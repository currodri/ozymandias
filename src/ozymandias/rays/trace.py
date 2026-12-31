"""Following rays through the cells of a table."""

from dataclasses import dataclass, field

import numpy as np
import unyt

from .. import gpu
from ..gpu.march import CHANNELS, LIGHT
from ..parallel import num_threads, thread_map
from ..reduce.maps import moment, weights_of
from . import kernels
from .cameras import Lines


class RayTree:
    """The cells of a table arranged for rays. Parts of the box without cells are empty."""

    def __init__(self, meta, level, ijk):
        self.finest = int(level.max(initial=0))
        size = np.ones(3, np.int64)
        size[: meta.ndim] = meta.ncoarse
        self.size = size
        self.scale = float(meta.coarse_size) / 2.0**self.finest  # length of a finest cell
        self.wrap = np.zeros(3, bool)
        self.wrap[: meta.ndim] = meta.periodic
        ijk = np.asarray(ijk, np.int64)
        self.roots, self.child = kernels.build(level, ijk, size, self.finest, meta.ndim)
        self.uploaded = {}  # GPU copies

    @property
    def fits_gpu(self):
        """GPUs count finest cells in 32 bits."""
        many = self.child.shape[1]
        return many == 8 and self.finest < 31 and int(self.size.max()) << self.finest < 2**31

    def on(self, backend):
        if backend not in self.uploaded:
            info = np.array([self.finest, *self.size, *self.wrap], np.int32)
            arrays = info, self.roots.astype(np.int32), self.child.astype(np.int32)
            self.uploaded[backend] = backend.upload(*arrays)
        return self.uploaded[backend]

    def window(self, center):
        """The part of space that rays see: the box, moved along periodic axes to be
        centred on ``center``, or repeated without end if that is infinite."""
        full = self.size * 2.0**self.finest
        if np.all(np.isinf(center)):
            return np.where(self.wrap, -np.inf, 0.0), np.where(self.wrap, np.inf, full)
        middle = np.full(3, 0.5) * full
        middle[: len(center)] = np.asarray(center, float) / self.scale
        shift = np.where(self.wrap, middle - 0.5 * full, 0.0)
        return shift, shift + full

    def arrays(self, table, aim):
        center = table.frame.center if aim.center is None else aim.center
        return self.roots, self.child, self.size, self.wrap, self.finest, *self.window(center)


@dataclass
class RayImage:
    """One value per pixel for each quantity; ``image["name"]`` has units."""

    data: dict
    units: dict
    camera: object
    basis: np.ndarray | None = None  # rows: image x, image y, towards the observer
    extent: tuple | None = None  # of a parallel view, in code lengths around the centre
    weights: np.ndarray | None = None
    optical_depth: dict = field(default_factory=dict)
    registry: object = field(default=None, repr=False)
    when: dict | None = None  # as in Map

    def __getitem__(self, name):
        return unyt.unyt_array(self.data[name], self.units[name], registry=self.registry)

    def extent_in(self, unit):
        values = unyt.unyt_array(self.extent, "code_length", registry=self.registry)
        return tuple(values.to_value(unit).tolist())


@dataclass
class Crossings:
    """Cells met by every ray, from its start onwards."""

    start: np.ndarray  # ray r owns entries start[r] to start[r + 1]
    rows: np.ndarray  # row of each cell in the table
    distance: object  # from the start of the ray to the cell, with units
    length: object  # path inside the cell, with units

    def __len__(self):
        return len(self.start) - 1

    def __getitem__(self, ray):
        """(rows, distance, length) of one ray."""
        ray = range(len(self))[ray]
        part = slice(self.start[ray], self.start[ray + 1])
        return self.rows[part], self.distance[part], self.length[part]


def _run(table, aim, work, threads, begin=0, end=None, rays=4096):
    """Call ``work(first, last, rays)`` on chunks of pixels, with rays in tree units."""
    end = int(np.prod(aim.shape)) if end is None else end
    total = end - begin
    count = num_threads(threads or table.threads)
    chunk = max(1, min(rays // aim.samples + 1, total // count + 1))
    scale = table.raytree.scale

    def one(first):
        last = min(first + chunk, end)
        o, d, near, far = aim.rays(first, last)
        o, near, far = np.array(o / scale), near / scale, far / scale
        return work(first, last, (o, np.ascontiguousarray(d), near, far))

    return thread_map(one, range(begin, end, chunk), count)


def _on_gpu(backend, table, aim, mode, power, values, back, nq, threads, batch=2**21):
    """Rows of the image in float32. Rays are set up in float64, a batch at a time."""
    tree = table.raytree
    on_device, columns = tree.on(backend), backend.values(np.ascontiguousarray(values, np.float32))
    window = tree.arrays(table, aim)[2:]
    total, k = int(np.prod(aim.shape)), aim.samples
    size = max(1, batch // k)
    back = np.asarray(back, np.float32)
    out = []
    for first in range(0, total, size):
        last = min(first + size, total)
        n = (last - first) * k
        cell, inside = np.empty((n, 3), np.int32), np.empty((n, 3), np.float32)
        start, rest = np.empty(n, np.float32), np.empty(n, np.float32)
        direction = np.empty((n, 3), np.float32)

        def prepare(i, j, rays, to=(cell, inside, start, rest), direction=direction, first=first):
            part = slice((i - first) * k, (j - first) * k)
            kernels.begin(*window, *rays, *(a[part] for a in to))
            direction[part] = rays[1]

        _run(table, aim, prepare, threads, first, last, rays=2**15)
        rays = cell, inside, start, rest, direction
        out.append(backend.run(on_device, columns, back, rays, mode, power, k, nq))
    return np.concatenate(out).astype(float)


def _largest(values):
    """Largest finite magnitude of each column: float32 cannot hold every unit system."""
    size = np.where(np.isfinite(values), np.abs(values), 0.0).max(axis=0, initial=0.0)
    return np.where(size > 0, size, 1.0)


def _names(names):
    names = [names] if isinstance(names, str) else list(names)
    if not names or len(set(names)) != len(names):
        raise ValueError("give at least one field, each only once")
    return names


def _check(camera):
    if int(camera.samples) != camera.samples or camera.samples < 1:
        raise ValueError("samples is a whole number of rays per pixel axis")


def _packed(table, fields, weight):
    """Fields times weight, and the weight, side by side for each cell; with their units."""
    key = tuple(fields), weight, table.ds.fields.version
    if table.kept is not None and key in table.kept:
        return table.kept[key]
    columns, units = zip(*[table.column(f) for f in fields], strict=True)
    weights = np.ones(len(table)) if weight is None else weights_of(table, weight)
    values = np.empty((len(table), len(fields) + 1))
    for q, c in enumerate(columns):
        values[:, q] = c if weight is None else c * weights
    values[:, -1] = weights
    if table.kept is not None:
        table.kept[key] = values, units
    return values, units


def trace(table, camera, fields, weight=None, operation="integral", per_solid_angle=False, backend=None,
          threads=None):  # fmt: skip
    if operation not in ("integral", "max"):
        raise ValueError("operation is 'integral' or 'max'")
    if (weight is not None or per_solid_angle) and operation == "max":
        raise ValueError("the maximum takes no weight and no solid angle")
    if weight is not None and per_solid_angle:
        raise ValueError("give either a weight or per_solid_angle")
    _check(camera)
    fields = _names(fields)
    aim = camera.aim(table)
    values, units = _packed(table, fields, weight)
    tree = table.raytree
    arrays = tree.arrays(table, aim)
    pixels = int(np.prod(aim.shape))
    out = np.empty((pixels, values.shape[1]))
    kind = 1 if operation == "max" else 0
    device = gpu.choose(backend, pixels * aim.samples, len(table), tree.fits_gpu)
    if device:
        top = _largest(values)
        out = _on_gpu(device, table, aim, kind, per_solid_angle, values / top, [0], len(top), threads) * top
    else:

        def work(i, j, rays):
            kernels.integrate(*arrays, *rays, aim.samples, values, per_solid_angle, kind, out[i:j])

        _run(table, aim, work, threads)
    data, out_units = {}, {}
    scale = tree.scale**3 if per_solid_angle else tree.scale
    power = "*code_length**3" if per_solid_angle else "*code_length"
    norm = out[:, -1]
    for q, (name, unit) in enumerate(zip(fields, units, strict=True)):
        if kind == 1:
            image, out_units[name] = np.where(np.isinf(out[:, q]), np.nan, out[:, q]), unit
        elif weight is None:
            image, out_units[name] = out[:, q] * scale, f"({unit}){power}"
        else:
            with np.errstate(invalid="ignore", divide="ignore"):
                image, out_units[name] = np.where(norm != 0, out[:, q] / norm, np.nan), unit
        data[name] = image.reshape(aim.shape)
    norm = None if kind == 1 else (norm * scale).reshape(aim.shape)
    return RayImage(
        data, out_units, camera, aim.basis, aim.extent, norm, {}, table.ds.units, moment(table.ds)
    )


def radiate(table, camera, emission, absorption, background=None, backend=None, threads=None):
    emission = _names(emission)
    absorption = [absorption] if isinstance(absorption, str) else list(absorption)
    if len(absorption) == 1:
        absorption = absorption * len(emission)
    if len(absorption) != len(emission):
        raise ValueError("give one absorption for all channels or one for each")
    _check(camera)
    system = table.ds.fields.system
    _, inverse = system.factor("1/code_length")
    kappa, tables = [], {}
    for name in absorption:
        if name not in tables:
            values, unit = table.column(name)
            factor, dim = system.factor(unit)
            if dim != inverse:
                raise ValueError(f"the absorption {name!r} must be an inverse length, not {unit}")
            values = np.asarray(values, float) * factor
            if np.any(values < 0):
                raise ValueError(f"the absorption {name!r} has negative values")
            tables[name] = values
        kappa.append(tables[name])
    columns, units = zip(*[table.column(f) for f in emission], strict=True)
    out_units = {f: f"({u})*code_length" for f, u in zip(emission, units, strict=True)}
    back = np.zeros(len(emission))
    if background is not None:
        given = [background] * len(emission) if np.ndim(background) == 0 else background
        if len(given) != len(emission):
            raise ValueError("give one background for all channels or one for each")
        for q, (name, b) in enumerate(zip(emission, given, strict=True)):
            if not hasattr(b, "units"):
                raise ValueError("the background needs units, those of emission times length")
            back[q] = b.to_value(unyt.Unit(out_units[name], registry=table.ds.units))
    aim = camera.aim(table)
    tree = table.raytree
    arrays = tree.arrays(table, aim)
    shape = int(np.prod(aim.shape)), len(emission)
    out, depth = np.empty(shape), np.empty(shape)
    j_values = np.stack([np.asarray(c, float) for c in columns], axis=1)
    k_values = np.stack(kappa, axis=1)
    nq = len(emission)
    device = gpu.choose(backend, shape[0] * aim.samples, len(table), tree.fits_gpu and nq <= CHANNELS)
    if device:
        top = _largest(j_values)
        values = np.concatenate([j_values / top, np.minimum(k_values * tree.scale, 1e30)], axis=1)
        both = _on_gpu(device, table, aim, LIGHT, False, values, back / (top * tree.scale), nq, threads)
        out, depth = both[:, :nq] * (top * tree.scale), both[:, nq:]
    else:

        def work(i, j, rays):
            fixed = aim.samples, tree.scale, j_values, k_values, back
            kernels.transfer(*arrays, *rays, *fixed, out[i:j], depth[i:j])

        _run(table, aim, work, threads)
    data = {f: out[:, q].reshape(aim.shape) for q, f in enumerate(emission)}
    tau = {f: depth[:, q].reshape(aim.shape) for q, f in enumerate(emission)}
    return RayImage(
        data, out_units, camera, aim.basis, aim.extent, None, tau, table.ds.units, moment(table.ds)
    )


def crossings(table, camera, threads=None):
    _check(camera)
    aim = camera.aim(table)
    if aim.samples != 1:
        raise ValueError("crossings follow single rays; use samples=1")
    tree = table.raytree
    arrays = tree.arrays(table, aim)
    count = np.zeros(int(np.prod(aim.shape)), np.int64)
    none, nothing = np.empty(0, np.int64), np.empty(0)

    def measure(i, j, rays):
        kernels.crossings(*arrays, *rays, count[i:j], none, nothing, nothing)

    def record(i, j, rays):
        kernels.crossings(*arrays, *rays, start[i:j], rows, distance, length)

    _run(table, aim, measure, threads)
    start = np.concatenate([[0], np.cumsum(count)])
    rows = np.empty(max(start[-1], 1), np.int64)  # never empty: that would mean counting
    distance, length = np.empty(len(rows)), np.empty(len(rows))
    _run(table, aim, record, threads)
    q, n = table.ds.quantity, start[-1]
    return Crossings(
        start,
        rows[:n],
        q(distance[:n] * tree.scale, "code_length"),
        q(length[:n] * tree.scale, "code_length"),
    )


def line(table, start, end):
    return crossings(table, Lines(start, end))[0]
