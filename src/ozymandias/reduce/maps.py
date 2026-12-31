"""Projections and slices of cells and particles."""

from dataclasses import dataclass, field

import numpy as np
import unyt

from ..parallel import num_threads, thread_map
from . import kernels


@dataclass
class Map:
    """Images on a common pixel grid. ``m["name"]`` has shape (ny, nx), y upwards."""

    data: dict
    units: dict
    extent: tuple  # (left, right, bottom, top) around the centre, code lengths
    basis: np.ndarray  # rows: image x, image y, and the direction towards the observer
    center: tuple
    depth: float | None
    weight: str | None
    weights: np.ndarray | None = None  # sum of weights per pixel, in code units
    registry: object = field(default=None, repr=False)
    when: dict | None = None  # "time" in seconds, since the Big Bang if there is a "redshift"

    def __getitem__(self, name):
        return unyt.unyt_array(self.data[name], self.units[name], registry=self.registry)

    @property
    def pixel(self):
        """Pixel size in code lengths."""
        ny, nx = next(iter(self.data.values())).shape
        return (self.extent[1] - self.extent[0]) / nx

    def extent_in(self, unit):
        """Extent for ``imshow(..., origin="lower", extent=...)`` in another unit."""
        values = unyt.unyt_array(self.extent, "code_length", registry=self.registry)
        return tuple(values.to_value(unit).tolist())


def moment(ds):
    """The time of an output, as results keep it."""
    from ..finders.cosmology import Cosmology

    cosmology = Cosmology.of(ds)
    if cosmology is None:
        return {"time": float(ds.meta.time * ds.meta.unit_t), "redshift": None}
    return {"time": float(cosmology.seconds()), "redshift": float(1 / cosmology.a - 1)}


_NAMED = {
    "x": ((0, 1, 0), (0, 0, 1), (1, 0, 0)),
    "y": ((0, 0, 1), (1, 0, 0), (0, 1, 0)),
    "z": ((1, 0, 0), (0, 1, 0), (0, 0, 1)),
}


def camera(los, up, axis, ndim):
    """Orthonormal rows (image x, image y, towards the observer); right-handed."""
    if ndim == 2:
        if los != "z" or up is not None:
            raise ValueError("a 2D output is always seen along z")
        return np.eye(3)
    if isinstance(los, str) and los in _NAMED and up is None:
        return np.array(_NAMED[los], float)
    axis = np.asarray(axis, float)
    if isinstance(los, str):
        if los in _NAMED:
            n = np.array(_NAMED[los][2], float)
        elif los == "faceon":
            n = axis
        elif los == "edgeon":
            helper = np.eye(3)[np.argmin(np.abs(axis))]
            n, up = np.cross(helper, axis), axis if up is None else up
        else:
            raise ValueError("los is a vector, 'x', 'y', 'z', 'faceon' or 'edgeon'")
    else:
        n = np.asarray(los, float)
    if n.shape != (3,) or not np.linalg.norm(n) > 0:
        raise ValueError("the line of sight needs 3 components and a non-zero length")
    n = n / np.linalg.norm(n)
    if up is None:
        up = (0, 0, 1) if abs(n[2]) < 0.999 else (0, 1, 0)
    v = np.asarray(up, float) - np.dot(up, n) * n
    if np.linalg.norm(v) < 1e-8 * np.linalg.norm(up):
        raise ValueError("'up' is parallel to the line of sight")
    v /= np.linalg.norm(v)
    basis = np.array([np.cross(v, n), v, n])
    # Remove roundoff so that views along the grid use the exact method.
    nearest = np.rint(basis)
    return nearest if np.allclose(basis, nearest, atol=1e-12) else basis


def _window(table, basis, width, resolution):
    """Image size in code lengths and pixels; pixels are square."""
    meta = table.ds.meta
    ndim = meta.ndim
    if width is None:
        region = table.region
        half = region.half_extent(ndim) if hasattr(region, "half_extent") else 0.5 * meta.width
        reach = np.abs(basis[:2, :ndim]) @ half
        width = 2 * reach
        if hasattr(region, "radius") and not hasattr(region, "axis"):
            width = np.full(2, 2 * region.radius)
    else:
        width = np.broadcast_to(np.asarray(table.ds.length(width), float), (2,)).copy()
    if np.any(width <= 0):
        raise ValueError("the image width must be positive")
    if np.any(np.asarray(resolution) < 1):
        raise ValueError("the image needs at least one pixel")
    if np.ndim(resolution) == 0:
        px = width.max() / int(resolution)
        shape = np.maximum(np.ceil(width / px - 1e-9), 1).astype(int)
    else:
        shape = np.asarray(resolution, int)
        px = width[0] / shape[0]
        if not np.isclose(width[1] / shape[1], px):
            raise ValueError("pixels must be square: use the same width / resolution on both axes")
    if np.any(shape < 1) or np.prod(shape.astype(float)) > 4e9:
        raise ValueError(f"invalid image size {tuple(shape)}")
    return -0.5 * shape * px, px, tuple(int(n) for n in shape)


def _camera_positions(table, basis):
    x = np.asarray(table.eval("offset"))
    x = x.astype(float)
    return x @ basis[:, : x.shape[1]].T


def _names(fields):
    fields = [fields] if isinstance(fields, str) else list(fields)
    if not fields or len(set(fields)) != len(fields):
        raise ValueError("give at least one field, each only once")
    return fields


def weights_of(table, weight):
    """Numbers of a weight for views, which already count the size of every cell."""
    values, unit = table.column(weight)
    if hasattr(table, "is_mesh"):
        unit = unyt.Unit(unit, registry=table.ds.units)
        for per_volume in ("dimensionless", "code_density", "code_pressure"):
            whole = unyt.Unit(f"{per_volume}*code_length**{table.ds.meta.ndim}", registry=table.ds.units)
            if unit.dimensions == whole.dimensions:
                raise ValueError(
                    f"{weight!r} is a total per cell, and maps, grids and rays already multiply by the size "
                    "of each cell, so large cells would count twice; for a mean by mass use "
                    "weight='density', and in general a quantity per volume"
                )
    return values


def _threads(table, threads, bytes_per_copy, rows):
    """Number of threads, limited by the work and by the memory of their private results."""
    count = num_threads(threads or table.threads)
    return max(1, min(count, int(4e9 // max(bytes_per_copy, 1)), rows // 20000 + 1))


def _in_threads(kernel, n, make, count):
    """Run ``kernel(first, last, out)`` on equal shares and add the results in order."""
    edges = np.linspace(0, n, count + 1).astype(int)

    def work(t):
        out = make()
        kernel(edges[t], edges[t + 1], out)
        return out

    parts = thread_map(work, range(count), count)
    for other in parts[1:]:
        parts[0] += other
    return parts[0]


def _in_bands(kernel, x, y, wide, tall, geometry, img, count):
    """Run ``kernel(items, first row, last row)`` on bands of rows in parallel.

    Every pixel adds its items in the same order whatever the number of threads.
    """
    ny, nx, _ = img.shape
    first, start, index = kernels.bands(x, y, wide, tall, *geometry, nx, ny, count)
    work = lambda b: kernel(index[start[b] : start[b + 1]], first[b], first[b + 1])  # noqa: E731
    thread_map(work, range(count), count)


def _repeats(table, basis, corner, px, shape, depth):
    """Box length along each camera axis for views in which periodic copies belong.

    That is the case along grid axes when the view is no larger than the box: a cell
    crossing the edge then shows its other half on the opposite side.
    """
    meta = table.ds.meta
    out = np.zeros(3)
    for k, size in enumerate((shape[0] * px, shape[1] * px, depth or np.inf)[: meta.ndim]):
        axis = int(np.argmax(np.abs(basis[k])))
        box = float(meta.width[axis])
        if abs(basis[k, axis]) == 1 and meta.periodic[axis] and size <= box * (1 + 1e-9):
            out[k] = box
    return out


def _with_copies(pos, half, low, high, repeats):
    """Positions including periodic copies that reach the view, and their row numbers."""
    rows = np.arange(len(pos))
    for k in np.flatnonzero(repeats):
        box = repeats[k]
        reach = int(np.ceil((max(-low[k], high[k]) + half.max(initial=0)) / box + 0.5))
        found = []
        for m in range(-reach, reach + 1):
            p = pos[:, k] + m * box
            keep = np.flatnonzero((p + half[rows] > low[k]) & (p - half[rows] < high[k]))
            moved = pos[keep]
            moved[:, k] = p[keep]
            found.append((moved, rows[keep]))
        pos, rows = (np.concatenate(v) for v in zip(*found, strict=True))
    return pos, rows


def _deposit(table, basis, corner, px, shape, depth, total, threads, repeats, exact):
    """Sum of ``total`` (n, nq) per pixel, by the exact method for each cell size."""
    nx, ny = shape
    pos = _camera_positions(table, basis)
    level = table.raw("level") if hasattr(table, "is_mesh") else None
    half = np.full(len(pos), 0.5 * px) if level is None else 0.5 * table.raw("dx")
    if np.any(repeats):
        far = 0.5 * depth if depth else np.inf
        low = np.array([corner[0], corner[1], -far])
        high = np.array([corner[0] + nx * px, corner[1] + ny * px, far])
        pos, rows = _with_copies(pos, half, low, high, repeats)
        half, total = half[rows], total[rows]
        level = None if level is None else level[rows]
    x, y, z = np.ascontiguousarray(pos.T)
    nq = total.shape[1]
    d = depth or 0.0
    geometry = (corner[0], corner[1], px)
    img = np.zeros((ny, nx, nq))
    count = min(_threads(table, threads, 0, len(x)), ny)
    if level is None:
        run = lambda *a: kernels.deposit_points(*a, x, y, z, total, d, *geometry, img)  # noqa: E731
        _in_bands(run, x, y, half, half, geometry, img, count)
        return img

    if table.ds.meta.ndim == 2:
        d = 0.0
    aligned = np.array_equal(np.abs(basis), np.abs(basis).round())
    size = table.ds.meta.coarse_size * np.exp2(-level.astype(float))
    small = size < px
    if small.any():
        # A tilted cube has the same mass, centre and second moments as this square.
        x1, y1, z1, h1, t1 = (np.ascontiguousarray(v[small]) for v in (x, y, z, half, total))
        run = lambda *a: kernels.deposit_squares(*a, x1, y1, z1, h1, t1, d, *geometry, img)  # noqa: E731
        _in_bands(run, x1, y1, h1, h1, geometry, img, count)
    if small.all():
        return img
    if not aligned:
        _tilted(x, y, z, half, total, level, ~small, basis, d, geometry, img, count, exact)
        return img
    for lv in np.unique(level[~small]):
        rows = np.flatnonzero(level == lv)
        dx = size[rows[0]]
        # Grid lines pass through the cell edges of this level.
        gx = x[rows[0]] - 0.5 * dx
        gy = y[rows[0]] - 0.5 * dx
        gx += np.floor((corner[0] - gx) / dx) * dx
        gy += np.floor((corner[1] - gy) / dx) * dx
        col = np.rint((x[rows] - gx) / dx - 0.5).astype(np.int64)
        row = np.rint((y[rows] - gy) / dx - 0.5).astype(np.int64)
        gnx = int(np.ceil((corner[0] + nx * px - gx) / dx)) + 1
        gny = int(np.ceil((corner[1] + ny * px - gy) / dx)) + 1
        zl, tl = np.ascontiguousarray(z[rows]), np.ascontiguousarray(total[rows])
        cells = (col, row, zl, 0.5 * dx, tl, d)
        grid = _level_grid(cells, (gny, gnx, nq), count)
        _spread(grid, (gx, gy, dx, corner[0], corner[1], px), img, count)
    return img


STEPS = 16  # positions per pixel, along each axis, at which footprints are computed


def _tilted(x, y, z, half, total, level, use, basis, depth, geometry, img, count, exact):
    """Tilted cubes wider than a pixel. Levels with many cells share footprints, unless ``exact``."""
    px = geometry[2]
    wide, tall, deep = np.abs(basis).sum(1)
    if depth:
        use = use & (np.abs(z) - deep * half < 0.5 * depth)
    rest = use.copy()
    if not exact:
        whole = use & (np.abs(z) + deep * half <= 0.5 * depth) if depth else use
        for lv in np.unique(level[whole]):
            rows = np.flatnonzero(whole & (level == lv))
            h = half[rows[0]]
            # Computing the footprints must cost less than it saves, and fit in memory.
            if len(rows) < 2 * (STEPS + 1) ** 2 or h > 50 * px:
                continue
            stamps = kernels.make_stamps(h / px, basis, STEPS)
            x1, y1, t1 = (np.ascontiguousarray(v[rows]) for v in (x, y, total))
            args = (x1, y1, t1, stamps, *geometry, img)
            # Footprint arrays reach up to a pixel beyond the cell.
            du, dv = np.full(len(rows), h * wide + 2 * px), np.full(len(rows), h * tall + 2 * px)
            _in_bands(_after(kernels.deposit_stamps, args), x1, y1, du, dv, geometry, img, count)
            rest[rows] = False
    if rest.any():
        x1, y1, z1, h1, t1 = (np.ascontiguousarray(v[rest]) for v in (x, y, z, half, total))
        args = (x1, y1, z1, h1, t1, basis, depth, *geometry, img)
        _in_bands(_after(kernels.deposit_cubes, args), x1, y1, h1 * wide, h1 * tall, geometry, img, count)


def _after(kernel, args):
    return lambda *first: kernel(*first, *args)


def _level_grid(cells, shape, count):
    grid = np.zeros(shape)
    x, y, none = cells[0] + 0.5, cells[1] + 0.5, np.zeros(len(cells[0]))
    run = lambda *a: kernels.deposit_level(*a, *cells, grid)  # noqa: E731
    _in_bands(run, x, y, none, none, (0.0, 0.0, 1.0), grid, min(count, shape[0]))
    return grid


def _spread(grid, geometry, img, count):
    starts = np.linspace(0, len(img), count + 1).astype(int)
    work = lambda t: kernels.spread_level(starts[t], starts[t + 1], grid, *geometry, img)  # noqa: E731
    thread_map(work, range(count), count)


def _smoothed(table, basis, corner, px, shape, depth, total, threads, repeats, exact, smooth):
    """Blur every level by ``smooth`` cell sizes, keeping its total."""
    from scipy.ndimage import gaussian_filter

    level = table.raw("level")
    nx, ny = shape
    out = np.zeros((ny, nx, total.shape[1]))
    for lv in np.unique(level):
        sigma = smooth * table.ds.meta.coarse_size / 2.0 ** int(lv) / px
        rows = np.flatnonzero(level == lv)
        part = _select(table, rows)
        # Include surroundings that blur into the image.
        pad = int(np.ceil(4 * sigma)) if sigma > 0.1 else 0
        if (nx + 2 * pad) * (ny + 2 * pad) > 2e8:
            raise ValueError("smoothing this image needs too much memory; reduce 'smooth' or its resolution")
        img = _deposit(
            part,
            basis,
            corner - pad * px,
            px,
            (nx + 2 * pad, ny + 2 * pad),
            depth,
            total[rows],
            threads,
            repeats,
            exact,
        )
        if pad:
            img = gaussian_filter(img, (sigma, sigma, 0), mode="constant", truncate=4)
        out += img[pad : pad + ny, pad : pad + nx]
    return out


def _select(table, rows):
    from ..dataset import Subset

    return Subset(table, rows)


def project(table, fields, weight=None, los="z", up=None, width=None, resolution=512, depth=None,
            smooth=None, exact=False, threads=None):  # fmt: skip
    ds = table.ds
    ndim = ds.meta.ndim
    if ndim == 1:
        raise ValueError("a 1D output has no projection; use profile()")
    fields = _names(fields)
    cells = hasattr(table, "is_mesh")
    basis = camera(los, up, table.frame.axis, ndim)
    corner, px, shape = _window(table, basis, width, resolution)
    if depth is not None:
        if ndim == 2:
            raise ValueError("a 2D output has no depth")
        depth = float(ds.length(depth))
        if depth <= 0:
            raise ValueError("depth must be positive")
    columns, units = zip(*[table.column(f) for f in fields], strict=True)
    size = table.raw("volume") if cells else np.ones(len(table))
    base = size if weight is None else size * weights_of(table, weight)
    total = np.empty((len(table), len(fields) + 1))
    for q, values in enumerate(columns):
        total[:, q] = values * base
    total[:, -1] = base
    repeats = _repeats(table, basis, corner, px, shape, depth)
    if smooth:
        if not cells:
            raise ValueError("smooth applies to cells only")
        img = _smoothed(table, basis, corner, px, shape, depth, total, threads, repeats, exact, float(smooth))
    else:
        img = _deposit(table, basis, corner, px, shape, depth, total, threads, repeats, exact)
    norm = img[..., -1]
    data, out_units = {}, {}
    for q, name in enumerate(fields):
        if weight is None:
            # Cells in 3D give a column along the line of sight, in 2D the mean over the pixel.
            data[name] = img[..., q] / px**2
            power = "" if cells and ndim == 2 else "*code_length" if cells else "/code_length**2"
            out_units[name] = f"({units[q]}){power}"
        else:
            with np.errstate(invalid="ignore", divide="ignore"):
                data[name] = np.where(norm != 0, img[..., q] / norm, np.nan)
            out_units[name] = units[q]
    nx, ny = shape
    extent = (corner[0], corner[0] + nx * px, corner[1], corner[1] + ny * px)
    extent = tuple(float(e) for e in extent)
    return Map(
        data, out_units, extent, basis, table.frame.center, depth, weight, norm.copy(), ds.units, moment(ds)
    )


def slice_plane(table, fields, los="z", up=None, width=None, resolution=512):
    ds = table.ds
    ndim = ds.meta.ndim
    if ndim == 1 or not hasattr(table, "is_mesh"):
        raise ValueError("slices need cells in 2D or 3D")
    fields = _names(fields)
    basis = camera(los, up, table.frame.axis, ndim)
    corner, px, shape = _window(table, basis, width, resolution)
    columns, units = zip(*[table.column(f) for f in fields], strict=True)
    values = np.stack([np.asarray(c, float) for c in columns], axis=1)
    x, y, z = np.ascontiguousarray(_camera_positions(table, basis).T)
    nx, ny = shape
    img = np.full((ny, nx, len(fields)), np.nan)
    half = 0.5 * table.raw("dx")
    kernels.fill_slice(
        x, y, z, half, values, np.ascontiguousarray(basis[:, :ndim]), corner[0], corner[1], px, img
    )
    extent = (corner[0], corner[0] + nx * px, corner[1], corner[1] + ny * px)
    data = {n: img[..., q] for q, n in enumerate(fields)}
    extent = tuple(float(e) for e in extent)
    return Map(
        data,
        dict(zip(fields, units, strict=True)),
        extent,
        basis,
        table.frame.center,
        0.0,
        None,
        None,
        ds.units,
        moment(ds),
    )
