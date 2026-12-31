"""User-facing access to one snapshot."""

import warnings
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import unyt

from . import io  # noqa: F401  (registers formats)
from .config import load_config
from .fields.compiler import evaluate
from .fields.registry import FieldSet, condition
from .io.base import find_reader
from .mesh.tree import Tree
from .parallel import num_threads, thread_map
from .select.regions import Box, Cylinder, Everything, Region, Sphere

FAMILIES = {"dm": 1, "star": 2, "cloud": 3, "debris": 4}  # numbers in RAMSES particle files
# Before RAMSES wrote families: stars have a birth time, and clouds around sinks a negative identity
UNMARKED = {
    "dm": "birth_time == 0 and identity > 0",
    "star": "birth_time != 0",
    "cloud": "birth_time == 0 and identity < 0",
}


def load(path, config=None, fields=None, threads=None):
    """Open a snapshot. Only small header files are read until data is requested.

    ``config`` completes the description of the output; ``fields`` is a file, or
    list of files, with your own field definitions.
    """
    path = Path(path).expanduser()
    if not path.is_dir():
        raise FileNotFoundError(f"no output directory at {path}")
    ds = Dataset(find_reader(path)(path, load_config(config)), threads)
    for file in [fields] if isinstance(fields, str | Path) else fields or []:
        ds.fields.load(file)
    return ds


def _registry(meta):
    reg = unyt.UnitRegistry()
    dims = unyt.dimensions
    length, density, time = meta.unit_l, meta.unit_d, meta.unit_t
    velocity = length / time
    rt = meta.params.get("rt", {})
    for name, cgs, dim in [
        ("code_length", length * 1e-2, dims.length),
        ("code_time", time, dims.time),
        ("code_density", density * 1e3, dims.density),
        ("code_mass", density * length**3 * 1e-3, dims.mass),
        ("code_velocity", velocity * 1e-2, dims.velocity),
        ("code_pressure", density * velocity**2 * 1e-1, dims.pressure),
        ("code_photon_flux", float(rt.get("unit_pf", 1.0)) * 1e4, dims.length**-2 / dims.time),
        # Gaussian field: B**2 / (8 pi) is a pressure.
        (
            "code_magnetic",
            np.sqrt(4 * np.pi * density) * velocity * 10**-0.5,
            dims.magnetic_field_cgs,
        ),
    ]:
        reg.add(name, base_value=cgs, dimensions=dim)
    return reg


@dataclass(frozen=True)
class Frame:
    """Origin, direction and bulk motion used by ``offset``, ``radius``, ``rhat``,
    ``axis`` and ``bulk_velocity`` in expressions. Values are in code units."""

    center: tuple
    axis: tuple = (0.0, 0.0, 1.0)
    bulk_velocity: tuple = (0.0, 0.0, 0.0)


class Dataset:
    def __init__(self, reader, threads=None):
        self.reader = reader
        self.meta = reader.meta
        self.threads = threads
        self.units = _registry(self.meta)
        self.fields = FieldSet(self)
        self.sources = {}  # masses for accel() and potential()

    def __repr__(self):
        m = self.meta
        return (
            f"<{m.format} output, {m.ndim}D, levels {m.levelmin}-{m.levelmax}, "
            f"{m.ndomain} files, {len(self.reader.cell_fields)} cell fields>"
        )

    # -- units -----------------------------------------------------------------------

    def quantity(self, value, unit):
        """Numbers with a unit, which may be a code unit of this output such as ``code_length``."""
        return unyt.unyt_array(value, unit, registry=self.units)

    def length(self, value):
        """Length in code units from a number, ``(value, unit)`` or unyt quantity."""
        if isinstance(value, unyt.unyt_array):
            return self.quantity(value.to_value("cm"), "cm").to_value("code_length")
        if isinstance(value, tuple) and len(value) == 2 and isinstance(value[1], str):
            return self.quantity(np.asarray(value[0], float), value[1]).to_value("code_length")
        return np.asarray(value, float)

    @property
    def time(self):
        """Time of the output."""
        return self.quantity(self.meta.time, "code_time")

    def age(self, birth_time, clock=None):
        """Ages of stars from ``birth_time`` as stored. In cosmological runs, NaN for what was never born.

        Such runs store "conformal" or "proper" times. By default the values decide, then ``use_proper_time``
        or ``rt_star`` in the namelist. ``clock`` insists on one.
        """
        from .clock import ages

        return ages(self, birth_time, clock)

    @property
    def center(self):
        """Middle of the box, in code units."""
        return 0.5 * self.meta.width

    # -- user-defined fields -----------------------------------------------------------

    def define(self, name, expr, units=None, params=None, replace=False):
        """Define a field from an expression; units are checked immediately."""
        self.fields.define(name, expr, units, params, replace)

    def field(self, name, units=None, replace=False):
        """Decorator: define a field with a Python function of the data table."""
        return self.fields.function(name, units, replace)

    def source(self, name, table, mass, softening=None, theta=0.5, method="tree", replace=False):
        """Name a set of masses, so that expressions can use ``accel(name)`` and ``potential(name)``.

        ``mass`` is a field or expression on ``table`` (cells or particles). For other bodies,
        such as sinks, ``table`` is an array of positions and ``mass`` one of masses. ``softening``
        is a length or an expression: the radius beyond which an element acts as a point.
        Cells default to a value that suits a uniform cube. A smaller ``theta`` is more
        accurate and slower; ``method="direct"`` sums every pair.
        """
        from .gravity.sources import Source

        if name in self.sources and not replace:
            raise ValueError(f"the source {name!r} exists; pass replace=True to change it")
        self.sources[name] = Source(self, table, mass, softening, theta, method)
        self.fields.version += 1

    def frame(self, center=None, axis=(0, 0, 1), bulk_velocity=(0, 0, 0)):
        """Origin, axis and motion that ``offset``, ``radius``, ``rhat``, ``axis``, ``bulk_velocity`` and the
        views ``"faceon"`` and ``"edgeon"`` refer to. Pass it to ``cells`` or ``particles``."""
        center = self.center if center is None else self._center(center)
        axis = np.asarray(axis, float)
        if axis.shape != (3,) or not np.linalg.norm(axis) > 0:
            raise ValueError("the axis needs 3 components and a non-zero length")
        axis = axis / np.linalg.norm(axis)
        v = bulk_velocity
        if isinstance(v, tuple) and len(v) == 2 and isinstance(v[1], str):
            v = self.quantity(np.asarray(v[0], float), v[1])
        if isinstance(v, unyt.unyt_array):
            v = self.quantity(v.to_value("cm/s"), "cm/s").to_value("code_velocity")
        v = np.asarray(v, float)
        if v.shape != (3,):
            raise ValueError("the bulk velocity needs 3 components")
        return Frame(tuple(center), tuple(axis), tuple(v))

    # -- regions ---------------------------------------------------------------------

    def _bind(self, region):
        return region.bind(self.meta.width, self.meta.periodic)

    def _center(self, center):
        center = np.atleast_1d(self.length(center))
        if center.shape != (self.meta.ndim,):
            raise ValueError(f"the centre needs {self.meta.ndim} coordinates")
        return center

    def box(self, center, widths):
        """A box with one width for all axes or one for each."""
        return self._bind(Box(self._center(center), self.length(widths)))

    def sphere(self, center, radius):
        """A sphere; a circle in 2D and an interval in 1D."""
        return self._bind(Sphere(self._center(center), self.length(radius)))

    def cylinder(self, center, axis, radius, height):
        """A cylinder of full length ``height`` around an axis."""
        if self.meta.ndim != 3:
            raise ValueError("cylinders exist only in 3D")
        c = self._center(center)
        return self._bind(Cylinder(c, axis, self.length(radius), self.length(height)))

    # -- data ------------------------------------------------------------------------

    def cells(self, region=None, levelmax=None, overlap=False, frame=None, threads=None):
        """Leaf cells, optionally inside ``region``.

        Cells are chosen by their centre, or with ``overlap=True`` if any part
        may touch the region. With ``levelmax`` finer cells are replaced by the
        coarser averages stored in the output.
        """
        lmax = self.meta.levelmax if levelmax is None else int(levelmax)
        if not 1 <= lmax:
            raise ValueError("levelmax must be at least 1")
        lmax = min(lmax, self.meta.levelmax)
        return Cells(self, region, lmax, overlap, frame, threads or self.threads)

    @property
    def particle_types(self):
        """Names of the kinds of particles that the output stores apart."""
        return list(self.reader.particle_fields)

    def particles(self, kind=None, region=None, frame=None, threads=None):
        """Particles of one type. RAMSES keeps all in one file: "dm", "star", "cloud" and "debris" then
        select by the ``family`` it gives them, or in older outputs by birth time and sign of the identity."""
        kinds = self.particle_types
        if kind is None:
            if not kinds:
                raise ValueError("this output has no particles")
            kind = kinds[0]
        if kind not in kinds:
            mixed = self.reader.particle_fields.get("particles", {})
            if kind in FAMILIES and "family" in mixed:
                return self.particles("particles", region, frame, threads).where(
                    f"family == {FAMILIES[kind]}"
                )
            if kind in UNMARKED and {"birth_time", "identity"} <= set(mixed):
                return self.particles("particles", region, frame, threads).where(UNMARKED[kind])
            raise ValueError(f"no particle type {kind!r}; this output has {kinds}")
        return Particles(self, kind, region, frame, threads or self.threads)

    def sinks(self):
        """Sink table as plain columns, with the unit expressions the file gives."""
        return self.reader.read_sinks()


class _Table:
    """Columns read or computed when first used, then kept."""

    _geometry = ()

    def _start(self, ds, region, frame, threads):
        self.ds = ds
        self.region = region
        self.threads = threads
        self.frame = frame or ds.frame(getattr(region, "center", None))
        self._cache = {}  # raw columns and geometry
        self._computed = {}  # user-defined fields
        self._programs = {}
        self._version = ds.fields.version
        self._kdtree = None
        self._raytree = None
        self.kept = None  # a dictionary while many views of the same fields are made

    def __repr__(self):
        return f"<{len(self):,} {'cells' if hasattr(self, 'is_mesh') else 'particles'} of {self.ds!r}>"

    def __contains__(self, name):
        return name in self._geometry or name in self.fields or name in self.ds.fields.definitions

    def __getitem__(self, name):
        """Column with units: code units for raw data, declared units for defined fields."""
        values = self.raw(name)
        if values.dtype == bool:
            return values
        if name in self.fields and self.fields[name].unit is None:
            warnings.warn(
                f"the unit of {name!r} is unknown and taken as dimensionless; set it in the config file",
                stacklevel=2,
            )
        return unyt.unyt_array(values, self.unit(name), registry=self.ds.units)

    def raw(self, name):
        """The same numbers as ``self[name]`` as a plain array.

        Raw fields keep the precision of the file; defined fields are float64.
        """
        if name in self._geometry or name in self.fields:
            if name not in self._cache:
                self.load([name])
            return self._cache[name]
        if name not in self.ds.fields.definitions:
            return self._run(self._compile(name))  # a vector of raw components, or an error
        item = self.ds.fields.definitions[name]
        self._refresh()
        if name not in self._computed:
            values = self._run(self._program(item)) if item.function is None else self._call(item)
            self._computed[name] = values
        return self._computed[name]

    def _refresh(self):
        """Forget computed fields if any definition changed since."""
        if self._version != self.ds.fields.version:
            self._computed.clear()
            self._programs.clear()
            self._version = self.ds.fields.version

    def unit(self, name):
        """Unit of a column, without reading it."""
        if name in self._geometry:
            power = self.ds.meta.ndim if name == "volume" else 1
            return "dimensionless" if name == "level" else f"code_length**{power}"
        if name in self.fields:
            return self.fields[name].unit or "dimensionless"
        fields = self.ds.fields
        item = fields.definitions.get(name)
        if item is None:
            return fields.system.name(self._compile(name).result.dim)
        if item.units is not None or item.function is not None:
            return item.units or "dimensionless"
        return fields.system.name(self._program(item).result.dim)

    def eval(self, expression, units=None):
        """Evaluate an expression without defining a field."""
        program = self._compile(expression, units)
        values = self._run(program)
        if values.dtype == bool:
            return values
        unit = units or self.ds.fields.system.name(program.result.dim)
        return unyt.unyt_array(values, unit, registry=self.ds.units)

    def where(self, test):
        """The rows that satisfy a condition, e.g. ``"density > 1e-24 * unit('g/cm**3')"``.

        An array with True or False for each row also works: ``np.isin(stars.raw("identity"), chosen)``.
        """
        mask = self._run(self._compile(condition(test))) if isinstance(test, str) else np.asarray(test)
        if mask.dtype != bool or mask.shape != (len(self),):
            raise ValueError(f"{test if isinstance(test, str) else 'array'!r} is no condition for each row")
        return Subset(self, np.flatnonzero(mask))

    def outside(self, regions):
        """The rows in none of the regions, such as ``[ds.sphere(x, r) for x, r in subhalos]``."""
        regions = [regions] if isinstance(regions, Region) else list(regions)
        keep = np.ones(len(self), bool)
        axes = "xyz"[: self.ds.meta.ndim]
        x = np.stack([self._coordinate(a) for a in axes], 1) if regions else None
        for region in regions:
            keep[keep] = ~region.contains(x[keep])
        return Subset(self, np.flatnonzero(keep))

    def column(self, name):
        """(numbers, unit) of a field or expression that gives one number per row."""
        if name in self:
            values, unit = self.raw(name), self.unit(name)
        else:
            result = self.eval(name)
            values = np.asarray(result)
            unit = str(result.units) if hasattr(result, "units") else "dimensionless"
        if values.ndim != 1:
            raise ValueError(f"{name!r} is a vector; use norm() or pick a component")
        return values, unit

    # -- neighbours ------------------------------------------------------------------

    @property
    def kdtree(self):
        """SciPy KD-tree of the positions, periodic where the box is."""
        if self._kdtree is None:
            from scipy.spatial import cKDTree

            meta = self.ds.meta
            box = np.where(meta.periodic, meta.width, 0.0)
            x = np.stack([self._coordinate(a) for a in "xyz"[: meta.ndim]], axis=1)
            self._kdtree = cKDTree(self._inside(x), boxsize=box)
        return self._kdtree

    def _inside(self, x):
        meta = self.ds.meta
        x = np.array(x, float)
        for a in np.flatnonzero(meta.periodic):
            x[:, a] %= meta.width[a]
            x[x[:, a] >= meta.width[a], a] = 0.0  # a tiny negative number rounds up to the width
        return x

    def nearest(self, points, k=1):
        """(distances, rows) of the ``k`` nearest cells or particles to each point."""
        points = self._inside(np.atleast_2d(self.ds.length(points)))
        return self.kdtree.query(points, k, workers=num_threads(self.threads))

    # -- reductions ------------------------------------------------------------------

    def project(self, fields, weight=None, los="z", up=None, width=None, resolution=512, depth=None,
                smooth=None, exact=False, threads=None):  # fmt: skip
        """Map of fields or expressions, centred on the frame.

        Without ``weight``, cells give the integral along the line of sight and
        particles the sum per area; with it, the weighted mean along the line.
        ``los`` is a vector towards the observer, "x", "y", "z", "faceon" or
        "edgeon". ``width`` is one length or two, ``resolution`` the number of
        pixels on the longer side. ``smooth`` blurs each cell by that many cell sizes.

        Every method conserves the total. Views along the grid are exact; in tilted
        views cells wider than a pixel share precomputed footprints, which ``exact``
        replaces by the exact, slower, volume behind each pixel.
        """
        from .reduce.maps import project

        return project(self, fields, weight, los, up, width, resolution, depth, smooth, exact, threads)

    def slice(self, fields, los="z", up=None, width=None, resolution=512):
        """Values on the plane through the frame centre, facing ``los``."""
        from .reduce.maps import slice_plane

        return slice_plane(self, fields, los, up, width, resolution)

    def grid(self, fields, weight=None, center=None, width=None, resolution=None, level=None,
             threads=None):  # fmt: skip
        """Fields on cubic pixels, each cell shared exactly among the pixels it overlaps.

        Cells give the mean over the pixel (by volume, or by volume times ``weight``), so the
        mass of a density is kept: ``sum(density * filled) * pixel**ndim``. Particles, as
        clouds one pixel wide, give the sum per volume, or the mean with ``weight``.
        The grid covers the region of the table, or ``width`` around ``center``.
        ``resolution`` is the number of pixels on the longest side (128) or on each;
        ``level`` instead aligns the pixels with the cells of that level.
        """
        from .reduce.grid import grid

        return grid(self, fields, weight, center, width, resolution, level, threads)

    # -- rays ------------------------------------------------------------------------

    @property
    def raytree(self):
        """These cells arranged for ray-tracing; space without cells is empty."""
        if self._raytree is None:
            from .rays.trace import RayTree

            if not hasattr(self, "is_mesh"):
                raise ValueError("rays need cells, not particles")
            self._raytree = RayTree(self.ds.meta, *self._leaves())
        return self._raytree

    def trace(self, camera, fields, weight=None, operation="integral", per_solid_angle=False, backend=None,
              threads=None):  # fmt: skip
        """Integrals (or weighted means, or maxima) of fields along the rays of a camera.

        With ``per_solid_angle`` the integrand is multiplied by the squared distance from
        the camera, which turns a density into mass per steradian.

        ``backend`` is "cpu" (float64, the default), "gpu" (float32) or "auto", which uses a
        GPU if there is one and enough rays. $OZY_BACKEND changes the default.
        """
        from .rays.trace import trace

        return trace(self, camera, fields, weight, operation, per_solid_angle, backend, threads)

    def radiate(self, camera, emission, absorption, background=None, backend=None, threads=None):
        """Light that reaches a camera from cells that emit and absorb, without scattering.

        ``emission`` is one field or a list of channels, in any unit per length;
        ``absorption`` is an inverse length, for all channels or one for each.
        ``backend`` is as in ``trace``.
        """
        from .rays.trace import radiate

        return radiate(self, camera, emission, absorption, background, backend, threads)

    def crossings(self, camera, threads=None):
        """The cells that each ray meets, in order, with distances and path lengths."""
        from .rays.trace import crossings

        return crossings(self, camera, threads)

    def line(self, start, end):
        """(rows, distance, length) of the cells between two points."""
        from .rays.trace import line

        return line(self, start, end)

    def histogram(self, names, bins=100, weight=None, limits=None, log=False, threads=None):
        """Histogram in one or more fields: counts, or the sum of ``weight``."""
        from .reduce.bins import histogram

        return histogram(self, names, bins, weight, limits, log, threads)

    def profile(self, name, fields, bins=50, weight=None, limits=None, log=False, quantiles=()):
        """Weighted statistics of fields in bins of ``name``. The default weight is the
        volume for cells and 1 for particles."""
        from .reduce.bins import profile

        return profile(self, name, fields, bins, weight, limits, log, quantiles)

    def sum(self, name):
        """Total of a field or expression."""
        from .reduce.bins import total

        return total(self, name)

    def mean(self, name, weight=None):
        """Weighted mean; the default weight is as in ``profile``."""
        from .reduce.bins import average

        return average(self, name, weight)

    def flux(self, density, radius=None, height=None, thickness=None, velocity="velocity",
             direction=None, samples=4):  # fmt: skip
        """Flow of any density through a sphere or a plane across the frame axis.

        Averages ``density * dot(velocity, normal)`` over a layer. ``direction``
        "out" or "in" keeps only that sense of motion ("in" is negative).
        The table must contain every cell that touches the layer.
        """
        from .reduce.bins import flux

        return flux(self, density, radius, height, thickness, velocity, direction, samples)

    def _compile(self, expression, units=None):
        return self.ds.fields.expression(expression, self.fields, units)

    def _program(self, item):
        self._refresh()
        if item.name not in self._programs:
            self._programs[item.name] = self.ds.fields.program(item.name, self.fields)
        return self._programs[item.name]

    def _call(self, item):
        values = item.function(self)
        if not hasattr(values, "units"):
            values = unyt.unyt_array(np.asarray(values), "dimensionless")
        out = np.asarray(values.to_value(unyt.Unit(item.units or "", registry=self.ds.units)), float)
        if out.shape != (len(self),):
            raise ValueError(f"field {item.name!r} returned shape {out.shape}, expected ({len(self)},)")
        return out

    def _run(self, program):
        self.load([n for kind, n in program.arrays if kind == "raw"])
        arrays = [self._array(kind, name) for kind, name in program.arrays]
        params = [float(self._setting(*v)) for v in program.params.values()]
        return evaluate(program, arrays, params, len(self), self.threads)

    def _array(self, kind, name):
        if kind == "stencil":
            return self._stencil(name[0])[:, name[1]]
        if kind == "gravity":
            return self._gravity(*name)
        if kind == "position":
            return self._coordinate(name)
        return np.ascontiguousarray(self.raw(name))

    def _gravity(self, kind, names, component):
        self._refresh()
        total = 0.0
        for name in names:
            if (kind, name) not in self._computed:
                x = np.stack([self._coordinate(a) for a in "xyz"], axis=1)
                values = self.ds.sources[name].pull(kind, x, self.threads)
                self._computed[kind, name] = values.reshape(len(x), 3 if kind == "accel" else 1)
            total = total + self._computed[kind, name][:, component]
        return np.ascontiguousarray(total)

    def _coordinate(self, axis):
        return self.raw(axis)

    def _setting(self, name, axis):
        if name == "wrap":
            return self.ds.meta.width[axis] if self.ds.meta.periodic[axis] else 0.0
        return getattr(self.frame, name)[axis]

    def _check(self, names):
        for name in names:
            if name not in self._geometry and name not in self.fields:
                raise KeyError(f"no raw field {name!r}; available: {sorted(self.fields)}")


class Subset(_Table):
    """Selected rows of another table."""

    def __init__(self, parent, rows):
        self._start(parent.ds, parent.region, parent.frame, parent.threads)
        self.parent = parent
        self.rows = rows
        self.fields = parent.fields
        self._geometry = parent._geometry
        self._coordinate = lambda axis: parent._coordinate(axis)[rows]
        if hasattr(parent, "is_mesh"):
            self.is_mesh = True

    def __len__(self):
        return len(self.rows)

    def _leaves(self):
        level, ijk = self.parent._leaves()
        return level[self.rows], ijk[self.rows]

    def _stencil(self, stencil):
        return np.asfortranarray(self.parent._stencil(stencil)[self.rows])

    def load(self, names):
        self.parent.load(names)
        for name in names:
            if name not in self._cache:
                self._cache[name] = self.parent.raw(name)[self.rows]
        return self


class Cells(_Table):
    is_mesh = True  # rows are mesh cells with a size, not points
    _geometry = ("level", "position", "x", "y", "z", "dx", "volume")

    def __init__(self, ds, region, lmax, overlap, frame, threads):
        self._start(ds, region, frame, threads)
        self.levelmax, self.overlap = lmax, overlap
        self.fields = ds.reader.cell_fields
        self.domains = ds.reader.domains(region or Everything(), lmax)
        pieces = thread_map(lambda d: ds.reader.read_mesh(d, region, lmax, overlap), self.domains, threads)
        self._pieces = [(d, p) for d, p in zip(self.domains, pieces, strict=True) if len(p)]
        self._offsets = np.cumsum([0] + [len(p) for _, p in self._pieces])
        ndim = ds.meta.ndim
        self.level = np.concatenate([np.empty(0, np.int8)] + [p.level for _, p in self._pieces])
        self.ijk = np.concatenate([np.empty((0, ndim), np.int64)] + [p.ijk for _, p in self._pieces])
        for _, piece in self._pieces:  # now held in the joined arrays
            piece.level = piece.ijk = None
        self._tree = None
        self._halos = {}

    def __len__(self):
        return len(self.level)

    def _leaves(self):
        return self.level, self.ijk

    @property
    def tree(self):
        """Neighbour index of these cells."""
        if self._tree is None:
            self._tree = Tree(self.ds.meta, self.level, self.ijk, self.threads)
        return self._tree

    def at(self, points):
        """Row of the cell containing each point; -1 where this table has none."""
        points = np.atleast_2d(self.ds.length(points))
        if points.shape[1] != self.ds.meta.ndim:
            raise ValueError(f"points need {self.ds.meta.ndim} coordinates")
        return self.tree.at(points)

    def _halo(self, reach):
        """A table that also holds the neighbours of these cells, and their rows in it."""
        if self.region is None or isinstance(self.region, Everything) or len(self) == 0:
            return self, np.arange(len(self))
        if reach not in self._halos:
            meta = self.ds.meta
            coarsest = meta.coarse_size / 2.0 ** int(self.level.min())
            region = self.region.expanded((reach + 1) * coarsest * np.sqrt(meta.ndim))
            wide = region.half_extent(meta.ndim) > 0.5 * meta.width
            region = None if np.any(wide & np.asarray(meta.periodic)) else self.ds._bind(region)
            halo = Cells(self.ds, region, self.levelmax, True, self.frame, self.threads)
            self._halos[reach] = halo, halo.tree.rows(self.level, self.ijk)
        return self._halos[reach]

    def _stencil(self, stencil):
        """Columns of an operator's result. Its argument is computed on the halo, which
        extends itself again if the argument uses neighbours too."""
        self._refresh()
        if stencil not in self._computed:
            halo, rows = self._halo(stencil.reach)
            values = halo._run(stencil.program)
            result = halo.tree.apply(stencil.kind, stencil.reach, values, rows)
            self._computed[stencil] = np.asfortranarray(result)
        return self._computed[stencil]

    def _geometric(self, name):
        if name == "level":
            return self.level
        dx = self.ds.meta.coarse_size * np.exp2(-self.level.astype(float))
        if name == "dx":
            return dx
        if name == "volume":
            return dx**self.ds.meta.ndim
        if name == "position":
            return (self.ijk + 0.5) * dx[:, None]
        axis = "xyz".index(name)
        if axis >= self.ds.meta.ndim:
            raise KeyError(f"a {self.ds.meta.ndim}D output has no {name} coordinate")
        return (self.ijk[:, axis] + 0.5) * dx

    def load(self, names):
        """Read several fields in one pass over the files."""
        self._check(names)
        wanted = []
        for name in dict.fromkeys(names):
            if name in self._cache:
                continue
            if name in self._geometry:
                self._cache[name] = self._geometric(name)
            else:
                wanted.append(name)
        if not wanted:
            return self
        reader = self.ds.reader
        out = {n: np.empty(len(self), reader.cell_dtype(n)) for n in wanted}

        def work(i):
            domain, piece = self._pieces[i]
            part = reader.read_cells(domain, piece, wanted)
            for name in wanted:
                out[name][self._offsets[i] : self._offsets[i + 1]] = part[name]

        thread_map(work, range(len(self._pieces)), self.threads)
        self._cache.update(out)
        return self


class Particles(_Table):
    def __init__(self, ds, kind, region, frame, threads):
        self._start(ds, region, frame, threads)
        self.kind = kind
        self.fields = ds.reader.particle_fields[kind]
        meta = ds.meta
        self._keep = None
        self.domains = list(range(meta.ndomain))
        if region is not None:
            # Particles can drift slightly out of their CPU's cells between balances.
            margin = meta.coarse_size / 2.0**meta.levelmin
            near = ds._bind(region.expanded(margin))
            self.domains = ds.reader.domains(near, meta.levelmax)
            axes = [f"position_{a}" for a in "xyz"[: meta.ndim]]
            parts = self._read(axes)
            self._keep = [region.contains(np.stack([p[a] for a in axes], 1)) for p in parts]
            self._store(axes, parts)

    def __len__(self):
        name = next(iter(self.fields))
        return len(self.raw(name))

    def _coordinate(self, axis):
        return self.raw(f"position_{axis}")

    def _read(self, names):
        reader = self.ds.reader
        return thread_map(lambda d: reader.read_particles(self.kind, d, names), self.domains, self.threads)

    def _store(self, names, parts):
        if self._keep is not None:
            parts = [{n: p[n][k] for n in names} for p, k in zip(parts, self._keep, strict=True)]
        for name in names:
            columns = [p[name] for p in parts]
            self._cache[name] = np.concatenate(columns) if columns else np.empty(0)

    def load(self, names):
        self._check(names)
        wanted = [n for n in dict.fromkeys(names) if n not in self._cache]
        if wanted:
            self._store(wanted, self._read(wanted))
        return self
