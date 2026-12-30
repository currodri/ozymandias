"""User-facing access to one snapshot."""

import warnings

import numpy as np
import unyt

from . import io  # noqa: F401  (registers formats)
from .config import load_config
from .io.base import find_reader
from .parallel import thread_map
from .select.regions import Box, Cylinder, Everything, Sphere


def load(path, config=None, threads=None):
    """Open a snapshot. Only small header files are read until data is requested."""
    from pathlib import Path

    path = Path(path).expanduser()
    if not path.is_dir():
        raise FileNotFoundError(f"no output directory at {path}")
    return Dataset(find_reader(path)(path, load_config(config)), threads)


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


class Dataset:
    def __init__(self, reader, threads=None):
        self.reader = reader
        self.meta = reader.meta
        self.threads = threads
        self.units = _registry(self.meta)

    def __repr__(self):
        m = self.meta
        return (
            f"<{m.format} output, {m.ndim}D, levels {m.levelmin}-{m.levelmax}, "
            f"{m.ndomain} files, {len(self.reader.cell_fields)} cell fields>"
        )

    # -- units -----------------------------------------------------------------------

    def quantity(self, value, unit):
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
        return self.quantity(self.meta.time, "code_time")

    @property
    def center(self):
        return 0.5 * self.meta.width

    # -- regions ---------------------------------------------------------------------

    def _bind(self, region):
        return region.bind(self.meta.width, self.meta.periodic)

    def _center(self, center):
        center = np.atleast_1d(self.length(center))
        if center.shape != (self.meta.ndim,):
            raise ValueError(f"the centre needs {self.meta.ndim} coordinates")
        return center

    def box(self, center, widths):
        return self._bind(Box(self._center(center), self.length(widths)))

    def sphere(self, center, radius):
        return self._bind(Sphere(self._center(center), self.length(radius)))

    def cylinder(self, center, axis, radius, height):
        if self.meta.ndim != 3:
            raise ValueError("cylinders exist only in 3D")
        c = self._center(center)
        return self._bind(Cylinder(c, axis, self.length(radius), self.length(height)))

    # -- data ------------------------------------------------------------------------

    def cells(self, region=None, levelmax=None, overlap=False, threads=None):
        """Leaf cells, optionally inside ``region``.

        Cells are chosen by their centre, or with ``overlap=True`` if any part
        may touch the region. With ``levelmax`` finer cells are replaced by the
        coarser averages stored in the output.
        """
        lmax = self.meta.levelmax if levelmax is None else int(levelmax)
        if not 1 <= lmax:
            raise ValueError("levelmax must be at least 1")
        lmax = min(lmax, self.meta.levelmax)
        return Cells(self, region, lmax, overlap, threads or self.threads)

    @property
    def particle_types(self):
        return list(self.reader.particle_fields)

    def particles(self, kind=None, region=None, threads=None):
        kinds = self.particle_types
        if kind is None:
            if not kinds:
                raise ValueError("this output has no particles")
            kind = kinds[0]
        if kind not in kinds:
            raise ValueError(f"no particle type {kind!r}; this output has {kinds}")
        return Particles(self, kind, region, threads or self.threads)

    def sinks(self):
        """Sink table as plain columns, with the unit expressions the file gives."""
        return self.reader.read_sinks()


class _Table:
    """Lazy columns stored per domain and joined on request."""

    _geometry = ()

    def __contains__(self, name):
        return name in self._geometry or name in self.fields

    def __getitem__(self, name):
        """Column as a unyt array in code units."""
        values = self.raw(name)
        if name in self.fields and self.fields[name].unit is None:
            warnings.warn(
                f"the unit of {name!r} is unknown and taken as dimensionless; set it in the config file",
                stacklevel=2,
            )
        return unyt.unyt_array(values, self.unit(name), registry=self.ds.units)

    def raw(self, name):
        """Column as a plain array in code units, in the precision of the file."""
        if name not in self._cache:
            self.load([name])
        return self._cache[name]

    def _check(self, names):
        for name in names:
            if name not in self:
                raise KeyError(f"no field {name!r}; available: {sorted(self.fields)}")


class Cells(_Table):
    _geometry = ("level", "position", "x", "y", "z", "dx", "volume")

    def __init__(self, ds, region, lmax, overlap, threads):
        self.ds = ds
        self.region = region
        self.levelmax = lmax
        self.threads = threads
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
        self._cache = {}

    def __len__(self):
        return len(self.level)

    def unit(self, name):
        if name in self._geometry:
            power = self.ds.meta.ndim if name == "volume" else 1
            return "dimensionless" if name == "level" else f"code_length**{power}"
        return self.fields[name].unit or "dimensionless"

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
    def __init__(self, ds, kind, region, threads):
        self.ds = ds
        self.kind = kind
        self.region = region
        self.threads = threads
        self.fields = ds.reader.particle_fields[kind]
        self._cache = {}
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

    def unit(self, name):
        return self.fields[name].unit or "dimensionless"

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
