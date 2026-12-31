"""Reader for standard RAMSES outputs (one Fortran file per CPU and quantity)."""

import os
import re
import warnings
from functools import cached_property, lru_cache
from pathlib import Path

import numpy as np

from ...fields.raw_units import raw_unit
from ..base import Field, MeshPiece, Metadata, Reader, register
from . import layout, text
from .hilbert import domains_for_region

_CELL_FILES = {"hydro": ("hydro", 6), "gravity": ("grav", 4), "rt": ("rt", 6)}


def make_fields(names, group, config):
    """Build the name -> Field table for one group, applying config overrides."""
    units = config.get("units", {})
    alias = config.get("alias", {})
    unknown = (set(units) - set(names) - set(alias.values())) | (set(alias) - set(names))
    if unknown:
        raise ValueError(f"[{group}] settings name fields that do not exist: {sorted(unknown)}")
    out = {}
    for i, raw in enumerate(names):
        name = alias.get(raw, raw)
        if name in out:
            raise ValueError(f"[{group}] two fields are called {name!r}")
        out[name] = Field(name, group, i, units.get(name, units.get(raw, raw_unit(name))))
    return out


@register
class RamsesReader(Reader):
    name = "ramses"

    @classmethod
    def accepts(cls, path):
        path = Path(path)
        return path.is_dir() and any(path.glob("info_[0-9]*.txt")) and bool(cls._find(path, "amr"))

    @staticmethod
    def _find(path, kind):
        """File path by CPU number, also looking in ``group_*`` directories."""
        pattern = re.compile(rf"{kind}_\d+\.out(\d+)$")
        found = {}
        for folder in [path, *sorted(path.glob("group_*"))]:
            for entry in os.scandir(folder):
                match = pattern.match(entry.name)
                if match:
                    found[int(match[1])] = entry.path
        return found

    def __init__(self, path, config):
        self.path = Path(path)
        self.config = config
        self.info = text.read_info(next(iter(sorted(self.path.glob("info_[0-9]*.txt")))))
        self._files = {"amr": self._find(self.path, "amr")}
        for group, (kind, _) in _CELL_FILES.items():
            self._files[group] = self._find(self.path, kind)
        self._files["particles"] = self._find(self.path, "part")
        ncpu = int(self.info["ncpu"])
        for group, files in self._files.items():
            if files and sorted(files) != list(range(1, ncpu + 1)):
                missing = sorted(set(range(1, ncpu + 1)) - set(files))
                raise FileNotFoundError(f"{self.path}: {group} files missing for CPUs {missing[:10]}")
        self._amr = lru_cache(maxsize=None)(self._amr)
        self._cell_file = lru_cache(maxsize=None)(self._cell_file)
        self.meta = self._metadata()
        self.cell_fields = self._cell_fields()

    # -- description of the output -------------------------------------------------

    def _amr(self, domain):
        return layout.read_amr_header(self._files["amr"][domain + 1])

    def _cell_file(self, group, domain):
        return layout.read_cell_header(
            self._files[group][domain + 1], self._amr(domain), _CELL_FILES[group][1]
        )

    def _metadata(self):
        info, amr = self.info, self._amr(0)
        ndim = amr.ndim
        first, count = self._active_coarse(amr)
        self._first = first
        params = dict(info)
        namelist = self.path / "namelist.txt"
        if namelist.exists():
            params["namelist"] = text.read_namelist(namelist)
        for rt in sorted(self.path.glob("info_rt_[0-9]*.txt")):
            params["rt"] = text.read_info(rt)
        return Metadata(
            format=self.name,
            ndim=ndim,
            ndomain=amr.ncpu,
            levelmin=int(info["levelmin"]),
            levelmax=int(info["levelmax"]),
            boxlen=amr.boxlen,
            coarse_size=amr.boxlen / count[0],
            ncoarse=tuple(int(n) for n in count),
            periodic=tuple(bool(c == n) for c, n in zip(count, amr.ncoarse, strict=False)),
            time=float(info["time"]),
            unit_l=float(info["unit_l"]),
            unit_d=float(info["unit_d"]),
            unit_t=float(info["unit_t"]),
            params=params,
        )

    def _active_coarse(self, amr):
        """First coarse cell and count per axis, leaving out boundary cells.

        Every CPU stores all level-1 octs, and boundary octs are listed apart,
        so the positions of the others show which coarse cells are real.
        """
        ndim = amr.ndim
        total = np.array(amr.ncoarse[:ndim])
        if amr.nboundary == 0:
            return np.zeros(ndim, int), total
        found = []
        path = self._files["amr"][1]
        with open(path, "rb") as f:
            for dom in range(amr.ncpu):
                n = int(amr.noct[0, dom])
                if n:
                    f.seek(amr.start[0, dom] + 3 * (8 + 4 * n))
                    data = f.read(ndim * (8 + n * amr.real.itemsize))
                    found.append(layout.records(data, amr.real, n, ndim, path=path).T)
        if not found:
            return total // 2, np.maximum(total - 2 * (total // 2), 1)
        cells = np.floor(np.concatenate(found)).astype(int)
        return cells.min(0), cells.max(0) - cells.min(0) + 1

    def _cell_fields(self):
        out = {}
        for group in _CELL_FILES:
            if not self._files[group]:
                if group in self.config:
                    raise ValueError(f"config has [{group}] but {self.path} has no such files")
                continue
            shape = self._sample(group)
            names = self._names(group, shape)
            for name, item in make_fields(names, group, self.config.get(group, {})).items():
                if name in out:  # same name in two files, e.g. RT data stored as hydro
                    item = Field(f"{group}_{name}", group, item.column, item.unit)
                if group == "gravity" and item.unit == raw_unit("potential") and self.meta.coarse_size != 1:
                    # RAMSES solves for the potential with lengths in level-0 cells.
                    item = Field(
                        item.name, group, item.column, f"{float(self.meta.coarse_size)!r}*{item.unit}"
                    )
                out[item.name] = item
        return out

    def _sample(self, group):
        """Layout of the first file of ``group`` that holds octs."""
        for domain in range(self.meta.ndomain):
            shape = self._cell_file(group, domain)
            if shape.dtype is not None:
                return shape
        return shape

    def _names(self, group, shape):
        config = self.config.get(group, {})
        want = config.get("precision", "auto")
        if want != "auto" and shape.dtype is not None and shape.dtype != np.dtype(want):
            raise ValueError(f"[{group}] precision is {want} but the files hold {shape.dtype}")
        if "fields" in config:
            names = list(config["fields"])
            if len(names) != shape.nvar:
                raise ValueError(f"[{group}] lists {len(names)} fields but the files hold {shape.nvar}")
            return names
        if group == "gravity":
            axes = [f"gravity_{a}" for a in "xyz"[: self.meta.ndim]]
            lead = {0: [], 1: ["potential"], 2: ["density", "potential"]}
            extra = shape.nvar - self.meta.ndim
            if extra not in lead:
                raise layout.FormatError(f"{self.path}: {shape.nvar} gravity variables")
            return lead[extra] + axes
        path = self.path / f"{_CELL_FILES[group][0]}_file_descriptor.txt"
        if group == "rt" and not path.exists():
            # Older versions do not list them, but always write c N and the flux of each photon group.
            groups = range(1, int(self.meta.params.get("rt", {}).get("nGroups", 0)) + 1)
            axes = ["", *(f"_{a}" for a in "xyz"[: self.meta.ndim])]
            names = [f"photon_flux_{g:02d}{a}" for g in groups for a in axes]
            if len(names) == shape.nvar:
                return names
        names = text.unique_names([n for n, _ in text.read_descriptor(path)]) if path.exists() else []
        if len(names) != shape.nvar:
            if names:
                warnings.warn(
                    f"{path} names {len(names)} fields but the files hold {shape.nvar}; "
                    "unnamed ones are called var_N",
                    stacklevel=2,
                )
            names = names[: shape.nvar]
            names += [f"{group}_var_{i + 1}" for i in range(len(names), shape.nvar)]
        return names

    # -- cells ---------------------------------------------------------------------

    def domains(self, region, lmax):
        amr = self._amr(0)
        everything = list(range(amr.ncpu))
        if amr.bounds is None or amr.ncpu == 1:
            return everything
        meta = self.meta
        return domains_for_region(
            amr.bounds,
            amr.ncpu,
            meta.ncoarse,
            amr.nlevelmax,
            meta.levelmin,
            lmax,
            region,
            meta.coarse_size,
        )

    def read_mesh(self, domain, region, lmax, overlap):
        amr = self._amr(domain)
        path = self._files["amr"][domain + 1]
        ndim, t = amr.ndim, 2**amr.ndim
        real = amr.real.itemsize
        corner = np.stack([(np.arange(t) >> d) & 1 for d in range(ndim)], axis=1)
        levels, cells, blocks = [], [], []
        fd = os.open(path, os.O_RDONLY)
        try:
            for il in range(min(lmax, amr.nlevelmax)):
                n = int(amr.noct[il, domain])
                if n == 0:
                    continue
                # From the positions up to and including the ``son`` records.
                skip = 3 * (8 + 4 * n)
                xg_size = ndim * (8 + n * real)
                gap = (1 + 2 * ndim) * (8 + 4 * n)
                size = xg_size + gap + t * (8 + 4 * n)
                data = layout.pread(fd, size, int(amr.start[il, domain]) + skip, path)
                son = layout.records(data, "<i4", n, t, xg_size + gap, path)
                leaf = np.ones((t, n), bool) if il + 1 == lmax else son == 0
                flat = np.flatnonzero(leaf)
                if len(flat) == 0:
                    continue
                centre = layout.records(data, amr.real, n, ndim, 0, path).T - self._first
                octs = np.rint(centre * 2.0**il - 0.5).astype(np.int64)  # oct index at its level
                which, where = np.divmod(flat, n)
                ijk = 2 * octs[where] + corner[which]
                if region is not None:
                    dx = self.meta.coarse_size / 2.0 ** (il + 1)
                    x = (ijk + 0.5) * dx
                    keep = region.touches(x, 0.5 * dx) if overlap else region.contains(x)
                    flat, ijk = flat[keep], ijk[keep]
                    if len(flat) == 0:
                        continue
                levels.append(np.full(len(flat), il + 1, np.int8))
                cells.append(ijk)
                blocks.append((il, n, flat))
        finally:
            os.close(fd)
        if not blocks:
            return MeshPiece(np.empty(0, np.int8), np.empty((0, ndim), np.int64), [])
        return MeshPiece(np.concatenate(levels), np.concatenate(cells), blocks)

    def cell_dtype(self, name):
        dtype = self._sample(self.cell_fields[name].group).dtype
        return np.dtype("f8") if dtype is None else dtype

    def read_cells(self, domain, piece, names):
        """Values of ``names`` for the cells in ``piece``."""
        out = {}
        groups = {}
        for name in names:
            groups.setdefault(self.cell_fields[name].group, []).append(name)
        for group, members in groups.items():
            out.update(self._read_group(domain, piece, group, members))
        return out

    def _read_group(self, domain, piece, group, names):
        shape = self._cell_file(group, domain)
        nvar = self._sample(group).nvar
        if shape.dtype is not None and shape.nvar != nvar:
            raise layout.FormatError(f"{group} files hold different numbers of variables")
        path = self._files[group][domain + 1]
        t = 2**self.meta.ndim
        columns = [self.cell_fields[n].column for n in names]
        first, last = min(columns), max(columns) + 1
        out = {n: np.empty(len(piece), self.cell_dtype(n)) for n in names}
        done = 0
        fd = os.open(path, os.O_RDONLY)
        try:
            for il, n, flat in piece.blocks:
                record = 8 + n * shape.dtype.itemsize
                base = int(shape.start[il, domain])
                span = slice(done, done + len(flat))
                done += len(flat)
                run = (last - first) * record
                if (nvar - (last - first)) * record < 65536:
                    # Gaps between cells are small: one read is cheaper than 2^ndim.
                    data = layout.pread(fd, t * nvar * record, base, path)
                    values = layout.records(data, shape.dtype, n, t * nvar, 0, path)
                    values = values.reshape(t, nvar, n)[:, first:last]
                else:
                    parts = [
                        layout.pread(fd, run, base + (c * nvar + first) * record, path) for c in range(t)
                    ]
                    values = layout.records(b"".join(parts), shape.dtype, n, t * (last - first), 0, path)
                    values = values.reshape(t, last - first, n)
                which, where = np.divmod(flat, n)
                for name, column in zip(names, columns, strict=True):
                    out[name][span] = values[which, column - first, where]
        finally:
            os.close(fd)
        return out

    # -- particles and sinks -------------------------------------------------------

    @cached_property
    def _particle_layout(self):
        """Names, dtypes and the CPU file they were checked against."""
        files = self._files["particles"]
        if not files:
            return []
        config = self.config.get("particles", {})
        path = self.path / "part_file_descriptor.txt"
        if "fields" in config:
            names = list(config["fields"])
        elif path.exists():
            names = text.unique_names([n for n, _ in text.read_descriptor(path)])
        else:
            header = next(iter(sorted(self.path.glob("header_[0-9]*.txt"))), None)
            names = text.read_header_fields(header, self.meta.ndim) if header else None
            if names is None:
                raise ValueError(f"{self.path}: list the particle fields under [particles] fields")
        declared = dict(config.get("dtypes", {}))
        if path.exists() and "fields" not in config:
            for (_, kind), name in zip(text.read_descriptor(path), names, strict=True):
                if kind:
                    declared.setdefault(name, kind)
        for domain in sorted(files):
            sizes = self._particle_records(files[domain])[1]
            if sizes is not None:
                break
        else:
            return [(n, np.dtype(declared.get(n, "f8"))) for n in names]
        if len(sizes) != len(names):
            raise layout.FormatError(
                f"{self.path}: {len(names)} particle fields are named but files hold {len(sizes)}; "
                "list them under [particles] fields"
            )
        return [(n, _particle_dtype(n, s, declared.get(n))) for n, s in zip(names, sizes, strict=True)]

    @staticmethod
    def _particle_records(path):
        """Particle count, bytes per value of each record, and their offsets."""
        with layout.Records(path) as r:
            r.skip(2)
            npart = int(r.ints()[0])
            r.skip(5)
            if npart == 0:
                return 0, None, None
            sizes, offsets = [], []
            end = os.path.getsize(path)
            while r.pos < end:
                offsets.append(r.pos + 4)
                r.skip()
                size, rest = divmod(r.pos - offsets[-1] - 4, npart)
                if rest or size not in (1, 2, 4, 8):
                    raise layout.FormatError(f"{path}: record {len(sizes) + 1} is not per-particle")
                sizes.append(size)
        return npart, sizes, offsets

    @cached_property
    def particle_fields(self):
        names = [n for n, _ in self._particle_layout]
        if not names:
            return {}
        return {"particles": make_fields(names, "particles", self.config.get("particles", {}))}

    def read_particles(self, species, domain, names):
        fields = self.particle_fields[species]
        path = self._files["particles"][domain + 1]
        npart, sizes, offsets = self._particle_records(path)
        out = {}
        with open(path, "rb") as f:
            for name in names:
                column = fields[name].column
                dtype = self._particle_layout[column][1]
                if npart == 0:
                    out[name] = np.empty(0, dtype)
                    continue
                if len(sizes) != len(self._particle_layout) or sizes[column] != dtype.itemsize:
                    raise layout.FormatError(f"{path}: particle records differ between CPUs")
                f.seek(offsets[column])
                out[name] = np.fromfile(f, dtype, npart)
        return out

    def read_sinks(self):
        files = sorted(self.path.glob("sink_[0-9]*.csv"))
        if not files:
            return {}, {}
        return text.read_table(files[0], self.config.get("sinks", {}).get("fields"))


_INTEGERS = {"identity", "levelp", "family", "tag"}


def _particle_dtype(name, size, declared):
    """Trust the record size; use the declared type only to choose int or float."""
    if declared is not None:
        kind = np.dtype(declared).kind
    else:
        kind = "i" if name in _INTEGERS or size < 4 else "f"
    if kind == "f" and size < 4:
        raise layout.FormatError(f"particle field {name}: {size}-byte values cannot be real")
    return np.dtype(f"<{kind}{size}")
