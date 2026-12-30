"""Reader for mini-ramses / RAMSES-2 outputs (raw streams, one oct after another)."""

import os
import re
from functools import cached_property
from pathlib import Path

import numpy as np

from ..base import MeshPiece, Metadata, Reader, register
from ..ramses import text
from ..ramses.layout import FormatError, pread
from ..ramses.reader import make_fields

_CELL_FILES = {"hydro": "hydro", "gravity": "grav", "rt": "rt"}
_SPECIES = ("part", "star", "sink", "tree")


@register
class MiniRamsesReader(Reader):
    name = "mini-ramses"

    @classmethod
    def accepts(cls, path):
        path = Path(path)
        return (path / "info.txt").is_file() and bool(cls._find(path, "amr"))

    @staticmethod
    def _find(path, kind):
        found = {}
        for entry in os.scandir(path):
            match = re.match(rf"{kind}\.(\d+)$", entry.name)
            if match:
                found[int(match[1])] = entry.path
        return [found[k] for k in sorted(found)]

    def __init__(self, path, config):
        self.path = Path(path)
        self.config = config
        self.info = info = text.read_info(self.path / "info.txt")
        self._amr_files = self._find(self.path, "amr")
        nfile = int(info.get("nfile", len(self._amr_files)))
        if len(self._amr_files) != nfile:
            raise FileNotFoundError(f"{self.path}: {len(self._amr_files)} of {nfile} AMR files")
        params = dict(info)
        if (self.path / "namelist.txt").exists():
            params["namelist"] = text.read_namelist(self.path / "namelist.txt")
        ndim = int(info["ndim"])
        self.meta = Metadata(
            format=self.name,
            ndim=ndim,
            ndomain=nfile,
            levelmin=int(info["levelmin"]),
            levelmax=int(info["levelmax"]),
            boxlen=float(info["boxlen"]),
            coarse_size=float(info["boxlen"]),
            ncoarse=(1,) * ndim,
            periodic=(True,) * ndim,
            time=float(info["time"]),
            unit_l=float(info["unit_l"]),
            unit_d=float(info["unit_d"]),
            unit_t=float(info["unit_t"]),
            params=params,
        )
        self._cell_paths = {}
        self._nvar = {}
        self.cell_fields = {}
        for group, kind in _CELL_FILES.items():
            files = self._find(self.path, kind)
            if not files:
                continue
            if len(files) != nfile:
                raise FileNotFoundError(f"{self.path}: {len(files)} of {nfile} {group} files")
            self._cell_paths[group] = files
            self._nvar[group] = int(np.fromfile(files[0], "<i4", 2)[1])
            names = self._names(group, kind)
            self.cell_fields.update(make_fields(names, group, config.get(group, {})))

    def _names(self, group, kind):
        nvar = self._nvar[group]
        names = self.config.get(group, {}).get("fields")
        header = self.path / f"{kind}_header.txt"
        if names is None and group == "gravity":
            names = ["potential"] + [f"gravity_{a}" for a in "xyz"[: self.meta.ndim]]
        elif names is None and header.exists():
            names = text.unique_names([n for n, _ in text.read_descriptor(header)])
        if names is None or len(names) != nvar:
            raise ValueError(f"{self.path}: list the {nvar} {group} fields under [{group}] fields")
        return list(names)

    def _octs(self, path, lead):
        """Levels, octs per level, and byte offset of the first oct."""
        head = np.fromfile(path, "<i4", lead + 2)
        lmin, lmax = int(head[lead]), int(head[lead + 1])
        noct = np.fromfile(path, "<i4", lmax - lmin + 1, offset=4 * (lead + 2)).astype(np.int64)
        return lmin, noct, 4 * (lead + 2 + len(noct))

    def read_mesh(self, domain, region, lmax, overlap):
        if lmax < self.meta.levelmin:
            raise ValueError(f"mini-ramses stores no cells coarser than level {self.meta.levelmin}")
        path = self._amr_files[domain]
        ndim, t = self.meta.ndim, 2**self.meta.ndim
        lmin, noct, start = self._octs(path, 1)
        size = os.path.getsize(path) - start
        # Two forks exist: one flag per cell, or one bitmask per oct.
        for width in (ndim + t, ndim + 1):
            if size == 4 * width * noct.sum():
                break
        else:
            raise FormatError(f"{path}: size matches neither known oct layout")
        corner = np.stack([(np.arange(t) >> d) & 1 for d in range(ndim)], axis=1)
        levels, cells, blocks = [], [], []
        fd = os.open(path, os.O_RDONLY)
        try:
            for i, n in enumerate(noct.tolist()):
                level = lmin + i
                offset = start
                start += 4 * width * n
                if n == 0 or level > lmax:
                    continue
                octs = np.frombuffer(pread(fd, 4 * width * n, offset, path), "<i4").reshape(n, width)
                if level == lmax:
                    leaf = np.ones((t, n), bool)
                elif width == ndim + 1:
                    leaf = ((octs[:, ndim] >> np.arange(t)[:, None]) & 1) == 0
                else:
                    leaf = octs[:, ndim:].T == 0
                flat = np.flatnonzero(leaf)
                which, where = np.divmod(flat, n)
                ijk = 2 * octs[where, :ndim].astype(np.int64) + corner[which]
                if region is not None and len(flat):
                    dx = self.meta.coarse_size / 2.0**level
                    x = (ijk + 0.5) * dx
                    keep = region.touches(x, 0.5 * dx) if overlap else region.contains(x)
                    flat, ijk = flat[keep], ijk[keep]
                if len(flat):
                    levels.append(np.full(len(flat), level, np.int8))
                    cells.append(ijk)
                    blocks.append((i, n, flat))
        finally:
            os.close(fd)
        if not blocks:
            return MeshPiece(np.empty(0, np.int8), np.empty((0, ndim), np.int64), [])
        return MeshPiece(np.concatenate(levels), np.concatenate(cells), blocks)

    def cell_dtype(self, name):
        return np.dtype("<f4")

    def read_cells(self, domain, piece, names):
        out = {n: np.empty(len(piece), "<f4") for n in names}
        t = 2**self.meta.ndim
        for group in {self.cell_fields[n].group for n in names}:
            path = self._cell_paths[group][domain]
            nvar = self._nvar[group]
            _, noct, start = self._octs(path, 2)
            if os.path.getsize(path) != start + 4 * t * nvar * noct.sum():
                raise FormatError(f"{path}: size does not match its header")
            first = start + 4 * t * nvar * np.concatenate([[0], np.cumsum(noct)])
            done = 0
            fd = os.open(path, os.O_RDONLY)
            try:
                for i, n, flat in piece.blocks:
                    if noct[i] != n:
                        raise FormatError(f"{path}: oct counts differ from the AMR file")
                    data = pread(fd, 4 * t * nvar * n, int(first[i]), path)
                    values = np.frombuffer(data, "<f4").reshape(n, nvar, t)
                    which, where = np.divmod(flat, n)
                    for name in names:
                        field = self.cell_fields[name]
                        if field.group == group:
                            out[name][done : done + len(flat)] = values[where, field.column, which]
                    done += len(flat)
            finally:
                os.close(fd)
        return out

    @cached_property
    def particle_fields(self):
        out = {}
        for kind in _SPECIES:
            if not self._find(self.path, kind):
                continue
            config = self.config.get({"part": "particles", "star": "stars"}.get(kind, "sinks"), {})
            header = self.path / f"{kind}_header.txt"
            names = config.get("fields")
            if names is None and header.exists():
                names = text.read_header_fields(header, self.meta.ndim)
            if names:
                out[kind] = make_fields(list(names), kind, config)
        return out

    def read_particles(self, species, domain, names):
        fields = self.particle_fields[species]
        path = self._find(self.path, species)[domain]
        n = int(np.fromfile(path, "<i4", 2)[1])
        kinds = ["<i4" if f.name in ("levelp", "level") else "<f4" for f in fields.values()]
        ids = [i for i, f in enumerate(fields.values()) if f.name.startswith(("identity", "merging"))]
        for width in ("<i8", "<i4"):  # depends on how the code was compiled
            for i in ids:
                kinds[i] = width
            row = sum(np.dtype(k).itemsize for k in kinds)
            if os.path.getsize(path) == 8 + n * row:
                break
        else:
            raise FormatError(f"{path}: size does not match the {len(kinds)} fields in its header")
        starts = 8 + n * np.cumsum([0] + [np.dtype(k).itemsize for k in kinds])
        return {
            name: np.fromfile(path, kinds[fields[name].column], n, offset=int(starts[fields[name].column]))
            for name in names
        }
