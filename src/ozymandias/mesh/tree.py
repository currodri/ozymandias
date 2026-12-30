"""Neighbour search and stencils for the leaf cells of a table."""

from dataclasses import dataclass, field

import numpy as np

from ..parallel import thread_map
from . import kernels


@dataclass(frozen=True)
class Stencil:
    """An operator applied to an expression; equal keys give equal results."""

    kind: str
    reach: int
    program: object = field(compare=False, repr=False)
    key: tuple = ()


class Tree:
    def __init__(self, meta, level, ijk, threads=None):
        self.threads = threads
        self.leaves = n = len(level)
        self.ndim = ndim = meta.ndim
        self.coarse = float(meta.coarse_size)
        self.size = np.ones(3, np.int64)
        self.size[:ndim] = meta.ncoarse
        self.wrap = np.zeros(3, bool)
        self.wrap[:ndim] = meta.periodic
        self.finest = int(level.max(initial=0))
        self.coarsest = int(level.min()) if n else 0
        most = n + n // (2**ndim - 1) + 1
        depth = np.int32 if self.size.max() * 2.0**self.finest < 2**31 else np.int64
        number = np.int32 if most < 2**31 else np.int64
        self.level = np.empty(most, np.int8)
        self.ijk = np.zeros((most, 3), depth)
        self.level[:n], self.ijk[:n, :ndim] = level, ijk
        self.child = np.empty((most - n, 2**ndim), number)
        self.slots = np.empty(1 << int(np.ceil(np.log2(2 * most))), number)
        self.nodes = kernels.build(n, self.level, self.ijk, self.child, self.slots, ndim)

    def _in_threads(self, kernel, n, *args, chunk=16384):
        starts = range(0, n, chunk)
        thread_map(lambda s: kernel(s, min(s + chunk, n), *args), starts, self.threads)

    @property
    def _search(self):
        return self.slots, self.level, self.ijk, self.leaves, self.ndim, self.size, self.wrap, self.coarsest

    def rows(self, level, ijk):
        """Rows of cells given by level and integer position; -1 where absent."""
        points = np.zeros((len(level), 3), np.int64)
        points[:, : self.ndim] = ijk
        out = np.full(len(level), -1, np.int64)
        if self.leaves:
            args = self.slots, self.level, self.ijk, self.ndim, np.asarray(level, np.int8), points, out
            kernels.find_many(*args)
        out[out >= self.leaves] = -1
        return out

    def at(self, x):
        """Row of the leaf containing each position; -1 where there is none."""
        x = np.asarray(x, float)
        out = np.full(len(x), -1, np.int64)
        good = np.all(np.isfinite(x), axis=1)
        if self.leaves and good.any():
            cells = np.zeros((good.sum(), 3), np.int64)
            cells[:, : self.ndim] = np.floor(x[good] * (2.0**self.finest / self.coarse))
            found = np.empty(len(cells), np.int64)
            kernels.find_points(*self._search, self.finest, cells, found)
            out[good] = np.where(found < self.leaves, found, -1)
        return out

    def _with_parents(self, values, kind):
        values = values.reshape(self.leaves, -1)
        out = np.empty((self.nodes, values.shape[1]))
        out[: self.leaves] = values
        kernels.fill_parents(out, self.leaves, self.child, kind)
        return out

    def apply(self, kind, reach, values, rows):
        """Result of an operator at ``rows``, one column per component."""
        columns = {"grad": self.ndim, "div": 1, "curl": 3}.get(kind, 1)
        out = np.empty((len(rows), columns), order="C")
        if len(rows) == 0:
            return out
        if kind in ("grad", "div", "curl"):
            values = self._with_parents(values, 0)
            mode = ("grad", "div", "curl").index(kind)
            self._in_threads(
                kernels.derivatives, len(rows), rows, *self._search, self.coarse, values, reach, mode, out
            )
            return out
        shift = 0.0
        if kind == "std":  # shifting avoids cancellation when the spread is small
            shift = np.mean(values)
            values = np.stack([values - shift, (values - shift) ** 2], axis=1)
            out = np.empty((len(rows), 2))
        mode = {"mean": 0, "std": 0, "min": 1, "max": 2}[kind]
        values = self._with_parents(values, mode)
        self._in_threads(kernels.surroundings, len(rows), rows, *self._search, values, reach, mode, out)
        if kind == "std":
            out = np.sqrt(np.maximum(out[:, 1] - out[:, 0] ** 2, 0.0))[:, None]
        return out
