"""Compiled neighbour search and stencils on a tree of cells.

Nodes are the leaf cells, in their table order, followed by every coarser cell whose
children are all present; those hold averages of their children. A hash table maps
(level, integer position) to a node. It stores node numbers only, so positions of any
depth work. Siblings are stored side by side, which keeps memory access local.
"""

import numpy as np
from numba import njit

_JIT = dict(cache=True, nogil=True, error_model="numpy")


@njit(inline="always", **_JIT)
def _slot(level, i, j, k, ndim, mask):
    h = (i >> 1) * 0x1E3779B97F4A7C15 ^ (j >> 1) * 0x42B2AE3D27D4EB4F ^ (k >> 1) * 0x165667B19E3779F9
    h = (h ^ level * 0x27D4EB2F165667C5) & 0x7FFFFFFFFFFFFFFF
    h = (h ^ (h >> 32)) * 0x2545F4914F6CDD1D & 0x7FFFFFFFFFFFFFFF
    h ^= h >> 29
    return ((h << ndim) | (i & 1) | (j & 1) << 1 | (k & 1) << 2) & mask


@njit(inline="always", **_JIT)
def find(slots, level, ijk, ndim, lv, i, j, k):
    """Node at exactly this level and position, or -1."""
    mask = len(slots) - 1
    s = _slot(lv, i, j, k, ndim, mask)
    while True:
        n = slots[s]
        if n < 0:
            return -1
        if level[n] == lv and ijk[n, 0] == i and ijk[n, 1] == j and ijk[n, 2] == k:
            return int(n)
        s = (s + 1) & mask


@njit(**_JIT)
def _insert(slots, ndim, n, lv, i, j, k):
    mask = len(slots) - 1
    s = _slot(lv, i, j, k, ndim, mask)
    while slots[s] >= 0:
        s = (s + 1) & mask
    slots[s] = n


@njit(**_JIT)
def build(leaves, level, ijk, child, slots, ndim):
    """Fill ``slots`` and append coarser nodes; returns the number of nodes.

    The first ``leaves`` rows of ``level`` and ``ijk`` are given.
    """
    if leaves == 0:
        return 0
    slots[:] = -1
    for n in range(leaves):
        _insert(slots, ndim, n, level[n], ijk[n, 0], ijk[n, 1], ijk[n, 2])
    lmax = level[:leaves].max()
    start = np.zeros(lmax + 2, np.int64)
    for n in range(leaves):
        start[level[n] + 1] += 1
    start = np.cumsum(start)
    fill = start.copy()
    order = np.empty(leaves, np.int64)
    for n in range(leaves):
        order[fill[level[n]]] = n
        fill[level[n]] += 1
    count = leaves
    made0 = made1 = leaves  # coarser nodes made at the current level
    many = 1 << ndim
    found = np.empty(many, np.int64)
    for lv in range(lmax, 0, -1):
        new0 = count
        here = start[lv + 1] - start[lv]
        for m in range(here + made1 - made0):
            n = order[start[lv] + m] if m < here else made0 + m - here
            i, j, k = ijk[n, 0], ijk[n, 1], ijk[n, 2]
            if (i | j | k) & 1:
                continue  # only the first child creates the parent
            found[0] = n
            complete = True
            for c in range(1, many):
                found[c] = find(slots, level, ijk, ndim, lv, i | c & 1, j | c >> 1 & 1, k | c >> 2)
                if found[c] < 0:
                    complete = False
                    break
            if complete:
                level[count] = lv - 1
                ijk[count, 0], ijk[count, 1], ijk[count, 2] = i >> 1, j >> 1, k >> 1
                child[count - leaves] = found
                _insert(slots, ndim, count, lv - 1, i >> 1, j >> 1, k >> 1)
                count += 1
        made0, made1 = new0, count
    return count


@njit(**_JIT)
def fill_parents(values, leaves, child, kind):
    """Give coarser nodes the mean (0), minimum (1) or maximum (2) of their children."""
    many = child.shape[1]
    for n in range(leaves, len(values)):
        for q in range(values.shape[1]):
            v = values[child[n - leaves, 0], q]
            for c in range(1, many):
                w = values[child[n - leaves, c], q]
                if kind == 0:
                    v += w
                elif v == v and ((w < v) == (kind == 1) or w != w):
                    v = w
            values[n, q] = v / many if kind == 0 else v


@njit(**_JIT)
def find_many(slots, level, ijk, ndim, lv, points, out):
    for n in range(len(points)):
        out[n] = find(slots, level, ijk, ndim, lv[n], points[n, 0], points[n, 1], points[n, 2])


@njit(**_JIT)
def locate(slots, level, ijk, leaves, ndim, size, wrap, coarsest, lv, i, j, k):
    """Leaf that covers a cell-sized place, or the average of the finer cells in it.

    ``size`` is the number of level-0 cells per axis. Returns -1 where there is no data.
    """
    p0, p1, p2 = i, j, k
    n0, n1, n2 = size[0] << lv, size[1] << lv, size[2] << lv
    if not 0 <= p0 < n0:
        if not wrap[0]:
            return -1
        p0 %= n0
    if not 0 <= p1 < n1:
        if not wrap[1]:
            return -1
        p1 %= n1
    if not 0 <= p2 < n2:
        if not wrap[2]:
            return -1
        p2 %= n2
    n = find(slots, level, ijk, ndim, lv, p0, p1, p2)
    while n < 0 and lv > coarsest:
        lv, p0, p1, p2 = lv - 1, p0 >> 1, p1 >> 1, p2 >> 1
        n = find(slots, level, ijk, ndim, lv, p0, p1, p2)
        if n >= leaves:
            return -1  # refined, but its finer cells were not loaded
    return n


@njit(**_JIT)
def find_points(slots, level, ijk, leaves, ndim, size, wrap, coarsest, finest, cells, out):
    """Leaf containing each point, given as positions in units of the finest cells."""
    for n in range(len(cells)):
        out[n] = locate(
            slots, level, ijk, leaves, ndim, size, wrap, coarsest, finest,
            cells[n, 0], cells[n, 1], cells[n, 2],
        )  # fmt: skip


@njit(**_JIT)
def _solve(m, b, ndim, nc):
    """Solve the symmetric normal equations in place; NaN if a direction has no data."""
    for c in range(ndim):
        if not m[c, c] > 1e-9:
            b[:] = np.nan
            return
        for r in range(c + 1, ndim):
            f = m[r, c] / m[c, c]
            for d in range(c, ndim):
                m[r, d] -= f * m[c, d]
            for q in range(nc):
                b[r, q] -= f * b[c, q]
    for c in range(ndim - 1, -1, -1):
        for q in range(nc):
            for d in range(c + 1, ndim):
                b[c, q] -= m[c, d] * b[d, q]
            b[c, q] /= m[c, c]


@njit(**_JIT)
def derivatives(first, last, rows, slots, level, ijk, leaves, ndim, size, wrap, coarsest, coarse,
                values, reach, kind, out):  # fmt: skip
    """Least-squares slopes from the neighbours along each axis, up to ``reach`` cells away.

    ``kind`` 0 writes the gradient of one quantity, 1 the divergence, 2 the curl.
    """
    nc = values.shape[1]
    m, b = np.empty((ndim, ndim)), np.empty((ndim, nc))
    step, d = np.empty(3, np.int64), np.empty(3)
    slope = np.zeros((3, 3))
    for t in range(first, last):
        me = rows[t]
        lv = level[me]
        i, j, k = ijk[me, 0], ijk[me, 1], ijk[me, 2]
        m[:] = 0.0
        b[:] = 0.0
        for axis in range(ndim):
            for s in range(-reach, reach + 1):
                if s == 0:
                    continue
                step[:] = 0
                step[axis] = s
                p0, p1, p2 = i + step[0], j + step[1], k + step[2]
                n = locate(slots, level, ijk, leaves, ndim, size, wrap, coarsest, lv, p0, p1, p2)
                if n < 0 or n == me:
                    continue
                up = max(lv - level[n], 0)
                if up == 0:
                    d[0], d[1], d[2] = step[0], step[1], step[2]
                else:  # centre of the coarser cell, in units of this cell
                    wide = float(1 << up)
                    d[0] = ((p0 >> up) + 0.5) * wide - i - 0.5
                    d[1] = ((p1 >> up) + 0.5) * wide - j - 0.5
                    d[2] = ((p2 >> up) + 0.5) * wide - k - 0.5
                square = 0.0
                for a in range(ndim):
                    square += d[a] * d[a]
                for a in range(ndim):
                    w = d[a] / square
                    for c in range(ndim):
                        m[a, c] += w * d[c]
                    for q in range(nc):
                        b[a, q] += w * (values[n, q] - values[me, q])
        _solve(m, b, ndim, nc)
        scale = 2.0**lv / coarse
        if kind == 0:
            for a in range(ndim):
                out[t, a] = b[a, 0] * scale
        elif kind == 1:
            total = 0.0
            for a in range(ndim):
                total += b[a, a]
            out[t, 0] = total * scale
        else:
            for a in range(ndim):
                for q in range(nc):
                    slope[a, q] = b[a, q] * scale
            out[t, 0] = slope[1, 2] - slope[2, 1]
            out[t, 1] = slope[2, 0] - slope[0, 2]
            out[t, 2] = slope[0, 1] - slope[1, 0]


@njit(**_JIT)
def surroundings(first, last, rows, slots, level, ijk, leaves, ndim, size, wrap, coarsest,
                 values, reach, kind, out):  # fmt: skip
    """Mean (0), minimum (1) or maximum (2) over the block of (2 reach + 1)**ndim cells."""
    nc = values.shape[1]
    r1, r2 = (reach if ndim > 1 else 0), (reach if ndim > 2 else 0)
    for t in range(first, last):
        me = rows[t]
        count = 0
        for q in range(nc):
            out[t, q] = 0.0 if kind == 0 else values[me, q]
        for c in range(-r2, r2 + 1):
            for b in range(-r1, r1 + 1):
                for a in range(-reach, reach + 1):
                    n = locate(slots, level, ijk, leaves, ndim, size, wrap, coarsest, level[me],
                               ijk[me, 0] + a, ijk[me, 1] + b, ijk[me, 2] + c)  # fmt: skip
                    if n < 0:
                        continue
                    count += 1
                    for q in range(nc):
                        v = values[n, q]
                        if kind == 0:
                            out[t, q] += v
                        elif out[t, q] == out[t, q] and ((v < out[t, q]) == (kind == 1) or v != v):
                            out[t, q] = v
        if kind == 0:
            for q in range(nc):
                out[t, q] /= count
