"""Octree of particles, their nearest neighbours and the density these give.

The rules (order of the walk, treatment of equal distances, arithmetic in the precision
of the positions) are those of AdaptaHOP by S. Colombi, so that the same particles
give the same neighbours and densities to the last digit.
"""

import numpy as np
from numba import njit

from ..parallel import num_threads, thread_map

_JIT = dict(cache=True, nogil=True, error_model="numpy")
LEAF, DEEPEST = 20, 30


@njit(**_JIT)
def _split(x, order, x2, order2, start, count, center, first, last, counts):
    """Sort the particles of each cell into its 8 parts, keeping their order within each."""
    for c in range(first, last):
        a, b = start[c], start[c] + count[c]
        cx, cy, cz = center[c, 0], center[c, 1], center[c, 2]
        n = counts[c - first]
        n[:] = 0
        for i in range(a, b):
            n[(x[i, 0] >= cx) + 2 * (x[i, 1] >= cy) + 4 * (x[i, 2] >= cz)] += 1
        at = np.empty(8, np.int64)
        at[0] = a
        for j in range(7):
            at[j + 1] = at[j] + n[j]
        for i in range(a, b):
            j = (x[i, 0] >= cx) + 2 * (x[i, 1] >= cy) + 4 * (x[i, 2] >= cz)
            k = at[j]
            at[j] = k + 1
            x2[k, 0], x2[k, 1], x2[k, 2] = x[i, 0], x[i, 1], x[i, 2]
            order2[k] = order[i]
        x[a:b] = x2[a:b]
        order[a:b] = order2[a:b]


class Octree:
    """Particles sorted by cell: ``x[i]`` is particle ``order[i]`` of the input.

    Positions are relative to the centre of a cube of edge ``size``.
    """

    def __init__(self, x, size, threads=None):
        T = x.dtype.type
        n = len(x)
        self.x, self.order = x.copy(), np.arange(n, dtype=np.int32 if n < 2**31 else np.int64)
        x2, order2 = np.empty_like(self.x), np.empty_like(self.order)
        half = [np.array([T(size) * T(0.5)])]
        center, start, count = np.zeros((1, 3), x.dtype), np.zeros(1, np.int64), np.array([n])
        levels = []
        corner = np.array([[(j >> a & 1) * 2 - 1 for a in range(3)] for j in range(8)], x.dtype)
        made = 1  # cells so far
        for level in range(DEEPEST + 1):
            split = (count > LEAF) & (level < DEEPEST)
            child = np.full(len(count), -1, np.int64)
            many = np.zeros(len(count), np.int8)
            rows = np.flatnonzero(split)
            levels.append([center, start, count, child, many])
            if len(rows) == 0:
                break
            s, c, m = start[rows], count[rows], center[rows]
            counts = np.empty((len(rows), 8), np.int64)
            workers = num_threads(threads)
            cuts = np.unique(np.searchsorted(np.cumsum(c), np.linspace(0, c.sum(), 4 * workers + 1)[1:-1]))
            cuts = np.unique(np.concatenate([[0], cuts, [len(rows)]]))

            def work(k, s=s, c=c, m=m, counts=counts, cuts=cuts):
                a, b = cuts[k], cuts[k + 1]
                _split(self.x, self.order, x2, order2, s, c, m, a, b, counts[a:b])

            thread_map(work, range(len(cuts) - 1), threads)
            cell, part = np.nonzero(counts)
            begin = s[:, None] + np.cumsum(counts, axis=1) - counts
            step = T(size) * corner * T(2.0 ** (-level - 2))
            center, start, count = m[cell] + step[part], begin[cell, part], counts[cell, part]
            number = np.bincount(cell, minlength=len(rows))
            child[rows] = made + np.cumsum(number) - number
            many[rows] = number
            made += len(cell)
            half.append(np.full(len(cell), T(2.0 ** (-level - 1)) * T(size) * T(0.5)))
        self.center, self.start, self.count, self.child, self.many = (
            np.concatenate([level[k] for level in levels]) for k in range(5)
        )
        self.half = np.concatenate(half)


@njit(**_JIT)
def _nearest(x, center, half, start, count, child, many, size, p, limit, d2, near, stack, far):
    """Fill the sorted squared distances ``d2[1:]`` and rows ``near[1:]`` of the neighbours of ``p``.

    ``limit`` is a squared distance known to hold them all; it only saves time.
    """
    K = len(d2) - 1
    zero = x.dtype.type(0)
    px, py, pz = x[p, 0], x[p, 1], x[p, 2]
    Lx, Ly, Lz = size[0], size[1], size[2]
    d2[0] = zero
    for k in range(1, K + 1):
        d2[k] = np.inf
        near[k] = -1
    top = 1
    stack[0], far[0] = 0, zero
    while top:
        top -= 1
        c = stack[top]
        if not far[top] < limit:
            continue
        if child[c] < 0:
            for i in range(start[c], start[c] + count[c]):
                dx, dy, dz = abs(x[i, 0] - px), abs(x[i, 1] - py), abs(x[i, 2] - pz)
                dx, dy, dz = min(dx, Lx - dx), min(dy, Ly - dy), min(dz, Lz - dz)
                dx, dy, dz = max(zero, dx), max(zero, dy), max(zero, dz)
                d = dx * dx + dy * dy + dz * dz
                if d < limit and i != p:
                    k = K - 1
                    while d2[k] > d:
                        d2[k + 1], near[k + 1] = d2[k], near[k]
                        k -= 1
                    d2[k + 1], near[k + 1] = d, i
                    limit = min(limit, d2[K])
            continue
        # The nearest child goes on top of the stack; of equal ones, the last created
        base = top
        for q in range(child[c] + many[c] - 1, child[c] - 1, -1):
            h = half[q]
            dx, dy, dz = abs(center[q, 0] - px), abs(center[q, 1] - py), abs(center[q, 2] - pz)
            dx = max(zero, min(dx, Lx - dx) - h)
            dy = max(zero, min(dy, Ly - dy) - h)
            dz = max(zero, min(dz, Lz - dz) - h)
            d = dx * dx + dy * dy + dz * dz
            if d < limit:
                k = top
                while k > base and far[k - 1] <= d:
                    k -= 1
                for m in range(top, k, -1):
                    stack[m], far[m] = stack[m - 1], far[m - 1]
                stack[k], far[k] = q, d
                top += 1


@njit(**_JIT)
def _densities(x, mass, center, half, start, count, child, many, size, a, b, K, hops, floor, out, keep):
    """Densities of particles a to b, and the ``hops`` nearest neighbours of those above ``floor``."""
    T = x.dtype.type
    one, two = T(1), T(2)
    c1, c2, c3 = T(1.5), T(0.75), T(0.25)
    d2, near = np.empty(K + 1, x.dtype), np.empty(K + 1, np.int64)
    stack, far = np.empty(8 * (DEEPEST + 2), np.int64), np.empty(8 * (DEEPEST + 2), x.dtype)
    volume = float(size[0]) * float(size[1]) * float(size[2])
    volume = volume if volume < np.inf else 1.0
    tiny = T(T(1.17549435e-38) ** T(1.0 / 3.0))
    pi = T(3.141592654)
    found = 0
    for p in range(a, b):
        # The neighbours of the last particle are no further than this from the present one
        limit = T(np.inf)
        if p > a:
            step = 0.0
            for k in range(3):
                step += (float(x[p, k]) - float(x[p - 1, k])) ** 2
            limit = T((np.sqrt(float(d2[K])) + np.sqrt(step)) ** 2 * 1.0001)
        _nearest(x, center, half, start, count, child, many, size, p, limit, d2, near, stack, far)
        r = max(tiny, T(np.sqrt(d2[K])) * T(0.5))
        inverse = one / r
        total = T(0)
        for k in range(1, K):
            u = T(np.sqrt(d2[k])) * inverse
            if u <= one:
                w = one - c1 * (u * u) + c2 * (u * u * u)
            elif u <= two:
                v = two - u
                w = c3 * (v * v * v)
            else:
                w = T(0)
            total += mass[near[k]] * w
        out[p] = T(volume * float(total + mass[p]) / float(pi * (r * r * r)))
        if out[p] > floor:
            for k in range(hops):
                keep[found, k] = near[k + 1]
            found += 1
    return found


def densities(tree, mass, size, neighbours, hops, floor, threads=None):
    """(density of each particle, rows above ``floor``, their ``hops`` nearest particles).

    All in the order of the tree. ``size`` is the periodic length of each axis or infinity,
    and densities are masses per ``prod(size)``, or per unit volume if that is infinite.
    """
    n = len(tree.x)
    if not 0 < hops <= neighbours < n:
        raise ValueError(f"need 0 < hops <= neighbours < number of particles ({n})")
    out = np.empty(n, tree.x.dtype)
    size = np.asarray(size, tree.x.dtype)
    step = 16384
    kind = np.int32 if n < 2**31 else np.int64

    def work(a):
        b = min(a + step, n)
        keep = np.empty((b - a, hops), kind)
        found = _densities(tree.x, mass, tree.center, tree.half, tree.start, tree.count, tree.child,
                           tree.many, size, a, b, neighbours, hops, floor, out, keep)  # fmt: skip
        return keep[:found].copy()

    near = thread_map(work, range(0, n, step), threads)
    return out, np.flatnonzero(out > floor), np.concatenate(near)
