"""Friends of friends: groups of particles closer to one another than a linking length."""

import numpy as np
from numba import njit

from ..parallel import thread_map
from .peaks import Structures, _cuts

_JIT = dict(cache=True, nogil=True, error_model="numpy")


@njit(**_JIT)
def _close(x, a0, a1, b0, b1, shift, r2):
    for i in range(a0, a1):
        for j in range(b0, b1):
            d = 0.0
            for k in range(3):
                d += (x[i, k] - x[j, k] - shift[k]) ** 2
            if d <= r2:
                return True
    return False


@njit(**_JIT)
def _touching(x, key, start, grid, edge, periodic, r2, first, last):
    """Pairs of cells that hold particles within the linking length, for cells first to last.

    Each cell is so small that its own particles are all linked.
    """
    near = []
    for i in range(0, 3):
        for j in range(-2 if i > 0 else 0, 3):
            for k in range(-2 if i > 0 or j > 0 else 1, 3):
                near.append((i, j, k))
    at = np.full(len(near), -1, np.int64)
    found = [(np.int64(0), np.int64(0)) for _ in range(0)]
    shift = np.zeros(3)
    for c in range(first, last):
        here = key[c]
        cell = here // (grid[1] * grid[2]), here // grid[2] % grid[1], here % grid[2]
        for q in range(len(near)):
            other = [cell[0] + near[q][0], cell[1] + near[q][1], cell[2] + near[q][2]]
            inside, wrapped = True, False
            for a in range(3):
                shift[a] = 0.0
                if other[a] < 0 or other[a] >= grid[a]:
                    if not periodic[a]:
                        inside = False
                        break
                    wrapped = True
                    turn = 1 if other[a] >= grid[a] else -1
                    other[a] -= turn * grid[a]
                    shift[a] = turn * edge[a]
            if not inside:
                continue
            want = (other[0] * grid[1] + other[1]) * grid[2] + other[2]
            if wrapped or at[q] < 0:
                n = np.searchsorted(key, want)
            else:  # wanted keys only grow between cells that do not wrap
                n = at[q]
                while n < len(key) and key[n] < want:
                    n += 1
            if not wrapped:
                at[q] = n
            if n < len(key) and key[n] == want and n != c:
                if _close(x, start[c], start[c + 1], start[n], start[n + 1], shift, r2):
                    found.append((np.int64(c), np.int64(n)))
    out = np.empty((len(found), 2), np.int64)
    for i in range(len(found)):
        out[i, 0], out[i, 1] = found[i]
    return out


@njit(**_JIT)
def _merge(pairs, n):
    root = np.arange(n)
    for i in range(len(pairs)):
        a, b = pairs[i]
        while root[a] != a:
            root[a] = root[root[a]]
            a = root[a]
        while root[b] != b:
            root[b] = root[root[b]]
            b = root[b]
        root[max(a, b)] = min(a, b)
    for i in range(n):  # roots have the smallest number, so they are settled first
        root[i] = root[root[i]]
    return root


def friends(x, length, size, members=20, threads=None):
    """Groups of at least ``members`` particles, the largest first, as ``Structures``.

    ``size`` is the periodic length of each axis, or infinity. HaloMaker also links the particles of
    small crowded cells that are up to two linking lengths apart; this does not.
    """
    if not length > 0:
        raise ValueError("the linking length must be positive")
    x = np.asarray(x, float)
    if not np.isfinite(x).all():
        raise ValueError("some positions are not finite numbers")
    n = len(x)
    none = np.empty(0, np.int64)
    if n == 0:
        return Structures(none, none, none, none, none, 0)
    size = np.broadcast_to(np.asarray(size, float), 3)
    periodic = np.isfinite(size)
    low = np.where(periodic, 0.0, x.min(axis=0))
    y = np.where(periodic, x % np.where(periodic, size, 1.0), x - low)
    edge = np.where(periodic, size, y.max(axis=0) + length)
    side = length / np.sqrt(3) * (1 - 1e-9)
    grid = np.ceil(edge / side).astype(np.int64)
    if np.any(periodic & (grid < 5)):
        raise ValueError("the linking length is not small compared with the box")
    if np.prod(grid.astype(float)) > 2.0**62:
        raise ValueError("the linking length is too small for this box")
    cell = np.minimum((y / edge * grid).astype(np.int64), grid - 1)
    key = (cell[:, 0] * grid[1] + cell[:, 1]) * grid[2] + cell[:, 2]
    order = np.argsort(key, kind="stable")
    key, y = key[order], y[order]
    start = np.concatenate([[0], np.flatnonzero(np.diff(key)) + 1, [n]])
    key = key[start[:-1]]
    work = _cuts(np.diff(start), 128)
    pairs = thread_map(lambda c: _touching(y, key, start, grid, edge, periodic, length**2, *c), work, threads)
    root = _merge(np.concatenate(pairs), len(key))
    count = np.bincount(root, weights=np.diff(start), minlength=len(key)).astype(np.int64)
    big = np.flatnonzero(count >= members)
    first = np.full(len(key), n)
    np.minimum.at(first, root, np.minimum.reduceat(order, start[:-1]))
    big = big[np.lexsort((first[big], -count[big]))]  # of equal groups, the one with the first particle
    number = np.full(len(key), -1)
    number[big] = np.arange(len(big))
    owner = np.empty(n, np.int64)
    owner[order] = np.repeat(number[root], np.diff(start))
    lone = np.full(len(big), -1)
    return Structures(owner, np.ones(len(big), np.int64), lone, lone.copy(), lone.copy(), len(big))
