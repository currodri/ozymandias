"""Compiled ray traversal of the cell tree.

Positions are in units of the finest cells, with the domain starting at 0. The tree is
an array ``child`` of nodes; an entry >= 0 is another node, -1 is empty space and
-2 - n is leaf n. Moving to the next cell only climbs to the closest common ancestor.
The length in each cell is the difference of two distances from the ray's origin, so
lengths add up to the whole path.
"""

import numpy as np
from numba import njit

_JIT = dict(cache=True, nogil=True, error_model="numpy")
EMPTY = -1
DEEPEST = 64


@njit(**_JIT)
def build(level, ijk, size, finest, ndim):
    """Tree of the given leaves: (roots, child). Places without a leaf stay empty."""
    many = 1 << ndim
    roots = np.full(size[0] * size[1] * size[2], EMPTY, np.int64)
    child = np.full((len(level) // (many - 1) + 64, many), EMPTY, np.int64)
    count = 0
    p = np.zeros(3, np.int64)
    for n in range(len(level)):
        lv = level[n]
        for a in range(ndim):
            p[a] = ijk[n, a]
        r = ((p[2] >> lv) * size[1] + (p[1] >> lv)) * size[0] + (p[0] >> lv)
        if lv == 0:
            roots[r] = -2 - n
            continue
        if roots[r] < 0:
            if count == len(child):
                child = np.concatenate((child, np.full_like(child, EMPTY)))
            roots[r] = count
            count += 1
        node = roots[r]
        for s in range(lv - 1, -1, -1):
            c = (p[0] >> s & 1) | (p[1] >> s & 1) << 1 | (p[2] >> s & 1) << 2
            if s == 0:
                child[node, c] = -2 - n
            else:
                if child[node, c] < 0:
                    if count == len(child):
                        child = np.concatenate((child, np.full_like(child, EMPTY)))
                    child[node, c] = count
                    count += 1
                node = child[node, c]
    return roots, child[: max(count, 1)].copy()


@njit(inline="always", **_JIT)
def _enter(roots, child, size, finest, p, path, lv):
    """Go down from level ``lv`` (-1: the top) to the leaf or empty cell at ``p``."""
    if lv < 0:
        entry = roots[((p[2] >> finest) * size[1] + (p[1] >> finest)) * size[0] + (p[0] >> finest)]
        lv = 0
        if entry < 0:
            return entry, lv
        path[0] = entry
    while True:
        s = finest - lv - 1
        c = (p[0] >> s & 1) | (p[1] >> s & 1) << 1 | (p[2] >> s & 1) << 2
        entry = child[path[lv], c]
        lv += 1
        if entry < 0:
            return entry, lv
        path[lv] = entry


@njit(inline="always", **_JIT)
def _start(o, d, low, high, size, wrap, finest, near, far, p):
    """Clip a ray to the window [low, high] and find its first cell. Shifts ``o`` into the box."""
    for a in range(3):
        if d[a] == 0.0:
            if not low[a] <= o[a] < high[a]:
                return near, near - 1.0
        else:
            t1, t2 = (low[a] - o[a]) / d[a], (high[a] - o[a]) / d[a]
            near, far = max(near, min(t1, t2)), min(far, max(t1, t2))
    if near < far:
        for a in range(3):
            x = o[a] + d[a] * near
            p[a] = np.int64(np.ceil(x)) - 1 if d[a] < 0 else np.int64(np.floor(x))
            full = size[a] << finest
            if wrap[a]:
                turns = p[a] // full
                p[a] -= turns * full
                o[a] -= float(turns * full)
            else:
                p[a] = min(max(p[a], 0), full - 1)
    return near, far


@njit(inline="always", **_JIT)
def _leave(o, d, p, lv, size, wrap, finest, t):
    """Distance at which the ray leaves its cell; moves ``p`` (and ``o``) to the next one.

    Returns (distance, level to restart from, whether the ray is still in the box).
    """
    s = finest - lv
    wide = np.int64(1) << s
    exit_t, axis = np.inf, 0
    for a in range(3):
        if d[a] != 0.0:
            face = ((p[a] >> s) << s) + (wide if d[a] > 0 else 0)
            u = (face - o[a]) / d[a]
            if u < exit_t:
                exit_t, axis = u, a
    exit_t = max(exit_t, t)
    differ = np.int64(0)
    for a in range(3):
        low = (p[a] >> s) << s
        if a == axis:
            q = low + wide if d[a] > 0 else low - 1
        else:
            q = min(max(np.int64(np.floor(o[a] + d[a] * exit_t)), low), low + wide - 1)
        full = size[a] << finest
        if q < 0 or q >= full:
            if not wrap[a]:
                return exit_t, -1, False
            turn = full if q < 0 else -full
            q += turn
            o[a] += float(turn)
        differ |= p[a] ^ q
        p[a] = q
    up = lv - 1
    while up >= 0 and differ >> (finest - up):
        up -= 1
    return exit_t, up, True


@njit(**_JIT)
def integrate(roots, child, size, wrap, finest, low, high, origins, directions, near, far,
              samples, values, power, kind, out):  # fmt: skip
    """Per pixel (``samples`` rays in a row): mean over its rays of the integral of each
    column of ``values`` along them (kind 0), times distance**2 if ``power``; or the
    largest value met (kind 1)."""
    nq = values.shape[1]
    path, p, o = np.empty(DEEPEST, np.int64), np.empty(3, np.int64), np.empty(3)
    out[:] = 0.0 if kind == 0 else -np.inf
    for r in range(len(origins)):
        pixel = r // samples
        o[:] = origins[r]
        d = directions[r]
        t, end = _start(o, d, low, high, size, wrap, finest, near[r], far[r], p)
        if not t < end:
            continue
        up, inside = -1, True
        while inside and t < end:
            entry, lv = _enter(roots, child, size, finest, p, path, up)
            leave, up, inside = _leave(o, d, p, lv, size, wrap, finest, t)
            stop = min(leave, end)
            if entry != EMPTY and stop > t:
                n = -2 - entry
                if kind == 1:
                    for q in range(nq):
                        out[pixel, q] = max(out[pixel, q], values[n, q])
                else:
                    w = (stop**3 - t**3) / 3 if power else stop - t
                    for q in range(nq):
                        out[pixel, q] += w * values[n, q]
            t = stop
    if kind == 0:
        out /= samples


@njit(**_JIT)
def transfer(roots, child, size, wrap, finest, low, high, origins, directions, near, far,
             samples, scale, emission, absorption, background, out, depth):  # fmt: skip
    """Emission minus absorption for each channel, starting at the observer.

    Within a cell both are constant, for which the solution is exact.
    """
    nq = emission.shape[1]
    path, p, o = np.empty(DEEPEST, np.int64), np.empty(3, np.int64), np.empty(3)
    tau = np.empty(nq)
    out[:] = 0.0
    depth[:] = 0.0
    for r in range(len(origins)):
        pixel = r // samples
        o[:] = origins[r]
        d = directions[r]
        tau[:] = 0.0
        t, end = _start(o, d, low, high, size, wrap, finest, near[r], far[r], p)
        up, inside = -1, True
        while inside and t < end:
            entry, lv = _enter(roots, child, size, finest, p, path, up)
            leave, up, inside = _leave(o, d, p, lv, size, wrap, finest, t)
            stop = min(leave, end)
            if entry != EMPTY and stop > t:
                n = -2 - entry
                length = (stop - t) * scale
                for q in range(nq):
                    step = absorption[n, q] * length
                    seen = -np.expm1(-step) / step if step != 0.0 else 1.0
                    out[pixel, q] += np.exp(-tau[q]) * seen * emission[n, q] * length
                    tau[q] += step
            t = stop
        for q in range(nq):
            out[pixel, q] += np.exp(-tau[q]) * background[q]
            depth[pixel, q] += tau[q]
    out /= samples
    depth /= samples


@njit(**_JIT)
def crossings(roots, child, size, wrap, finest, low, high, origins, directions, near, far,
              start, rows, enter, length):  # fmt: skip
    """Cells met by each ray, in order. With empty ``rows`` only counts them in ``start``."""
    path, p, o = np.empty(DEEPEST, np.int64), np.empty(3, np.int64), np.empty(3)
    fill = len(rows) > 0
    for r in range(len(origins)):
        o[:] = origins[r]
        d = directions[r]
        t, end = _start(o, d, low, high, size, wrap, finest, near[r], far[r], p)
        up, inside = -1, True
        count = 0
        while inside and t < end:
            entry, lv = _enter(roots, child, size, finest, p, path, up)
            leave, up, inside = _leave(o, d, p, lv, size, wrap, finest, t)
            stop = min(leave, end)
            if entry != EMPTY and stop > t:
                if fill:
                    m = start[r] + count
                    rows[m], enter[m], length[m] = -2 - entry, t, stop - t
                count += 1
            t = stop
        if not fill:
            start[r] = count


@njit(**_JIT)
def begin(size, wrap, finest, low, high, origins, directions, near, far, cell, inside, start, rest):
    """First cell of each ray and the position in it, for backends that work in float32.

    ``rest`` is the length to follow, 0 for rays that miss.
    """
    p, o = np.zeros(3, np.int64), np.empty(3)
    for r in range(len(origins)):
        o[:] = origins[r]
        d = directions[r]
        t, end = _start(o, d, low, high, size, wrap, finest, near[r], far[r], p)
        start[r], rest[r] = t, max(end - t, 0.0)
        for a in range(3):
            cell[r, a] = p[a] if t < end else 0
            inside[r, a] = min(max(o[a] + d[a] * t - p[a], 0.0), 1.0) if t < end else 0.0
