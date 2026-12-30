"""AdaptaHOP: a tree of density peaks, and the halos and subhalos chosen from it.

Ported with permission from HaloMaker. AdaptaHOP is by S. Colombi (Aubert, Pichon & Colombi 2004);
its use for halos and subhalos (Tweed et al. 2009) by D. Tweed, J. Devriendt, J. Blaizot and others.

Particles climb to the densest of their neighbours, which gives one group per density peak.
Groups touch at saddles. Raising a density threshold separates them, and every piece that is
significant becomes a node of a tree. ``method`` then decides which nodes are one object:

``MSM``  the most massive child of a node continues it, the others are subhalos
``DPM``  the same with the densest child
``BHM``  the child continues it that shares its main progenitor of the previous output
``HOP``  no subhalos
"""

from dataclasses import dataclass

import numpy as np
from numba import njit

from ..parallel import thread_map
from .density import Octree, densities

_JIT = dict(cache=True, nogil=True, error_model="numpy")


@dataclass
class Structures:
    """Objects found: ``owner`` is the object of each particle, or -1.

    Links are rows, or -1. The first ``halos`` objects are halos, the others subhalos.
    """

    owner: np.ndarray
    level: np.ndarray  # 1 for halos, 2 for their subhalos, ...
    mother: np.ndarray
    daughter: np.ndarray  # first one
    sister: np.ndarray  # next one
    halos: int
    density: np.ndarray | None = None  # of each particle, in units of the reference density
    nodes: int = 0

    def __len__(self):
        return len(self.level)


@njit(**_JIT)
def _climb(near, row, density, rank, a, b, up):
    """The densest neighbour of each particle, or itself; ``rank`` settles equal densities."""
    for d in range(a, b):
        best, top = d, density[d]
        for k in range(near.shape[1]):
            n = row[near[d, k]]
            if n < 0:
                continue
            if density[n] > top:
                best, top = n, density[n]
            elif density[n] == top and rank[n] < rank[best]:
                best = n
        up[d] = best


@njit(**_JIT)
def _peaks(up, a, b, peak):
    for d in range(a, b):
        p = up[d]
        while up[p] != p:
            p = up[p]
        peak[d] = p


@njit(**_JIT)
def _members(group, start, member):
    at = start.copy()
    for d in range(len(group)):
        g = group[d]
        member[at[g]] = d
        at[g] += 1


@njit(**_JIT)
def _saddles(near, row, density, group, start, member, a, b, groups):
    """For groups a to b: (group, other group, highest density at which they touch)."""
    place = np.full(groups, -1, np.int64)
    own, other, height = [np.int64(0) for _ in range(0)], [np.int64(0) for _ in range(0)], [density[0]]
    height.pop()
    for g in range(a, b):
        first = len(other)
        for m in range(start[g], start[g + 1]):
            d = member[m]
            for k in range(near.shape[1]):
                n = row[near[d, k]]
                if n < 0 or group[n] == g:
                    continue
                h, s = group[n], min(density[d], density[n])
                if place[h] < first:
                    place[h] = len(other)
                    own.append(g)
                    other.append(h)
                    height.append(s)
                elif s > height[place[h]]:
                    height[place[h]] = s
    out = np.empty(len(own), np.int64), np.empty(len(own), np.int64), np.empty(len(own), density.dtype)
    for i in range(len(own)):
        out[0][i], out[1][i], out[2][i] = own[i], other[i], height[i]
    return out


@njit(**_JIT)
def _sums(x, mass, density, size, start, member, a, b, peak, total):
    """Sort the members of groups a to b by falling density, and add up mass, density, mass * offset
    and mass * offset**2 from the peak downwards."""
    for g in range(a, b):
        s, e = start[g], start[g + 1]
        member[s:e] = member[s:e][np.argsort(-density[member[s:e]], kind="mergesort")]
        p = peak[g]
        run = np.zeros(6)
        for i in range(s, e):
            d = member[i]
            m, r2 = float(mass[d]), 0.0
            run[0] += m
            run[1] += float(density[d])
            for k in range(3):
                w = float(x[d, k]) - float(x[p, k])
                if size[k] < np.inf:
                    w -= size[k] * np.floor(w / size[k] + 0.5)
                run[2 + k] += m * w
                r2 += w * w
            run[5] += m * r2
            total[i] = run


@njit(**_JIT)
def _above(density, member, s, n, threshold):
    """How many of the ``n`` members from ``s``, by falling density, are above the threshold."""
    lo, hi = 0, n
    while lo < hi:
        mid = (lo + hi) // 2
        if density[member[s + mid]] > threshold:
            lo = mid + 1
        else:
            hi = mid
    return lo


@njit(**_JIT)
def _nodes(x, density, size, start, member, peak, total, sad_start, sad_group, sad_height, floor,
           least, fudge, alpha, smallest, lone, owner):  # fmt: skip
    """The tree of nodes; ``owner`` receives the deepest node of each particle.

    Node 0 is everything. Returns integers (mother, first child, sister, level, particles) and
    numbers (mass, peak density) of each node.
    """
    groups = len(peak)
    links = np.zeros((2 * groups + 2, 5), np.int64)
    links[:, :3] = -1
    data = np.zeros((2 * groups + 2, 2))
    owner[:] = 0
    nodes = 1
    alive = np.empty(groups, np.int64)
    for g in range(groups):
        alive[g] = start[g + 1] - start[g]
    links[0, 4], data[0, 0] = len(owner), 0.0
    order, place = np.arange(groups), np.arange(groups)
    color, spare = np.zeros(groups, np.int64), np.empty(groups, np.int64)
    reach = sad_start[1:].copy()  # end of the saddles above the threshold
    queue = np.empty(groups, np.int64)
    todo = [(floor, 0, 0, groups)]
    while todo:
        threshold, node, first, last = todo.pop()
        # Pieces: groups joined by saddles above the threshold
        color[first:last] = -1
        pieces = 0
        for i in range(first, last):
            if color[i] >= 0:
                continue
            color[i] = pieces
            queue[0], waiting = i, 1
            while waiting:
                waiting -= 1
                g = order[queue[waiting]]
                k = sad_start[g]
                while k < reach[g] and sad_height[k] > threshold:
                    j = place[sad_group[k]]
                    if color[j] < 0:
                        color[j] = pieces
                        queue[waiting] = j
                        waiting += 1
                    k += 1
                reach[g] = k
            pieces += 1
        # Gather the groups of each piece, and drop those below the threshold
        begin = np.zeros(pieces + 1, np.int64)
        for i in range(first, last):
            if density[peak[order[i]]] > threshold:
                begin[color[i] + 1] += 1
        begin[0] = first
        for c in range(pieces):
            begin[c + 1] += begin[c]
        at = begin[:-1].copy()
        for i in range(first, last):
            g = order[i]
            if density[peak[g]] > threshold:
                spare[at[color[i]]] = g
                at[color[i]] += 1
        last = begin[pieces]
        for i in range(first, last):
            order[i] = spare[i]
            place[order[i]] = i
        good = np.zeros(pieces, np.bool_)
        info = np.zeros((pieces, 5))  # particles, mass, highest density, largest group, its peak
        for c in range(pieces):
            if begin[c + 1] == begin[c]:
                continue
            n, mass, sumdens, r2 = 0, 0.0, 0.0, 0.0
            m1 = np.zeros(3)
            top, largest, dense = -1.0, 0, -1.0
            ref = peak[order[begin[c]]]
            for i in range(begin[c], begin[c + 1]):
                g = order[i]
                k = _above(density, member, start[g], alive[g], threshold)
                alive[g] = k
                t = total[start[g] + k - 1]
                n += k
                mass += t[0]
                sumdens += t[1]
                r2 += t[5]
                for a in range(3):
                    s = float(x[peak[g], a]) - float(x[ref, a])
                    if size[a] < np.inf:
                        s -= size[a] * np.floor(s / size[a] + 0.5)
                    m1[a] += t[2 + a] + s * t[0]
                    r2 += 2 * s * t[2 + a] + s * s * t[0]
                top = max(top, float(density[peak[g]]))
                largest = max(largest, k)
                dense = max(dense, t[1] / k / (1.0 + fudge / np.sqrt(k)))
            radius = np.sqrt(abs((mass * r2 - (m1[0] ** 2 + m1[1] ** 2 + m1[2] ** 2)) / mass**2))
            mean = sumdens / n
            info[c, 0], info[c, 1], info[c, 2], info[c, 3] = n, mass, top, largest
            good[c] = (
                n >= least
                and (mean > threshold * (1.0 + fudge / np.sqrt(n)) or dense > threshold)
                and top >= alpha * mean
                and radius >= smallest
            )
        many = good.sum()
        if many > 1 or (many == 1 and lone and node == 0):
            before = -1
            for c in range(pieces):
                if not good[c]:
                    continue
                links[nodes, 0], links[nodes, 2] = node, before
                links[nodes, 3], links[nodes, 4] = links[node, 3] + 1, int(info[c, 0])
                data[nodes, 0], data[nodes, 1] = info[c, 1], info[c, 2]
                before = nodes
                nodes += 1
                for i in range(begin[c], begin[c + 1]):
                    g = order[i]
                    for m in range(start[g], start[g] + alive[g]):
                        owner[member[m]] = before
            links[node, 1] = before
            number = nodes
            for c in range(pieces - 1, -1, -1):  # the first piece is split next
                if good[c]:
                    number -= 1
                    if begin[c + 1] - begin[c] > 1:
                        higher = threshold * (1.0 + fudge / np.sqrt(info[c, 3]))
                        todo.append((higher, number, begin[c], begin[c + 1]))
        elif many == 1 and last - first > 1:
            largest = info[np.flatnonzero(good)[0], 3]
            todo.append((threshold * (1.0 + fudge / np.sqrt(largest)), node, first, last))
    return links[:nodes].copy(), data[:nodes].copy()


def _cuts(weight, pieces):
    """Ranges of rows with about equal sums of weight."""
    edges = np.searchsorted(np.cumsum(weight), np.linspace(0, weight.sum(), pieces + 1)[1:-1])
    edges = np.unique(np.concatenate([[0], edges, [len(weight)]]))
    return list(zip(edges[:-1], edges[1:], strict=True))


def adaptahop(x, mass, size, identity=None, method="MSM", neighbours=20, hops=16, threshold=80.0,
              members=20, fudge=4.0, peak=1.0, smallest=0.0, lone_halo=True, previous=None,
              threads=None):  # fmt: skip
    """Halos and subhalos among particles, as ``Structures``.

    ``x`` are positions relative to the middle of the box of edge ``size`` (one number, or one per
    axis with infinity where the box is not periodic), and ``mass`` is such that the density is
    ``threshold`` or more, in units of the reference, for the particles of halos.

    ``neighbours``  particles used for the density
    ``hops``        neighbours searched for a denser particle
    ``members``     least number of particles of an object
    ``fudge``       significance: a mean density must exceed the threshold by ``fudge / sqrt(n)``
    ``peak``        least ratio of the highest to the mean density
    ``smallest``    least rms radius, in units of ``x``
    ``lone_halo``   keep a halo that is the only one of the box; HaloMaker looks for its parts instead
    ``previous``    for BHM: (object of each particle in the previous output or -1, level of each object)
    ``identity``    numbers that settle ties between particles or objects; the order of ``x`` if not given
    """
    if method not in ("MSM", "DPM", "BHM", "HOP"):
        raise ValueError("method is 'MSM', 'DPM', 'BHM' or 'HOP'")
    if not fudge > 0:
        raise ValueError("fudge must be positive")
    if method == "BHM" and previous is None:
        method = "MSM"
    size = np.broadcast_to(np.asarray(size, float), 3)
    x = np.ascontiguousarray(x)
    if not np.isfinite(x).all():
        raise ValueError("some positions are not finite numbers")
    edge = size.max() if np.isfinite(size).all() else 2.0 * float(np.abs(x).max()) * (1 + 1e-6)
    n = len(x)
    if n <= 2 * neighbours:
        none = np.empty(0, np.int64)
        return Structures(np.full(n, -1), none, none, none, none, 0)
    threshold = float(x.dtype.type(threshold))
    tree = Octree(x, edge, threads)
    mass = np.asarray(mass, x.dtype)[tree.order]
    dens, rows, near = densities(tree, mass, size, neighbours, hops, threshold, threads)
    # From here on only particles above the threshold, in the order of the tree
    order, x = tree.order[rows], tree.x[rows]
    density = np.empty_like(dens)
    density[tree.order] = dens
    del tree
    row = np.full(n, -1, near.dtype)
    row[rows] = np.arange(len(rows))
    mass, dens = mass[rows], dens[rows]
    result = Structures(np.full(n, -1), *(np.empty(0, np.int64) for _ in range(4)), 0, density)
    if len(rows) == 0:
        return result
    pieces = _cuts(np.ones(len(rows)), 128)
    up, top = np.empty_like(rows), np.empty_like(rows)
    thread_map(lambda c: _climb(near, row, dens, order, *c, up), pieces, threads)
    thread_map(lambda c: _peaks(up, *c, top), pieces, threads)
    peaks = np.flatnonzero(up == np.arange(len(up)))
    peaks = peaks[np.argsort(order[peaks])]
    number = np.empty(len(rows), np.int64)
    number[peaks] = np.arange(len(peaks))
    group = number[top]
    start = np.concatenate([[0], np.cumsum(np.bincount(group))])
    member = np.empty(len(rows), np.int64)
    _members(group, start, member)
    work = _cuts(np.diff(start), 64)
    links = thread_map(
        lambda c: _saddles(near, row, dens, group, start, member, *c, len(peaks)), work, threads
    )
    saddles = _symmetric(*(np.concatenate(part) for part in zip(*links, strict=True)), len(peaks))
    total = np.empty((len(rows), 6))
    thread_map(lambda c: _sums(x, mass, dens, size, start, member, *c, peaks, total), work, threads)
    owner = np.empty(len(rows), np.int64)
    links, data = _nodes(x, dens, size, start, member, peaks, total, *saddles, threshold,
                         members, fudge, peak, smallest, lone_halo, owner)  # fmt: skip
    if len(links) == 1:
        return result
    identity = order if identity is None else np.asarray(identity)[order]
    if method == "BHM":
        past, depth = np.asarray(previous[0])[order], np.asarray(previous[1])
    else:
        past, depth = np.empty(0, np.int64), np.empty(0, np.int64)
    heavy = data[:, 0].astype(x.dtype)
    joined = _join(
        links, heavy, data[:, 1], owner, identity, ("MSM", "DPM", "BHM", "HOP").index(method), past, depth
    )
    struct, *family, halos = _family(links, joined, method == "HOP", method == "DPM")
    result.owner[order] = struct[owner]
    result.mother, result.daughter, result.sister, result.level = family
    result.halos, result.nodes = halos, len(links) - 1
    return result


def _symmetric(own, other, height, groups):
    """Keep links that both groups have, at the lower of their two heights, the highest first."""
    key = own * groups + other
    by = np.argsort(key)
    back = other * groups + own
    at = np.minimum(np.searchsorted(key[by], back), max(len(key) - 1, 0))
    at = by[at] if len(key) else at
    both = key[at] == back
    height = np.minimum(height, height[at])[both]
    own, other = own[both], other[both]
    by = np.lexsort((-height, own))
    start = np.concatenate([[0], np.cumsum(np.bincount(own, minlength=groups))])
    return start, other[by], height[by]


@njit(**_JIT)
def _main(count, past, first, after, node, joined, extra):
    """The previous object that gave most particles to a node, what was joined to it, and ``extra``."""
    count[:] = 0
    todo = [node]
    if extra >= 0:
        todo.append(extra)
    while todo:
        n = todo.pop()
        d = first[n]
        while d >= 0:
            count[past[d] + 1] += 1
            d = after[d]
        if joined[n] >= 0 and not (extra >= 0 and n == node):
            todo.append(joined[n])
    return np.argmax(count) - 1


@njit(**_JIT)
def _join(links, mass, top, owner, identity, method, past, depth):
    """The child that continues each node, or -1."""
    nodes = len(links)
    joined = np.full(nodes, -1, np.int64)
    if method == 3:
        return joined
    mass, top = mass.copy(), top.copy()
    if method == 1:
        for n in range(1, nodes):
            best, c = 0.0, links[n, 1]
            while c >= 0:
                if top[c] > best:
                    best, joined[n] = top[c], c
                c = links[c, 2]
        return joined
    # Mass outside the children, and the smallest identity among those particles
    for n in range(1, nodes):
        c = links[n, 1]
        while c >= 0:
            mass[n] -= mass[c]
            c = links[c, 2]
    least = np.full(nodes, np.iinfo(np.int64).max)
    for d in range(len(owner)):
        least[owner[d]] = min(least[owner[d]], identity[d])
    if method == 2:
        first, after = np.full(nodes, -1, np.int64), np.empty(len(owner), np.int64)
        for d in range(len(owner)):
            after[d] = first[owner[d]]
            first[owner[d]] = d
        count = np.zeros(len(depth) + 1, np.int64)
    for n in range(nodes - 1, 0, -1):
        c = links[n, 1]
        if c < 0:
            continue
        best = c
        while c >= 0:
            if mass[c] > mass[best] or (method == 0 and mass[c] == mass[best] and least[c] < least[best]):
                best = c
            c = links[c, 2]
        if method == 0:
            joined[n] = best
        else:
            chosen, progenitor = -1, -1
            c = links[n, 1]
            while c >= 0:
                if mass[n] + mass[c] > mass[best]:
                    # with this child the node would outweigh every other child
                    main = _main(count, past, first, after, c, joined, -1)
                    if main == _main(count, past, first, after, n, joined, c):
                        old = nodes if main < 0 else depth[main]  # a known progenitor goes first
                        now = nodes if progenitor < 0 else depth[progenitor]
                        better = main != progenitor and old < now
                        equal = main == progenitor or old == now
                        if chosen < 0 or better or (equal and mass[c] > mass[chosen]):
                            chosen, progenitor = c, main
                c = links[c, 2]
            if chosen < 0 and mass[n] <= mass[best]:
                chosen = best
            joined[n] = chosen
        if joined[n] >= 0:
            mass[n] += mass[joined[n]]
            top[n] = top[joined[n]]
    return joined


@njit(**_JIT)
def _family(links, joined, flat, backwards):
    """Number the objects, and link them; with ``flat`` halos have no parts, with
    ``backwards`` the last of the sisters is numbered first, as DPM does.
    Returns the object of each node first."""
    nodes = len(links)
    struct = np.full(nodes, -1, np.int64)
    count = halos = 0
    for n in range(1, nodes):
        mother = links[n, 0]
        if backwards and mother > 0:
            c = links[mother, 1] if struct[n] < 0 else -1
            while c >= 0:
                struct[c] = struct[mother] if joined[mother] == c else count
                count += joined[mother] != c
                c = links[c, 2]
        elif mother > 0 and (flat or joined[mother] == n):
            struct[n] = struct[mother]
        else:
            struct[n] = count
            count += 1
            halos += mother == 0
    none = np.full(count, -1, np.int64)
    up, down, next_, level, end = none, none.copy(), none.copy(), none.copy(), none.copy()
    for n in range(1, nodes):
        s = struct[n]
        if level[s] >= 0:
            continue
        if links[n, 0] == 0:
            level[s] = 1
            continue
        m = struct[links[n, 0]]
        up[s], level[s] = m, level[m] + 1
        if down[m] < 0:
            down[m] = s
        else:
            next_[end[m]] = s
        end[m] = s
    return struct, up, down, next_, level, halos
