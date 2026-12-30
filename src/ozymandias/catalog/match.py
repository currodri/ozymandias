"""Links between two sets of objects, such as galaxies and their halos."""

import numpy as np
from scipy.spatial import cKDTree


def assign(points, hosts, reach, rank=None, host_rank=None, width=None, many=False):
    """Host of each point: its row in ``hosts``, or -1.

    A host may take points within ``reach`` (one length, or one for each host) of its centre. Hosts choose
    in order of decreasing ``host_rank``, and take the free point of largest ``rank``, or with ``many`` all
    free points in reach. All lengths are plain numbers in one unit. ``width`` is the size of a periodic box.
    """
    points, hosts = (np.asarray(x, float).reshape(-1, np.shape(x)[-1]) for x in (points, hosts))
    reach = np.broadcast_to(np.asarray(reach, float), len(hosts))
    rank = np.zeros(len(points)) if rank is None else np.asarray(rank, float)
    host_rank = np.zeros(len(hosts)) if host_rank is None else np.asarray(host_rank, float)
    if len(rank) != len(points) or len(host_rank) != len(hosts):
        raise ValueError("give one rank for each object")
    if not (np.all(np.isfinite(reach)) and np.all(reach >= 0)):
        raise ValueError("reach must be finite and not negative")
    owner = np.full(len(points), -1)
    if len(points) == 0 or len(hosts) == 0:
        return owner
    if width is not None:
        points, hosts = points % width, hosts % width
    near = cKDTree(points, boxsize=width).query_ball_point(hosts, reach)
    for h in np.argsort(-host_rank, kind="stable"):
        free = np.array([p for p in near[h] if owner[p] < 0], int)
        if len(free):
            owner[free if many else free[np.argmax(rank[free])]] = h
    return owner


def nearest(points, hosts, reach, width=None):
    """The closest host of each point among those that have it within their ``reach``, or -1.

    Unlike in ``assign``, a host takes any number of points. Arguments are as there.
    """
    points, hosts = (np.asarray(x, float).reshape(-1, np.shape(x)[-1]) for x in (points, hosts))
    reach = np.broadcast_to(np.asarray(reach, float), len(hosts))
    if not (np.all(np.isfinite(reach)) and np.all(reach >= 0)):
        raise ValueError("reach must be finite and not negative")
    owner, best = np.full(len(points), -1), np.full(len(points), np.inf)
    if len(points) == 0 or len(hosts) == 0:
        return owner
    if width is not None:
        points, hosts = points % width, hosts % width
    for h, near in enumerate(cKDTree(points, boxsize=width).query_ball_point(hosts, reach)):
        d = np.abs(points[near] - hosts[h])
        if width is not None:
            d = np.minimum(d, width - d)
        d = np.linalg.norm(d, axis=1)
        closer = d < best[near]
        rows = np.asarray(near, int)[closer]
        owner[rows], best[rows] = h, d[closer]
    return owner
