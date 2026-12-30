"""Where rays start and which way they go. Lengths are numbers in code units, ``(value,
unit)`` or unyt quantities; positions default to the centre of the table's frame."""

from dataclasses import dataclass

import numpy as np
from numba import njit

from ..reduce.maps import _window, camera
from . import healpix


@njit(cache=True, nogil=True)
def _plane(first, last, nx, k, corner, px, basis):
    """Points of pixels ``first`` to ``last``, k x k in each, on the image plane."""
    out = np.empty(((last - first) * k * k, 3))
    r = 0
    for pixel in range(first, last):
        for b in range(k):
            v = corner[1] + px * (pixel // nx + (b + 0.5) / k)
            for a in range(k):
                u = corner[0] + px * (pixel % nx + (a + 0.5) / k)
                for c in range(3):
                    out[r, c] = u * basis[0, c] + v * basis[1, c]
                r += 1
    return out


@njit(cache=True, nogil=True)
def _pinhole(first, last, nx, k, corner, px, basis):
    """Unit vectors from the pinhole through those points, on a plane at distance 1."""
    out = _plane(first, last, nx, k, corner, px, basis)
    for d in out:
        for c in range(3):
            d[c] -= basis[2, c]
        d /= np.sqrt(d[0] ** 2 + d[1] ** 2 + d[2] ** 2)
    return out


@dataclass(frozen=True)
class Parallel:
    """The view of ``project``: parallel rays through the centre of every pixel."""

    los: object = "z"
    up: object = None
    width: object = None
    resolution: object = 512
    depth: object = None
    samples: int = 1  # rays per pixel along each axis

    def aim(self, table):
        meta = table.ds.meta
        if meta.ndim != 3:
            raise ValueError("cameras need a 3D output; use Lines")
        basis = camera(self.los, self.up, table.frame.axis, 3)
        corner, px, (nx, ny) = _window(table, basis, self.width, self.resolution)
        reach = float(np.sum(meta.width))  # beyond everything
        if self.depth is not None:
            reach = 0.5 * float(table.ds.length(self.depth))
            if reach <= 0:
                raise ValueError("depth must be positive")
        center = np.asarray(table.frame.center, float)
        front = center + reach * basis[2]
        k = self.samples

        fixed = nx, k, np.asarray(corner, float), float(px), basis

        def rays(first, last):
            origin = _plane(first, last, *fixed) + front
            n = len(origin)
            return origin, np.broadcast_to(-basis[2], (n, 3)), np.zeros(n), np.full(n, 2 * reach)

        extent = (corner[0], corner[0] + nx * px, corner[1], corner[1] + ny * px)
        return Aim((ny, nx), k * k, rays, basis, tuple(float(e) for e in extent))


@dataclass(frozen=True)
class Perspective:
    """A pinhole camera at ``position`` looking along ``towards``. ``fov`` is the angle across
    the image in degrees. Depths are distances from the camera."""

    position: object
    towards: object
    up: object = None
    fov: float = 60.0
    resolution: object = 512  # pixels across, or (nx, ny)
    near: object = 0.0
    far: object = None
    samples: int = 1

    def aim(self, table):
        if table.ds.meta.ndim != 3:
            raise ValueError("cameras need a 3D output; use Lines")
        if not 0 < self.fov < 180:
            raise ValueError("fov must be between 0 and 180 degrees")
        basis = camera(-np.asarray(self.towards, float), self.up, table.frame.axis, 3)
        shape = np.broadcast_to(np.asarray(self.resolution, int), (2,))
        if np.any(shape < 1):
            raise ValueError("the image needs at least one pixel")
        nx, ny = (int(n) for n in shape)
        origin = _point(table, self.position)
        near, far = _limits(table, self.near, self.far)
        px = 2 * np.tan(np.radians(self.fov) / 2) / nx
        k = self.samples

        fixed = nx, k, np.array([-nx / 2, -ny / 2]) * px, float(px), basis

        def rays(first, last):
            d = _pinhole(first, last, *fixed)
            n = len(d)
            return np.broadcast_to(origin, (n, 3)), d, np.full(n, near), np.full(n, far)

        return Aim((ny, nx), k * k, rays, basis)


@dataclass(frozen=True)
class Healpix:
    """The whole sky around ``position``, in ``12 * nside**2`` pixels of equal area."""

    nside: int
    position: object = None
    near: object = 0.0
    far: object = None
    nested: bool = False
    samples: int = 1

    def aim(self, table):
        if table.ds.meta.ndim != 3:
            raise ValueError("cameras need a 3D output; use Lines")
        n = int(self.nside)
        if n < 1 or n != self.nside or (self.nested and n & (n - 1)):
            raise ValueError("nside is a positive integer, and a power of 2 in nested order")
        origin = _point(table, self.position)
        near, far = _limits(table, self.near, self.far)

        def rays(first, last):
            d = healpix.directions(n, np.arange(first, last), self.nested, self.samples)
            m = len(d)
            return np.broadcast_to(origin, (m, 3)), d, np.full(m, near), np.full(m, far)

        return Aim((12 * n * n,), self.samples**2, rays, center=origin)


class Lines:
    """Straight lines between pairs of points, in 1D, 2D or 3D."""

    samples = 1

    def __init__(self, start, end):
        self.start, self.end = start, end

    def aim(self, table):
        ndim = table.ds.meta.ndim
        a, b = (np.atleast_2d(table.ds.length(p)) for p in (self.start, self.end))
        a, b = np.broadcast_arrays(a, b)
        if a.ndim != 2 or a.shape[1] != ndim:
            raise ValueError(f"start and end need {ndim} coordinates")
        length = np.linalg.norm(b - a, axis=1)
        if not np.all(length > 0):
            raise ValueError("start and end must differ")
        origin = np.zeros((len(a), 3))
        d = np.zeros((len(a), 3))
        origin[:, :ndim], d[:, :ndim] = a, (b - a) / length[:, None]

        def rays(i, j):
            return origin[i:j], d[i:j], np.zeros(j - i), length[i:j]

        return Aim((len(a),), 1, rays, center=np.inf)


@dataclass(frozen=True)
class Aim:
    """A camera applied to one table; ``rays(i, j)`` makes the rays of pixels i to j."""

    shape: tuple
    samples: int
    rays: object
    basis: np.ndarray | None = None
    extent: tuple | None = None
    center: object = None  # middle of the visible box on periodic axes: None is the
    # centre of the frame, infinity means that the box repeats without end


def _point(table, position):
    if position is None:
        return np.asarray(table.frame.center, float)
    x = np.asarray(table.ds.length(position), float)
    if x.shape != (3,):
        raise ValueError("the camera position needs 3 coordinates")
    return x


def _limits(table, near, far):
    near = float(table.ds.length(near))
    far = 2 * float(np.sum(table.ds.meta.width)) if far is None else float(table.ds.length(far))
    if not 0 <= near < far:
        raise ValueError("near must be at least 0 and smaller than far")
    return near, far
