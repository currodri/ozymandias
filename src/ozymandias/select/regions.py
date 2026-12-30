"""Geometric regions. All lengths are in code units; ``Dataset`` converts units.

Every region answers two questions, both aware of periodic boundaries:
``contains(points)`` and ``touches(centres, half)`` for cubes of half-width
``half``. ``touches`` may return false positives, never false negatives.
"""

import numpy as np


class Region:
    def bind(self, width, periodic):
        """Return a copy that knows the domain size and which axes wrap."""
        new = object.__new__(type(self))
        new.__dict__.update(self.__dict__)
        width = np.asarray(width, float)
        half = self.half_extent(len(width))
        # An axis is wrapped only while the nearest image is unambiguous.
        new._wrap = np.where(np.asarray(periodic) & (half <= 0.5 * width), width, 0.0)
        return new

    def _delta(self, x):
        d = np.asarray(x, float) - self.center
        wrap = getattr(self, "_wrap", None)
        if wrap is not None:
            for a, w in enumerate(wrap):
                if w > 0:
                    d[..., a] -= w * np.round(d[..., a] / w)
        return d

    def expanded(self, pad):
        """A region containing every point within ``pad`` of this one."""
        raise NotImplementedError


class Everything(Region):
    def bind(self, width, periodic):
        return self

    def contains(self, x):
        return np.ones(len(x), bool)

    def touches(self, x, half):
        return np.ones(len(x), bool)

    def expanded(self, pad):
        return self


class Box(Region):
    def __init__(self, center, widths):
        self.center = np.atleast_1d(np.asarray(center, float))
        self.half = 0.5 * np.broadcast_to(np.asarray(widths, float), self.center.shape)
        if np.any(self.half <= 0):
            raise ValueError("box widths must be positive")

    def half_extent(self, ndim):
        return self.half

    def contains(self, x):
        d = self._delta(x)
        return np.all((d >= -self.half) & (d < self.half), axis=-1)

    def touches(self, x, half):
        return np.all(np.abs(self._delta(x)) <= (self.half + half) * (1 + 1e-12), axis=-1)

    def expanded(self, pad):
        return Box(self.center, 2 * (self.half + pad))


class Sphere(Region):
    def __init__(self, center, radius):
        self.center = np.atleast_1d(np.asarray(center, float))
        self.radius = float(radius)
        if self.radius <= 0:
            raise ValueError("sphere radius must be positive")

    def half_extent(self, ndim):
        return np.full(ndim, self.radius)

    def contains(self, x):
        return np.sum(self._delta(x) ** 2, axis=-1) <= self.radius**2

    def touches(self, x, half):
        gap = np.maximum(np.abs(self._delta(x)) - half, 0.0)
        return np.sum(gap**2, axis=-1) <= self.radius**2 * (1 + 1e-12)

    def expanded(self, pad):
        return Sphere(self.center, self.radius + pad)


class Cylinder(Region):
    """Cylinder (or thin disc) of given ``radius`` and full ``height``; 3D only."""

    def __init__(self, center, axis, radius, height):
        self.center = np.asarray(center, float)
        axis = np.asarray(axis, float)
        if self.center.shape != (3,) or axis.shape != (3,):
            raise ValueError("a cylinder needs a 3D centre and axis")
        norm = np.linalg.norm(axis)
        if norm == 0 or radius <= 0 or height <= 0:
            raise ValueError("cylinder axis, radius and height must be non-zero")
        self.axis = axis / norm
        self.radius = float(radius)
        self.height = float(height)

    def half_extent(self, ndim):
        across = np.sqrt(np.maximum(1 - self.axis**2, 0))
        return self.radius * across + 0.5 * self.height * np.abs(self.axis)

    def _split(self, x):
        d = self._delta(x)
        along = d @ self.axis
        return along, np.sqrt(np.maximum(np.sum(d**2, axis=-1) - along**2, 0))

    def contains(self, x):
        along, r = self._split(x)
        return (np.abs(along) <= 0.5 * self.height) & (r <= self.radius)

    def touches(self, x, half):
        near = np.all(np.abs(self._delta(x)) <= (self.half_extent(3) + half) * (1 + 1e-12), axis=-1)
        along, r = self._split(x)
        near &= np.abs(along) <= (0.5 * self.height + half * np.abs(self.axis).sum()) * (1 + 1e-12)
        return near & (r <= (self.radius + half * np.sqrt(3)) * (1 + 1e-12))

    def expanded(self, pad):
        return Cylinder(self.center, self.axis, self.radius + pad, self.height + 2 * pad)
