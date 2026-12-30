"""Input of DisPerSE: particle positions, or a field on a grid, as binary NDfield files."""

import struct

import numpy as np

from ..reduce.grid import Grid
from ..select.regions import Everything
from .common import reversed_axes, shifts, target
from .text import _write
from .vtk import _scale

DIMS = 20
DOUBLE = 512


def disperse(path, data, field=None, length="Mpc", fraction=1.0, seed=0, text=False, replace=False):
    """Write particles for ``delaunay_2D``/``delaunay_3D``, or one field of a ``Grid`` for ``mse``.

    ``fraction`` keeps a random part of the particles, the same one for the same ``seed``.
    The binary format records the box, which DisPerSE needs for periodic boundaries.
    ``text=True`` writes a table instead, whose box DisPerSE guesses from the points.
    """
    path = target(path, replace)
    if isinstance(data, Grid):
        if text or fraction != 1:
            raise ValueError("'text' and 'fraction' apply to particles")
        names = list(data.data)
        if field is None and len(names) > 1:
            raise ValueError(f"choose one field of {names}")
        x = np.asarray(data.data[field or names[0]], float)
        if not np.all(np.isfinite(x)):
            raise ValueError("the grid has empty pixels; use a box without gaps")
        scale = _scale(length, data.registry)
        corner, width = np.asarray(data.origin) * scale, np.array(x.shape) * data.pixel * scale
        return _ndfield(
            path, x.shape, 0, corner, width, reversed_axes(x), f"{field or names[0]}, lengths in {length}"
        )
    if hasattr(data, "is_mesh"):
        raise ValueError("DisPerSE reads particles or grids; put the cells on a grid first")
    if field is not None:
        raise ValueError("'field' applies to grids; particles are written as positions")
    if not 0 < fraction <= 1:
        raise ValueError("the fraction is between 0 and 1")
    meta = data.ds.meta
    if meta.ndim == 1:
        raise ValueError("DisPerSE needs 2 or 3 dimensions")
    x, n = shifts(data)
    region = data.region
    if region is None or isinstance(region, Everything):
        x, corner, width = data._inside(x), np.zeros(meta.ndim), np.asarray(meta.width, float)
    else:
        x += n * meta.width
        half = np.asarray(region.half_extent(meta.ndim), float)
        corner, width = np.asarray(region.center) - half, 2 * half
    if fraction < 1:
        x = x[np.random.default_rng(seed).random(len(x)) < fraction]
    scale = _scale(length, data.ds.units)
    x, corner, width = x * scale, corner * scale, width * scale
    if text:  # column names must be on the first line
        return _write(path, [" ".join(f"p{a}" for a in "xyz"[: meta.ndim])], list(x.T))
    return _ndfield(path, x.T.shape, 1, corner, width, x, f"positions in {length}")


def _ndfield(path, dims, coordinates, corner, width, values, comment):
    if max(dims) >= 2**31:
        raise ValueError("DisPerSE counts with 32 bits; write fewer particles")
    ndim = len(corner)
    pad = lambda x: [*x, *[0] * (DIMS - len(x))]  # noqa: E731
    header = struct.pack(
        f"<80si{DIMS}iii{DIMS}d{DIMS}d160x",
        comment.encode()[:79], ndim, *pad(dims), coordinates, DOUBLE, *pad(corner), *pad(width),
    )  # fmt: skip
    values = np.ascontiguousarray(values, "<f8")
    with open(path, "wb") as f:
        for record in (struct.pack("<16s", b"NDFIELD"), header, values):
            # Lengths of large records do not fit; DisPerSE ignores them.
            size = struct.pack("<I", memoryview(record).nbytes & 0xFFFFFFFF)
            f.write(size)
            f.write(record)
            f.write(size)
    return path
