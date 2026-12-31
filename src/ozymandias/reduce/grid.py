"""Cells and particles on a uniform grid in 1D, 2D or 3D."""

from dataclasses import dataclass, field

import numpy as np
import unyt
from numba import njit

from ..parallel import num_threads, thread_map
from ..select.regions import Everything

EMPTY = 1e-9  # share of a pixel below which its filling is roundoff


@dataclass
class Grid:
    """Values on cubic pixels. ``g["name"]`` has one axis per dimension: ``[i, j, k]`` for x, y, z."""

    data: dict
    units: dict
    origin: np.ndarray  # lower corner of the first pixel, code lengths from the corner of the box
    pixel: float  # pixel size in code lengths
    weight: str | None
    filled: np.ndarray | None = None  # share of each pixel that is covered by cells
    registry: object = field(default=None, repr=False)

    def __getitem__(self, name):
        return unyt.unyt_array(self.data[name], self.units[name], registry=self.registry)

    @property
    def shape(self):
        return next(iter(self.data.values())).shape

    def centers(self, axis):
        """Positions of the pixel centres along axis 0, 1 or 2."""
        x = self.origin[axis] + (np.arange(self.shape[axis]) + 0.5) * self.pixel
        return unyt.unyt_array(x, "code_length", registry=self.registry)


@njit(cache=True, nogil=True, error_model="numpy")
def _span(x, h, px, first, last):
    """Pixels first..last - 1 that x +- h may touch."""
    return int(max(np.floor((x - h) / px), first)), int(min(np.floor((x + h) / px) + 1, last))


@njit(cache=True, nogil=True, error_model="numpy")
def _share(x, h, px, k):
    """Fraction of x +- h inside pixel k."""
    return (min(x + h, (k + 1) * px) - max(x - h, k * px)) / (2 * h)


@njit(cache=True, nogil=True, error_model="numpy")
def deposit_boxes(first, last, pos, half, total, px, period, img):
    """Share the total of each box among the pixels it overlaps. ``img`` holds planes first..last - 1.

    ``pos`` is relative to the corner of the grid, which is no wider than the period
    (0 along axes that do not repeat).
    """
    _, ny, nz, nq = img.shape
    ca, cb, cc = [1 if p > 0 else 0 for p in period]
    for i in range(len(pos)):
        ha, hb, hc = half[i]
        for sa in range(-ca, ca + 1):
            x = pos[i, 0] + sa * period[0]
            j0, j1 = _span(x, ha, px, first, last)
            if j0 >= j1:
                continue
            for sb in range(-cb, cb + 1):
                y = pos[i, 1] + sb * period[1]
                k0, k1 = _span(y, hb, px, 0, ny)
                if k0 >= k1:
                    continue
                for sc in range(-cc, cc + 1):
                    z = pos[i, 2] + sc * period[2]
                    m0, m1 = _span(z, hc, px, 0, nz)
                    for j in range(j0, j1):
                        fx = _share(x, ha, px, j)
                        if fx <= 0:
                            continue
                        for k in range(k0, k1):
                            fy = fx * _share(y, hb, px, k)
                            if fy <= 0:
                                continue
                            for m in range(m0, m1):
                                f = fy * _share(z, hc, px, m)
                                if f > 0:
                                    for q in range(nq):
                                        img[j - first, k, m, q] += f * total[i, q]


def _window(table, center, width, resolution, level):
    """Lower corner, pixel size and shape."""
    meta = table.ds.meta
    ndim = meta.ndim
    region = None if isinstance(table.region, Everything) else table.region
    if width is not None:
        width = np.broadcast_to(np.asarray(table.ds.length(width), float), (ndim,)).copy()
    elif region is None:
        width = np.array(meta.width, float)
        center = 0.5 * width if center is None else center
    else:
        width = 2 * np.asarray(region.half_extent(ndim), float)
    if np.any(width <= 0):
        raise ValueError("the grid width must be positive")
    center = np.asarray(table.frame.center if center is None else table.ds._center(center), float)
    corner = center - 0.5 * width
    if level is not None:
        if resolution is not None:
            raise ValueError("give either a resolution or a level")
        px = meta.coarse_size / 2.0 ** int(level)
        first = np.floor(corner / px + 1e-6)
        shape = np.ceil((corner + width) / px - 1e-6) - first
        corner = first * px
    elif np.ndim(resolution) == 0:
        n = 128 if resolution is None else int(resolution)
        if n < 1:
            raise ValueError("the grid needs at least one pixel")
        px = width.max() / n
        shape = np.maximum(np.ceil(width / px - 1e-9), 1)
        corner = center - 0.5 * shape * px
    else:
        shape = np.asarray(resolution, float)
        if shape.shape != (ndim,) or np.any(shape < 1):
            raise ValueError(f"the resolution is one number or {ndim}")
        px = width[0] / shape[0]
        if not np.allclose(width / shape, px):
            raise ValueError("pixels must be cubic: use the same width / resolution on all axes")
    if np.prod(shape) > 4e9:
        raise ValueError(f"a grid of {'x'.join(f'{s:.0f}' for s in shape)} pixels is too large")
    wide = shape * px > np.asarray(meta.width) * (1 + 1e-9)
    if np.any(wide & np.asarray(meta.periodic)):
        raise ValueError("the grid is wider than the periodic box")
    return corner, float(px), tuple(int(s) for s in shape)


def grid(table, fields, weight=None, center=None, width=None, resolution=None, level=None, threads=None):
    from .maps import _names, weights_of

    meta = table.ds.meta
    ndim = meta.ndim
    fields = _names(fields)
    cells = hasattr(table, "is_mesh")
    corner, px, shape = _window(table, center, width, resolution, level)
    size = table.raw("volume") if cells else np.ones(len(table))
    base = size if weight is None else size * weights_of(table, weight)
    columns, units = zip(*[table.column(f) for f in fields], strict=True)
    # Sums per pixel: the fields, the weight, and the volume if that is something else.
    apart = cells and weight is not None
    total = np.empty((len(table), len(fields) + 1 + apart))
    for q, values in enumerate(columns):
        total[:, q] = values * base
    total[:, len(fields)] = base
    if apart:
        total[:, -1] = size
    # An axis that the output lacks is one pixel, filled by every cell.
    pos, half = np.full((len(table), 3), 0.5 * px), np.full((len(table), 3), 0.5 * px)
    for a in range(ndim):
        pos[:, a] = table._coordinate("xyz"[a]) - corner[a]
        if cells:
            half[:, a] = 0.5 * table.raw("dx")
    period = np.zeros(3)
    period[:ndim] = np.where(meta.periodic, meta.width, 0.0)
    planes = (*shape, *(1,) * (3 - ndim))[1:]
    volume = px**ndim
    mean = cells or weight is not None
    data = {name: np.empty(shape) for name in fields}
    filled = np.empty(shape) if cells else None

    def work(edge):
        first, last = edge
        img = np.zeros((last - first, *planes, total.shape[1]))
        deposit_boxes(first, last, pos, half, total, px, period, img)
        img = img.reshape(last - first, *shape[1:], -1)
        norm = img[..., len(fields)]
        if cells:
            share = img[..., -1] / volume
            empty = share < EMPTY
            filled[first:last] = np.where(empty, 0.0, share)
        else:
            empty = norm == 0
        for q, name in enumerate(fields):
            if mean:
                with np.errstate(invalid="ignore", divide="ignore"):
                    data[name][first:last] = np.where(empty, np.nan, img[..., q] / norm)
            else:
                data[name][first:last] = img[..., q] / volume

    # More slabs than threads, because refined regions are small.
    count = num_threads(threads or table.threads)
    edges = np.unique(np.linspace(0, shape[0], 4 * count + 1).astype(int)).tolist()
    thread_map(work, list(zip(edges[:-1], edges[1:], strict=True)), count)
    power = "" if mean else f"/code_length**{ndim}"
    out_units = {
        name: f"({unit}){power}" if power else unit for name, unit in zip(fields, units, strict=True)
    }
    return Grid(data, out_units, corner, px, weight, filled, table.ds.units)
