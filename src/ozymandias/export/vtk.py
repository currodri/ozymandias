"""VTKHDF files, which ParaView and VTK open directly."""

import h5py
import numpy as np

from ..reduce.grid import Grid
from .common import requests, reversed_axes, shifts, target, values

SHAPES = {1: 3, 2: 8, 3: 11}  # line, pixel, voxel: corners in the order x, then y, then z
VERTEX = 1


def vtk(path, data, fields=None, length="code_length", replace=False):
    """Write a grid, cells or particles. The name of the file must end in ``.vtkhdf``.

    ``fields`` is a name, a list, or a dictionary of names and units. A ``Grid`` becomes an
    image, which ParaView renders fastest; cells stay a mesh with their own sizes. Each array
    keeps its unit in the attribute ``unit``; positions are in ``length``.
    """
    path = target(path, replace)
    if path.suffix != ".vtkhdf":
        raise ValueError("ParaView recognises these files by the ending .vtkhdf")
    if isinstance(data, Grid):
        wanted = requests(list(data.data) if fields is None else fields)
        arrays = {name: _image(data, name, unit) for name, unit in wanted.items()}
        write = _write_image
    else:
        if not fields:
            raise ValueError("name the fields to write")
        arrays = {name: values(data, name, unit) for name, unit in requests(fields).items()}
        write = _write_mesh
    registry = data.registry if isinstance(data, Grid) else data.ds.units
    scale = _scale(length, registry)
    with h5py.File(path, "w") as f:
        root = f.create_group("VTKHDF")
        root.attrs["Version"] = np.array([1, 0])
        write(root, data, arrays, scale)
        root.attrs["length_unit"] = length
    return path


def _scale(length, registry):
    import unyt

    return float(unyt.unyt_quantity(1.0, "code_length", registry=registry).to_value(length))


def _image(grid, name, unit):
    column = grid[name] if unit is None else grid[name].to(unit)
    return np.asarray(column), str(column.units)


def _type(root, name):
    root.attrs["Type"] = np.bytes_(name)


def _single(x):
    """float32 unless the range of the numbers needs float64."""
    x = np.asarray(x)
    if x.dtype == bool:
        return x.astype(np.uint8)
    if x.dtype.kind != "f":
        return x
    size = np.abs(x[np.isfinite(x) & (x != 0)])
    fits = size.size == 0 or (size.max() < 3e38 and size.min() > 1.2e-38)
    return x.astype(np.float32 if fits else np.float64)


def _store(group, arrays, arrange):
    for name, (x, unit) in arrays.items():
        item = group.create_dataset(name.replace("/", "|"), data=arrange(_single(x)))
        item.attrs["unit"] = unit


def _write_image(root, grid, arrays, scale):
    _type(root, "ImageData")
    ndim = len(grid.shape)
    extent, origin = np.zeros(6, np.int64), np.zeros(3)
    extent[1 : 2 * ndim : 2] = grid.shape
    origin[:ndim] = np.asarray(grid.origin) * scale
    root.attrs["WholeExtent"] = extent
    root.attrs["Origin"] = origin
    root.attrs["Spacing"] = np.full(3, grid.pixel * scale)
    root.attrs["Direction"] = np.eye(3).ravel()
    # x varies fastest in the file; axes that the output lacks are left out.
    _store(root.create_group("CellData"), arrays, reversed_axes)


def _write_mesh(root, table, arrays, scale):
    _type(root, "UnstructuredGrid")
    cells = hasattr(table, "is_mesh")
    if cells:
        points, corners = _corners(table)
        kind = SHAPES[table.ds.meta.ndim]
    else:
        x, n = shifts(table)
        points, corners, kind = x + n * table.ds.meta.width, np.arange(len(x))[:, None], VERTEX
    full = np.zeros((len(points), 3))
    full[:, : points.shape[1]] = points * scale
    root["NumberOfPoints"] = np.array([len(full)])
    root["NumberOfCells"] = np.array([len(corners)])
    root["NumberOfConnectivityIds"] = np.array([corners.size])
    root["Points"] = full
    root["Connectivity"] = corners.ravel()
    root["Offsets"] = np.arange(len(corners) + 1) * corners.shape[1]
    root["Types"] = np.full(len(corners), kind, np.uint8)
    # Vectors need three components.
    pad = lambda x: np.pad(x, ((0, 0), (0, 3 - x.shape[1]))) if x.ndim == 2 else x  # noqa: E731
    _store(root.create_group("CellData" if cells else "PointData"), arrays, pad)


def _corners(table):
    """Corner positions, each once, and the rows of the corners of every cell."""
    meta = table.ds.meta
    level, ijk = table._leaves()
    if not len(level):
        return np.empty((0, meta.ndim)), np.empty((0, 2**meta.ndim), np.int64)
    finest = int(level.max())
    dx = meta.coarse_size / 2.0**finest
    size = np.left_shift(np.int64(1), finest - level.astype(np.int64))
    _, n = shifts(table)
    low = ijk * size[:, None] + n * np.rint(np.asarray(meta.width) / dx).astype(np.int64)
    first = low.min(0)
    span = (low + size[:, None]).max(0) - first + 1
    if np.prod(span.astype(float)) > 2.0**63:
        raise ValueError("these cells span too many levels for one mesh; choose a smaller region or levelmax")
    keys = np.zeros((len(level), 2**meta.ndim), np.int64)
    for c in range(2**meta.ndim):
        for a in reversed(range(meta.ndim)):
            keys[:, c] = keys[:, c] * span[a] + low[:, a] - first[a] + size * (c >> a & 1)
    unique, rows = np.unique(keys, return_inverse=True)
    points = np.empty((len(unique), meta.ndim))
    for a in range(meta.ndim):
        points[:, a] = (unique % span[a] + first[a]) * dx
        unique = unique // span[a]
    return points, rows.reshape(keys.shape)
