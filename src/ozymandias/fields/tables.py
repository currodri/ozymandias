"""Lookup tables for ``interp("file", x, ...)``: multilinear, constant outside."""

from functools import lru_cache
from pathlib import Path

import numpy as np
from numba import njit


@lru_cache(maxsize=64)
def _read(path, _stamp):
    if path.endswith(".npz"):
        with np.load(path, allow_pickle=False) as f:
            data = {k: np.asarray(f[k], float) for k in f.files}
    else:
        import h5py

        with h5py.File(path, "r") as f:
            data = {k: np.asarray(f[k], float) for k in f if isinstance(f[k], h5py.Dataset)}
    axes = []
    while f"axis{len(axes)}" in data:
        axes.append(np.ascontiguousarray(data[f"axis{len(axes)}"]))
    values = data.get("values")
    if values is None or not axes or values.shape != tuple(len(a) for a in axes):
        raise ValueError(f"{path}: a table needs 'values' and matching 'axis0', 'axis1', ...")
    if len(axes) > 3:
        raise ValueError(f"{path}: tables have at most 3 axes")
    for a in axes:
        if len(a) < 2 or np.any(np.diff(a) <= 0):
            raise ValueError(f"{path}: axes must increase and have at least 2 points")
    return axes, np.ascontiguousarray(values)


def read_table(path):
    path = Path(path).expanduser().resolve()
    return _read(str(path), path.stat().st_mtime_ns)


@njit(cache=True, nogil=True, inline="always")
def _locate(axis, x):
    if not x > axis[0]:
        return 0, (0.0 if x == x else np.nan)
    if x >= axis[-1]:
        return len(axis) - 2, 1.0
    i = np.searchsorted(axis, x, side="right") - 1
    return i, (x - axis[i]) / (axis[i + 1] - axis[i])


@njit(cache=True, nogil=True)
def interp1(a, v, x):
    i, f = _locate(a, x)
    return v[i] * (1 - f) + v[i + 1] * f


@njit(cache=True, nogil=True)
def interp2(a, b, v, x, y):
    i, f = _locate(a, x)
    return interp1(b, v[i], y) * (1 - f) + interp1(b, v[i + 1], y) * f


@njit(cache=True, nogil=True)
def interp3(a, b, c, v, x, y, z):
    i, f = _locate(a, x)
    return interp2(b, c, v[i], y, z) * (1 - f) + interp2(b, c, v[i + 1], y, z) * f
