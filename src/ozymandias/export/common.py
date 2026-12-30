"""What the writers share."""

from pathlib import Path

import numpy as np
import unyt

from ..parallel import thread_map
from ..select.regions import Everything


def target(path, replace):
    path = Path(path).expanduser()
    if path.exists() and not replace:
        raise FileExistsError(f"{path} exists; pass replace=True to overwrite it")
    return path


def requests(fields):
    """name -> unit (None: as it is) from a name, a list of names or a dictionary."""
    if isinstance(fields, str):
        fields = [fields]
    return dict(fields) if isinstance(fields, dict) else dict.fromkeys(fields)


def values(table, name, unit=None):
    """(numbers, unit) of a field or expression, which may be a vector."""
    column = table[name] if name in table else table.eval(name)
    if not hasattr(column, "units"):
        return np.asarray(column), "dimensionless"
    if unit is not None:
        try:
            column = column.to(unyt.Unit(unit, registry=table.ds.units))
        except unyt.exceptions.UnitConversionError:
            raise ValueError(f"{name!r} is in {column.units}, which does not convert to {unit}") from None
    return np.asarray(column), str(column.units)


def shifts(table):
    """Boxes to add to each position so that a region across a periodic edge is in one piece."""
    meta = table.ds.meta
    x = np.stack([table._coordinate(a) for a in "xyz"[: meta.ndim]], axis=1).astype(float)
    if table.region is None or isinstance(table.region, Everything):
        return x, np.zeros_like(x, dtype=np.int64)
    n = np.rint((np.asarray(table.region.center) - x) / meta.width) * np.asarray(meta.periodic)
    return x, n.astype(np.int64)


def reversed_axes(x):
    """``x.T`` as a contiguous array, by tiles because a plain copy is slow for large grids."""
    if x.ndim < 3:
        return np.ascontiguousarray(x.T)
    out = np.empty(x.shape[::-1], x.dtype)
    step = 32

    def work(i):
        for k in range(0, x.shape[2], step):
            out[k : k + step, :, i : i + step] = x[i : i + step, :, k : k + step].T

    thread_map(work, range(0, len(x), step))
    return out
