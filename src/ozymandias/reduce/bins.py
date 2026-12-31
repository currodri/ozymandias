"""Histograms, profiles, totals and fluxes."""

from dataclasses import dataclass, field

import numpy as np
import unyt

from . import kernels
from .maps import _in_threads, _names, _threads


@dataclass
class Histogram:
    """``values`` has one axis per binned quantity."""

    names: tuple
    edges: list  # unyt arrays
    values: object  # unyt array
    weight: str | None

    @property
    def centers(self):
        return [_centers(e, log) for e, log in zip(self.edges, self.log, strict=True)]

    log: tuple = ()

    def density(self):
        """Values divided by the bin widths (in dex for logarithmic bins)."""
        out = self.values
        for axis, (e, log) in enumerate(zip(self.edges, self.log, strict=True)):
            width = np.diff(np.log10(e.v)) if log else np.diff(e)
            shape = [-1 if i == axis else 1 for i in range(len(self.edges))]
            out = out / width.reshape(shape)
        return out


@dataclass
class Profile:
    """Statistics of several fields in bins of one quantity; empty bins are NaN."""

    name: str
    edges: object
    log: bool
    weight: str | None
    count: np.ndarray
    weights: object  # sum of weights per bin
    mean: dict = field(default_factory=dict)
    std: dict = field(default_factory=dict)
    min: dict = field(default_factory=dict)
    max: dict = field(default_factory=dict)
    quantiles: dict = field(default_factory=dict)  # name -> array (bin, quantile)

    @property
    def centers(self):
        return _centers(self.edges, self.log)

    def __getitem__(self, name):
        return self.mean[name]


def _centers(edges, log):
    if log:
        return np.sqrt(edges[1:] * edges[:-1])
    return 0.5 * (edges[1:] + edges[:-1])


def _edges(table, name, values, unit, bins, limits, log):
    """Bin edges in the unit of the column, and whether spacing is even."""
    system = table.ds.quantity
    if np.ndim(bins) == 1:
        if hasattr(bins, "units"):
            edges = system(bins.to_value(unit), unit).v
        else:
            edges = np.asarray(bins, float)
        if len(edges) < 2 or np.any(np.diff(edges) <= 0):
            raise ValueError("bin edges must increase")
        return edges, False
    if int(bins) < 1:
        raise ValueError("at least one bin is needed")
    if limits is None:
        good = values[np.isfinite(values) & (values > 0 if log else True)]
        if len(good) == 0:
            raise ValueError(f"{name!r} has no {'positive ' if log else ''}values to bin")
        low, high = float(good.min()), float(good.max())
        if np.any(np.diff(_spaced(low, high, int(bins), log)) <= 0):  # equal but for rounding
            pad = 0.5 if abs(low) < 1e9 else 0.5 * abs(low)  # beyond that, 0.5 is lost in rounding
            low, high = (low / 2, high * 2) if log else (low - pad, high + pad)
    else:
        if len(limits) == 3 or (len(limits) == 2 and isinstance(limits[1], str)):
            limits, text = (limits[:2], limits[2]) if len(limits) == 3 else limits
            limits = system(np.asarray(limits, float), text).to_value(unit)
        low, high = (float(v) for v in limits)
    if not low < high or (log and low <= 0):
        raise ValueError(f"invalid limits {low}, {high} for {name!r}")
    edges = _spaced(low, high, int(bins), log)
    if np.any(np.diff(edges) <= 0):
        raise ValueError(f"{low} and {high} are too close for {bins} bins in {name!r}")
    # The direct formula for the bin number needs bins much wider than rounding errors.
    a, b = (np.log10(low), np.log10(high)) if log else (low, high)
    return edges, bool((b - a) / int(bins) > 1e-12 * max(abs(a), abs(b), 1.0 if log else 0.0))


def _spaced(low, high, bins, log):
    if log:
        edges = np.logspace(np.log10(low), np.log10(high), bins + 1)
        edges[0], edges[-1] = low, high
        return edges
    return np.linspace(low, high, bins + 1)


def _index(table, name, bins, limits, log):
    values, unit = table.column(name)
    values = np.ascontiguousarray(values, dtype=float)
    edges, even = _edges(table, name, values, unit, bins, limits, log)
    out = np.empty(len(values), np.int64)
    kernels.find_bins(values, edges, even, bool(log) and even, out)
    return out, table.ds.quantity(edges, unit), len(edges) - 1


def _each(value, count, single):
    """One setting per axis; ``single`` tells whether a value stands for all axes."""
    if single(value):
        return [value] * count
    if len(value) != count:
        raise ValueError(f"expected {count} settings, one per axis")
    return list(value)


def histogram(table, names, bins=100, weight=None, limits=None, log=False, threads=None):
    names = _names(names)
    n = len(names)
    if n == 1:
        bins, limits, log = [bins], [limits], [log] if isinstance(log, bool) else log
    else:
        bins = _each(bins, n, lambda b: not isinstance(b, list | tuple) and np.ndim(b) == 0)
        limits = _each(limits, n, lambda b: b is None)
        log = _each(log, n, lambda b: isinstance(b, bool))
    parts = [_index(table, *a) for a in zip(names, bins, limits, log, strict=True)]
    shape = tuple(p[2] for p in parts)
    flat = np.zeros(len(table), np.int64)
    bad = np.zeros(len(table), bool)
    for index, _, size in parts:
        flat = flat * size + index
        bad |= index < 0
    flat[bad] = -1
    w, unit = (np.ones(len(table)), "dimensionless") if weight is None else table.column(weight)
    w = np.ascontiguousarray(w, dtype=float)[:, None]
    total = int(np.prod(shape))
    count = _threads(table, threads, 8 * total, len(table))
    run = lambda a, b, out: kernels.accumulate(a, b, flat, w, out)  # noqa: E731
    values = _in_threads(run, len(table), lambda: np.zeros((total, 1)), count)
    values = table.ds.quantity(values[:, 0].reshape(shape), unit)
    return Histogram(tuple(names), [p[1] for p in parts], values, weight, tuple(bool(v) for v in log))


def _default_weight(table, weight):
    if weight is not None:
        values, unit = table.column(weight)
        values = np.ascontiguousarray(values, dtype=float)
        if np.any(values < 0):
            raise ValueError(f"the weight {weight!r} has negative values")
        return values, unit
    if hasattr(table, "is_mesh"):
        return np.ascontiguousarray(table.raw("volume")), table.unit("volume")
    return np.ones(len(table)), "dimensionless"


def profile(table, name, fields, bins=50, weight=None, limits=None, log=False, quantiles=()):
    fields = _names(fields)
    index, edges, n = _index(table, name, bins, limits, log)
    w, unit = _default_weight(table, weight)
    columns, units = zip(*[table.column(f) for f in fields], strict=True)
    values = np.stack([np.asarray(c, float) for c in columns], axis=1)
    shape = (n, len(fields))
    sums, mean, m2 = np.zeros(shape), np.zeros(shape), np.zeros(shape)
    low, high = np.full(shape, np.inf), np.full(shape, -np.inf)
    kernels.accumulate_moments(0, len(w), index, w, values, sums, mean, m2, low, high)
    count = np.bincount(index[index >= 0], minlength=n)
    empty = sums == 0
    with np.errstate(invalid="ignore", divide="ignore"):
        std = np.sqrt(m2 / sums)
    mean[empty] = std[empty] = np.nan
    low[count == 0] = high[count == 0] = np.nan
    q = table.ds.quantity
    out = Profile(name, edges, bool(log), weight, count, q(sums[:, 0], unit))
    for k, (f, u) in enumerate(zip(fields, units, strict=True)):
        out.mean[f], out.std[f] = q(mean[:, k], u), q(std[:, k], u)
        out.min[f], out.max[f] = q(low[:, k], u), q(high[:, k], u)
        if len(quantiles):
            out.quantiles[f] = q(_quantiles(index, values[:, k], w, n, quantiles), u)
    return out


def _quantiles(index, values, w, n, fractions):
    """Weighted quantiles per bin: smallest value whose cumulated weight reaches q."""
    fractions = np.asarray(fractions, float)
    if np.any((fractions < 0) | (fractions > 1)):
        raise ValueError("quantiles lie between 0 and 1")
    out = np.full((n, len(fractions)), np.nan)
    keep = np.flatnonzero((index >= 0) & (w > 0))
    order = keep[np.lexsort((values[keep], index[keep]))]
    first = np.searchsorted(index[order], np.arange(n + 1))
    for k in range(n):
        rows = order[first[k] : first[k + 1]]
        if len(rows):
            total = np.cumsum(w[rows])
            at = np.searchsorted(total, fractions * total[-1] * (1 - 1e-14))
            out[k] = values[rows[np.minimum(at, len(rows) - 1)]]
    return out


def total(table, name):
    """Plain sum of a field."""
    values, unit = table.column(name)
    return unyt.unyt_quantity(np.sum(values, dtype=float), unit, registry=table.ds.units)


def average(table, name, weight=None):
    values, unit = table.column(name)
    w, _ = _default_weight(table, weight)
    if not np.sum(w) > 0:
        raise ValueError("the weights add up to zero")
    return unyt.unyt_quantity(np.sum(values * w) / np.sum(w), unit, registry=table.ds.units)


def flux(table, density, radius=None, height=None, thickness=None, velocity="velocity", direction=None,
         samples=4):  # fmt: skip
    ds = table.ds
    if ds.meta.ndim != 3 or not hasattr(table, "is_mesh"):
        raise ValueError("fluxes need cells of a 3D output")
    if (radius is None) == (height is None):
        raise ValueError("give either radius (a sphere) or height (a plane across the axis)")
    if direction not in (None, "out", "in"):
        raise ValueError("direction is 'out', 'in' or None for the net flux")
    if thickness is None:
        raise ValueError("give the thickness of the layer to average over")
    kind = 0 if height is None else 1
    middle = float(ds.length(radius if kind == 0 else height))
    d = float(ds.length(thickness))
    low, high = middle - 0.5 * d, middle + 0.5 * d
    if d <= 0 or (kind == 0 and low < 0):
        raise ValueError("the layer needs a positive thickness that fits inside the radius")
    q, unit = table.column(density)
    v = table.eval(velocity)
    if v.ndim != 2 or v.shape[1] != 3:
        raise ValueError(f"{velocity!r} is not a vector with 3 components")
    speed = str(v.units)
    offset = np.asarray(table.eval("offset"))
    sign = {None: 0, "out": 1, "in": -1}[direction]
    args = (offset, 0.5 * table.raw("dx"), np.ascontiguousarray(q, dtype=float), np.asarray(v))
    axis = np.asarray(table.frame.axis)
    count = _threads(table, None, 8, len(table))
    result = _in_threads(
        lambda a, b, out: out.__iadd__(
            kernels.surface_flux(a, b, *args, axis, kind, low, high, sign, int(samples))
        ),
        len(table), lambda: np.zeros(1), count,
    )  # fmt: skip
    return unyt.unyt_quantity(result[0] / d, f"({unit})*({speed})*code_length**2", registry=ds.units)
