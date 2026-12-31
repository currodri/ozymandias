"""Maps side by side, without axes: colour bars, scale and time are written on the images."""

import re
from dataclasses import replace
from types import SimpleNamespace

import numpy as np
import unyt

from .drawing import Panel, bar_text, columns_for, compose, extremes, round_length, size_of
from .movies.figure import _TIMES, time_unit
from .movies.frames import Frame


def picture(maps, panels=None, *, clock="auto", scale_bar=True, labels=(), circles=(), columns=None, size=3.3,
            dpi=150):  # fmt: skip
    """Draw maps edge to edge; returns a Matplotlib figure.

    ``maps`` is a map, or a list with one item for each row: a map, or a list of maps that share the row.
    ``panels`` says what to show, from left to right: ``Panel`` objects, or texts such as
    ``"hydrogen [cm**-2]=n_H:magma:log:1e19:1e23"``. By default every field is shown. If two maps of a
    row have the same field, the second panel of that field takes the second map.

    Rows share the colours of each column, so the bars are drawn once. A single row breaks after
    ``columns`` panels. ``clock`` is "auto" (redshift, or time without expansion), "time" or "none", and
    ``scale_bar`` a length such as ``(5, "kpc")``, or False. ``labels`` names the rows. ``circles`` are
    lengths around the centre, or dictionaries with a ``radius``, a ``center`` and options of a
    Matplotlib ``Circle``. ``size`` is the width of a panel in inches. Panels without a unit are in cgs.
    """
    import matplotlib.pyplot as plt

    rows = [list(r) if isinstance(r, list | tuple) else [r] for r in _listed(maps)]
    if not rows or not all(rows):
        raise ValueError("give at least one map in each row")
    if clock not in ("auto", "time", "none"):
        raise ValueError(f"clock must be 'auto', 'time' or 'none', not {clock!r}")
    labels = _listed(labels)
    if labels and len(labels) != len(rows):
        raise ValueError(f"{len(labels)} labels for {len(rows)} rows")
    panels = _panels(panels, rows)
    grid = [_frames(row, panels) for row in rows]
    panels = [_with_units(p, column[0]) for p, column in zip(panels, zip(*grid, strict=True), strict=True)]
    limits = [_limits(p, column) for p, column in zip(panels, zip(*grid, strict=True), strict=True)]

    columns = columns_for(len(panels), columns, len(rows))
    aspects = [max(_aspect(f) for f in row) for row in grid]
    width, tall = size_of(len(panels), columns, size, aspects)
    fig = plt.figure(figsize=(width, sum(tall)), dpi=dpi, facecolor="black", layout="none")
    notes = [(_clock(row[0].image, clock), _scale(row[0].image, scale_bar)) for row in grid]
    for n in range(len(notes) - 1, 0, -1):  # once is enough for rows that agree
        notes[n] = tuple(None if a == b else a for a, b in zip(notes[n], notes[n - 1], strict=True))

    def extra(ax, frame):
        ax.set_aspect("equal")
        for circle in _listed(circles):
            _circle(ax, frame.image, circle)

    words = [bar_text(panel) for panel in panels]
    compose(fig, grid, panels, limits, words, notes, labels, size, tall, columns, extra=extra)
    return fig


def _listed(value):
    if isinstance(value, list):
        return value
    return list(value) if isinstance(value, tuple) and not _is_length(value) else [value]


def _is_length(value):
    return isinstance(value, tuple) and len(value) == 2 and isinstance(value[1], str)


# -- what to show ------------------------------------------------------------------------


def _panels(panels, rows):
    if panels is None:
        return [_guess(name, [r[k] for r in rows if len(r) > k and name in r[k].data])
                for k, m in enumerate(rows[0]) for name in m.data]  # fmt: skip
    panels = [panels] if isinstance(panels, str | Panel) else list(panels)
    if not panels:
        raise ValueError("give at least one panel")
    return [Panel.parse(p) if isinstance(p, str) else p for p in panels]


def _guess(name, maps):
    """Logarithmic for a positive field; around zero for one of both signs."""
    values = np.concatenate([np.asarray(m.data[name], float).ravel() for m in maps])
    values = values[np.isfinite(values)]
    if values.size == 0 or values.min() >= 0:
        return Panel(name)
    return Panel(name, scale="linear", colormap="RdBu_r")


def _frames(row, panels):
    """The map of a row that each panel draws."""
    for m in row:
        if any(np.ndim(v) != 2 for v in m.data.values()):
            raise ValueError("a picture needs images; a view of the whole sky or of single lines is not one")
    frames = [Frame(0, _flat(m), SimpleNamespace(ndim=2, params={})) for m in row]
    used, out = {}, []
    for panel in panels:
        have = [f for f in frames if all(name in f.image.units for name in panel.fields)]
        if have:
            k = used.get(panel.fields, 0)
            used[panel.fields] = k + 1
            out.append(have[min(k, len(have) - 1)])
            continue
        for k, frame in enumerate(frames):
            try:
                for name in panel.fields:
                    frame[name]
            except Exception:
                if k == len(frames) - 1:
                    raise
            else:
                out.append(frame)
                break
    return out


def _flat(m):
    """Views in perspective have no size in length: count in pixels."""
    if m.extent is not None:
        return m
    ny, nx = next(iter(m.data.values())).shape
    more = dict(data=m.data, units=m.units, registry=m.registry, when=m.when, basis=m.basis)
    return _Pixels(**more, extent=(-nx / 2, nx / 2, -ny / 2, ny / 2))


class _Pixels(SimpleNamespace):
    def __getitem__(self, name):
        return unyt.unyt_array(self.data[name], self.units[name], registry=self.registry)


def _aspect(frame):
    left, right, bottom, top = frame.image.extent
    return (top - bottom) / (right - left)


def _with_units(panel, frame):
    """Without a unit of its own, a panel is in cgs unless the map has a plain one."""
    if panel.units or len(panel.fields) > 1:
        return panel
    unit = frame.unit(panel.field)
    if unit in (None, "dimensionless", "1"):
        return panel
    if "code_" in unit or "(" in re.sub(r"\*\*\([^)]*\)", "", unit):
        unit = str(frame[panel.field].units.get_cgs_equivalent())
        if unit == "dimensionless":
            return panel
    return replace(panel, units=unit)


def _limits(panel, frames):
    if panel.limits is not None and panel.limits != "follow":
        return np.array(panel.limits, float).reshape(-1, 2)
    found = np.array([extremes(f, panel) for f in frames])
    out = []
    for low, high in zip(found[..., 0].T, found[..., 1].T, strict=True):
        if np.all(np.isnan(low)):
            low, high = 1.0, 10.0  # nothing to show
        else:
            low, high = np.nanmin(low), np.nanmax(high)
        if panel.scale == "linear" and low < 0 < high:
            high = max(-low, high)
            low = -high
        if not low < high:
            low, high = (low / 2, low * 2) if panel.scale == "log" else (low - 0.5, low + 0.5)
        out.append((low, high))
    return np.array(out)


# -- what is written on it ---------------------------------------------------------------


def _clock(m, clock):
    when = getattr(m, "when", None)
    if not when or clock == "none":
        return None
    if when["redshift"] is not None and clock == "auto":
        return f"z = {abs(when['redshift']):.2f}"
    unit = time_unit(when["time"])
    return f"t = {when['time'] / _TIMES[unit]:.3g} {unit}"


def _length(m, value):
    """In code lengths."""
    if isinstance(value, tuple):
        value = unyt.unyt_array(np.asarray(value[0], float), value[1], registry=m.registry)
    return value.to_value("code_length") if isinstance(value, unyt.unyt_array) else np.asarray(value, float)


def _scale(m, wanted):
    if wanted is False or isinstance(m, _Pixels):
        return None
    if wanted is not True:
        return float(_length(m, wanted)), f"{wanted[0]:g} {wanted[1]}"
    code = unyt.unyt_quantity(1.0, "code_length", registry=m.registry).to_value("cm")
    width = m.extent[1] - m.extent[0]
    if width * code < 1e9:  # smaller than any object: a test in code units
        ten = 10.0 ** np.floor(np.log10(0.3 * width))
        length = next(k * ten for k in (5, 2, 1) if k * ten <= 0.3 * width * (1 + 1e-9))
        return length, f"{length:g}"
    length, words = round_length(width * code)
    return length / code, words


def _circle(ax, m, circle):
    from matplotlib.patches import Circle

    circle = dict(circle) if isinstance(circle, dict) else {"radius": circle}
    if isinstance(m, _Pixels):
        raise ValueError("circles need a view without perspective")
    place = np.zeros(2)
    if "center" in circle:
        away = _length(m, circle.pop("center")) - np.asarray(m.center, float)
        place = np.asarray(m.basis)[:2, : len(away)] @ away
    radius = float(_length(m, circle.pop("radius")))
    look = dict(fill=False, edgecolor="white", linestyle="--", linewidth=1.2, zorder=5)
    ax.add_patch(Circle(place, radius, **look | circle))
