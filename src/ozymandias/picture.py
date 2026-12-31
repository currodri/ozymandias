"""Maps side by side, without axes: colour bars, scale and time are written on the images."""

import re
from dataclasses import replace
from types import SimpleNamespace

import numpy as np
import unyt

from .movies.figure import _TIMES, Panel, _image, _norm, extremes, round_length, time_unit
from .movies.frames import Frame
from .plots import fill_bar, font, ink_on, unit_text

_BAR = (0.1, 0.8, 0.17)  # left edge and width in parts of the panel, height in inches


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
    Matplotlib ``Circle``. ``size`` is the width of a panel in inches.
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

    single = len(rows) == 1
    columns = min(columns or _columns(len(panels)), len(panels)) if single else len(panels)
    lines = [range(i, min(i + columns, len(panels))) for i in range(0, len(panels), columns)]
    lines = [(grid[0], line) for line in lines] if single else [(row, range(len(panels))) for row in grid]
    tall = [size * max(_aspect(row[p]) for p in line) for row, line in lines]
    width, height = columns * size, sum(tall)
    fig = plt.figure(figsize=(width, height), dpi=dpi, facecolor="black", layout="none")

    before = None
    top = height
    for n, ((row, line), high) in enumerate(zip(lines, tall, strict=True)):
        top -= high
        axes = []
        for i, p in enumerate(line):
            ax = fig.add_axes((i * size / width, top / height, size / width, high / height))
            shown = _image(ax, row[p], panels[p], limits[p], empty="black", clear=_written(high, i == 0))
            ax.set(xticks=[], yticks=[], facecolor="black", aspect="equal")
            ax.spines[:].set_visible(False)
            for circle in _listed(circles):
                _circle(ax, row[p].image, circle)
            if shown is None:
                _channels(ax, panels[p])
            elif single or n == 0:
                _bar(ax, panels[p], limits[p][0], size, high)
            axes.append(ax)
        first = row[line[0]].image
        notes = _clock(first, clock), _scale(first, scale_bar)
        if notes[0] and (before is None or notes[0] != before[0]):
            _write(axes[0], 0.05, 1 - 0.16 / high, notes[0], size=12, va="top")
        down = 0.16
        if notes[1] and (before is None or notes[1] != before[1]):
            _scale_bar(axes[0], first, notes[1], high)
            down += 0.42 if len(axes) == 1 else 0
        if labels and (not single or n == 0):
            _write(axes[-1], 0.95, 1 - down / high, labels[n], size=11.5, va="top", ha="right")
        before = notes
    return fig


def _listed(value):
    if isinstance(value, list):
        return value
    return list(value) if isinstance(value, tuple) and not _is_length(value) else [value]


def _is_length(value):
    return isinstance(value, tuple) and len(value) == 2 and isinstance(value[1], str)


def _columns(n):
    return n if n <= 4 else int(np.ceil(np.sqrt(n * 1.5)))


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


def _words(panel):
    label = panel.label or ", ".join(panel.fields)
    head, bracket, rest = label.partition("[")
    if bracket:
        return label if "$" in rest else f"{head}[{unit_text(rest.rstrip('] '))}]"
    return f"{label} [{unit_text(panel.units)}]" if panel.units else label


def _write(ax, x, y, words, size=10, **more):
    """Text in white, or dark where the image is bright."""
    more = {"va": "bottom", "ha": "left", "zorder": 6} | more
    if "color" not in more:
        high = ax.figure.get_figheight() * ax.get_position().height
        wide = ax.figure.get_figwidth() * ax.get_position().width
        w, h = 0.0075 * size * len(re.sub(r"[\\${}^_]", "", words)) / wide, 0.018 * size / high
        left = x - {"left": 0, "center": 0.5, "right": 1}[more["ha"]] * w
        low = y - (h if more["va"] == "top" else 0)
        more["color"] = _ink(ax, left, left + w, low, low + h)
    return ax.text(x, y, words, fontsize=size, transform=ax.transAxes, **font() | more)


def _written(high, first):
    """Where text goes, as (left, right, bottom, top) in parts of the panel: no streamlines there."""
    places = [(0.07, 0.93, 0.0, 0.62 / high)]
    return places + ([(0.0, 0.32, 1 - 0.42 / high, 1), (0.62, 1, 1 - 0.55 / high, 1)] if first else [])


def _ink(ax, left, right, low, high):
    """The colour that is easier to read on a part of the image, given in fractions of the panel."""
    image = ax.images[0]
    values = image.get_array()
    ny, nx = values.shape[:2]
    rows = slice(max(int(low * ny), 0), max(int(np.ceil(high * ny)), 1))
    columns = slice(max(int(left * nx), 0), max(int(np.ceil(right * nx)), 1))
    part = values[rows, columns]
    return ink_on(part if values.ndim == 3 else image.cmap(image.norm(part)), bright=0.68)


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


def _scale_bar(ax, m, scale, high):
    length, words = scale
    share = length / (m.extent[1] - m.extent[0])
    y = 1 - 0.2 / high
    ink = _ink(ax, 0.95 - share, 0.95, y - 0.25 / high, y + 0.05 / high)
    ax.plot(
        [0.95 - share, 0.95],
        [y, y],
        transform=ax.transAxes,
        color=ink,
        lw=1.8,
        solid_capstyle="butt",
        zorder=6,
    )
    _write(ax, 0.95 - share / 2, y - 0.06 / high, words, size=10, ha="center", va="top", color=ink)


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


def _channels(ax, panel):
    names = panel.label.split(",") if panel.label else panel.fields
    if len(names) != 3:
        return _write(ax, 0.05, 0.05, panel.label, size=12)
    for i, (name, colour) in enumerate(zip(names, ("#ff7a6b", "#74d680", "#7fb2ff"), strict=True)):
        _write(ax, 0.05, 0.17 - 0.06 * i, name.strip(), size=11.5, color=colour)


def _bar(ax, panel, limits, size, high):
    import matplotlib

    left, width, inches = _BAR
    words = _write(ax, left + width / 2, (0.13 + inches + 0.05) / high, _words(panel), size=10.5, ha="center")
    bar = ax.inset_axes((left, 0.13 / high, width, inches / high), zorder=6)
    colormap, norm = matplotlib.colormaps[panel.colormap], _norm(panel, *limits)
    fill_bar(bar, colormap, norm, panel.scale, size * width, edge=words.get_color())
