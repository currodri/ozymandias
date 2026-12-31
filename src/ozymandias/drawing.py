"""How panels are drawn, in pictures and in movies: edge to edge, with everything written on the images."""

import re
from dataclasses import dataclass

import numpy as np

from .plots import brightness, fill_bar, font, ink_on, unit_text

_LENGTHS = {"AU": 1.495978707e13, "pc": 3.0856775814913673e18, "kpc": 3.0856775814913673e21}
_LENGTHS["Mpc"] = 1e3 * _LENGTHS["kpc"]
_BAR = (0.1, 0.8, 0.17)  # left edge and width in parts of the panel, height in inches


@dataclass(frozen=True)
class Panel:
    """What one panel shows.

    ``field`` is a map or expression; three of them make a red, green and blue composite. ``limits`` are
    two numbers (three pairs for a composite), ``"follow"`` to let them drift with the movie, or None to
    choose them once for all frames. ``blur`` spreads particles by a Gaussian, in pixels.
    ``streamlines`` are the two components of a vector along the image axes.
    """

    field: str | tuple
    label: str | None = None
    units: str | None = None
    colormap: str = "magma"
    scale: str = "log"
    limits: tuple | str | None = None
    blur: float = 0.0
    streamlines: tuple | None = None

    def __post_init__(self):
        fields = self.fields
        if len(fields) not in (1, 3):
            raise ValueError("a panel shows one field, or three as red, green and blue")
        if self.scale not in ("log", "linear"):
            raise ValueError(f"scale must be 'log' or 'linear', not {self.scale!r}")
        if self.streamlines is not None and len(self.streamlines) != 2:
            raise ValueError("streamlines need two components")
        if self.limits is None or self.limits == "follow":
            return
        limits = np.array(self.limits, float).reshape(-1, 2)
        if len(limits) != len(fields) or not np.all(limits[:, 0] < limits[:, 1]):
            raise ValueError(f"{self.name}: limits must be a lower and a higher number for each field")
        if self.scale == "log" and limits.min() <= 0:
            raise ValueError(f"{self.name}: limits of a logarithmic scale must be positive")

    @property
    def fields(self):
        return (self.field,) if isinstance(self.field, str) else tuple(self.field)

    @property
    def name(self):
        return self.label or ", ".join(self.fields)

    @classmethod
    def parse(cls, text):
        """``LABEL [UNIT]=FIELD:COLORMAP:log|lin:MIN:MAX``; all but FIELD can be left out."""
        label, eq, rest = text.partition("=")
        if not eq or eq and rest[:1] == "=" or label[-1:] in "<>!":
            label, rest = None, text
        field, *more = rest.split(":")
        more += [""] * (4 - len(more))
        if len(more) != 4:
            raise ValueError(f"panel {text!r} is not LABEL [UNIT]=FIELD:COLORMAP:log|lin:MIN:MAX")
        colormap, scale, low, high = (m.strip() for m in more)
        if bool(low) != bool(high):
            raise ValueError(f"panel {text!r}: give both limits or neither")
        units = re.search(r"\[([^\]]*)\]\s*$", label or "")
        return cls(
            field.strip(),
            label.strip() if label else None,
            units[1].strip() if units else None,
            colormap or "magma",
            {"": "log", "lin": "linear"}.get(scale, scale),
            (float(low), float(high)) if low else None,
        )


def images(frame, panel):
    """The values of a panel in its units, one image for each field."""
    out = []
    for field in panel.fields:
        values = np.array(frame.eval(field, panel.units).d if panel.units else frame[field].d, float)
        if panel.blur:
            from scipy.ndimage import gaussian_filter

            values = gaussian_filter(values, panel.blur, mode="constant")
        out.append(values)
    return out


def extremes(frame, panel, percentiles=(1.0, 99.8)):
    """Limits that suit one frame; NaN if it has nothing to show."""
    out = []
    for values in images(frame, panel):
        step = max(1, int(np.sqrt(values.size / 1e5)))  # 1e5 pixels are enough
        values = values[step // 2 :: step, step // 2 :: step]
        good = values[np.isfinite(values) & ((values > 0) | (panel.scale == "linear"))]
        out.append(np.percentile(good, percentiles) if good.size else (np.nan, np.nan))
    return np.array(out)


def round_length(width):
    """``(length in cm, text)`` of a scale bar for an image ``width`` cm wide: 1, 2 or 5 times 10**n."""
    unit = next((u for u in ("Mpc", "kpc", "pc") if 0.3 * width >= _LENGTHS[u]), None)
    if unit is None:
        unit = "pc" if width >= 0.05 * _LENGTHS["pc"] else "AU"
    most = 0.3 * width / _LENGTHS[unit]
    ten = 10.0 ** np.floor(np.log10(most))
    value = next(m * ten for m in (5, 2, 1) if m * ten <= most * (1 + 1e-9))
    return value * _LENGTHS[unit], f"{value:g} {unit}"


def _norm(panel, low, high):
    from matplotlib.colors import LogNorm, Normalize

    return LogNorm(low, high) if panel.scale == "log" else Normalize(low, high)


def _shown(values, panel, low):
    """On a logarithmic scale zero is less than everything, not missing."""
    return np.where(values <= 0, low, values) if panel.scale == "log" else values


class Inks:
    """White or dark text, whichever is easier to read. A movie fixes the choices, so that none flickers."""

    def __init__(self, seen=()):
        self.fixed = {}
        for key in {k for s in seen for k in s.found}:
            self.fixed[key] = float(np.mean([s.found[key] for s in seen if key in s.found]))
        self.found = {}

    def __call__(self, key, ax, left, right, low, high):
        """For a part of the image, given in fractions of the panel."""
        if key not in self.fixed:
            image = ax.images[0]
            values = image.get_array()
            ny, nx = values.shape[:2]
            rows = slice(max(int(low * ny), 0), max(int(np.ceil(high * ny)), 1))
            columns = slice(max(int(left * nx), 0), max(int(np.ceil(right * nx)), 1))
            part = values[rows, columns]
            self.found[key] = brightness(part if values.ndim == 3 else image.cmap(image.norm(part)))
        return ink_on(self.fixed.get(key, self.found.get(key)), bright=0.68)


def columns_for(count, columns, rows):
    """Panels side by side. Several rows are a comparison, with all panels in each."""
    if rows > 1:
        return count
    return min(columns or (count if count <= 4 else int(np.ceil(np.sqrt(count * 1.5)))), count)


def size_of(count, columns, size, aspects):
    """Width of the figure and heights of its rows in inches."""
    lines = len(aspects) if len(aspects) > 1 else -(-count // columns)
    return columns * size, [size * a for a in (aspects if len(aspects) > 1 else aspects * lines)]


def compose(fig, grid, panels, limits, words, notes, labels, size, tall, columns, inks=None, extra=None):
    """Fill a figure. ``grid`` has for each row the frame of every panel, or None if there is none.

    ``words`` are the texts of the colour bars. ``notes`` holds for each row the text at the top left and
    the scale bar as (length, text), or None. ``extra(ax, frame)`` draws more on every panel.
    """
    inks = inks or Inks()
    single = len(grid) == 1
    lines = [range(i, min(i + columns, len(panels))) for i in range(0, len(panels), columns)]
    lines = [(0, line) for line in lines] if single else [(r, range(len(panels))) for r in range(len(grid))]
    width, height = columns * size, sum(tall)
    top = height
    for n, ((r, line), high) in enumerate(zip(lines, tall, strict=True)):
        top -= high
        axes = []
        for i, p in enumerate(line):
            ax = fig.add_axes((i * size / width, top / height, size / width, high / height))
            axes.append(ax)
            frame = grid[r][p]
            if frame is None:
                ax.text(0.5, 0.5, "no frame at this time", ha="center", fontsize=10, transform=ax.transAxes,
                        **font(color="0.6"))  # fmt: skip
            else:
                shown = _image(ax, frame, panels[p], limits[p], clear=_written(high, i == 0))
                if extra:
                    extra(ax, frame)
                if shown is None:
                    _channels(ax, panels[p], (n, i), inks)
                elif single or n == 0:
                    _bar(ax, panels[p], limits[p][0], words[p], size, high, (n, i), inks)
            ax.set(xticks=[], yticks=[], facecolor="black")
            ax.spines[:].set_visible(False)
        if single and n > 0:
            continue
        text, scale = notes[r]
        there = grid[r][line[0]] is not None
        if text and there:
            _write(axes[0], 0.05, 1 - 0.16 / high, text, (n, "note"), inks, size=12, va="top")
        if scale and there:
            _scale_bar(axes[0], grid[r][line[0]].image.extent, scale, high, (n, "scale"), inks)
        if labels:
            down = 0.58 if len(axes) == 1 and scale and there else 0.16
            more = dict(size=11.5, va="top", ha="right") | ({} if there else {"color": "white"})
            _write(axes[-1], 0.95, 1 - down / high, labels[r], (n, "label"), inks, **more)


def _image(ax, frame, panel, limits, clear=()):
    """Draw a panel; the coloured image, or None for a composite."""
    import matplotlib

    extent = frame.image.extent
    values = images(frame, panel)
    colour = None
    if len(values) == 1:
        low, high = limits[0]
        colormap = matplotlib.colormaps[panel.colormap].with_extremes(bad="black")
        colour = ax.imshow(
            _shown(values[0], panel, low), origin="lower", extent=extent, cmap=colormap,
            norm=_norm(panel, low, high), aspect="auto",
        )  # fmt: skip
    else:
        layers = []
        for v, (low, high) in zip(values, limits, strict=True):
            level = np.ma.filled(_norm(panel, low, high)(_shown(v, panel, low)), 0.0)
            layers.append(np.clip(np.nan_to_num(level), 0, 1))
        ax.imshow(np.stack(layers, -1), origin="lower", extent=extent, aspect="auto")
    if panel.streamlines:
        u, v = (np.nan_to_num(np.asarray(frame[c], float)) for c in panel.streamlines)
        ny, nx = u.shape
        x = extent[0] + (np.arange(nx) + 0.5) * (extent[1] - extent[0]) / nx
        y = extent[2] + (np.arange(ny) + 0.5) * (extent[3] - extent[2]) / ny
        hidden = np.zeros(u.shape, bool)
        for left, right, low, high in clear:
            across, up = (np.arange(nx) + 0.5) / nx, (np.arange(ny) + 0.5) / ny
            hidden |= ((across > left) & (across < right)) & ((up > low) & (up < high))[:, None]
        if np.any(u) or np.any(v):
            u, v = (np.ma.array(c, mask=hidden) for c in (u, v)) if clear else (u, v)
            lines = dict(density=0.8, color="white", linewidth=0.6, arrowsize=0.6)
            ax.streamplot(x, y, u, v, **lines)
    ax.set(xlim=extent[:2], ylim=extent[2:])
    return colour


def _written(high, first):
    """Where text goes, as (left, right, bottom, top) in parts of the panel: no streamlines there."""
    places = [(0.07, 0.93, 0.0, 0.62 / high)]
    return places + ([(0.0, 0.32, 1 - 0.42 / high, 1), (0.62, 1, 1 - 0.55 / high, 1)] if first else [])


def _write(ax, x, y, words, key, inks, size=10, **more):
    more = {"va": "bottom", "ha": "left", "zorder": 6} | more
    if "color" not in more:
        box = ax.get_position()
        wide, high = np.array([box.width, box.height]) * ax.figure.get_size_inches()
        rows = words.split("\n")
        w = 0.0075 * size * max(len(re.sub(r"[\\${}^_]", "", row)) for row in rows) / wide
        h = 0.018 * size * len(rows) / high
        left = x - {"left": 0, "center": 0.5, "right": 1}[more["ha"]] * w
        low = y - (h if more["va"] == "top" else 0)
        more["color"] = inks(key, ax, left, left + w, low, low + h)
    return ax.text(x, y, words, fontsize=size, transform=ax.transAxes, **font() | more)


def _scale_bar(ax, extent, scale, high, key, inks):
    length, words = scale
    share = length / (extent[1] - extent[0])
    y = 1 - 0.2 / high
    ink = inks(key, ax, 0.95 - share, 0.95, y - 0.25 / high, y + 0.05 / high)
    line = dict(color=ink, lw=1.8, solid_capstyle="butt", zorder=6)
    ax.plot([0.95 - share, 0.95], [y, y], transform=ax.transAxes, **line)
    _write(ax, 0.95 - share / 2, y - 0.06 / high, words, key, inks, ha="center", va="top", color=ink)


def _channels(ax, panel, key, inks):
    names = panel.label.split(",") if panel.label else panel.fields
    if len(names) != 3:
        return _write(ax, 0.05, 0.05, panel.label, key, inks, size=11.5)
    for i, (name, colour) in enumerate(zip(names, ("#ff7a6b", "#74d680", "#7fb2ff"), strict=True)):
        _write(ax, 0.05, 0.17 - 0.06 * i, name.strip(), key, inks, size=11.5, color=colour)


def bar_text(panel, unit=None):
    """The name of a panel with its unit in brackets."""
    label = panel.label or ", ".join(panel.fields)
    head, bracket, rest = label.partition("[")
    if bracket:
        return label if "$" in rest else f"{head}[{unit_text(rest.rstrip('] '))}]"
    unit = panel.units or unit
    return label if unit in (None, "", "1", "dimensionless") else f"{label} [{unit_text(unit)}]"


def _bar(ax, panel, limits, words, size, high, key, inks):
    import matplotlib

    left, width, inches = _BAR
    place = left + width / 2, (0.13 + inches + 0.05) / high
    words = _write(ax, *place, words, key, inks, size=10.5, ha="center")
    bar = ax.inset_axes((left, 0.13 / high, width, inches / high), zorder=6)
    colormap, norm = matplotlib.colormaps[panel.colormap], _norm(panel, *limits)
    fill_bar(bar, colormap, norm, panel.scale, size * width, edge=words.get_color())
