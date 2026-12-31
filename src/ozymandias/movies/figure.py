"""How a frame is drawn. Everything has a fixed place, so that nothing moves between frames."""

import re
from dataclasses import dataclass, replace

import numpy as np

_LENGTHS = {"AU": 1.495978707e13, "pc": 3.0856775814913673e18, "kpc": 3.0856775814913673e21}
_LENGTHS["Mpc"] = 1e3 * _LENGTHS["kpc"]
_TIMES = {"s": 1.0, "yr": 3.15576e7, "kyr": 3.15576e10, "Myr": 3.15576e13, "Gyr": 3.15576e16}
_BAR, _GAP, _TEXT = 0.09, 0.08, 0.42  # inches: colour bar, space between panels, ticks and label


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


@dataclass(frozen=True)
class Style:
    layout: str = "bars"  # colour bars below the panels, or "full": inside, with panels side by side
    background: str = "white"
    size: float = 3.3  # width of a panel, inches
    dpi: int = 150
    title: str = ""
    clock: str = "auto"  # redshift, time or none
    start: float = 0.0  # seconds, subtracted from the time
    time_unit: str = "Myr"
    scale_bar: bool = True
    sinks: bool = False

    @property
    def ink(self):
        return "black" if self.background == "white" else "white"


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


def clock_text(frame, style):
    if style.clock == "none":
        return ""
    if frame.redshift is not None and style.clock != "time":
        return f"z = {abs(frame.redshift):.2f}"
    return f"t = {(frame.age - style.start) / _TIMES[style.time_unit]:.2f} {style.time_unit}"


def time_unit(seconds):
    """The unit that suits the longest time of a movie."""
    return next((u for u in ("Gyr", "Myr", "kyr", "yr") if abs(seconds) >= _TIMES[u]), "s")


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


def _raised(text):
    """``cm**-3`` as it is written on paper."""
    text = re.sub(r"\*\*\(?(-?[\d./]+)\)?", r"$^{\1}$", text)
    return text.replace("*", " ")


def _pretty(panel, unit):
    unit = panel.units or ("" if unit in (None, "dimensionless") else unit)
    if panel.label:
        head, bracket, inside = panel.label.partition("[")
        return head + bracket + _raised(inside) if "$" not in panel.label else panel.label
    return ", ".join(panel.fields) + (f" [{_raised(unit)}]" if unit else "")


def draw(rows, panels, limits, style, columns, aspect):
    """Figure of one moment. ``rows`` holds ``(name, frame or None)``; with several, each is a row."""
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure

    compare = len(rows) > 1
    columns = len(panels) if compare else min(columns or _columns(len(panels)), len(panels))
    count = len(rows) if compare else -(-len(panels) // columns)
    bars = style.layout == "bars"
    wide, tall = style.size, style.size * aspect
    gap = _GAP if bars else 0.0
    below = _BAR + _TEXT if bars else 0.0
    top = 0.32 if bars and (style.title or (style.clock != "none" and not compare)) else 0.0
    # In a comparison the colours are the same in each column, so one bar at the bottom is enough
    step = tall + (gap if compare else below + gap)
    width = columns * wide + (columns + 1) * gap
    height = top + count * step + gap + (below if compare else 0.0)
    fig = Figure(figsize=(width, height), dpi=style.dpi, facecolor=style.background)
    FigureCanvasAgg(fig)

    def place(x, y, w, h, **more):
        return fig.add_axes((x / width, y / height, w / width, h / height), **more)

    clocks = [clock_text(f, style) if f else "" for _, f in rows]
    for r, (name, frame) in enumerate(rows):
        for p, panel in enumerate(panels):
            row, col = (r, p) if compare else divmod(p, columns)
            x = gap + col * (wide + gap)
            y = height - top - gap - tall - row * step
            ax = place(x, y, wide, tall)
            ax.set(xticks=[], yticks=[], facecolor="black")
            for side in ax.spines.values():
                side.set_visible(False)
            if compare and p == 0:
                _write(ax, 0.04, 0.96 if bars else 0.80, name, va="top")
            if frame is None:
                ax.text(0.5, 0.5, "no frame at this time", color="0.6", ha="center", transform=ax.transAxes)
                continue
            shown = _image(ax, frame, panel, limits[p])
            last = not compare or r == count - 1
            words = _pretty(panel, frame.unit(panel.fields[0]))
            if shown is not None and bars and last:
                cax = place(x + 0.04 * wide, y - 0.05 - _BAR, 0.92 * wide, _BAR)
                _bar(fig, shown, cax, words, style.ink)
            elif shown is not None and not bars and (not compare or r == 0):
                cax = place(x + 0.12 * wide, y + tall - 0.12 - _BAR, 0.76 * wide, _BAR)
                _bar(fig, shown, cax, words, "white", edge=True)
            elif shown is None:
                _names(ax, panel)
            if style.sinks:
                s = frame.sinks()
                ax.scatter(s[:, 0], s[:, 1], s=9, c="white", edgecolors="black", linewidths=0.6, zorder=3)
            if style.scale_bar and p == 0:
                _scale_bar(ax, frame)
            if (compare and p == len(panels) - 1) or (not bars and not compare and p == len(panels) - 1):
                _write(ax, 0.96, 0.05, clocks[r], ha="right")
    if top:
        words = [style.title] if compare else [style.title, clocks[0]]
        fig.text(
            0.5,
            1 - 0.5 * top / height - 0.02 / height,
            "    ".join(w for w in words if w),
            ha="center",
            va="center",
            color=style.ink,
            fontsize=11,
        )
    return fig


def _columns(n):
    return n if n <= 4 else int(np.ceil(np.sqrt(n * 1.8)))


def _image(ax, frame, panel, limits, empty="0.5", clear=()):
    """Draw a panel; the coloured image, or None for a composite."""
    import matplotlib

    extent = frame.image.extent
    values = images(frame, panel)
    colour = None
    if len(values) == 1:
        low, high = limits[0]
        colormap = matplotlib.colormaps[panel.colormap].with_extremes(bad=empty)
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


def _bar(fig, shown, cax, words, ink, edge=False):
    bar = fig.colorbar(shown, cax=cax, orientation="horizontal")
    bar.outline.set_linewidth(0.5)
    bar.outline.set_edgecolor(ink)
    cax.tick_params(which="both", labelsize=7, colors=ink, width=0.5, pad=1.5)
    cax.tick_params(which="major", length=2)
    cax.tick_params(which="minor", length=0)
    cax.set_xlabel(words, fontsize=8.5, color=ink, labelpad=1.5)
    if edge:  # over an image of any colour
        for text in (cax.xaxis.label, *cax.get_xticklabels(which="both")):
            text.set_path_effects(_edge(1.5))


def _edge(width):
    from matplotlib.patheffects import withStroke

    return [withStroke(linewidth=width, foreground="black", alpha=0.6)]


def _write(ax, x, y, words, **more):
    more = {"va": "bottom", "ha": "left", "fontsize": 9} | more
    ax.text(x, y, words, color="white", transform=ax.transAxes, path_effects=_edge(1.5), zorder=4, **more)


def _names(ax, panel):
    names = panel.label.split(",") if panel.label else panel.fields
    if len(names) != 3:
        return _write(ax, 0.04, 0.96, panel.label, va="top")
    for i, (name, colour) in enumerate(zip(names, ("#ff7a6b", "#74d680", "#7fb2ff"), strict=True)):
        ax.text(
            0.04, 0.96 - 0.06 * i, name.strip(), color=colour, transform=ax.transAxes, va="top", fontsize=9
        )


def _scale_bar(ax, frame):
    left, right, bottom, top = frame.image.extent
    wide = right - left
    length, words = round_length(wide * frame.meta.unit_l)
    length /= frame.meta.unit_l
    x, y = left + 0.05 * wide, bottom + 0.05 * (top - bottom)
    ax.plot(
        [x, x + length], [y, y], color="white", lw=2, solid_capstyle="butt", path_effects=_edge(3.5), zorder=4
    )
    _write(ax, 0.05 + 0.5 * length / wide, 0.065, words, ha="center", fontsize=8)


def with_limits(panel, limits):
    return replace(panel, limits=tuple(map(tuple, limits)) if len(limits) > 1 else tuple(limits[0]))
