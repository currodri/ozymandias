"""The frames of a movie. Everything has a fixed place and colour, so that nothing moves between them."""

from dataclasses import dataclass

from ..drawing import Inks, Panel, bar_text, columns_for, compose, extremes, images, round_length, size_of

__all__ = ["Panel", "Style", "clock_text", "draw", "extremes", "images", "text_colours", "time_unit"]
_TIMES = {"s": 1.0, "yr": 3.15576e7, "kyr": 3.15576e10, "Myr": 3.15576e13, "Gyr": 3.15576e16}


@dataclass(frozen=True)
class Style:
    size: float = 3.3  # width of a panel, inches
    dpi: int = 150
    title: str = ""
    clock: str = "auto"  # redshift, time or none
    start: float = 0.0  # seconds, subtracted from the time
    time_unit: str = "Myr"
    scale_bar: bool = True
    sinks: bool = False


def clock_text(frame, style):
    if style.clock == "none":
        return ""
    if frame.redshift is not None and style.clock != "time":
        return f"z = {abs(frame.redshift):.2f}"
    return f"t = {(frame.age - style.start) / _TIMES[style.time_unit]:.2f} {style.time_unit}"


def time_unit(seconds):
    """The unit that suits the longest time of a movie."""
    return next((u for u in ("Gyr", "Myr", "kyr", "yr") if abs(seconds) >= _TIMES[u]), "s")


def draw(rows, panels, limits, style, columns, aspect, inks=None):
    """Figure of one moment. ``rows`` holds ``(name, frame or None)``; with several, each is a row."""
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure

    columns = columns_for(len(panels), columns, len(rows))
    width, tall = size_of(len(panels), columns, style.size, [aspect] * len(rows))
    fig = Figure(figsize=(width, sum(tall)), dpi=style.dpi, facecolor="black")
    FigureCanvasAgg(fig)
    grid = [[frame] * len(panels) for _, frame in rows]
    first = next(frame for _, frame in rows if frame is not None)
    words = []
    for p in panels:
        unit = first.unit(p.fields[0])
        words.append(bar_text(p, None if p.label and "code_" in (unit or "") else unit))
    notes = []
    for i, (_, frame) in enumerate(rows):
        lines = [style.title if i == 0 else "", clock_text(frame, style) if frame else ""]
        notes.append(("\n".join(t for t in lines if t), _scale(frame) if frame and style.scale_bar else None))
    names = [name for name, _ in rows] if len(rows) > 1 else []
    extra = _sinks if style.sinks else None
    compose(fig, grid, panels, limits, words, notes, names, style.size, tall, columns, inks, extra)
    return fig


def text_colours(figures):
    """White or dark for each text of a movie, from ``draw`` arguments of a few of its frames."""
    seen = []
    for arguments in figures:
        seen.append(Inks())
        draw(*arguments, seen[-1])
    return Inks(seen)


def _scale(frame):
    left, right = frame.image.extent[:2]
    length, words = round_length((right - left) * frame.meta.unit_l)
    return length / frame.meta.unit_l, words


def _sinks(ax, frame):
    s = frame.sinks()
    ax.scatter(s[:, 0], s[:, 1], s=9, c="white", edgecolors="black", linewidths=0.6, zorder=3)
