"""The look of the figures: typeface, colours, and a colour bar with its numbers inside."""

import re
from dataclasses import replace
from functools import cache
from pathlib import Path

import numpy as np

INK = "#1d2733"
_HERE = Path(__file__).parent
# The first font that has a character draws it; STIX comes with Matplotlib and has the symbol of the Sun
_FAMILY = ["Fira Sans Medium", "STIXGeneral"]
_SYMBOLS = {"Msun": "M⊙", "Lsun": "L⊙", "Rsun": "R⊙", "Zsun": "Z⊙", "uG": "μG", "um": "μm", "angstrom": "Å"}
_RAISED = str.maketrans("0123456789-", "⁰¹²³⁴⁵⁶⁷⁸⁹⁻")


@cache
def fonts():
    """Make the fonts of the package known to Matplotlib."""
    from matplotlib.font_manager import fontManager

    for name in ("Medium", "Italic", "Regular"):
        fontManager.addfont(_HERE / "fonts" / f"FiraSans-{name}.ttf")
        if name == "Medium":  # also as a family of its own: STIX, behind it, has no such weight
            fontManager.ttflist.append(replace(fontManager.ttflist[-1], name="Fira Sans Medium", weight=400))


def font(**more):
    """Options of texts that keep their look whatever the settings of Matplotlib."""
    fonts()
    return dict(family=_FAMILY, weight="normal", math_fontfamily="stixsans") | more


def use_style():
    """Draw all further plots of this session in the style of Ozymandias.

    Open axes, thin lines, Fira Sans (which comes with the package) and colours that differ for every kind
    of colour vision. ``matplotlib.pyplot.rcdefaults()`` goes back; inside ``with
    matplotlib.pyplot.rc_context():`` it lasts for the block only.
    """
    import matplotlib.pyplot as plt

    fonts()
    plt.style.use(_HERE / "ozymandias.mplstyle")


def label_lines(ax, lines=None, gap=4, size=None):
    """Write the label of each line at its right end, in its colour, instead of a legend.

    Call it last, when the limits of the axes are final. Names that would touch are moved apart.
    """
    from matplotlib.colors import to_rgb

    lines = [n for n in (ax.get_lines() if lines is None else lines) if not n.get_label().startswith("_")]
    size = size or _points("legend.fontsize")
    low, high = sorted(ax.get_xlim())
    ends = []
    for line in lines:
        x, y = (np.asarray(v, float) for v in line.get_data())
        seen = np.flatnonzero(np.isfinite(x) & np.isfinite(y) & (x >= low) & (x <= high))
        if len(seen):
            last = seen[np.argmax(x[seen])]
            ends.append((ax.transData.transform((x[last], y[last])), x[last], y[last], line))
    ends = [e for e in ends if np.all(np.isfinite(e[0]))]
    if not ends:
        return []
    ends.sort(key=lambda e: e[0][1])
    want = np.array([e[0][1] for e in ends]) * 72 / ax.figure.dpi
    place = _apart(want, 1.25 * size)
    out = []
    for (_, x, y, line), up in zip(ends, place - want, strict=True):
        colour = 0.75 * np.array(to_rgb(line.get_color())) + 0.25 * np.array(to_rgb(INK))
        out.append(
            ax.annotate(
                line.get_label(), (x, y), xytext=(gap, up), textcoords="offset points", color=tuple(colour),
                fontsize=size, va="center", annotation_clip=False,
            )
        )  # fmt: skip
    return out


def _points(name):
    """A font size of the settings, which can be a word, in points."""
    from matplotlib import rcParams
    from matplotlib.font_manager import FontProperties

    return FontProperties(size=rcParams[name]).get_size_in_points()


def _apart(y, step):
    """The sorted positions nearest to ``y`` that keep a distance ``step``."""
    groups = []
    for value in y - step * np.arange(len(y)):
        groups.append([value, 1])
        while len(groups) > 1 and groups[-2][0] > groups[-1][0]:
            b, a = groups.pop(), groups.pop()
            groups.append([(a[0] * a[1] + b[0] * b[1]) / (a[1] + b[1]), a[1] + b[1]])
    return np.concatenate([np.full(n, v) for v, n in groups]) + step * np.arange(len(y))


def colorbar(image, label=""):
    """A slim colour bar over the axes of an image or a histogram, with its numbers inside; returns its axes.

    ``image`` is what ``imshow``, ``pcolormesh`` or ``scatter`` returns, with a logarithmic or linear scale.
    """
    from matplotlib.colors import LogNorm, Normalize

    ax = image.axes
    if type(image.norm) not in (LogNorm, Normalize):
        raise ValueError("the scale must be logarithmic or linear")
    scale = "log" if isinstance(image.norm, LogNorm) else "linear"
    image.autoscale_None()
    box = ax.get_position()
    wide, high = np.array([box.width, box.height]) * ax.figure.get_size_inches()
    bar = ax.inset_axes((0, 1 + 0.05 / high, 1, 0.16 / high))
    fill_bar(bar, image.cmap, image.norm, scale, 0.95 * wide)
    label = label.replace("⊙", r"$_\odot$") if "$" in label else label  # what is around $ has no other font
    ax.text(0, 1 + 0.24 / high, label, transform=ax.transAxes, va="bottom", fontsize=10.5, **font(color=INK))
    return bar


def fill_bar(bar, colormap, norm, scale, room, edge=None):
    """Draw colours and numbers into the axes ``bar``, ``room`` inches wide."""
    steps = np.linspace(0, 1, 256)[None]
    bar.imshow(steps, extent=(0, 1, 0, 1), aspect="auto", cmap=colormap, vmin=0, vmax=1)
    bar.set(xticks=[], yticks=[], xlim=(0, 1), ylim=(0, 1))
    bar.minorticks_off()
    bar.spines[:].set(visible=edge is not None, color=edge or INK, linewidth=0.7)
    for value, words in ticks(scale, norm.vmin, norm.vmax, room):
        x = float(norm(value))
        ink = ink_on(brightness(colormap(x)))
        bar.text(x, 0.47, words, fontsize=8.5, ha="center", va="center", **font(color=ink))


def brightness(colours):
    """Mean brightness of red, green and blue as the eye sees it, 0 to 1."""
    r, g, b = np.moveaxis(np.asarray(colours, float)[..., :3], -1, 0)
    return float(np.sqrt(0.299 * r**2 + 0.587 * g**2 + 0.114 * b**2).mean())


def ink_on(light, bright=0.6):
    """White, or dark on what is brighter than ``bright``."""
    return "white" if light < bright else "#14110f"


# -- numbers and units as they are written on paper ----------------------------------------


def unit_text(unit):
    """``erg/cm**3`` as erg cm⁻³."""
    words, sign = [], 1
    for token in re.split(r"\s+|(\*|/)", unit.replace("**", "^")):
        if not token or token == "1":
            continue
        if token in "*/":
            sign = 1 if token == "*" else -1
            continue
        match = re.fullmatch(r"([A-Za-z_]+)(?:\^\(?([-+]?[\d.]+)\)?)?", token)
        if not match:
            return unit
        power = float(match[2] or 1) * sign
        if power != int(power):
            return unit
        name = _SYMBOLS.get(match[1], match[1])
        words.append(name if power == 1 else name + str(int(power)).translate(_RAISED))
        sign = 1
    return " ".join(words)


def number_text(value):
    """Plain between 0.001 and 9999, otherwise with a power of ten."""
    if value == 0:
        return "0"
    power = int(np.floor(np.log10(abs(value)) + 1e-9))
    if -3 <= power <= 3:
        return f"{value:.10g}".replace("-", "−")
    head = f"{value / 10.0**power:.6g}".replace("-", "−")
    head = {"1": "", "−1": "−"}.get(head, head + "×")
    return f"{head}10{str(power).translate(_RAISED)}"


def ticks(scale, low, high, room):
    """Values and texts that fit side by side inside a bar ``room`` inches wide."""
    choices = []
    if scale == "log":
        a, b = np.log10(low), np.log10(high)
        decades = np.arange(np.ceil(a - 1e-9), np.floor(b + 1e-9) + 1)
        if len(decades) >= 3:
            choices = [10.0 ** decades[decades % step == 0] for step in (1, 2, 3, 4, 5, 10)]
        else:
            powers = 10.0 ** np.arange(np.floor(a), np.ceil(b) + 1)
            choices = [np.sort(np.outer(powers, m).ravel()) for m in ((1, 2, 5), (1, 3), (1,))]
    if scale == "linear" or high / low < 3:
        from matplotlib.ticker import MaxNLocator

        choices = [MaxNLocator(n, steps=[1, 2, 2.5, 5, 10]).tick_values(low, high) for n in (5, 4, 3, 2)]
    place = np.log if scale == "log" else np.asarray
    start, end = place(low), place(high)
    best = []
    for values in choices:
        values = values[(values >= low) & (values <= high)]
        x = (place(values) - start) / (end - start) * room
        texts = [number_text(v) for v in values]
        half = np.array([0.036 * len(t) for t in texts])  # about 0.07 inches for each character
        inside = (x - half > 0.03) & (x + half < room - 0.03)
        found = [(float(v), t) for v, t, keep in zip(values, texts, inside, strict=True) if keep]
        x, half = x[inside], half[inside]
        if np.all(np.diff(x) > half[1:] + half[:-1] + 0.1):
            if len(found) >= 2:
                return found
            best = max(best, found, key=len)
    return best
