"""Cells and points of one output as pictures, with or without a window."""

from dataclasses import replace
from pathlib import Path

import numpy as np
from numba import njit

from ..dataset import Dataset
from . import output
from .gpu import MARKER, SETTINGS, Drawing
from .look import MODES, Look, Path3D, View, load, save

DEEPEST = 28  # halvings of the box: positions are 32-bit integers, with room around the box
_PLAIN, _WEIGHTED, _LARGEST = 0, 1, 2


@njit(cache=True, nogil=True, error_model="numpy")
def _averages(child, leaves, kind, out):
    """Values of the nodes from their filled children. Nodes come after their parents."""
    many = child.shape[1]
    for node in range(len(child) - 1, -1, -1):
        a = b = share = 0.0
        top_a = top_b = -np.inf
        filled = 0
        for c in range(many):
            entry = child[node, c]
            if entry == -1:
                continue
            row = -2 - entry if entry < 0 else leaves + entry
            x, w = float(out[row, 0]), float(out[row, 1])
            use = max(w, 0.0) if kind == _WEIGHTED else 1.0
            a += x * use
            share += use
            b += w
            top_a, top_b = max(top_a, x), max(top_b, w)
            filled += 1
        if filled == 0:
            out[leaves + node] = 0.0
        elif kind == _LARGEST:
            out[leaves + node, 0], out[leaves + node, 1] = top_a, top_b
        else:
            if share > 0:
                out[leaves + node, 0] = a / share
            else:  # no weight anywhere: any child will do
                out[leaves + node, 0] = top_a
            out[leaves + node, 1] = b / filled


def _limits(values, log):
    """Limits that suit the values of the cells."""
    good = values[:: max(1, len(values) // 1000000)]
    good = good[np.isfinite(good) & ((good > 0) | (not log))]
    if good.size == 0:
        raise ValueError(
            "nothing to show on a logarithmic scale; use log=False" if log else "no finite values"
        )
    low, high = np.percentile(good, (1, 99.9))
    if log:
        low = max(low, high * 1e-12)
        return (float(low), float(high)) if high > low * 1.001 else (float(low / 3), float(high * 3))
    if not high - low > 1e-9 * max(abs(high), abs(low), 1e-300):
        low, high = low - 0.5 * abs(low) - 1e-30, high + 0.5 * abs(high) + 1e-30
    return float(low), float(high)


def _colour(value):
    import matplotlib.colors

    return matplotlib.colors.to_rgb(value)


class Column:
    """One field as the GPU has it: divided by its largest value."""

    def __init__(self, table, name, units):
        values = table.eval(name, units) if units else table[name]
        self.units = str(values.units)
        self.values = np.asarray(values.d, float)
        if self.values.ndim != 1:
            raise ValueError(f"{name!r} is a vector; a picture needs a number")
        finite = np.isfinite(self.values)
        if not finite.all():
            self.values = np.where(finite, self.values, 0.0)
        self.top = float(np.abs(self.values).max(initial=0.0)) or 1.0

    def shader(self, limits, log):
        low, high = (x / self.top for x in limits)
        if log:
            low, high = np.log2(low), np.log2(high)
        return low, 1 / (high - low), float(log), 0.0


class Scene:
    """What a viewer shows. ``source`` is a dataset, or cells of one: a region or a selection.

    ``scene.image()`` gives pixels, ``scene.save("x.png")`` a file, ``scene.movie(path, "x.mp4")`` a flight
    and ``scene.show()`` a window. ``look`` and ``view`` can be set at any time.
    """

    def __init__(self, source, look=None, view=None, region=None, levelmax=None):
        whole = isinstance(source, Dataset)
        if not whole and (region is not None or levelmax is not None):
            raise ValueError("region and levelmax go with a dataset; these cells are already chosen")
        self.ds = source if whole else source.ds
        meta = self.ds.meta
        if meta.ndim != 3:
            raise ValueError(f"the viewer needs a 3D output; this one is {meta.ndim}D")
        if not whole and not hasattr(source, "is_mesh"):
            raise ValueError("the viewer needs cells; show particles with add_points")
        self.region = region if whole else source.region
        self.levelmax = min(
            meta.levelmax if levelmax is None else int(levelmax),
            DEEPEST - int(np.ceil(np.log2(max(meta.ncoarse)))),
        )
        self.given = None if whole else source
        shape = self.region
        if hasattr(shape, "half_extent"):
            self.center = np.asarray(shape.center, float)
            self.width = 2 * float(np.max(shape.half_extent(3)))
        else:
            self.center, self.width = np.asarray(self.ds.center, float), float(np.max(meta.width))
        self.drawing = Drawing()
        self.table = None
        self.points = {}
        self.flight = Path3D()
        self.view = view or View(tuple(self.center), 3.6 * self.width, (-0.5, 0.8, -0.35), (0, 0, 1))
        self._look = look or Look()
        self._columns = {}
        self._markers_changed = True

    def __repr__(self):
        cells = "nothing read yet" if self.table is None else f"{len(self.table):,} cells"
        return f"<scene of {self.look.field}, {cells}>"

    # -- data -------------------------------------------------------------------------------

    def read(self, level=None):
        """Cells up to a level, ready for ``use``. Does not touch the GPU, so it may run in a thread."""
        if self.given is not None:
            table = self.given
        else:
            table = self.ds.cells(
                self.region, levelmax=level or self.levelmax, overlap=self.region is not None
            )
        if len(table) == 0:
            raise ValueError("there are no cells here")
        tree = table.raytree
        if int(tree.size.max()) << tree.finest > 2**DEEPEST:
            raise ValueError(f"at most {DEEPEST} levels can be shown; use levelmax")
        return table

    def prepare(self, table, look):
        """The numbers that a look needs from a table: ``(columns, values, limits)``."""
        names = (
            (look.field, look.units),
            (look.weight or look.field, look.weight_units if look.weight else look.units),
        )
        known = self._columns if table is self.table else {}
        columns = {n: known.get(n) or Column(table, *n) for n in dict.fromkeys(names)}
        colour, weight = (columns[n] for n in names)
        child = table.raytree.child
        n = len(table)
        values = np.zeros((n + len(child), 2), np.float32)
        values[:n, 0], values[:n, 1] = colour.values / colour.top, weight.values / weight.top
        kind = (
            _LARGEST if look.mode == "max" else _WEIGHTED if look.weight and look.mode != "column" else _PLAIN
        )
        _averages(child, n, kind, values)
        limits = look.limits or _limits(colour.values, look.log)
        if look.weight_limits:
            other = look.weight_limits
        elif not look.weight and look.log == look.weight_log:
            other = limits
        else:
            other = _limits(weight.values, look.weight_log)
        return columns, values, (limits, other), (colour, weight)

    def use(self, table, look, prepared):
        """Send to the GPU what ``read`` and ``prepare`` gave."""
        columns, values, limits, pair = prepared
        if table is not self.table:
            tree = table.raytree
            self.drawing.set_tree(tree.roots, tree.child)
            self.table = table
            low, _ = tree.window(self.center)
            self._low = np.rint(low).astype(np.int64)
            self._markers_changed = True
        self.drawing.set_values(values)
        self._columns, self.limits, self._pair, self._look = columns, limits, pair, look
        self._paint(look)

    def _paint(self, look):
        import matplotlib

        colours = matplotlib.colormaps[look.colormap](np.linspace(0, 1, 256))[:, :3]
        x, y = np.asarray(look.curve, float).T
        self.drawing.set_palette(colours, np.interp(np.linspace(0, 1, 256), x, y))

    def _ready(self):
        if self.table is None:
            table = self.read()
            self.use(table, self._look, self.prepare(table, self._look))

    @property
    def look(self):
        return self._look

    @look.setter
    def look(self, new):
        if self.table is not None:
            if self.needs_data(new):
                self.use(self.table, new, self.prepare(self.table, new))
            else:
                self._paint(new)
                self.limits = self.new_limits(new)
        self._look = new

    def needs_data(self, new):
        """Whether a look needs other numbers than those on the GPU."""
        old = self._look
        same = ("field", "weight", "units", "weight_units")
        averaging = (new.mode == "max") != (old.mode == "max") or (new.mode == "column") != (
            old.mode == "column"
        )
        return any(getattr(new, k) != getattr(old, k) for k in same) or averaging

    def new_limits(self, look):
        colour, weight = self._pair
        old = self._look

        def one(given, log, column, before, current):
            if given:
                return given
            return current if log == before[1] and not before[0] else _limits(column.values, log)

        first = one(look.limits, look.log, colour, (old.limits, old.log), self.limits[0])
        if look.weight_limits is None and not look.weight and look.log == look.weight_log:
            return first, first
        same = old.weight or old.log != old.weight_log
        before = (old.weight_limits if same else True, old.weight_log)
        return first, one(look.weight_limits, look.weight_log, weight, before, self.limits[1])

    @property
    def units(self):
        return tuple(c.units for c in self._pair)

    # -- points -------------------------------------------------------------------------------

    def add_points(self, name, x, color="white", size=2.0):
        """Show points at positions ``x``, (n, 3) in code units or with units. ``color`` is one for all or
        (n, 3) numbers from 0 to 1; ``size`` is a diameter in pixels, for all or each. Large ones get a rim"""
        x = np.atleast_2d(np.asarray(self.ds.length(x), float))
        if x.shape[1:] != (3,):
            raise ValueError("points need 3 coordinates")
        good = np.isfinite(x).all(axis=1)
        colour = np.empty((len(x), 4), np.float32)
        colour[:, :3] = _colour(color) if isinstance(color, str) else color
        colour[:, 3] = size
        self.points[name] = dict(x=x[good], colour=colour[good], shown=True)
        self._markers_changed = True

    def add_particles(self, kind, color="white", size=1.5, by=None, colormap="viridis", log=False,
                      limits=None, most=5_000_000):  # fmt: skip
        """Show particles of a type, coloured ``by`` a field or expression if given. Of more than ``most``
        an even sample is shown."""
        import matplotlib

        table = self.ds.particles(kind, self.region)
        step = max(1, -(-len(table) // int(most)))
        x = np.stack([table.raw(f"position_{a}") for a in "xyz"], axis=1)[::step]
        if by is not None:
            values = np.asarray(table.eval(by), float)[::step]
            low, high = limits or _limits(values, log)
            if log:
                values, low, high = np.log(np.maximum(values, low)), np.log(low), np.log(high)
            color = matplotlib.colormaps[colormap](np.clip((values - low) / (high - low), 0, 1))[:, :3]
        self.add_points(kind, x, color, size)
        return len(x)

    def add_sinks(self, color="white", size=9.0):
        data, _ = self.ds.sinks()
        names = {n.lower(): v for n, v in data.items()}
        found = [names.get(a, names.get(f"position_{a}")) for a in "xyz"]
        if any(v is None for v in found):
            return 0
        x = np.stack([np.asarray(v, float) for v in found], axis=1)
        self.add_points("sinks", x, color, size)
        return len(x)

    def show_points(self, name, shown=True):
        self.points[name]["shown"] = shown
        self._markers_changed = True

    def _markers(self, x, colour):
        """Positions as whole finest cells and the place inside, in the copy of the box that is shown."""
        tree = self.table.raytree
        x = x / tree.scale
        full = tree.size * 2.0**tree.finest
        x = np.where(tree.wrap, x - np.floor((x - self._low) / full) * full, x)
        keep = np.all((x >= self._low - 1e-6 * full) & (x <= self._low + full * (1 + 1e-6)), axis=1)
        cell = np.floor(x)
        out = np.zeros(keep.sum(), MARKER)
        out["cell"], out["inside"], out["colour"] = cell[keep], (x - cell)[keep], colour[keep]
        return out

    def _place(self):
        shown = [p for p in self.points.values() if p["shown"] and len(p["x"])]
        markers = [self._markers(p["x"], p["colour"]) for p in shown]
        self.drawing.set_markers("points", np.concatenate(markers) if markers else np.zeros(0, MARKER))
        tree = self.table.raytree
        corner = np.array([[i >> a & 1 for a in range(3)] for i in range(8)])
        ends = [(i, i | 1 << a) for i in range(8) for a in range(3) if not i >> a & 1]
        lines = np.zeros(24, MARKER)
        lines["cell"] = self._low + corner[np.ravel(ends)] * (tree.size << tree.finest)
        lines["colour"] = (0.45, 0.45, 0.45, 1)
        self.drawing.set_markers("lines", lines if self._box else lines[:0])
        self._markers_changed = False

    # -- pictures -------------------------------------------------------------------------------

    def _settings(self, view, size, shift=(0.0, 0.0), numbers=False, detail=None):
        look, tree = self._look, self.table.raytree
        nx, ny = size
        out = np.zeros((), SETTINGS)
        basis = view.basis
        reach = float(np.sum(tree.size)) * 2.0**tree.finest
        half = np.tan(np.radians(view.fov) / 2)
        target = np.asarray(view.target, float) / tree.scale
        distance = view.distance / tree.scale
        eye = target + basis[2] * (reach + np.linalg.norm(target - self.center / tree.scale) if view.parallel
                                   else min(distance, 4 * reach))  # fmt: skip
        if view.parallel:
            half *= distance
        whole = np.floor(eye)
        if np.abs(whole).max() > 2**31 - 2**29:
            raise ValueError("the camera is too far away")
        for name, row, w in (("right", 0, half), ("up", 1, half * ny / nx), ("back", 2, view.parallel)):
            out[name] = *basis[row], w
        detail = look.detail if detail is None else detail
        out["eye_cell"] = *whole, tree.finest
        out["eye_inside"] = *(eye - whole), 2 * half / nx * detail
        out["size"] = *tree.size, len(self.table)
        out["low"] = *self._low, MODES.index(look.mode)
        colour, weight = self._pair
        out["colour"] = colour.shader(self.limits[0], look.log)
        out["weight"] = weight.shader(self.limits[1], look.weight_log)
        if look.slice is not None:
            given = {"normal": (0, 0, 1), "position": 0.0, "opacity": 1.0, "cut": True} | look.slice
            n = np.asarray(given["normal"], float)
            n = n / np.linalg.norm(n)
            at = (self.center @ n + float(self.ds.length(given["position"]))) / tree.scale
            out["plane"] = *n, at - n @ eye
            out["slice"] = 1, given["opacity"], given["cut"], 0
        if look.surface is not None:
            low, scale, log, _ = out["weight"]
            value = look.surface["value"] / weight.top
            if log and not value > 0:
                raise ValueError("the value of a surface must be positive on a logarithmic scale")
            value = ((np.log2(value) if log else value) - low) * scale
            out["surface"] = 1, value, look.surface.get("opacity", 1.0), 0
        out["light"] = look.strength * tree.scale / self.width, *shift, numbers
        out["background"] = *look.background, 1
        out["pixels"] = nx, ny, 4 * reach + (0 if view.parallel else distance), 1e-4 * distance
        return out

    def draw(self, view, size, frames=0, shift=(0.0, 0.0), numbers=False, detail=None):
        """One pass of the GPU, averaged with ``frames`` earlier ones."""
        self._ready()
        self._box = self._look.box and not numbers
        if self._markers_changed or numbers:
            self._place()
            self._markers_changed = numbers
        self.drawing.resize(*size)
        self.drawing.draw(self._settings(view, size, shift, numbers, detail), frames, numbers)

    def image(self, view=None, size=(1280, 720), samples=3):
        """Pixels (height, width, 3) as bytes, with ``samples`` x ``samples`` rays in each."""
        shifts = (np.arange(samples) + 0.5) / samples - 0.5
        for i, (y, x) in enumerate((y, x) for y in shifts for x in shifts):
            self.draw(view or self.view, size, i, (float(x), float(y)))
        return np.rint(np.clip(self.drawing.read()[..., :3], 0, 1) * 255).astype(np.uint8)

    def numbers(self, view=None, size=(512, 512), detail=0):
        """The values behind the picture, (height, width) from the bottom up, in 32-bit precision.

        For "max", "column" and "mean" these are quantities. For "light" there are four columns: red,
        green, blue, and the share of light from behind that arrives. Points and the box are left out.
        """
        hidden, self.points = self.points, {}
        try:
            self.draw(view or self.view, size, numbers=True, detail=detail)
        finally:
            self.points = hidden
        top, total, norm, _ = np.moveaxis(out := self.drawing.read(numbers=True)[::-1].astype(float), -1, 0)
        if self._look.mode == "light":
            return out
        colour, weight = self._pair
        unit = colour.units
        if self._look.mode == "max":
            values = np.where(top < -1e29, np.nan, top) * colour.top
        elif self._look.mode == "column":
            values, unit = total * colour.top * self.table.raytree.scale, f"({unit})*code_length"
        else:
            with np.errstate(invalid="ignore", divide="ignore"):
                values = total / norm * colour.top
        return self.ds.quantity(values, unit)

    def save(self, path, view=None, size=(1920, 1080), samples=3):
        """Write a .png picture, or a .json file with the look, view and path, which ``open`` reads."""
        path = Path(path).expanduser()
        if path.suffix == ".json":
            save(path, self.look, view or self.view, self.flight)
        elif path.suffix == ".png":
            output.write_png(path, self.image(view, size, samples))
        else:
            raise ValueError(f"write a .png picture or a .json file, not {path.name!r}")
        return path

    def open(self, path):
        look, view, flight = load(path)
        self.look = look
        self.view, self.flight = view or self.view, flight

    def movie(self, path=None, out="flight.mp4", size=(1920, 1080), fps=30, samples=2, progress=None):
        """Fly along a ``Path3D`` (by default ``scene.flight``) and write a .mp4 file."""
        path = path or self.flight
        if len(path.views) < 2:
            raise ValueError("a flight needs at least two views")
        total = max(int(round(path.length * fps)), 1) + 1
        size = tuple(n // 2 * 2 for n in size)

        def frames():
            for i in range(total):
                yield self.image(path.at(i / fps), size, samples)
                if progress:
                    progress(i + 1, total)

        return output.write_movie(Path(out).expanduser(), frames(), size, fps)

    def show(self):
        """Open a window and wait until it is closed."""
        from .window import Window

        Window(self).run()

    def zoom_to(self, center, width):
        """Look at a place, given in code units or with units, from the present direction."""
        center = tuple(np.asarray(self.ds.length(center), float).tolist())
        distance = float(self.ds.length(width)) / (2 * np.tan(np.radians(self.view.fov) / 2))
        self.view = replace(self.view, target=center, distance=distance)
