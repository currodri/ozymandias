"""Movies of one output, seen by a camera that flies through it."""

import shutil
import tempfile
from pathlib import Path

import numpy as np

from ..dataset import Dataset
from ..rays.cameras import Perspective
from ..reduce.maps import Map, camera, moment
from .figure import Panel
from .frames import Frame, sinks_of
from .render import make_movie

METHODS = ("column", "mean", "max", "light")
PACES = ("smooth", "even", "zoom")
SHARPEST = 30.0  # degrees that the camera may turn from one frame to the next


class Flight:
    """The frames of a flight, a source for ``make_movie``.

    ``cells`` is a dataset or a table of its cells. ``path`` is ``[start, ..., end]``, with a smooth curve
    through the points between, or a ``Path3D`` of the viewer, which brings its own directions, angles and
    duration. The camera looks at ``look_at`` (a point, or one for each point of the path), or else ahead.

    ``method`` says what happens along the rays, for all fields or as ``{field: method}``: "column", "mean"
    (by ``weight``), "max", or "light", where fields are emission and ``absorption`` an inverse length.

    ``pace`` is "smooth" (starts and stops gently), "even", or "zoom", which slows down in proportion to the
    distance from ``look_at``. Nothing nearer than ``near`` or beyond ``far`` is seen.
    """

    computed = True  # frames are worth keeping
    definitions = ()

    def __init__(self, cells, path, fields, method="column", weight=None, absorption=None, look_at=None,
                 up=None, fov=60.0, seconds=None, fps=30, pace="smooth", resolution=(1280, 720), samples=2,
                 near=0.0, far=None, backend="auto"):  # fmt: skip
        self.cells = cells.cells() if isinstance(cells, Dataset) else cells
        self.ds = self.cells.ds
        if self.ds.meta.ndim != 3:
            raise ValueError("a flight needs a 3D output")
        self.fields = [fields] if isinstance(fields, str) else list(dict.fromkeys(fields))
        self.methods = self._methods(method, weight, absorption)
        self.weight, self.absorption, self.backend = weight, absorption, backend
        if fps <= 0 or seconds is not None and seconds <= 0:
            raise ValueError("fps and seconds must be positive")
        if pace not in PACES:
            raise ValueError(f"pace is one of {', '.join(PACES)}, not {pace!r}")
        self.fps = fps
        if hasattr(path, "views"):
            if look_at is not None or up is not None or pace != "smooth":
                raise ValueError("a path of the viewer has its own look_at, up and pace")
            views = self._from_viewer(path, seconds)
        else:
            views = self._from_points(path, look_at, up, fov, seconds or 10.0, pace)
        common = dict(resolution=resolution, near=near, far=far, samples=samples)
        self.cameras = [Perspective(p, -b[2], b[1], angle, **common) for p, b, angle, _ in views]
        self.bases = [b for _, b, _, _ in views]
        self.distances = [d for *_, d in views]  # to what the camera looks at
        self._check_turns()

    def _methods(self, method, weight, absorption):
        given = method if isinstance(method, dict) else dict.fromkeys(self.fields, method)
        if set(given) - set(self.fields):
            raise ValueError(f"no panel shows {', '.join(sorted(set(given) - set(self.fields)))}")
        methods = {f: given.get(f, "column") for f in self.fields}
        for m in methods.values():
            if m not in METHODS:
                raise ValueError(f"method is one of {', '.join(METHODS)}, not {m!r}")
        if "mean" in methods.values() and weight is None:
            raise ValueError("a mean needs its weight, such as weight='density'")
        if "light" in methods.values() and absorption is None:
            raise ValueError("light needs its absorption, an inverse length")
        return methods

    def _from_viewer(self, path, seconds):
        if len(path.views) < 2:
            raise ValueError("a flight needs at least two views")
        n = max(round((seconds or path.length) * self.fps), 2)
        views = [path.at(t) for t in np.linspace(0, path.length, n)]
        if any(v.parallel for v in views):
            raise ValueError("a flight is in perspective; the path has parallel views")
        return [(v.position, v.basis, v.fov, float(v.distance)) for v in views]

    def _from_points(self, path, look_at, up, fov, seconds, pace):
        points = np.array([self.ds.length(p) for p in path], float)
        if points.ndim != 2 or points.shape[1] != 3 or len(points) < 2:
            raise ValueError("the path is a list of at least two positions, each with 3 coordinates")
        targets = None
        if look_at is not None:
            targets = np.array(self._targets(look_at), float)
            if targets.shape not in ((1, 3), points.shape):
                raise ValueError("look_at is one position, or one for each point of the path")
            targets = np.broadcast_to(targets, points.shape)
        elif pace == "zoom":
            raise ValueError("the pace 'zoom' needs look_at")
        n = max(round(seconds * self.fps), 2)
        curve, slope = _curve(points)
        gaze = _gaze(points, targets) if targets is not None else None

        # Share of the time that has passed at each place
        s = np.linspace(0, 1, 4001)
        steps = np.linalg.norm(np.diff(curve(s), axis=0), axis=1)
        if pace == "zoom":
            away = np.linalg.norm(curve(s) - gaze(s), axis=1)
            steps = steps / np.maximum(0.5 * (away[1:] + away[:-1]), 1e-12)
        if not steps.sum() > 0:
            if gaze is None:
                raise ValueError("start and end are the same place: say where to look")
            steps = np.linalg.norm(np.diff(gaze(s), axis=0), axis=1)
        if not steps.sum() > 0:
            raise ValueError("the camera would not move")
        passed = np.concatenate([[0], np.cumsum(steps)]) / steps.sum()
        t = np.linspace(0, 1, n)
        where = np.interp(t if pace == "even" else t * t * (3 - 2 * t), passed, s)

        position = curve(where)
        ahead = slope(where) if gaze is None else gaze(where) - position
        distance = np.linalg.norm(ahead, axis=1)
        if not np.all(distance > 1e-12):
            raise ValueError("the camera would reach the point it looks at; stop before it or pass beside it")
        ahead = ahead / distance[:, None]
        if gaze is None:
            distance[:] = max(self.ds.meta.width)
        if up is None:  # the axis that stays farthest from the line of sight, z if it is good enough
            closest = np.abs(ahead).max(axis=0)
            up = np.eye(3)[2 if closest[2] < 0.97 else int(np.argmin(closest))]
        return [
            (p, camera(-a, up, (0, 0, 1), 3), fov, float(d))
            for p, a, d in zip(position, ahead, distance, strict=True)
        ]

    def _targets(self, look_at):
        """One position, also as (values, unit), or a list of them."""
        try:
            one = np.asarray(self.ds.length(look_at), float)
        except (TypeError, ValueError):
            one = None
        return np.atleast_2d(one) if one is not None and one.ndim else [self.ds.length(p) for p in look_at]

    def _check_turns(self):
        for i, (a, b) in enumerate(zip(self.bases[:-1], self.bases[1:], strict=True)):
            angle = np.degrees(np.arccos(np.clip((np.trace(a @ b.T) - 1) / 2, -1, 1)))
            if angle > SHARPEST:
                raise ValueError(
                    f"the camera would turn by {angle:.0f} degrees within one frame, {i / self.fps:.1f} s "
                    "from the start: pass farther from look_at, choose another up, or fly for longer"
                )

    def __len__(self):
        return len(self.cameras)

    def __iter__(self):
        return (self[n] for n in self.numbers)

    @property
    def numbers(self):
        return list(range(len(self)))

    def complete(self, expressions):
        missing = set(expressions) - set(self.fields)
        if missing:
            raise ValueError(f"the flight does not have {', '.join(sorted(missing))}")
        return self.numbers

    def age(self, number):
        """Seconds since the start, so that flights in several rows go together."""
        return number / self.fps

    def __getitem__(self, number):
        view, basis, distance = self.cameras[number], self.bases[number], self.distances[number]
        data, units = {}, {}
        for method in dict.fromkeys(self.methods.values()):
            fields = [f for f in self.fields if self.methods[f] == method]
            if method == "light":
                image = self.cells.radiate(view, fields, self.absorption, backend=self.backend)
            else:
                how = {"weight": self.weight} if method == "mean" else {}
                how["operation"] = "max" if method == "max" else "integral"
                image = self.cells.trace(view, fields, backend=self.backend, **how)
            data |= image.data
            units |= image.units
        # Lengths on the image are those at the distance of what the camera looks at
        ny, nx = next(iter(data.values())).shape
        half = distance * np.tan(np.radians(view.fov) / 2)
        extent = (-half, half, -half * ny / nx, half * ny / nx)
        target = tuple(np.asarray(view.position, float) - distance * basis[2])
        image = Map(data, units, extent, basis, target, None, None, None, self.ds.units, moment(self.ds))
        return Frame(number, image, self.ds.meta, lambda: self._seen(view, basis, distance))

    def _seen(self, view, basis, distance):
        found = sinks_of(self.ds)
        if found is None:
            return None
        x, mass = found
        x = (x - np.asarray(view.position, float)) @ basis.T
        front = x[:, 2] < 0
        x, mass = x[front], mass[front]
        return x[:, 0] / -x[:, 2] * distance, x[:, 1] / -x[:, 2] * distance, mass


def _gaze(points, targets):
    """What to look at along the way: each target when its point is reached, held where two are the same."""
    from scipy.interpolate import PchipInterpolator

    steps = np.linalg.norm(np.diff(points, axis=0), axis=1)
    if not steps.all():  # a turn on the spot
        steps = np.ones(len(steps))
    return PchipInterpolator(np.concatenate([[0], np.cumsum(steps)]) / steps.sum(), targets)


def _curve(points):
    """Position and slope at a share 0 to 1 of the way through ``points``."""
    if len(points) == 2:
        a, b = points
        return (lambda s: a + np.multiply.outer(s, b - a)), (lambda s: np.broadcast_to(b - a, (len(s), 3)))
    from scipy.interpolate import CubicSpline

    steps = np.linalg.norm(np.diff(points, axis=0), axis=1)
    if not steps.any():
        return (lambda s: np.broadcast_to(points[0], (len(s), 3))), None
    if not steps.all():
        raise ValueError("two points in a row are the same")
    spline = CubicSpline(np.concatenate([[0], np.cumsum(steps)]) / steps.sum(), points)
    return spline, spline.derivative()


def fly_through(cells, path, panels, out, *, method="column", weight=None, absorption=None, look_at=None,
                up=None, fov=60.0, seconds=None, fps=30, pace="smooth", resolution=(1280, 720), samples=2,
                near=0.0, far=None, backend="auto", **movie):  # fmt: skip
    """Fly a camera through one output, write the movie, and return the path of the file.

    ``panels`` are ``Panel`` objects or fields, and ``resolution`` the pixels of each. Named options are
    those of ``Flight``; the rest go to ``make_movie``. The scale bar holds at the distance of
    ``look_at``; without that there is none.
    """
    from ..picture import _with_units

    single = isinstance(panels, str | Panel)
    panels = [p if isinstance(p, Panel) else Panel(p) for p in ([panels] if single else panels)]
    if any(p.streamlines for p in panels):
        raise ValueError("flights draw no streamlines")
    fields = [f for p in panels for f in p.fields]
    resolution = tuple(int(n) for n in np.broadcast_to(resolution, (2,)))
    flight = Flight(cells, path, fields, method, weight, absorption, look_at, up, fov, seconds, fps, pace,
                    resolution, samples, near, far, backend)  # fmt: skip
    first = flight[0]
    panels = [_with_units(p, first) for p in panels]
    if "dpi" not in movie:  # one pixel of the panel for each ray
        movie["dpi"] = max(round(resolution[0] / movie.get("size", 6.0 if len(panels) == 1 else 4.0)), 1)
        movie["size"] = resolution[0] / movie["dpi"]
    if look_at is None and not hasattr(path, "views"):
        movie.setdefault("scale_bar", False)
    folder = Path(movie.get("frames") or tempfile.gettempdir()).expanduser()
    need = 4 * len(flight) * len(flight.fields) * resolution[0] * resolution[1]
    there = next(p for p in (folder, *folder.absolute().parents) if p.exists())
    if shutil.disk_usage(there).free < 1.5 * need:
        raise OSError(
            f"the frames need {1.5 * need / 1e9:.1f} GB in {there}; choose another place with frames="
        )
    flight.cells.kept = {}
    try:
        return make_movie(flight, panels, out, fps=fps, **movie)
    finally:
        flight.cells.kept = None


def place(cells, text):
    """A position from text: ``x,y,z``, ``x,y,z UNIT``, or ``max:FIELD``, the cell with the largest value."""
    kind, colon, name = text.partition(":")
    if colon and kind.strip() == "max":
        values = np.asarray(cells[name.strip()].d)
        row = int(np.nanargmax(values))
        return np.array([cells[a].to_value("code_length")[row] for a in "xyz"])
    numbers, _, unit = text.strip().partition(" ")
    try:
        x = [float(n) for n in numbers.split(",")]
    except ValueError:
        x = []
    if len(x) != 3:
        raise ValueError(f"a position is x,y,z, 'x,y,z UNIT' or max:FIELD, not {text!r}")
    return np.asarray(cells.ds.length((x, unit.strip())) if unit.strip() else x, float)
