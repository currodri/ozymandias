"""What to show and from where. Plain data: it can be saved, edited and read again."""

import dataclasses
import json
from dataclasses import dataclass, field, replace
from pathlib import Path

import numpy as np

MODES = ("light", "max", "column", "mean")


@dataclass(frozen=True)
class Look:
    """How cells become colours.

    ``field`` gives the colour and ``weight`` (the same field if None) the opacity, through ``curve``:
    points (x, y) between 0 and 1, where x is the place of the weight within its limits. ``strength`` is
    the optical depth of the width of the scene where the curve is 1.

    ``mode`` is "light" for that, or "max", "column" and "mean" (weighted by ``weight``) of the field along
    each ray. ``slice`` is ``{"normal": (0, 0, 1), "position": x, "opacity": 1, "cut": True}`` with the
    distance of the plane from the centre of the scene along the normal; ``cut`` removes what lies beyond it.
    ``surface`` is ``{"value": v, "opacity": 1}``, where the weight equals ``v``.
    Values and limits are in ``units`` and ``weight_units``, or in the units of the field in code units.
    """

    field: str = "density"
    weight: str | None = None
    mode: str = "light"
    colormap: str = "magma"
    log: bool = True
    limits: tuple | None = None
    units: str | None = None
    weight_log: bool = True
    weight_limits: tuple | None = None
    weight_units: str | None = None
    curve: tuple = ((0.0, 0.0), (0.2, 0.0), (1.0, 1.0))
    strength: float = 100.0
    slice: dict | None = None
    surface: dict | None = None
    background: tuple = (0.0, 0.0, 0.0)
    detail: float = 1.0  # cells smaller than this many pixels are shown by their average; 0: never
    box: bool = True

    def __post_init__(self):
        if self.mode not in MODES:
            raise ValueError(f"mode is one of {', '.join(MODES)}, not {self.mode!r}")
        curve = np.asarray(self.curve, float)
        good = curve.ndim == 2 and curve.shape[1:] == (2,) and len(curve) >= 2
        if not good or np.any(np.diff(curve[:, 0]) < 0) or curve.min() < 0 or curve.max() > 1:
            raise ValueError("curve is a list of points (x, y) between 0 and 1, with x increasing")
        for limits, log in ((self.limits, self.log), (self.weight_limits, self.weight_log)):
            if limits is not None and (
                len(limits) != 2 or not limits[0] < limits[1] or log and limits[0] <= 0
            ):
                raise ValueError(f"limits are a lower and a higher number, positive if logarithmic: {limits}")
        if self.strength < 0 or self.detail < 0:
            raise ValueError("strength and detail cannot be negative")
        for name, known in (
            ("slice", {"normal", "position", "opacity", "cut"}),
            ("surface", {"value", "opacity"}),
        ):
            given = getattr(self, name)
            if given is not None and set(given) - known:
                raise ValueError(f"unknown entries in {name}: {', '.join(sorted(set(given) - known))}")
        if self.surface is not None and "value" not in self.surface:
            raise ValueError("a surface needs its value")

    def change(self, **values):
        return replace(self, **values)


def _unit(v):
    v = np.asarray(v, float)
    size = np.linalg.norm(v)
    if v.shape != (3,) or not size > 0:
        raise ValueError("a direction needs 3 components and a non-zero length")
    return v / size


@dataclass(frozen=True)
class View:
    """A camera looking at ``target`` (code units) from ``distance`` along ``towards``.

    ``fov`` is the angle across the image in degrees. A ``parallel`` view shows the same width at the target.
    """

    target: tuple
    distance: float
    towards: tuple = (0.0, 0.0, -1.0)
    up: tuple = (0.0, 1.0, 0.0)
    fov: float = 40.0
    parallel: bool = False

    def __post_init__(self):
        if not self.distance > 0 or not 0 < self.fov < 180:
            raise ValueError("the distance must be positive and fov between 0 and 180 degrees")

    @property
    def basis(self):
        """Rows: image x, image y, direction towards the observer."""
        back = -_unit(self.towards)
        up = np.asarray(self.up, float) - np.dot(self.up, back) * back
        if np.linalg.norm(up) < 1e-9:
            raise ValueError("'up' is parallel to the line of sight")
        up = _unit(up)
        return np.array([np.cross(up, back), up, back])

    @property
    def position(self):
        return np.asarray(self.target, float) + self.distance * self.basis[2]

    @property
    def width(self):
        """Width of the image at the target."""
        return 2 * self.distance * np.tan(np.radians(self.fov) / 2)

    def turned(self, x, y, pole=None):
        """Orbit: by angles in radians to the right and upwards. With a ``pole`` the horizon stays level."""
        basis = self.basis
        if pole is not None:
            pole = _unit(pole)
            height = np.arcsin(np.clip(basis[2] @ pole, -1, 1))
            y = np.clip(height + y, -1.55, 1.55) - height
        basis = basis @ _rotation(basis[0], -y).T
        basis = basis @ _rotation(basis[1] if pole is None else pole, x).T
        return replace(self, towards=tuple(-basis[2]), up=tuple(basis[1]))

    def moved(self, x, y, z=0.0):
        """Shift the target by fractions of the image width, right, up and forwards."""
        step = np.array([x, y, -z]) @ self.basis * self.width
        return replace(self, target=tuple(np.asarray(self.target, float) + step))

    def zoomed(self, factor):
        return replace(self, distance=self.distance / factor)

    def camera(self, resolution):
        """The same view for ``trace`` and ``radiate``."""
        from ..rays.cameras import Perspective

        if self.parallel:
            raise ValueError("use Parallel(los, up, width) around a frame centred on the target")
        return Perspective(self.position, self.towards, self.up, self.fov, resolution)


def _rotation(axis, angle):
    x, y, z = axis
    k = np.array([[0, -z, y], [z, 0, -x], [-y, x, 0]])
    return np.eye(3) + np.sin(angle) * k + (1 - np.cos(angle)) * k @ k


def between(a, b, s):
    """The view a share ``s`` of the way from ``a`` to ``b``. Zooms go at an even pace and
    turns by the shortest way."""
    turn = b.basis.T @ a.basis
    angle = np.arccos(np.clip((np.trace(turn) - 1) / 2, -1, 1))
    axis = np.array([turn[2, 1] - turn[1, 2], turn[0, 2] - turn[2, 0], turn[1, 0] - turn[0, 1]])
    if np.linalg.norm(axis) < 1e-9:  # none, or half a turn
        axis = a.basis[1] if angle > 1 else np.array([0.0, 0.0, 1.0])
    basis = a.basis @ _rotation(_unit(axis), angle * s).T
    distance = a.distance * (b.distance / a.distance) ** s
    share = s
    if abs(b.distance / a.distance - 1) > 1e-6:
        share = (distance - a.distance) / (b.distance - a.distance)
    p, q = np.asarray(a.target, float), np.asarray(b.target, float)
    return View(
        tuple((p + (q - p) * share).tolist()),
        float(distance),
        tuple((-basis[2]).tolist()),
        tuple(basis[1].tolist()),
        a.fov + (b.fov - a.fov) * s,
        a.parallel if s < 0.5 else b.parallel,
    )


@dataclass
class Path3D:
    """Views and the seconds to reach each from the one before. The camera rests at each, unless ``even``."""

    views: list = field(default_factory=list)
    seconds: list = field(default_factory=list)
    even: bool = False

    def add(self, view, seconds=3.0):
        if seconds <= 0:
            raise ValueError("a step must take some time")
        self.views.append(view)
        self.seconds.append(float(seconds))
        return self

    @property
    def length(self):
        return float(sum(self.seconds[1:]))

    def at(self, time):
        if not self.views:
            raise ValueError("the path has no views")
        for k in range(1, len(self.views)):
            if time < self.seconds[k]:
                s = max(time, 0) / self.seconds[k]
                return between(self.views[k - 1], self.views[k], s if self.even else s * s * (3 - 2 * s))
            time -= self.seconds[k]
        return self.views[-1]

    @classmethod
    def around(cls, view, pole=None, seconds=10.0):
        """A full turn."""
        path = cls([view], [1.0], even=True)
        for k in range(1, 5):
            path.add(view.turned(k * np.pi / 2, 0, pole if pole is not None else view.basis[1]), seconds / 4)

        return path


def save(path, look, view=None, flight=None):
    """Everything about a picture except the data, as JSON."""
    out = {"look": dataclasses.asdict(look)}
    if view is not None:
        out["view"] = dataclasses.asdict(view)
    if flight is not None and flight.views:
        out["even"] = flight.even
        out["path"] = [
            {"seconds": s, "view": dataclasses.asdict(v)}
            for v, s in zip(flight.views, flight.seconds, strict=True)
        ]
    Path(path).expanduser().write_text(
        json.dumps(out, indent=1, default=lambda x: np.asarray(x).tolist()) + "\n"
    )


def _tuples(x):
    if isinstance(x, dict):
        return {k: _tuples(v) for k, v in x.items()}
    return tuple(_tuples(i) for i in x) if isinstance(x, list) else x


def load(path):
    """``(look, view or None, path)`` from such a file."""
    data = json.loads(Path(path).expanduser().read_text())

    def make(kind, given):
        known = {f.name for f in dataclasses.fields(kind)}
        if set(given) - known:
            raise ValueError(f"{path}: unknown entries {', '.join(sorted(set(given) - known))}")
        return kind(**{k: _tuples(v) for k, v in given.items()})

    look = make(Look, data.get("look", {}))
    view = make(View, data["view"]) if "view" in data else None
    flight = Path3D(even=bool(data.get("even", False)))
    for item in data.get("path", []):
        flight.add(make(View, item["view"]), item["seconds"])
    return look, view, flight
