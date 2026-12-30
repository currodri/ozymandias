"""The cameras of RAMSES movies, from ``&movie_params`` of a namelist."""

import re
from dataclasses import dataclass

import numpy as np

from ..io.ramses.text import number

_AXES = {"x": (1, 2, 0), "y": (0, 2, 1), "z": (0, 1, 2)}  # image x, image y, towards the observer


def _values(params, name, count, default):
    """A namelist array, given as ``name``, ``name(3)`` or ``name(1:8)`` and with ``4*0.0`` repeats."""
    out = [default] * count
    for key, text in params.items():
        match = re.fullmatch(rf"{name}\s*(?:\(\s*(\d+)?\s*(?::\s*\d*\s*)?\))?", key)
        if not match:
            continue
        at = int(match[1] or 1) - 1
        for word in str(text).split(",") if not isinstance(text, bool) else [text]:
            repeat = re.fullmatch(r"\s*(\d+)\*(.*)", word) if isinstance(word, str) else None
            for _ in range(int(repeat[1]) if repeat else 1):
                value = repeat[2] if repeat else word
                if isinstance(value, str):
                    value = value.strip().strip("'\"")
                    value = {".true.": True, ".false.": False}.get(value.lower(), number(value))
                if at < count and value != "":
                    out[at] = value
                at += 1
    return out


@dataclass(frozen=True)
class MovieCamera:
    """Follows ``output_frame`` in RAMSES' ``movie.f90``. Lengths are in code units."""

    axis: str
    center: tuple  # for each axis, four coefficients of a polynomial in time or scale factor
    theta: tuple = (0.0, 0.0, 0.0, 0.0)  # start in degrees, change per unit, first, longest time of change
    phi: tuple = (0.0, 0.0, 0.0, 0.0)
    distance: tuple = (np.inf, 0.0)
    focal: float = 0.0
    perspective: bool = False
    method: str = "mean_mass"

    @classmethod
    def read(cls, namelist, index, boxlen, expands):
        """Camera number ``index``, from 1; None if the namelist does not describe it."""
        p = namelist.get("MOVIE_PARAMS")
        axes = "z" if p is None else str(p.get("proj_axis", "z")).strip()
        if p is None or index > len(axes):
            return None
        i = index - 1

        def one(name, default):
            return _values(p, name, index, default)[i]

        first = float(p.get("astartmov" if expands else "tstartmov", 0) or 0)
        last = float(p.get("aendmov" if expands else "tendmov", 0) or 0)
        span = last - first

        def turning(angle):
            rate = float(one(f"d{angle}_camera", 0.0))
            begin = float(one(f"tstart_{angle}_camera", 0.0))
            longest = float(one(f"tend_{angle}_camera", 0.0))
            return (
                float(one(f"{angle}_camera", 0.0)),
                rate / span if rate and span > 0 else 0.0,
                begin,
                longest if longest > 0 else last,
            )

        center = []
        for a in "xyz":
            c = [float(v) for v in _values(p, f"{a}centre_frame", 4 * index, 0.0)[4 * i :]]
            center.append((c[0] or 0.5 * boxlen, *c[1:]))
        distance = float(one("dist_camera", 0.0))
        away = float(one("ddist_camera", 0.0))
        theta, phi = turning("theta"), turning("phi")
        if expands:  # RAMSES then starts both rotations together
            phi = (*phi[:2], theta[2], phi[3])
        return cls(
            axes[i],
            tuple(center),
            theta,
            phi,
            (distance if distance > 0 else boxlen, away / span if away and span > 0 else 0.0),
            float(one("focal_camera", 0.0)),
            bool(one("perspective_camera", False)),
            str(one("method_frame", "mean_mass")),
        )

    def at(self, clock):
        """Centre and basis (rows: image x, image y, towards the observer) at a time or scale factor.

        A ``y`` camera shows x to the right and z upwards, as seen from *behind*: its image is mirrored.
        """
        center = np.array([np.polyval(c[::-1], clock) for c in self.center])

        def turned(angle):
            start, rate, begin, longest = angle
            return np.radians(start + rate * min(max(clock - begin, 0.0), longest))

        c, s = np.cos(turned(self.theta)), np.sin(turned(self.theta))
        about_z = np.array([[c, s, 0], [-s, c, 0], [0, 0, 1]])
        c, s = np.cos(turned(self.phi)), np.sin(turned(self.phi))
        about_x = np.array([[1, 0, 0], [0, c, s], [0, -s, c]])
        return center, (about_x @ about_z)[list(_AXES[self.axis])]

    def scale(self, clock, depth):
        """Magnification of things ``depth`` in front of the centre; 0 behind the camera."""
        begin, longest = self.theta[2:]
        distance = self.distance[0] + self.distance[1] * min(max(clock - begin, 0.0), longest)
        ahead = distance - np.asarray(depth, float)
        focal = self.focal if 0 < self.focal <= self.distance[0] else distance
        with np.errstate(divide="ignore", invalid="ignore"):
            size = focal / ahead if self.perspective else np.ones_like(ahead)
        return np.where(ahead > 0, size, 0.0)
