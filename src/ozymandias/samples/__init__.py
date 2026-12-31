"""Small outputs with known content, to learn and to test with. ``ozy sample`` writes them.

``tube``    1D shock tube of Sod at t = 0.2, from its exact solution
``vortex``  2D vortex of Gresho, whose spin is known everywhere
``galaxy``  3D disc of gas and stars with two spiral arms, in balance with a given gravity
"""

from pathlib import Path

import numpy as np
import unyt

from .writer import Spec, write_ramses

# As in unyt, so that numbers come out round
MSUN, PC, YEAR = (float((1 * u).to_value(c)) for u, c in ((unyt.Msun, "g"), (unyt.pc, "cm"), (unyt.yr, "s")))


def shock_tube(x, time=0.2, gamma=1.4):
    """``(density, velocity, pressure)`` of Sod's tube, with the wall between the two gases at x = 0.5."""
    r1, p1, r2, p2 = 1.0, 1.0, 0.125, 0.1
    a, b = (gamma - 1) / (gamma + 1), 2 / (gamma + 1)
    c1 = np.sqrt(gamma * p1 / r1)

    def difference(p):  # of the velocities behind the shock and behind the expansion
        shock = (p - p2) * np.sqrt(b / r2 / (p + a * p2))
        return shock - 2 * c1 / (gamma - 1) * (1 - (p / p1) ** ((gamma - 1) / (2 * gamma)))

    low, high = p2, p1
    for _ in range(80):
        p = 0.5 * (low + high)
        low, high = (p, high) if difference(p) < 0 else (low, p)
    u = (p - p2) * np.sqrt(b / r2 / (p + a * p2))
    shock = np.sqrt(gamma * p2 / r2 * ((gamma + 1) / (2 * gamma) * p / p2 + (gamma - 1) / (2 * gamma)))
    inner = r1 * (p / p1) ** (1 / gamma)
    outer = r2 * (p / p2 + a) / (a * p / p2 + 1)
    s = (np.asarray(x, float) - 0.5) / time
    fan = b * (1 + (gamma - 1) / 2 * -s / c1)  # sound speed in the expansion, over c1
    where = [s < -c1, s < u - c1 * (p / p1) ** ((gamma - 1) / (2 * gamma)), s < u, s < shock]
    density = np.select(where, [r1, r1 * np.abs(fan) ** (2 / (gamma - 1)), inner, outer], r2)
    velocity = np.select(where, [0.0, b * (c1 + s), u, u], 0.0)
    pressure = np.select(where, [p1, p1 * np.abs(fan) ** (2 * gamma / (gamma - 1)), p, p], p2)
    return density, velocity, pressure


def _tube():
    def refine(level, x):
        step = np.abs(shock_tube(x[:, 0] + 0.7 / 2**level)[0] - shock_tube(x[:, 0] - 0.7 / 2**level)[0])
        return step > 0.02

    def values(name, x):
        if name in ("density", "velocity_x", "pressure"):
            return shock_tube(x[:, 0])[("density", "velocity_x", "pressure").index(name)]
        return np.zeros(len(x))

    return Spec(
        ndim=1,
        ncpu=2,
        levelmin=6,
        levelmax=10,
        refine=refine,
        values=values,
        npart=0,
        time=0.2,
        boundary=True,
    )


def _vortex():
    def refine(level, x):  # around the edges of the vortex and of its core
        r = np.hypot(*(x - 0.5).T)
        return np.minimum(np.abs(r - 0.2), np.abs(r - 0.4)) < 1.5 / 2**level

    def values(name, x):
        d = x - 0.5
        r = np.maximum(np.hypot(*d.T), 1e-12)
        spin = np.select([r < 0.2, r < 0.4], [5 * r, 2 - 5 * r], 0.0)
        middle = 9 + 12.5 * r**2 - 20 * r + 4 * np.log(5 * r)
        if name == "pressure":
            return np.select([r < 0.2, r < 0.4], [5 + 12.5 * r**2, middle], 3 + 4 * np.log(2))
        found = {
            "density": np.ones(len(x)),
            "velocity_x": -spin * d[:, 1] / r,
            "velocity_y": spin * d[:, 0] / r,
        }
        return found.get(name, np.zeros(len(x)))

    return Spec(
        ndim=2,
        ncpu=4,
        levelmin=5,
        levelmax=8,
        fields=["density", "velocity_x", "velocity_y", "pressure"],
        refine=refine,
        values=values,
        npart=0,
        time=0.0,
        gamma=5 / 3,
    )


BOX, CORE, SPEED = 40.0, 1.5, 200.0  # kpc, kpc, km/s: potential SPEED**2 / 2 * log(r**2 + CORE**2)
LONG, HIGH, STARS = 3.5, 0.4, 30000  # kpc, kpc
KPC_KMS = 1e3 * PC / 1e5 / YEAR / 1e9  # one kpc / (km/s) in Gyr


def _galaxy():
    def disc(x):
        d = x - BOX / 2
        radius = np.hypot(d[:, 0], d[:, 1])
        arms = np.cos(2 * (np.arctan2(d[:, 1], d[:, 0]) - 2.2 * np.log(np.maximum(radius, 0.3))))
        return d, radius, 1 + 0.75 * arms * np.clip(radius / 3 - 0.3, 0, 1)

    def values(name, x):
        d, radius, arms = disc(x)
        r2 = np.sum(d**2, axis=1) + CORE**2
        gas = 5.0 * arms * np.exp(-radius / LONG) / np.cosh(d[:, 2] / HIGH) ** 2  # atoms of H per cm3
        gas = gas + 1e-3 / (1 + r2 / 100)
        if name == "density":
            return gas
        if name == "pressure":  # warm disc in a hot halo
            return 0.5 * (150.0 * np.minimum(gas, 0.1) / 0.1 + 0.5 * gas)
        if name.startswith("velocity"):
            spin = SPEED / np.sqrt(r2)  # balance on circles
            return {"x": -spin * d[:, 1], "y": spin * d[:, 0], "z": 0 * spin}[name[-1]]
        if name == "metallicity":
            return 0.02 * 10 ** (-0.05 * radius)
        if name == "potential":  # RAMSES stores it divided by the size of the box
            return 0.5 * SPEED**2 * np.log(r2) / BOX
        return -(SPEED**2) * d[:, "xyz".index(name[-1])] / r2

    def refine(level, x):
        mass = values("density", x) * (BOX / 2**level) ** 3
        return mass > 0.025

    def stars(rng):
        radius = LONG * rng.gamma(2.0, 1.0, 4 * STARS)
        angle = 2 * np.pi * rng.random(len(radius))
        high = 0.7 * HIGH * np.arctanh(rng.uniform(-0.999, 0.999, len(radius)))
        x = np.stack([radius * np.cos(angle), radius * np.sin(angle), high], axis=1) + BOX / 2
        _, _, arms = disc(x)
        keep = np.flatnonzero((rng.random(len(x)) * 1.75 < arms) & (radius < 0.45 * BOX))[:STARS]
        x = x[keep]
        v = np.stack([values(f"velocity_{a}", x) for a in "xyz"], axis=1) + rng.normal(0, 15, x.shape)
        age = -3 * np.log(1 - rng.random(len(x)) * (1 - np.exp(-8 / 3))) / KPC_KMS  # Gyr
        return {"x": x, "velocity": v, "mass": np.full(len(x), 4e10 / len(x)) / UNIT_MASS,
                "birth_time": 8 / KPC_KMS - age}  # fmt: skip

    return Spec(
        ncpu=8,
        levelmin=5,
        levelmax=8,
        boxlen=BOX,
        fields=["density", "velocity_x", "velocity_y", "velocity_z", "pressure", "metallicity"],
        refine=refine,
        values=values,
        particles=stars,
        units=UNITS,
        time=8 / KPC_KMS,
        gamma=5 / 3,
    )


UNITS = 1e3 * PC, 1.6726e-24 / 0.76, 1e3 * PC / 1e5  # kpc, one atom of H per cm3, km/s
UNIT_MASS = UNITS[1] * UNITS[0] ** 3 / MSUN
KINDS = {"tube": _tube, "vortex": _vortex, "galaxy": _galaxy}


def write(kind, folder="."):
    """Write a sample output into ``folder/kind`` and return its path. One already there is kept."""
    if kind not in KINDS:
        raise ValueError(f"unknown sample {kind!r}; choose from {', '.join(KINDS)}")
    folder = Path(folder).expanduser() / kind
    path = folder / "output_00001"
    if (path / "info_00001.txt").exists():
        return path
    folder.mkdir(parents=True, exist_ok=True)
    return write_ramses(folder, KINDS[kind]())[0]
