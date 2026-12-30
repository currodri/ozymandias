"""Properties of halos from their particles, with the definitions of HaloMaker.

Lengths are in Mpc, velocities in km/s and masses in 1e11 Msun, all physical.
"""

from dataclasses import dataclass

import numpy as np
from numba import njit

from ..parallel import thread_map
from .peaks import _cuts

_JIT = dict(cache=True, nogil=True, error_model="numpy")
G = 430.0917270  # (km/s)**2 Mpc / (1e11 Msun)
SHELLS = 1000
PAIRS = 1000  # below this number of particles the potential energy is summed over pairs

NAMES = ("mass", "position", "velocity", "angular_momentum", "radius", "axes", "kinetic_energy",
         "potential_energy", "spin", "virial_radius", "virial_mass", "virial_velocity")  # fmt: skip
_WIDTH = (1, 3, 3, 3, 1, 3, 1, 1, 1, 1, 1, 1)


@dataclass(frozen=True)
class Background:
    """What the properties need to know of the universe, in the units above."""

    density: float  # that virial_density multiplies
    overdensity: float
    hubble: float = 0.0  # km/s/Mpc; 0 without expansion


@njit(**_JIT)
def _wrap(d, size):
    return d - size * np.floor(d / size + 0.5) if size < np.inf else d


@njit(**_JIT)
def _elliptic(x, y, z):
    """Carlson's integral R_F."""
    while True:
        a, b, c = np.sqrt(x), np.sqrt(y), np.sqrt(z)
        s = a * (b + c) + b * c
        x, y, z = 0.25 * (x + s), 0.25 * (y + s), 0.25 * (z + s)
        mean = (x + y + z) / 3
        a, b, c = 1 - x / mean, 1 - y / mean, 1 - z / mean
        if max(abs(a), abs(b), abs(c)) < 2e-3:
            e2, e3 = a * b - c * c, a * b * c
            return (1 + (e2 / 24 - 0.1 - 3 * e3 / 44) * e2 + e3 / 14) / np.sqrt(mean)


@njit(**_JIT)
def _spline(r, h):
    """Potential of a unit mass softened over a radius 2 h, without G and sign."""
    u = r / h
    if u >= 2:
        return 1 / r
    if u <= 1:
        return (1.4 - 2 * u**2 * (1 / 3 - 3 * u**2 / 20 + u**3 / 20)) / h
    return (-1 / (15 * u) + 1.6 - u**2 * (4 / 3 - u + 0.3 * u**2 - u**3 / 30)) / h


@njit(**_JIT)
def _center(d, m, density, size, mode):
    """Row of the central particle; ``d`` are offsets from the first particle.

    Mode 0: closest to the centre of mass; 1: densest; 2: closest to the centre of shrinking spheres.
    """
    if mode == 1:
        return int(np.argmax(density))
    n = len(d)
    c = np.zeros(3)
    for i in range(n):
        for k in range(3):
            c[k] += m[i] * d[i, k]
    c /= m.sum()
    best, low, high = 0, np.inf, 0.0
    for i in range(n):
        r2 = (d[i, 0] - c[0]) ** 2 + (d[i, 1] - c[1]) ** 2 + (d[i, 2] - c[2]) ** 2
        high = max(high, r2)
        if r2 < low:
            best, low = i, r2
    if mode == 0:
        return best
    r2max = high * 0.81
    while r2max > high * 0.81e-8:
        new, mass, low = np.zeros(3), 0.0, np.inf
        for i in range(n):
            r2 = (d[i, 0] - c[0]) ** 2 + (d[i, 1] - c[1]) ** 2 + (d[i, 2] - c[2]) ** 2
            if r2 < r2max:
                mass += m[i]
                for k in range(3):
                    new[k] += m[i] * d[i, k]
        if mass == 0:  # the last particles left the sphere together
            break
        c = new / mass
        for i in range(n):
            r2 = (d[i, 0] - c[0]) ** 2 + (d[i, 1] - c[1]) ** 2 + (d[i, 2] - c[2]) ** 2
            if r2 < low:
                best, low = i, r2
        r2max *= 0.81
    return best


@njit(**_JIT)
def _virial(shells, step, density):
    """(radius, mass) of the virialised part, given mass, kinetic and potential energy inside each shell.

    The outermost shell inside which |2 K + W| < 0.2 |K + W|, or the one that is closest. If that is
    not close, or less dense than ``density``, the outermost shell inside which the mean is that dense.
    """
    mass, kinetic, potential = shells
    n = len(mass)
    total = mass[n - 1]
    volume = 4 / 3 * np.pi
    i = n - 1
    while i > 0 and not mass[i - 1] < mass[i]:
        i -= 1
    outer = i
    found, m, old, now = outer, total, 1.0, 1.0
    for i in range(n - 1, -1, -1):
        energy = kinetic[i] + potential[i]
        if energy >= 0:
            continue
        now = abs((2 * kinetic[i] + potential[i]) / energy)
        if now < old:
            m, found, old = mass[i], min(outer, i), now
            if now <= 0.2:
                break
    if now > 0.2 or m < density * volume * (found * step) ** 3:
        found = 0
        for i in range(n - 1, 0, -1):
            if mass[i] >= density * volume * (i * step) ** 3 and mass[i - 1] < total:
                found = i
                break
        m = mass[found]
    return found * step, m


@njit(**_JIT)
def _measure(x, v, mass, density, size, start, member, a, b, mode, soft, hubble, virial, out):
    for h in range(a, b):
        rows = member[start[h] : start[h + 1]]
        n = len(rows)
        m = np.empty(n)
        d, u = np.empty((n, 3)), np.empty((n, 3))
        rho = np.zeros(n if mode == 1 else 0)
        for i in range(n):
            m[i] = mass[rows[i]]
            if mode == 1:
                rho[i] = density[rows[i]]
            for k in range(3):
                d[i, k] = _wrap(float(x[rows[i], k]) - float(x[rows[0], k]), size[k])
                u[i, k] = v[rows[i], k]
        total = m.sum()
        c = _center(d, m, rho, size, mode)
        middle = d[c].copy()
        bulk = np.zeros(3)
        for i in range(n):
            for k in range(3):
                bulk[k] += m[i] * u[i, k]
        bulk /= total
        spin, shape = np.zeros(3), np.zeros((3, 3))
        far = kinetic = 0.0
        for i in range(n):
            for k in range(3):
                d[i, k] -= middle[k]
                u[i, k] -= bulk[k]
            for k in range(3):
                p, q = (k + 1) % 3, (k + 2) % 3
                spin[k] += m[i] * (d[i, p] * u[i, q] - d[i, q] * u[i, p])
                for j in range(3):
                    shape[k, j] += m[i] * d[i, k] * d[i, j]
            far = max(far, d[i, 0] ** 2 + d[i, 1] ** 2 + d[i, 2] ** 2)
            for k in range(3):
                u[i, k] += hubble * d[i, k]
                kinetic += 0.5 * m[i] * u[i, k] ** 2
        far = np.sqrt(far)
        o = out[h]
        o[0], o[1:4], o[4:7], o[7:10], o[10] = total, middle, bulk, spin, far
        o[14] = kinetic
        if far == 0:  # one particle, or all at one place
            continue
        values, vectors = np.linalg.eigh(shape / total)
        axes = np.sqrt(np.maximum(values[::-1], (1e-6 * far) ** 2))
        vectors = np.ascontiguousarray(vectors[:, ::-1])
        o[11:14] = axes
        ellipsoid = -0.3 * G * _elliptic(axes[0] ** 2, axes[1] ** 2, axes[2] ** 2)
        potential = 0.0
        if n < PAIRS:
            for i in range(n):
                for j in range(i + 1, n):
                    r = np.sqrt(
                        (d[i, 0] - d[j, 0]) ** 2 + (d[i, 1] - d[j, 1]) ** 2 + (d[i, 2] - d[j, 2]) ** 2
                    )
                    if soft > 0:
                        potential -= G * m[i] * m[j] * _spline(r, soft)
                    elif r > 0:
                        potential -= G * m[i] * m[j] / r
        else:
            potential = ellipsoid * total**2
        o[15] = potential
        o[16] = np.sqrt((spin**2).sum()) * np.sqrt(abs(kinetic + potential)) / total**2.5 / G
        # Concentric ellipsoids of the shape of the halo
        r = np.empty(n)
        for i in range(n):
            s = 0.0
            for k in range(3):
                s += (
                    (d[i, 0] * vectors[0, k] + d[i, 1] * vectors[1, k] + d[i, 2] * vectors[2, k]) / axes[k]
                ) ** 2
            r[i] = np.sqrt(s)
        largest = r.max() * 1.01
        shells = np.zeros((3, SHELLS))
        for i in range(n):
            s = int(r[i] / largest * SHELLS)
            shells[0, s] += m[i]
            shells[1, s] += 0.5 * m[i] * (u[i, 0] ** 2 + u[i, 1] ** 2 + u[i, 2] ** 2)
        for s in range(1, SHELLS):
            shells[0, s] += shells[0, s - 1]
            shells[1, s] += shells[1, s - 1]
        shells[2] = shells[0] ** 2 * (potential / shells[0, SHELLS - 1] ** 2)
        mean = (axes[0] * axes[1] * axes[2]) ** (1 / 3) * largest
        radius, inside = _virial(shells, mean / (SHELLS - 1), virial)
        if radius > 0 and inside > 0:
            radius = min(radius, far)
            o[17], o[18] = radius, inside
            o[19] = np.sqrt(G * inside / radius)


CENTERS = ("mass", "density", "shrinking")


def measure(
    owner, objects, x, v, mass, size, background, center="mass", density=None, softening=0.0, threads=None
):
    """(properties by name, start of each object in the list of members, members).

    ``center`` is the particle closest to the centre of mass, the densest one, or the one that
    shrinking spheres lead to. ``softening`` is the length that rounds off the potential of pairs.
    What cannot be defined, such as the virial radius of an object without one, is NaN.
    """
    if center not in CENTERS:
        raise ValueError(f"center is one of {', '.join(CENTERS)}")
    mode = CENTERS.index(center)
    if mode == 1 and density is None:
        raise ValueError("center='density' needs the density of the particles")
    inside = np.flatnonzero(owner >= 0)
    member = inside[np.argsort(owner[inside], kind="stable")]
    start = np.concatenate([[0], np.cumsum(np.bincount(owner[inside], minlength=objects))])
    out = np.full((objects, sum(_WIDTH)), np.nan)
    size = np.broadcast_to(np.asarray(size, float), 3)
    density = np.zeros(1) if density is None else density
    n = np.diff(start).astype(float)
    cost = np.where(n < PAIRS, n * n / 20, 0) + n * (200 if mode == 2 else 1) + 100
    virial = background.density * background.overdensity

    def work(rows):
        _measure(
            x, v, mass, density, size, start, member, *rows, mode, softening, background.hubble, virial, out
        )

    thread_map(work, _cuts(cost, 128) if objects else [], threads)
    if objects:
        out[:, 1:4] += x[member[start[:-1]]]
    edges = np.cumsum((0, *_WIDTH))
    columns = {
        name: out[:, a] if w == 1 else out[:, a : a + w]
        for name, a, w in zip(NAMES, edges, _WIDTH, strict=False)
    }
    return columns, start, member
