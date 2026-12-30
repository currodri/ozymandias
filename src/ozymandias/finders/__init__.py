"""Halo and galaxy finders that work on any table of particles or cells."""

import numpy as np

from ..catalog.core import Catalog, Column, Table
from .cosmology import Cosmology
from .density import Octree, densities
from .fof import friends
from .links import link_halos
from .peaks import adaptahop
from .properties import Background, measure

__all__ = ["HALOMAKER", "find_halos", "link_halos"]

METHODS = ("MSM", "DPM", "BHM", "HOP", "FOF")
HALOMAKER = dict(precision="f4", lone_halo=False)  # settings that repeat what HaloMaker does for dark matter
_UNITS = {
    "mass": (1e11, "Msun"),
    "velocity": (1, "km/s"),
    "angular_momentum": (1e11, "Msun*Mpc*km/s"),
    "kinetic_energy": (1e11, "Msun*km**2/s**2"),
    "potential_energy": (1e11, "Msun*km**2/s**2"),
    "spin": (1, None),
    "virial_mass": (1e11, "Msun"),
    "virial_velocity": (1, "km/s"),
}


def find_halos(table, method="MSM", mass="mass", velocity=("velocity_x", "velocity_y", "velocity_z"),
               identity="identity", reference=None, overdensity="tophat", threshold=80.0, members=20,
               neighbours=20, hops=16, fudge=4.0, peak=1.0, smallest=0.0, lone_halo=True, linking=0.2,
               center="mass", softening=0.0, previous=None, precision="f8", threads=None):  # fmt: skip
    """Halos, or galaxies, among the particles of ``table``, as a catalogue with one table ``halos``.

    ``method`` is AdaptaHOP with a choice of subhalos ("MSM", "DPM", "BHM", or "HOP" for none), or "FOF".
    ``mass`` and ``velocity`` are fields or expressions; ``identity`` is the field that names particles.

    ``reference`` is the density that ``threshold`` and ``overdensity`` multiply, the mean of all matter
    if not given. ``threshold`` is the least density of a halo particle, or "bryan-norman".
    ``overdensity`` is the mean density inside the virial radius where the virial theorem does not
    settle it: a number, "tophat" or "bryan-norman". An output that is not cosmological needs numbers.

    ``members`` is the least number of particles. ``neighbours``, ``hops``, ``fudge``, ``peak``,
    ``smallest`` (a length) and ``lone_halo`` are explained in ``adaptahop``. For "FOF", ``linking`` is the
    linking length in units of the mean separation of the lightest particles.

    ``center`` is "mass", "density" or "shrinking"; see ``measure``. ``softening`` is a length.
    ``previous`` is the catalogue of the previous output, for "BHM". ``precision`` is that of the
    positions and densities; ``**HALOMAKER`` gives what HaloMaker finds in dark matter.
    """
    if method not in METHODS:
        raise ValueError(f"method is one of {', '.join(METHODS)}")
    if precision not in ("f4", "f8"):
        raise ValueError("precision is 'f4' or 'f8'")
    ds = table.ds
    meta = ds.meta
    if meta.ndim != 3:
        raise ValueError("halos need a 3D output")
    threads = threads or table.threads
    cosmology = Cosmology.of(ds)

    def number(value, unit):
        if value is None:
            return None
        return float(ds.quantity(np.asarray(value[0], float), value[1]).to_value(unit)
                     if isinstance(value, tuple) else ds.quantity(value.to_value(unit), unit).v)  # fmt: skip

    density = number(reference, "1e11*Msun/Mpc**3") if reference is not None else None
    if density is None:
        if cosmology is None:
            raise ValueError(
                "this output is not cosmological: give the reference density, such as (200, 'Msun/kpc**3')"
            )
        density = cosmology.matter
    background = Background(
        density, _contrast(overdensity, cosmology, density, 1.0), cosmology.hubble if cosmology else 0.0
    )
    threshold = _contrast(threshold, cosmology, density, 1 / 3)

    m = np.array(table.eval(mass, "Msun"), float) / 1e11
    if m.shape != (len(table),) or not np.all(m > 0):
        raise ValueError(f"{mass!r} must be a positive mass for every particle")
    ids = np.asarray(table.raw(identity)).astype(np.int64) if identity in table else np.arange(len(table))
    unit = float(ds.quantity(1.0, "code_length").to_value("Mpc"))
    raw = np.stack([np.asarray(table._coordinate(a), float) for a in "xyz"], axis=1)
    width = meta.width
    periodic = np.asarray(meta.periodic)
    middle = 0.5 * width
    # AdaptaHOP breaks ties by the order of the particles, so give it one that does not depend on the files
    by = np.argsort(ids, kind="stable")
    edge = float(width.max())
    x = _scaled(raw[by], width, edge, periodic, np.dtype(precision))
    size = np.where(periodic, width / edge, np.inf)
    contrast = m[by] / (density * (edge * unit) ** 3)
    smallest = float(ds.length(smallest)) / edge
    if method == "FOF":
        separation = (m.min() / m.sum() * np.prod(width / edge)) ** (1 / 3)
        found = friends(x, linking * separation, size, members, threads)
        if center == "density" and len(found):
            found.density = _density(x, contrast, size, neighbours, threads)
    else:
        past = _past(previous, ids[by]) if method == "BHM" and previous is not None else None
        found = adaptahop(x, contrast, size, None, method, neighbours, hops, threshold, members, fudge, peak,
                          smallest, lone_halo, past, threads)  # fmt: skip
    v = [
        np.asarray(table.eval(c, "km/s"), float)
        for c in ([velocity] if isinstance(velocity, str) else velocity)
    ]
    v = v[0] if len(v) == 1 else np.stack(v, axis=1)
    lengths = np.where(periodic, width * unit, np.inf)
    columns, start, member = measure(
        found.owner, len(found), (raw[by] - middle) * unit, v[by], m[by], lengths, background, center,
        found.density, float(ds.length(softening)) * unit, threads,
    )  # fmt: skip
    return _catalogue(ds, table, found, columns, start, by[member], ids, m, middle, unit, method)


def _contrast(value, cosmology, density, bryan_norman):
    if not isinstance(value, str):
        return float(value)
    if cosmology is None:
        raise ValueError(f"{value!r} needs a cosmological output; give a number")
    if value == "tophat":
        return cosmology.tophat() * cosmology.matter / density
    if value == "bryan-norman":
        return bryan_norman * cosmology.bryan_norman() * cosmology.critical / density
    raise ValueError("a density contrast is a number, 'tophat' or 'bryan-norman'")


def _scaled(x, width, edge, periodic, kind):
    """Positions from the middle of the box in units of its edge, rounded as HaloMaker rounds them."""
    T = kind.type
    y = (x / edge).astype(kind) - (0.5 * width / edge).astype(kind)
    half = (0.5 * width / edge).astype(kind)
    out = (y < -half) | (y >= half)
    if np.any(out & periodic):
        y = np.where(out & periodic, y - np.floor(y + half) * T(1), y).astype(kind)
    return y


def _density(x, mass, size, neighbours, threads):
    edge = 1.0 if np.isfinite(size).all() else 2.0 * float(np.abs(x).max()) * (1 + 1e-6)
    tree = Octree(x, edge, threads)
    neighbours = min(neighbours, len(x) - 1)
    found, _, _ = densities(tree, mass[tree.order].astype(x.dtype), size, neighbours, 1, np.inf, threads)
    out = np.empty_like(found)
    out[tree.order] = found
    return out


def _past(previous, ids):
    """(object in the previous catalogue of each particle or -1, level of each object)."""
    halos = previous.halos
    parts = [halos.members(i, "particles") for i in range(len(halos))]
    level = np.asarray(halos.raw("level"))
    if not parts:
        return np.full(len(ids), -1), level
    old = np.concatenate(parts)
    owner = np.repeat(np.arange(len(parts)), [len(p) for p in parts])
    by = np.argsort(old)
    at = np.minimum(np.searchsorted(old[by], ids), len(old) - 1)
    return np.where(old[by][at] == ids, owner[by][at], -1), level


def _catalogue(ds, table, found, columns, start, rows, ids, mass, middle, unit, method):
    n = len(found)
    out = {"ID": Column(lambda: np.arange(1, n + 1)), "npart": Column(lambda: np.diff(start))}
    host = np.arange(n)
    after = found.daughter.copy()  # the next subhalo in a walk through all those of a halo
    for i in range(n):  # mothers come before their daughters
        if found.mother[i] >= 0:
            host[i] = host[found.mother[i]]
        k = i
        while after[i] < 0 and found.level[k] > 1:
            after[i], k = found.sister[k], found.mother[k]
    # Numbers of objects count from 1, as in HaloMaker
    links = {
        "level": found.level,
        "host": host + 1,
        "hostsub": found.mother + 1,
        "nsub": np.bincount(found.mother[found.mother >= 0], minlength=n),
        "nextsub": np.where(after >= 0, after + 1, -1),
    }
    for name, values in links.items():
        out[name] = Column(lambda values=values: values)
    for name, values in columns.items():
        if name == "position":
            x = (values / unit + middle) % np.where(ds.meta.periodic, ds.meta.width, np.inf)
            out[name] = Column(lambda x=x: x, "code_length")
        elif name in ("radius", "axes", "virial_radius"):
            out[name] = Column(lambda values=values: values / unit, "code_length")
        else:
            factor, u = _UNITS[name]
            out[name] = Column(lambda values=values, factor=factor: values * factor, u)
    light = mass.min() if len(mass) else 0.0
    if len(mass) and mass.max() > light * 1.00001:
        # Objects with a heavier particle, or in a halo with one
        heavy = np.bincount(np.repeat(np.arange(n), np.diff(start)), mass[rows] > light * 1.00001, n) > 0
        whole = np.zeros(n, bool)
        np.logical_or.at(whole, host, heavy)
        out["contaminated"] = Column(lambda: whole[host])
    members = {
        "particles": lambda i: ids[rows[start[i] : start[i + 1]]],
        "rows": lambda i: rows[start[i] : start[i + 1]],
    }
    info = dict(method=method, particles=len(ids), halos=found.halos, subhalos=n - found.halos)
    if "aexp" in ds.meta.params:
        info["scale_factor"] = float(ds.meta.params["aexp"])
    return Catalog(None, "ozymandias", {"halos": Table("halos", n, out, ds.units, members)}, info)
