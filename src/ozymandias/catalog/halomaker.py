"""HaloMaker ``tree_bricks`` files, for dark matter or stars.

A Fortran file: 6 header records, then for each halo its particle count, the particle
identifiers and 12 records of properties. Files cleaned for speed lack the identifiers.
Builds for stars add 4 records of particle properties, and builds for zoom simulations 1
flag of contamination.
"""

import numpy as np
import unyt
from numba import njit

from .core import Catalog, Column, Table

MPC = 3.08e24 / 3.0856775814913673e24  # HaloMaker's megaparsec
HEADER, PROPERTIES, STARS = 6, 12, 4

# record of the halo, position in it, and what the number is
_COLUMNS = {
    "ID": (0, 0, 1, None),
    "timestep": (1, 0, 1, None),
    "level": (2, 0, 1, None),
    "host": (2, 1, 1, None),
    "hostsub": (2, 2, 1, None),
    "nsub": (2, 3, 1, None),
    "nextsub": (2, 4, 1, None),
    "mass": (3, 0, 1e11, "Msun"),
    "position": (4, slice(3), 1, None),
    "velocity": (5, slice(3), 1, "km/s"),
    "angular_momentum": (6, slice(3), 1e11 * MPC, "Msun*Mpc*km/s"),
    "radius": (7, 0, MPC, "Mpc"),
    "axes": (7, slice(1, 4), MPC, "Mpc"),
    "kinetic_energy": (8, 0, 1e11, "Msun*km**2/s**2"),
    "potential_energy": (8, 1, 1e11, "Msun*km**2/s**2"),
    "total_energy": (8, 2, 1e11, "Msun*km**2/s**2"),
    "spin": (9, 0, 1, None),
    "virial_radius": (10, 0, MPC, "Mpc"),
    "virial_mass": (10, 1, 1e11, "Msun"),
    "virial_temperature": (10, 2, 1, "K"),
    "virial_velocity": (10, 3, 1, "km/s"),
    "profile_density": (11, 0, 1e11 / MPC**3, "Msun/Mpc**3"),
    "profile_radius": (11, 1, MPC, "Mpc"),
}
_NUMBERS = (1, 1, 5, 1, 3, 3, 3, 4, 3, 1, 4, 2)  # in each of the 12 records


@njit(cache=True)
def _scan(words, start, size):
    """Position and length in bytes of each record; the last length is -1 in a broken file."""
    count, at = 0, 0
    while at < len(words):
        n = words[at]
        end = at + 1 + n // 4
        if n < 0 or n % 4 or end >= len(words) or words[end] != n:
            size[count] = -1
            return count + 1
        start[count], size[count] = at + 1, n
        count += 1
        at = end + 1
    return count


def _records(path):
    if path.stat().st_size % 4 or path.stat().st_size < 8:
        return None
    words = np.memmap(path, np.int32, "r")
    start, size = np.empty(len(words) // 2, np.int64), np.empty(len(words) // 2, np.int64)
    count = _scan(words, start, size)
    return None if size[count - 1] < 0 else (words, start[:count], size[:count])


def _layout(start, size, n, path):
    """(records per halo, records before its properties, for stars, with flag)."""
    many = len(start) - HEADER
    for skip in (2, 1, 2 + STARS):  # 1: files cleaned of their particle lists
        for flag in (False, True):
            each = skip + PROPERTIES + flag
            if many != n * each:
                continue
            levels = HEADER + np.arange(n) * each + skip + 2
            if np.all(size[levels] == 20) and np.all(size[levels + 2] == size[levels + 3]):
                return each, skip, skip > 2, flag
    raise ValueError(f"{path}: {len(start)} records do not fit {n} halos in a known layout")


def recognise(path):
    with open(path, "rb") as f:
        head = np.frombuffer(f.read(12), np.int32)
        if len(head) < 3 or head[0] != 4 or head[2] != 4 or head[1] < 0:
            return False
        # Four reals of the same precision, then the numbers of halos and subhalos
        size = np.frombuffer(f.read(4), np.int32)
        if len(size) == 0 or size[0] not in (4, 8):
            return False
        f.seek(12 + 4 * (int(size[0]) + 8))
        return f.read(4) == np.int32(8).tobytes()


def read(path, ds=None, lengths=None, name=None):
    """Halos of a brick file, or galaxies if it was made for stars or its name says "star".

    HaloMaker takes lengths to be in Mpc, but some versions were fed positions as fractions of the box.
    ``lengths`` says which: "Mpc", or "box" together with ``ds``, the matching output. It is needed when the
    positions do not tell. For "box", lengths become code lengths, and the energies, velocities,
    temperatures and spins that HaloMaker derived from lengths in the wrong unit are corrected.

    HaloMaker counts positions from the centre of the box; with ``ds`` they are counted from its corner.
    """
    found = _records(path)
    if found is None:
        raise ValueError(f"{path} is not a complete HaloMaker file")
    words, start, size = found

    def get(record, whole=False):
        part = words[start[record] : start[record] + size[record] // 4]
        return np.array(part if whole else part.view(np.float32 if size[record] == 4 else np.float64))

    nbodies = int(words[start[0]])
    mass, aexp, omega, age = (float(get(k)[0]) for k in range(1, 5))
    halos, subs = (int(v) for v in words[start[5] : start[5] + 2])
    n = halos + subs
    each, skip, stars, flag = _layout(start, size, n, path)
    first = HEADER + np.arange(n) * each  # record of each particle count
    columns = {"npart": Column(lambda: words[start[first]])}

    def block(record, numbers):
        at = first + skip + record
        if n == 0:
            return np.empty((0, numbers))
        if np.any(size[at] != size[at[0]]):
            raise ValueError(f"{path}: record {record} changes length between halos")
        wide = int(size[at[0]]) // 4
        rows = words[start[at][:, None] + np.arange(wide)]
        if record < 3 or record == PROPERTIES:
            return rows
        return np.ascontiguousarray(rows).view(np.float32 if wide == numbers else np.float64)

    for column, (record, part, factor, unit) in _COLUMNS.items():
        numbers = _NUMBERS[record]

        def values(record=record, part=part, factor=factor, numbers=numbers):
            rows = block(record, numbers)[:, part]
            return rows if factor == 1 else rows.astype(float) * factor  # float32 may overflow

        columns[column] = Column(values, unit)
    if flag:
        columns["contaminated"] = Column(lambda: block(PROPERTIES, 1)[:, 0])
    _lengths(columns, ds, lengths, path)

    kinds = {"particles": 1} if skip > 1 else {}
    if stars:
        kinds |= {"mass": 2, "age": 3, "metallicity": 4, "identifiers": 5}
    members = {
        kind: lambda i, r=r, whole=kind in ("particles", "identifiers"): get(first[i] + r, whole)
        for kind, r in kinds.items()
    }
    label = name or ("galaxies" if stars or "star" in path.name.lower() else "halos")
    registry = ds.units if ds is not None else unyt.UnitRegistry()
    info = dict(particles=nbodies, particle_mass=mass, scale_factor=aexp, omega_matter=omega, age=age,
                halos=halos, subhalos=subs)  # fmt: skip
    return Catalog(path, "halomaker", {label: Table(label, n, columns, registry, members)}, info)


LENGTHS = ("position", "radius", "axes", "virial_radius", "profile_radius")


def _lengths(columns, ds, lengths, path):
    """Settle the unit of length, and what HaloMaker derived with it."""
    if lengths not in (None, "Mpc", "box"):
        raise ValueError("lengths is 'Mpc' or 'box'")
    x = columns["position"].read()
    if lengths is None:
        if len(x) and np.abs(x).max() <= 0.5:
            raise ValueError(
                f"{path}: lengths may be in Mpc or fractions of the box; pass lengths='Mpc', "
                "or lengths='box' and the output as ds"
            )
        lengths = "Mpc"
    if lengths == "Mpc":
        columns["position"] = Column(lambda: x * MPC, "Mpc")
        if ds is not None:
            scale = ds.quantity(MPC, "Mpc").to_value("code_length")
            columns["position"] = Column(lambda: 0.5 * ds.meta.width + x * scale, "code_length")
        return
    if ds is None:
        raise ValueError("lengths='box' needs the matching output as ds")
    width = ds.meta.width
    if np.any(width != width[0]):
        raise ValueError("lengths='box' needs a cubic box")
    size = float(ds.quantity(width[0], "code_length").to_value("Mpc"))
    for name in LENGTHS:
        read = columns[name].read
        columns[name] = Column(lambda read=read: read() * (width[0] / MPC), "code_length")
    columns["position"] = Column(lambda: (0.5 + x) * width, "code_length")
    rescale(columns, size)


def rescale(columns, size):
    """Correct what HaloMaker derived from lengths given as fractions of a box of ``size`` Mpc, which
    is one number or one per halo."""
    old = dict(columns)

    def change(name, factor):
        def values(read=columns[name].read if name in columns else None):
            x = read()
            return x * (factor[:, None] if x.ndim == 2 and np.ndim(factor) else factor)

        if name in columns:
            columns[name] = Column(values, old[name].unit)

    change("angular_momentum", size / MPC)
    change("profile_density", (MPC / size) ** 3)
    wrong = size / MPC  # HaloMaker's numbers are for a box of 1 of its Mpc
    change("virial_velocity", wrong**-0.5)
    change("virial_temperature", 1 / wrong)
    change("potential_energy", 1 / wrong)
    kinetic, energy = old["kinetic_energy"], old["total_energy"]

    def total():
        return kinetic.read() + columns["potential_energy"].read()

    def spin():  # proportional to length * |energy|**0.5
        with np.errstate(divide="ignore", invalid="ignore"):
            return old["spin"].read() * wrong * np.sqrt(np.abs(total() / energy.read()))

    columns["total_energy"], columns["spin"] = Column(total, energy.unit), Column(spin)
