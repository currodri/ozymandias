"""HaloMaker ``tree_bricks`` files, for dark matter or stars.

A Fortran file: 6 header records, then for each halo its particle count, the particle
identifiers and 12 records of properties. Builds for stars add 4 records of particle
properties, and builds for zoom simulations 1 flag of contamination.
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


def read(path, ds=None, positions=None, name=None):
    """Halos of a brick file, or galaxies if it was made for stars.

    HaloMaker counts positions from the centre of the box. With ``ds``, the matching output, they become
    code lengths from its corner. Versions differ in the unit: ``positions`` is "Mpc" or "box"
    (fractions of the box), and needed when the numbers do not tell.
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
    each = (len(start) - HEADER) // n if n else 2 + PROPERTIES
    extra = each - 2 - PROPERTIES
    if HEADER + n * each != len(start) or extra not in (0, 1, STARS, STARS + 1):
        raise ValueError(f"{path}: {len(start)} records do not fit {n} halos in a known layout")
    stars, flag = extra >= STARS, extra % STARS == 1
    first = HEADER + np.arange(n) * each  # record of each particle count
    skip = 2 + (STARS if stars else 0)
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
            return rows if factor == 1 else rows * factor

        columns[column] = Column(values, unit)
    if flag:
        columns["contaminated"] = Column(lambda: block(PROPERTIES, 1)[:, 0])
    _place(columns, ds, positions, path)

    kinds = {"particles": 1}
    if stars:
        kinds |= {"mass": 2, "age": 3, "metallicity": 4, "identifiers": 5}
    members = {
        kind: lambda i, r=r, whole=kind in ("particles", "identifiers"): get(first[i] + r, whole)
        for kind, r in kinds.items()
    }
    label = name or ("galaxies" if stars else "halos")
    registry = ds.units if ds is not None else unyt.UnitRegistry()
    info = dict(particles=nbodies, particle_mass=mass, scale_factor=aexp, omega_matter=omega, age=age,
                halos=halos, subhalos=subs)  # fmt: skip
    return Catalog(path, "halomaker", {label: Table(label, n, columns, registry, members)}, info)


def _place(columns, ds, positions, path):
    """Positions as code lengths from the corner of the box of ``ds``."""
    if positions not in (None, "Mpc", "box"):
        raise ValueError("positions is 'Mpc' or 'box'")
    given = columns["position"].read
    if ds is None:
        unit = "Mpc" if positions == "Mpc" else None
        columns["position"] = Column((lambda: given() * MPC) if unit else given, unit)
        return
    if positions is None:
        if np.abs(given()).max(initial=0.0) <= 0.5:
            raise ValueError(
                f"{path}: the positions may be fractions of the box or Mpc; pass positions='box' or 'Mpc'"
            )
        positions = "Mpc"
    width = ds.meta.width
    scale = width if positions == "box" else ds.quantity(MPC, "Mpc").to_value("code_length")
    columns["position"] = Column(lambda: 0.5 * width + given() * scale, "code_length")
