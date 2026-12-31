"""Split a RAMSES ``cooling_XXXXX.out`` file into tables that ``interp()`` can read.

    python convert_cooling.py cooling_00017.out FOLDER

All values are log10, except mu: density in 1/cm**3, T/mu in K, rates in erg cm**3/s (Compton: erg/s).
Most versions of RAMSES also store e, HI, HII, HeI, HeII and HeIII; they are written per hydrogen nucleus.
"""

import sys
from pathlib import Path

import numpy as np

NAMES = ["cool", "heat", "cool_com", "heat_com", "metal", "cool_prime", "heat_prime", "cool_com_prime",
         "heat_com_prime", "metal_prime", "mu"]  # fmt: skip
SPECIES = ["electrons", "HI", "HII", "HeI", "HeII", "HeIII"]


def convert(source, folder):
    data = Path(source).read_bytes()
    at = 0

    def record(kind):
        nonlocal at
        size = int(np.frombuffer(data, "<i4", 1, at)[0])
        values = np.frombuffer(data, kind, size // np.dtype(kind).itemsize, at + 4)
        if int(np.frombuffer(data, "<i4", 1, at + 4 + size)[0]) != size:
            raise ValueError(f"{source} is not a RAMSES cooling table")
        at += size + 8
        return values

    n1, n2 = record("<i4")
    density, temperature = record("<f8"), record("<f8")
    if (len(density), len(temperature)) != (n1, n2):
        raise ValueError(f"{source} is not a RAMSES cooling table")
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    for name in NAMES:
        values = record("<f8").reshape(n1, n2, order="F")
        np.savez(folder / f"{name}.npz", axis0=density, axis1=temperature, values=values)
    if at < len(data):
        species = record("<f8").reshape(n1, n2, 6, order="F") - density[:, None, None]
        for i, name in enumerate(SPECIES):
            np.savez(folder / f"{name}.npz", axis0=density, axis1=temperature, values=species[:, :, i])


if __name__ == "__main__":
    convert(*sys.argv[1:])
