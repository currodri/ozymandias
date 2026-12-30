"""Physical dimensions as exponents of mass, length, time, temperature, angle.

Calculations run in one coherent system: code mass, length and time, plus kelvin.
Every unit therefore reduces to a factor and a dimension.
"""

from fractions import Fraction

import unyt
from unyt import dimensions as ud

_BASES = (ud.mass, ud.length, ud.time, ud.temperature)
NONE = (Fraction(0),) * len(_BASES)


class UnitError(ValueError):
    """An expression combines incompatible units."""


def dimension(unit):
    out = [Fraction(0)] * len(_BASES)
    for base, power in unit.dimensions.as_powers_dict().items():
        if base in _BASES:
            out[_BASES.index(base)] = Fraction(str(power)).limit_denominator(24)
        elif base not in (1, ud.angle):
            raise UnitError(f"unit {unit} uses {base}, which is not supported")
    return tuple(out)


def multiply(a, b, sign=1):
    return tuple(x + sign * y for x, y in zip(a, b, strict=True))


def power(a, n):
    n = Fraction(n).limit_denominator(24)
    return tuple(x * n for x in a)


class System:
    """Converts units to and from the coherent code system of one dataset."""

    def __init__(self, registry):
        self.registry = registry
        names = ("code_mass", "code_length", "code_time", "K")
        self._base = [float(unyt.Unit(n, registry=registry).base_value) for n in names]

    def _scale(self, dim):
        out = 1.0
        for base, exponent in zip(self._base, dim, strict=True):
            out *= base ** float(exponent)
        return out

    def factor(self, text):
        """(value of one ``text`` in coherent units, dimension)."""
        try:
            unit = unyt.Unit(text or "dimensionless", registry=self.registry)
        except (unyt.exceptions.UnitParseError, unyt.exceptions.UnitsNotReducible) as error:
            raise UnitError(f"unknown unit {text!r}") from error
        if unit.base_offset:
            raise UnitError(f"{text!r} has a shifted zero point; use an absolute unit such as K")
        dim = dimension(unit)
        value = float(unit.base_value) / self._scale(dim)
        return (1.0 if abs(value - 1) < 1e-12 else value), dim

    def name(self, dim):
        """Unit string for a dimension, in code units."""
        names = ("code_mass", "code_length", "code_time", "K")
        parts = [f"{n}**({e})" if e != 1 else n for n, e in zip(names, dim, strict=True) if e]
        return "*".join(parts) or "dimensionless"
