"""The background universe of an output: densities, expansion rate and virial overdensities."""

from dataclasses import dataclass

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

from .properties import G


@dataclass(frozen=True)
class Cosmology:
    """At scale factor ``a``; densities in 1e11 Msun / Mpc**3 and rates in km/s/Mpc, physical."""

    a: float
    h0: float
    omega_m: float
    omega_l: float

    @classmethod
    def of(cls, ds):
        """The cosmology in the header of an output, or None if it does not expand."""
        p = ds.meta.params
        if any(k not in p for k in ("aexp", "H0", "omega_m", "omega_l")):
            return None
        a, h0, m, lam = (float(p[k]) for k in ("aexp", "H0", "omega_m", "omega_l"))
        # Outputs without expansion are written with aexp = 1 and H0 = 1
        return None if h0 <= 1 or m <= 0 else cls(a, h0, m, lam)

    @property
    def hubble(self):
        a, m, lam = self.a, self.omega_m, self.omega_l
        return self.h0 * np.sqrt(m / a**3 + (1 - m - lam) / a**2 + lam)

    @property
    def matter(self):
        return self.omega_m * 3 * self.h0**2 / (8 * np.pi * G) / self.a**3

    @property
    def critical(self):
        return 3 * self.hubble**2 / (8 * np.pi * G)

    def bryan_norman(self):
        """Virial density over the critical one; fit of Bryan & Norman (1998)."""
        x = self.matter / self.critical - 1
        return 18 * np.pi**2 + 82 * x - 39 * x**2

    def age(self):
        """In units of 1 / H0."""
        m, lam = self.omega_m, self.omega_l
        return quad(lambda a: np.sqrt(a) / np.sqrt(m + (1 - m - lam) * a + lam * a**3), 0, self.a)[0]

    def seconds(self):
        """Time since the Big Bang."""
        return self.age() / (self.h0 * 1e5) * 3.0856775814913673e24

    def tophat(self):
        """Virial density over the mean one, for a sphere that collapses now."""
        lam, half = self.omega_l, 0.5 * self.age()

        def turn(w):  # time to largest expansion, where a = 1; s**2 = 1 - a removes the singular end
            def rate(s):
                a = 1 - s * s
                return 2 * np.sqrt(a) / np.sqrt(w - lam * a * (1 + a)) if a > 0 else 0.0

            return quad(rate, 0, 1)[0]

        w = np.exp(
            brentq(lambda u: turn(np.exp(u)) - half, np.log(max(2 * lam, 1e-3) * (1 + 1e-9) + 1e-9), 30)
        )
        eta = 2 * lam / w  # HaloMaker divides this by a**3, which is wrong except at a = 1
        # Radius after virialisation over the largest: 2 eta y**3 - (2 + eta) y + 1 = 0
        y = 0.5 if eta == 0 else brentq(lambda y: 2 * eta * y**3 - (2 + eta) * y + 1, 0, 0.51)
        return w / self.omega_m / y**3 * self.a**3
