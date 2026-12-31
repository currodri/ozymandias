"""Ages from the birth times that RAMSES stores.

Without expansion they are times of the run. With expansion they are either conformal times or, with
``use_proper_time`` (which ``rt_star`` switches on), proper times. Both are in units of 1/H0, zero today
and negative before.
"""

import numpy as np
from scipy.integrate import cumulative_simpson
from scipy.interpolate import PchipInterpolator

from .finders.cosmology import Cosmology

CLOCKS = ("conformal", "proper")


class Background:
    """Conformal and proper time of an expanding universe, tabulated between a = 1e-4 and at least 1."""

    def __init__(self, omega_m, omega_l, a_now=1.0, n=20001):
        x = np.linspace(np.log(1e-4), np.log(max(a_now, 1.0) * 1.001), n)  # log a
        a = np.exp(x)
        f = np.sqrt(omega_m + (1 - omega_m - omega_l) * a + omega_l * a**3)
        early = 2 / 3 * a[0] ** 1.5 / np.sqrt(omega_m)  # from a = 0, when matter dominates
        since = early + cumulative_simpson(a**1.5 / f, x=x, initial=0)
        conformal = cumulative_simpson(1 / (np.sqrt(a) * f), x=x, initial=0)
        self.a = a
        self.since = PchipInterpolator(x, since)  # time since the Big Bang
        self.conformal = PchipInterpolator(x, conformal)
        zero = self.conformal(0.0)
        self._age = PchipInterpolator(conformal - zero, since)
        self.today = float(self.since(0.0))
        self.zero = float(zero)
        self.first = float(conformal[0] - zero)

    def at(self, a):
        """(conformal time, proper time) at a scale factor, both zero at a = 1."""
        x = np.log(a)
        return float(self.conformal(x)) - self.zero, float(self.since(x)) - self.today

    def proper(self, conformal):
        """Proper time from conformal time."""
        return self._age(np.maximum(conformal, self.first)) - self.today


def ages(ds, birth_time, clock=None):
    """Ages in Gyr; see ``Dataset.age``."""
    if clock is not None and clock not in CLOCKS:
        raise ValueError(f"clock must be one of {CLOCKS}, not {clock!r}")
    born = np.asarray(birth_time, float)
    cosmology = Cosmology.of(ds)
    if cosmology is None:
        return ds.quantity(ds.meta.time - born, "code_time").to("Gyr")
    if born.size == 0:
        return ds.quantity(born.copy(), "Gyr")
    history = Background(cosmology.omega_m, cosmology.omega_l, cosmology.a)
    tau, t = history.at(cosmology.a)
    slack = 1e-3 * (1 + abs(tau))  # stars are born within a step, which can end after the header's time
    exists = born != 0
    clock = clock or _clock(ds, born[exists], tau, t, history.today, slack)
    if clock == "conformal":
        born, now = history.proper(born), t
    else:
        now = t
    age = np.where(exists, now - born, np.nan)
    limit = slack * history.today
    if np.any(age[exists] < -limit) or np.any(age[exists] > now + history.today + limit):
        raise ValueError(f"these birth times are not {clock} times of this output; pass the other clock")
    gyr = 3.0856775814913673e19 / cosmology.h0 / 3.15576e16
    return ds.quantity(np.clip(age, 0, None) * gyr, "Gyr")


def _clock(ds, born, tau, t, today, slack):
    """What the values show, else what the namelist says, else the default of RAMSES."""
    if len(born) and born.min() < -today - slack:
        return "conformal"  # before the Big Bang in proper time
    if len(born) and born.max() > tau + slack:
        return "proper"  # in the future in conformal time
    namelist = ds.meta.params.get("namelist") or {}
    said = {k: v for block in namelist.values() for k, v in block.items()}
    return "proper" if said.get("use_proper_time") is True or said.get("rt_star") is True else "conformal"
