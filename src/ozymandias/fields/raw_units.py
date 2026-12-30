"""Units of quantities as RAMSES writes them. This describes files, not physics."""

import re

_RULES = [
    (r"density", "code_density"),
    (r"(velocity|vel)(_.*)?", "code_velocity"),
    (r"(thermal_|non_thermal_|total_)?pressure(_\d+)?", "code_pressure"),
    (r"B(_left|_right)?_[xyz](_left|_right)?", "code_magnetic"),
    (r"gravity_[xyz]", "code_length/code_time**2"),
    (r"potential", "code_velocity**2"),
    (r"photon_(flux|density)_\d+(_[xyz])?", "code_photon_flux"),
    (r"position_[xyz]", "code_length"),
    (r"(initial_)?mass", "code_mass"),
    (r"birth_time", "code_time"),
    (r"birth_density", "code_density"),
    (r"identity|levelp|family|tag", "dimensionless"),
    (r"metallicity|(scalar|passive_scalar)_?\d*|.*_fraction(_\d+)?", "dimensionless"),
]
_RULES = [(re.compile(p), u) for p, u in _RULES]


def raw_unit(name):
    """Unit string for a raw field name, or None if it is not recognised."""
    for pattern, unit in _RULES:
        if pattern.fullmatch(name):
            return unit
    return None
