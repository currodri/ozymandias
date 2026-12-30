"""TOML settings that complete or override what an output says about itself."""

import tomllib
from pathlib import Path

_GROUP_KEYS = {"fields", "units", "alias", "precision", "dtypes"}
_GROUPS = {"hydro", "gravity", "rt", "particles", "stars", "sinks"}


def load_config(source):
    """Accept None, a mapping, or the path of a TOML file."""
    if source is None:
        config = {}
    elif isinstance(source, dict):
        config = source
    else:
        with open(Path(source), "rb") as f:
            config = tomllib.load(f)
    for group, table in config.items():
        if group not in _GROUPS:
            raise ValueError(f"unknown config section [{group}]; use one of {sorted(_GROUPS)}")
        unknown = set(table) - _GROUP_KEYS
        if unknown:
            raise ValueError(f"unknown keys in [{group}]: {sorted(unknown)}")
        if table.get("precision", "auto") not in ("auto", "f4", "f8"):
            raise ValueError(f"[{group}] precision must be 'auto', 'f4' or 'f8'")
    return config
