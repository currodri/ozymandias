"""Catalogues of halos and galaxies from several codes, as tables of columns with units."""

from pathlib import Path

from . import halomaker, ozy_v1, treemaker, velociraptor
from .core import Catalog, Table
from .match import assign, nearest
from .store import Store
from .tree import MergerTree

READERS = {"ozy_v1": ozy_v1, "halomaker": halomaker, "treemaker": treemaker, "velociraptor": velociraptor}

__all__ = ["Catalog", "MergerTree", "Table", "READERS", "Store", "assign", "nearest", "open_catalog"]


def _more():
    """Formats that other packages add through the entry point ``ozymandias.catalogs``."""
    from importlib.metadata import entry_points

    for point in entry_points(group="ozymandias.catalogs"):
        if point.name not in READERS:
            READERS[point.name] = point.load()


def open_catalog(path, format=None, **options):
    """Open a catalogue. The format is recognised from the file unless given.

    Options depend on the format; see ``ozymandias.catalog.<format>.read``.
    """
    _more()
    path = Path(path).expanduser()
    if not path.is_file():
        raise FileNotFoundError(f"no catalogue at {path}")
    if format is None:
        format = next((name for name, reader in READERS.items() if reader.recognise(path)), None)
        if format is None:
            raise ValueError(f"{path} is in no known catalogue format ({', '.join(READERS)})")
    if format not in READERS:
        raise ValueError(f"unknown catalogue format {format!r}; known are {', '.join(READERS)}")
    return READERS[format].read(path, **options)
