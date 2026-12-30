"""What a snapshot format must provide. Everything above this layer is format-free."""

from dataclasses import dataclass, field

import numpy as np


@dataclass
class Metadata:
    """Facts about a snapshot. Lengths are in code units of the output."""

    format: str
    ndim: int
    ndomain: int  # number of independently readable pieces
    levelmin: int
    levelmax: int
    boxlen: float  # as written by the code
    coarse_size: float  # edge of a level-0 cell
    ncoarse: tuple  # level-0 cells per axis, boundaries excluded
    periodic: tuple
    time: float
    unit_l: float  # cgs
    unit_d: float
    unit_t: float
    params: dict = field(default_factory=dict)  # everything else that was read

    @property
    def width(self):
        return np.array(self.ncoarse) * self.coarse_size


@dataclass(frozen=True)
class Field:
    name: str
    group: str  # which file it lives in: hydro, gravity, rt, particles, ...
    column: int  # 0-based position in that file
    unit: str | None  # None when the output does not say and no rule matches


@dataclass
class MeshPiece:
    """Selected cells of one domain, in file order."""

    level: np.ndarray
    ijk: np.ndarray  # integer position in units of the cell size at its level
    blocks: list  # (level, number of octs, flat cell index) for later field reads

    def __len__(self):
        return sum(len(cells) for _, _, cells in self.blocks)


class Reader:
    """Base class for snapshot formats; subclasses fill in the methods below."""

    name = ""
    meta: Metadata
    cell_fields: dict
    particle_fields: dict  # species -> {name: Field}

    @classmethod
    def accepts(cls, path):
        raise NotImplementedError

    def domains(self, region, lmax):
        """Domains that may hold cells of ``region``; a superset is allowed."""
        return list(range(self.meta.ndomain))

    def read_mesh(self, domain, region, lmax, overlap):
        raise NotImplementedError

    def read_cells(self, domain, piece, names):
        raise NotImplementedError

    def read_particles(self, species, domain, names):
        raise NotImplementedError

    def read_sinks(self):
        return {}, {}


_READERS = []


def register(cls):
    """Class decorator that adds a format. Later registrations are tried first."""
    _READERS.insert(0, cls)
    return cls


def find_reader(path):
    from importlib.metadata import entry_points

    for point in entry_points(group="ozymandias.formats"):
        cls = point.load()
        if cls not in _READERS:
            register(cls)
    for cls in _READERS:
        if cls.accepts(path):
            return cls
    known = ", ".join(c.name for c in _READERS)
    raise ValueError(f"{path} is not a snapshot I recognise (known formats: {known})")
