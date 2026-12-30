"""What every catalogue reader returns."""

from dataclasses import dataclass, field

import numpy as np
import unyt


@dataclass(frozen=True)
class Column:
    read: object  # function without arguments that returns the numbers
    unit: str | None = None  # None for counts, flags and numbers without a declared unit


class Table:
    """Objects as rows. Columns are read when first used."""

    def __init__(self, name, size, columns, registry, members=None, results=None, rows=None):
        self.name, self._size = name, size
        self._columns, self._registry = columns, registry
        self._members = members or {}
        self.results = results or {}  # row -> kind -> name -> Result
        self._rows = rows  # rows of the file, None for all
        self._cache = {}

    def __len__(self):
        return self._size if self._rows is None else len(self._rows)

    def __repr__(self):
        return f"<{len(self)} {self.name}, {len(self._columns)} columns>"

    def __contains__(self, name):
        return name in self._columns

    def __iter__(self):
        return iter(self._columns)

    def keys(self):
        return list(self._columns)

    def unit(self, name):
        return self._column(name).unit

    def _column(self, name):
        if name not in self._columns:
            end = name.rsplit(".", 1)[-1]
            near = [c for c in self._columns if end in c][:5]
            raise KeyError(f"no column {name!r}" + (f"; similar: {', '.join(near)}" if near else ""))
        return self._columns[name]

    def raw(self, name):
        """The numbers of the file, without units."""
        column = self._column(name)
        if name not in self._cache:
            values = np.asarray(column.read())
            self._cache[name] = values if self._rows is None else values[self._rows]
        return self._cache[name]

    def __getitem__(self, key):
        """A column by name, or the table of the rows given by a mask or by indices."""
        if isinstance(key, str):
            values, unit = self.raw(key), self._columns[key].unit
            return values if unit is None else unyt.unyt_array(values, unit, registry=self._registry)
        rows = np.arange(self._size) if self._rows is None else self._rows
        rows = np.atleast_1d(rows[key])
        return Table(self.name, self._size, self._columns, self._registry, self._members, self.results, rows)

    def row(self, i):
        """All columns of one object."""
        return {name: self[name][i] for name in self}

    @property
    def rows(self):
        """Rows of the file that this table holds; ``results`` and links count these."""
        return np.arange(self._size) if self._rows is None else self._rows

    def members(self, i, kind=None):
        """Identifiers of the particles, or rows of the objects, that belong to object ``i``."""
        if not self._members:
            raise ValueError(f"this catalogue lists no members of its {self.name}")
        if kind is None and len(self._members) > 1:
            raise ValueError(f"choose a kind of member: {', '.join(self._members)}")
        kind = kind or next(iter(self._members))
        if kind not in self._members:
            raise ValueError(f"no members {kind!r}; there are {', '.join(self._members)}")
        return self._members[kind](int(self.rows[i]))


@dataclass(frozen=True)
class Result:
    """A stored profile, histogram or flow: its settings and its arrays with units."""

    settings: dict
    data: dict

    def __getitem__(self, name):
        return self.data[name]


@dataclass
class Catalog:
    path: object
    format: str
    tables: dict
    info: dict = field(default_factory=dict)
    corrections: list = field(default_factory=list)  # changes made to what the file says
    tree: object = None  # MergerTree, if the file links objects of different outputs

    def __repr__(self):
        return f"<{self.format} catalogue: {', '.join(f'{len(t)} {n}' for n, t in self.tables.items())}>"

    def __getattr__(self, name):
        tables = self.__dict__.get("tables", {})
        if name in tables:
            return tables[name]
        raise AttributeError(f"this catalogue has no {name!r}; it has {', '.join(tables) or 'no tables'}")
