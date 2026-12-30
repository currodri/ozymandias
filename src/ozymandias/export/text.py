"""Column text files: plain tables and the input of SKIRT 9."""

import re

import numpy as np
import unyt

from .common import requests, target, values

ROWS = 50_000  # formatted at once


def _write(path, header, columns):
    columns = [np.asarray(c) for c in columns]
    line = " ".join("%d" if c.dtype.kind in "iub" else "%.10g" for c in columns) + "\n"
    with open(path, "w", encoding="utf-8") as f:
        f.writelines(f"# {text}".rstrip() + "\n" for text in header)
        for start in range(0, len(columns[0]), ROWS):
            part = [c[start : start + ROWS].tolist() for c in columns]
            flat = [None] * (len(part) * len(part[0]))
            for j, c in enumerate(part):
                flat[j :: len(part)] = c
            f.write(line * len(part[0]) % tuple(flat))
    return path


def text(path, table, fields, replace=False):
    """One row per cell or particle; the header names each column and its unit."""
    path = target(path, replace)
    names, columns = [], []
    for name, unit in requests(fields).items():
        x, unit = values(table, name, unit)
        for suffix, column in zip(_suffixes(x), np.atleast_2d(x.T), strict=True):
            names.append(f"column {len(names) + 1}: {name}{suffix} ({unit})")
            columns.append(column)
    if not columns:
        raise ValueError("name the fields to write")
    return _write(path, names, columns)


def _suffixes(x):
    return [""] if x.ndim == 1 else [f" {a}" for a in "xyz"[: x.shape[1]]]


# SKIRT's own names and default units, in the order in which it reads the columns.
AMOUNTS = {"mass density": "Msun/pc3", "mass": "Msun", "number density": "1/cm3", "number": "1"}
MEDIUM = {"metallicity": "1", "temperature": "K", "velocity": "km/s", "magnetic field": "uG"}
SOURCE = {"velocity": "km/s", "velocity dispersion": "km/s", "current mass": "Msun", "bias": "1"}
VECTORS = {"velocity", "magnetic field"}
PARAMETERS = {"initial mass": "Msun", "metallicity": "1", "age": "yr", "temperature": "K"}


def skirt(path, table, columns, size=None, note="", replace=False):
    """Write a source or medium that SKIRT 9 imports, centred on the frame of the table.

    ``columns`` maps SKIRT's column names to your fields or expressions. With "mass density",
    "mass", "number density" or "number" the file is a medium, else a source. Columns are put
    in the order SKIRT expects; those it does not know follow in the order given, as
    ``(expression, unit)``, for the parameters of an SED or material family.
    Cells are written as cuboids; particles need ``size``, their smoothing length.
    """
    ds = table.ds
    if ds.meta.ndim != 3:
        raise ValueError("SKIRT needs a 3D output")
    path = target(path, replace)
    cells = hasattr(table, "is_mesh")
    x = np.asarray(table.eval("offset", "code_length"), float)
    header, out = [], []

    def add(name, column, unit):
        if not np.all(np.isfinite(column)):
            raise ValueError(f"{name!r} is not finite everywhere")
        header.append(f"column {len(header) + 1}: {name} ({unit})")
        out.append(column)

    scale = float(ds.quantity(1.0, "code_length").to_value("pc"))
    if cells:
        if size is not None:
            raise ValueError("cells have their own size; leave out 'size'")
        half = 0.5 * table.raw("dx")
        for side, sign in (("min", -1), ("max", 1)):
            for a, axis in enumerate("xyz"):
                add(f"box {axis}{side}", (x[:, a] + sign * half) * scale, "pc")
    else:
        if size is None:
            raise ValueError("particles need 'size', the field or expression of their smoothing length")
        for a, axis in enumerate("xyz"):
            add(f"position {axis}", x[:, a] * scale, "pc")
        add("size h", _in(table, size, "pc"), "pc")

    amount = [name for name in columns if name in AMOUNTS]
    if len(amount) > 1:
        raise ValueError(f"give only one of {amount}")
    if amount and not cells and "density" in amount[0]:
        raise ValueError("particles have a 'mass' or 'number', not a density")
    known = {**{n: AMOUNTS[n] for n in amount}, **(MEDIUM if amount else SOURCE)}
    order = [n for n in known if n in columns] + [n for n in columns if n not in known]
    for name in order:
        item = columns[name]
        expression, unit = (item, None) if isinstance(item, str) else item
        if unit is None:
            unit = known.get(name) or PARAMETERS.get(name)
            if unit is None:
                raise ValueError(f"SKIRT has no standard column {name!r}; give (expression, unit)")
        column = _in(table, expression, unit)
        if (column.ndim == 2) != (name in VECTORS and name in known):
            raise ValueError(f"{name!r} needs {'a vector' if column.ndim == 1 else 'one number per row'}")
        for suffix, part in zip(_suffixes(column), np.atleast_2d(column.T), strict=True):
            add(name + suffix, part, unit)
    kind = f"{'cell' if cells else 'particle'} {'medium' if amount else 'source'}"
    return _write(path, [f"SKIRT 9 {kind}, {len(x)} rows", *note.splitlines(), *header], out)


def _in(table, expression, unit):
    """Numbers in a unit spelt as in SKIRT, such as ``Msun/pc3``."""
    plain = "dimensionless" if unit in ("1", "") else re.sub(r"([A-Za-z])(\d)", r"\1**\2", unit)
    try:
        unyt.Unit(plain, registry=table.ds.units)
    except unyt.exceptions.UnitParseError:
        raise ValueError(f"unknown unit {unit!r}") from None
    return np.asarray(values(table, expression, plain)[0], float)
