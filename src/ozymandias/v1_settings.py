"""Settings of the Fortran version (``ozy_settings.py``) as a TOML file. The old file is parsed, never run."""

import ast
import json
import re
from pathlib import Path

from .fields.raw_units import raw_unit

TABLE = "hydro_variables_ordering"
PLAIN = {"code_metallicity": "dimensionless", "radian": "dimensionless"}


def _assigned(tree, name):
    """The last value given to a name at the top level of the file, or None."""
    found = None
    for node in tree.body:
        if isinstance(node, ast.Assign) and any(
            isinstance(t, ast.Name) and t.id == name for t in node.targets
        ):
            found = node.value
    return found


def _units(node):
    """``code_units`` of the variables in one of the ``dict(name = {...}, ...)`` tables."""
    pairs = []
    if isinstance(node, ast.Call):
        pairs = [(k.arg, k.value) for k in node.keywords]
    elif isinstance(node, ast.Dict):
        pairs = [
            (k.value, v) for k, v in zip(node.keys, node.values, strict=True) if isinstance(k, ast.Constant)
        ]
    out = {}
    for name, value in pairs:
        if isinstance(value, ast.Dict):
            for k, v in zip(value.keys, value.values, strict=True):
                if isinstance(k, ast.Constant) and k.value == "code_units" and isinstance(v, ast.Constant):
                    out[name] = PLAIN.get(v.value, v.value)
    return out


def convert(path):
    """``(text, notes)``: the TOML file and what to know about it."""
    path = Path(path)
    tree = ast.parse(path.read_text(), str(path))
    node = _assigned(tree, TABLE)
    if node is None:
        raise ValueError(f"{path} has no {TABLE}")
    try:
        order = ast.literal_eval(node)
    except ValueError:
        raise ValueError(f"{path}: {TABLE} is not a plain dictionary of names and numbers") from None
    if not isinstance(order, dict) or not order or not all(type(v) is int and v > 0 for v in order.values()):
        raise ValueError(f"{path}: {TABLE} must give a positive whole number for each name")
    names, notes = {}, []
    for name, column in order.items():
        if column in names:
            notes.append(f"{name} is another name of {names[column]}; to keep it, put in a field file: "
                         f'[fields.{name}] expr = "{names[column]}"')  # fmt: skip
            continue
        names[column] = name
    count = max(names)
    missing = [i for i in range(1, count + 1) if i not in names]
    if missing:
        notes.append(f"no names for variables {', '.join(map(str, missing))}; they are called unnamed_N")
    fields = [names.get(i, f"unnamed_{i}") for i in range(1, count + 1)]
    given = _units(_assigned(tree, "raw_gas_variables"))
    units = {n: given[n] for n in fields if n in given and given[n] != raw_unit(n)}
    unknown = [n for n in fields if n not in units and raw_unit(n) is None]
    if unknown:
        notes.append(f"no unit known for {', '.join(unknown)}: treated as dimensionless until you add one")
    if _assigned(tree, "part_variables_ordering") is not None:
        notes.append(
            "the list of particle variables was left out: outputs describe their particles themselves"
        )
    notes.append("colours, labels and limits of plots have no counterpart and were left out")
    key = lambda n: n if re.fullmatch(r"[A-Za-z0-9_-]+", n) else json.dumps(n)  # noqa: E731
    lines = [f"# From {path.name} of the Fortran version of Ozymandias", "[hydro]", "fields = ["]
    lines += [f"    {json.dumps(n)}," for n in fields] + ["]"]
    if units:
        lines += ["[hydro.units]"] + [f"{key(n)} = {json.dumps(u)}" for n, u in units.items()]
    return "\n".join(lines) + "\n", notes
