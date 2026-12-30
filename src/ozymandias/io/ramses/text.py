"""Parsers for the text files in an output. Nothing here evaluates file content."""

import csv
import re

import numpy as np


def number(text):
    """Convert ``text`` to int or float (Fortran exponents included), else keep it."""
    text = text.strip()
    for kind in (int, float):
        try:
            return kind(text)
        except ValueError:
            pass
    try:
        return float(re.sub(r"(?<=[\d.])[dD](?=[+-]?\d)", "e", text))
    except ValueError:
        return text


def read_info(path):
    """``key = value`` pairs; several values become a list, other lines are ignored.

    Photon groups repeat the same keys, so each ``---Group N`` section goes to
    ``out["groups"][N]``, where every key holds one row of values per line.
    """
    out = {}
    group = None
    with open(path, errors="replace") as f:
        for line in f:
            start = re.match(r"\s*-+\s*Group\s+(\d+)", line)
            if start:
                group = out.setdefault("groups", {}).setdefault(int(start[1]), {})
                continue
            if "=" not in line:
                continue
            key, value = line.split("=", 1)
            key = key.strip()
            if group is not None:
                name = re.sub(r"\s*\[.*\]$", "", key)
                group.setdefault(name, []).append([number(w) for w in value.split()])
                continue
            if key == "ordering type":
                out[key] = value.strip()
                continue
            words = [number(w) for w in value.split()]
            if words and key not in out:
                out[key] = words[0] if len(words) == 1 else words
    return out


_V1_DTYPE = {"d": "f8", "f": "f4", "s": "f4", "i": "i4", "l": "i8", "q": "i8", "b": "i1"}


def read_descriptor(path):
    """Field names and declared dtypes (or None) from either descriptor dialect."""
    fields = []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            old = re.match(r"variable\s*#\s*(\d+)\s*:\s*(\S+)", line)
            if old:
                fields.append((int(old[1]), old[2], None))
                continue
            parts = [p.strip() for p in line.split(",")]
            if len(parts) >= 3 and parts[0].isdigit():
                fields.append((int(parts[0]), parts[1], _V1_DTYPE.get(parts[2])))
    fields.sort(key=lambda t: t[0])
    if [i for i, *_ in fields] != list(range(1, len(fields) + 1)):
        raise ValueError(f"{path}: field numbers are not 1..n; cannot trust the descriptor")
    return [(name, dtype) for _, name, dtype in fields]


def unique_names(names):
    """Make repeated names distinct (some codes write the same name twice)."""
    seen = {}
    out = []
    for name in names:
        seen[name] = seen.get(name, 0) + 1
        out.append(name if seen[name] == 1 else f"{name}_{seen[name]}")
    return out


_HEADER_FIELDS = {
    "pos": "position",
    "vel": "velocity",
    "mass": "mass",
    "iord": "identity",
    "birth_id": "identity",
    "level": "levelp",
    "tform": "birth_time",
    "birth_date": "birth_time",
    "metal": "metallicity",
    "imass": "initial_mass",
    "pot": "potential",
}


def read_header_fields(path, ndim):
    """Particle field names from the ``Particle fields`` line of a header file."""
    with open(path) as f:
        lines = f.read().splitlines()
    for i, line in enumerate(lines):
        if line.strip().lower() == "particle fields" and i + 1 < len(lines):
            names = []
            for word in lines[i + 1].split():
                name = _HEADER_FIELDS.get(word, word)
                names += [f"{name}_{a}" for a in "xyz"[:ndim]] if word in ("pos", "vel") else [name]
            return unique_names(names)
    return None


def read_table(path, columns=None):
    """Sink-like CSV: optional name line and unit line, both starting with ``#``."""
    names, units, rows = None, None, []
    with open(path, newline="") as f:
        for row in csv.reader(f):
            row = [c.strip() for c in row]
            if not any(row):
                continue
            if row[0].startswith("#"):
                row[0] = row[0].lstrip("# ")
                if names is None:
                    names = row
                elif units is None:
                    units = row
                continue
            rows.append([number(c) for c in row])
    if columns is not None:
        names = list(columns)
    if names is None:
        if not rows:
            return {}, {}
        raise ValueError(f"{path} has no column names; list them under [sinks] fields")
    names = unique_names(names)
    if rows and len(rows[0]) != len(names):
        raise ValueError(f"{path}: {len(names)} column names but {len(rows[0])} columns")
    data = {n: np.array([r[i] for r in rows]) for i, n in enumerate(names)}
    return data, dict(zip(names, units or [], strict=False))


def read_namelist(path):
    """Fortran namelist as ``{block: {key: raw value}}`` with simple values converted."""
    blocks, block = {}, None
    last = None
    with open(path, errors="replace") as f:
        for line in f:
            line = _strip_comment(line).strip()
            if not line:
                continue
            if line.startswith("&"):
                block = blocks.setdefault(line[1:].split()[0].upper(), {})
                last = None
            elif line == "/" or line.upper().startswith("&END"):
                block = None
            elif block is not None:
                key, eq, value = line.partition("=")
                if eq and re.fullmatch(r"[\w%(),: ]+", key):
                    last = key.strip().lower()
                    block[last] = value.strip().rstrip(",")
                elif last:
                    block[last] += "," + line.rstrip(",")
    return {b: {k: _value(v) for k, v in d.items()} for b, d in blocks.items()}


def _strip_comment(line):
    quote = None
    for i, c in enumerate(line):
        if quote:
            quote = None if c == quote else quote
        elif c in "'\"":
            quote = c
        elif c == "!":
            return line[:i]
    return line


def _value(text):
    low = text.lower()
    if low in (".true.", "t"):
        return True
    if low in (".false.", "f"):
        return False
    if len(text) > 1 and text[0] == text[-1] and text[0] in "'\"" and text.count(text[0]) == 2:
        return text[1:-1]
    return number(text)
