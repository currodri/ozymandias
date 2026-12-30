"""Merger trees by TreeMaker, in both layouts.

Simplified trees (built with SIMPL; one descendant per halo) are sets of ``tree_file_NNN.III``, with the
properties in ``props_NNN.III`` and the times in ``tstep_file_NNN.III``. Full trees, with every exchange of
mass, are in ``tree_file_NNN.III`` or ``tree.dat`` alone.
"""

import re
import warnings
from pathlib import Path

import numpy as np
import unyt
from numba import njit

from . import halomaker
from .core import Catalog, Column, Table
from .halomaker import _COLUMNS, LENGTHS, MPC, _records, rescale
from .tree import MergerTree, group

IDS = ("bush", "tree", "halo_id", "ID", "timestep", "first_progenitor", "next_progenitor", "descendant",
       "last_progenitor", "host_id", "hostsub_id", "nextsub_id")  # fmt: skip
INDICES = 9
# column of the file with properties -> name and part of the column of a halo catalogue
_PROPS = {
    "position": slice(0, 3), "velocity": slice(3, 6), "mass": 6, "radius": 7, "spin": 8, "virial_radius": 9,
    "virial_mass": 10, "virial_temperature": 11, "virial_velocity": 12, "accreted_mass": 13, "fragment": 14,
    "angular_momentum": slice(15, 18), "potential_energy": 18, "kinetic_energy": 19, "total_energy": 20,
}  # fmt: skip
UNITS = {name: item[2:] for name, item in _COLUMNS.items()} | {
    "accreted_mass": (1e11, "Msun"),
    "fragment": (1, None),
}


def _head(path):
    """Lengths of the first two records, and the numbers of the first."""
    with open(path, "rb") as f:
        n = np.frombuffer(f.read(4), np.int32)
        if len(n) == 0 or n[0] not in (4, 12):
            return None
        first = np.frombuffer(f.read(int(n[0])), np.int32)
        ends = np.frombuffer(f.read(8), np.int32)
    return (first, int(ends[1])) if len(ends) == 2 and ends[0] == n[0] and first[0] > 0 else None


def recognise(path):
    head = _head(path)
    if head is None:
        return False
    first, second = head
    if len(first) == 3:
        return tuple(first[1:]) == (len(IDS), INDICES) and second == 4 * first[0]
    return second == 8 * first[0]


def read(path, ds=None, lengths=None, outputs=None, bricks=None, name="halos"):
    """Halos of all outputs in one table, and their links as ``catalogue.tree``.

    Any file of a set opens all of it. As for HaloMaker, ``lengths`` is "Mpc", or "box" with ``ds``, any
    output of the simulation, if positions were given to HaloMaker as fractions of the box. Lengths are
    physical Mpc at the time of each halo, positions from the centre of the box; divide by
    ``scale_factor`` to compare times.

    TreeMaker misreads the positions, velocities and angular momenta of HaloMaker files that hold them in
    double precision. Such columns are left out, unless ``bricks``, the folder of those files, is given.

    ``outputs`` are the output numbers of the steps, by default taken from ``input_TreeMaker.dat``
    beside the file.
    """
    head = _head(path)
    if head is None:
        raise ValueError(f"{path} is not a TreeMaker file")
    match = re.fullmatch(r"(tree_file_\d+)\.\d+", path.name)
    files = [path]
    if match:
        files = [f for f in path.parent.glob(match[1] + ".*") if re.fullmatch(r"\.\d+", f.suffix)]
        files.sort(key=lambda f: int(f.suffix[1:]))
    simple = len(head[0]) == 3
    columns, links, times, corrections = (_simple if simple else _full)(files)
    steps = len(times["halos"])
    sources = _sources(path.parent / "input_TreeMaker.dat", steps)
    if outputs is None:
        outputs = sources and [int(re.findall(r"\d+", source)[-1]) for source in sources]
    elif len(outputs) != steps:
        raise ValueError(f"this tree has {steps} steps, not {len(outputs)}")
    step = columns["timestep"]
    if outputs is not None:
        columns["output"] = times["output"] = np.asarray(outputs)
        columns["output"] = columns["output"][step - 1]
    _vectors(columns, corrections, bricks, sources, path)
    registry = ds.units if ds is not None else unyt.UnitRegistry()
    table = {}
    for key, x in columns.items():
        factor, unit = UNITS.get(key, (1, None))
        table[key] = Column((lambda x=x, f=factor: x if f == 1 else x.astype(float) * f), unit)
    for key, unit in (("scale_factor", None), ("age", "Gyr")):
        if key in times:
            table[key] = Column(lambda x=times[key]: x[step - 1], unit)
    if "radius" in columns:
        _lengths(table, columns.get("position"), ds, lengths, times, step, path)
    tables = {
        name: Table(name, len(step), table, registry),
        "steps": Table("steps", steps, {k: Column(lambda x=x: x, "Gyr" if k == "age" else None)
                                        for k, x in times.items()}, registry),
    }  # fmt: skip
    tree = MergerTree(step, columns["ID"], *links, outputs=outputs)
    info = dict(files=len(files), simplified=simple)
    return Catalog(path, "treemaker", tables, info, corrections, tree)


def _sources(path, steps):
    """Names of the halo files that TreeMaker read, if they are known."""
    if not path.is_file():
        return None
    names = [Path(line.strip().strip("'\"")).name for line in path.read_text().splitlines()[1:]]
    names = [name for name in names if re.search(r"\d", name)]
    # TreeMaker leaves out steps whose file is missing, without saying which.
    return names if len(names) == steps else None


VECTORS = ("position", "velocity", "angular_momentum")


def _vectors(columns, corrections, bricks, sources, path):
    """Replace or remove vectors that TreeMaker misread."""
    bad = [key for key in VECTORS if key in columns and _misread(columns[key])]
    if not bad:
        return
    text = f"{', '.join(bad)}: misread by TreeMaker from double precision, "
    if bricks is None:
        for key in bad:
            del columns[key]
        note = text + "and removed; pass bricks=, the folder of the HaloMaker files, to have them"
        warnings.warn(f"{path}: {note}", stacklevel=5)
        corrections.append(note)
        return
    if sources is None:
        raise ValueError(f"{path}: the names of the halo files are unknown without input_TreeMaker.dat")
    good = {key: np.empty((len(columns["ID"]), 3)) for key in bad}
    for i, source in enumerate(sources):
        rows = np.flatnonzero(columns["timestep"] == i + 1)
        halos = halomaker.read(Path(bricks) / source, lengths="Mpc", name="halos").halos
        at = columns["ID"][rows] - 1
        mass = columns["mass"][rows].astype(float) * 1e11
        if len(rows) and (at.max() >= len(halos) or not np.allclose(halos["mass"][at].v, mass, 1e-6)):
            raise ValueError(f"{Path(bricks) / source} is not the file that this tree was made from")
        for key in bad:
            good[key][rows] = np.asarray(halos[key][at]) / UNITS[key][0]
    good["position"] = good["position"] / MPC if "position" in good else None
    columns |= {key: x for key, x in good.items() if x is not None}
    corrections.append(text + "and taken from the HaloMaker files")


def _misread(x):
    """Halves of double-precision numbers look like zeros or absurd powers of ten."""
    size = np.abs(x[:, [0, 2]])
    return len(x) > 0 and np.mean((size < 1e-12) | (size > 1e18) | ~np.isfinite(size)) > 0.3


def _lengths(table, x, ds, lengths, times, step, path):
    if lengths not in (None, "Mpc", "box"):
        raise ValueError("lengths is 'Mpc' or 'box'")
    if lengths is None:
        if x is None or len(x) and np.abs(x).max() <= 0.5:
            raise ValueError(
                f"{path}: lengths may be in Mpc or fractions of the box; pass lengths='Mpc', "
                "or lengths='box' and any output of the simulation as ds"
            )
        lengths = "Mpc"
    if lengths == "Mpc":
        if x is not None:
            table["position"] = Column(lambda: x * MPC, "Mpc")
        return
    if ds is None:
        raise ValueError("lengths='box' needs an output of the simulation as ds")
    if "scale_factor" not in times or not ds.meta.params.get("aexp", 0) > 0:
        raise ValueError("lengths='box' needs the scale factors, from tstep_file and from the output")
    width = ds.meta.width
    if np.any(width != width[0]):
        raise ValueError("lengths='box' needs a cubic box")
    size = float(ds.quantity(width[0], "code_length").to_value("Mpc")) / ds.meta.params["aexp"]
    size = size * times["scale_factor"][step - 1].astype(float)
    for key in LENGTHS:
        if key in table:
            old = x if key == "position" else table[key].read() / MPC
            table[key] = Column(lambda old=old: old * (size[:, None] if old.ndim == 2 else size), "Mpc")
    rescale(table, size)


# -- simplified trees ----------------------------------------------------------------------


def _numbers(found, record, kind):
    words, start, size = found
    return words[start[record] : start[record] + size[record] // 4].view(kind)


def _open(path):
    found = _records(path)
    if found is None:
        raise ValueError(f"{path} is not a complete Fortran file")
    return found


def _simple(files):
    ids, indices, props, times = [], [], [], {}
    counts, first = 0, 0
    for path in files:
        found = _open(path)
        n = np.array(_numbers(found, 1, np.int32))
        filled = np.flatnonzero(n)
        if len(found[1]) != 2 + 2 * len(filled):
            raise ValueError(f"{path}: {len(found[1])} records do not fit {len(filled)} filled steps")
        parts = [_numbers(found, 2 + 2 * k, np.int64).reshape(-1, len(IDS)) for k in range(len(filled))]
        part = np.concatenate([np.empty((0, len(IDS)), np.int64), *parts])
        links = [_numbers(found, 3 + 2 * k, np.int32).reshape(-1, INDICES) for k in range(len(filled))]
        links = np.concatenate([np.empty((0, INDICES), np.int32), *links]).astype(np.int64)
        if len(part) != n.sum() or len(links) != n.sum():
            raise ValueError(f"{path}: the number of halos differs from its header")
        # Links count halos within one step of one file, from 1.
        begin = first + np.concatenate([[0], np.cumsum(n)])
        step = part[:, IDS.index("timestep")]
        row = lambda k, shift=0, b=begin, s=step, l=links: np.where(  # noqa: E731, E741
            l[:, k] > 0, b[np.clip(s - 1 + shift, 0, len(b) - 1)] + l[:, k] - 1, -1
        )
        ids.append(part)
        indices.append(np.stack([row(1, 1), row(5), row(6), row(7), links[:, 8]], axis=1))
        counts, first = counts + n, first + len(part)
        beside = lambda kind, p=path: p.with_name(p.name.replace("tree_file", kind))  # noqa: E731
        if beside("props").is_file():
            props.append(_props(beside("props"), n))
        if beside("tstep_file").is_file():
            found = _open(beside("tstep_file"))
            times = {"scale_factor": np.array(_numbers(found, 2, np.float32)),
                     "age": np.array(_numbers(found, 3, np.float32))}  # fmt: skip
    if props and len(props) != len(files):
        raise FileNotFoundError(f"{files[0].parent}: some files with properties (props_*) are missing")
    ids, indices = np.concatenate(ids), np.concatenate(indices)
    columns = {name: ids[:, k] for k, name in enumerate(IDS)}
    columns |= dict(host=indices[:, 1], hostsub=indices[:, 2], nextsub=indices[:, 3], level=indices[:, 4])
    if props:
        props = np.concatenate(props)
        columns |= {name: props[:, part] for name, part in _PROPS.items()}
    after = indices[:, 0]
    # Identifiers grow along each tree, the main progenitor before the others.
    rows = np.flatnonzero(after >= 0)
    rows = rows[np.lexsort((columns["halo_id"][rows], after[rows]))]
    links = after, group(after[rows], len(after)), rows
    return columns, links, {"halos": counts, **times}, []


def _props(path, n):
    found = _open(path)
    wide = int(_numbers(found, 0, np.int32)[1])
    if wide != 21 or not np.array_equal(_numbers(found, 1, np.int32), n):
        raise ValueError(f"{path} does not match its tree file")
    parts = [_numbers(found, k, np.float32) for k in range(2, len(found[1]))]
    return np.concatenate([np.empty(0, np.float32), *parts]).reshape(-1, wide)


# -- full trees ----------------------------------------------------------------------------

HEADER = 5


@njit(cache=True)
def _walk(words, start, size, n, flag, at):
    """First record of each halo, and its records of progenitors and of the virial quantities."""
    r = HEADER
    for i in range(n):
        if r + 12 >= len(start) or size[r + 3] != 20:
            return False
        at[i, 0], at[i, 1] = r, r + 12
        r += 13 + (2 if words[start[r + 12]] > 0 else 0)
        if r >= len(start) or size[r] != 4:
            return False
        r += 1 + (1 if words[start[r]] > 0 else 0)
        at[i, 2] = r
        r += 2 + flag
    return r == len(start)


# record of the halo, position in it
_FULL = {
    "mass": (4, 0), "accreted_mass": (5, 0), "position": (6, slice(3)), "velocity": (7, slice(3)),
    "angular_momentum": (8, slice(3)), "radius": (9, 0), "axes": (9, slice(1, 4)), "kinetic_energy": (10, 0),
    "potential_energy": (10, 1), "total_energy": (10, 2), "spin": (11, 0),
}  # fmt: skip
_VIRIAL = {
    "virial_radius": (0, 0), "virial_mass": (0, 1), "virial_temperature": (0, 2), "virial_velocity": (0, 3),
    "profile_density": (1, 0), "profile_radius": (1, 1),
}  # fmt: skip


def _full(files):
    columns, links, counts = [], [], 0
    first = 0
    for path in files:
        found = _open(path)
        words, start, size = found
        steps = int(_numbers(found, 0, np.int32)[0])
        n = _numbers(found, 1, np.int32).reshape(2, steps).sum(0)
        total = int(n.sum())
        at = np.empty((total, 3), np.int64)
        if not any(_walk(words, start, size, total, flag, at) for flag in (0, 1)):
            raise ValueError(f"{path}: the records do not fit {total} halos in a known layout")

        def block(record, kind=np.float32, found=found):
            words, start, size = found
            if len(record) == 0:
                return np.empty((0, 5), kind)
            wide = int(size[record[0]]) // 4
            rows = np.ascontiguousarray(words[start[record][:, None] + np.arange(wide)])
            return rows.view(kind)

        own = {"ID": block(at[:, 0], np.int32)[:, 0], "bush": block(at[:, 0] + 1, np.int32)[:, 0],
               "timestep": block(at[:, 0] + 2, np.int32)[:, 0]}  # fmt: skip
        link = block(at[:, 0] + 3, np.int32)
        own |= {k: link[:, j] for j, k in enumerate(("level", "host", "hostsub", "nsub", "nextsub"))}
        for key, (record, part) in _FULL.items():
            kind = np.float64 if key == "accreted_mass" else np.float32
            own[key] = block(at[:, 0] + record, kind)[:, part]
        own |= {key: block(at[:, 2] + record)[:, part] for key, (record, part) in _VIRIAL.items()}
        columns.append(own)
        number = words[start[at[:, 1]]]
        owner = np.repeat(np.arange(total), number)
        some = at[number > 0, 1]
        fathers = [_numbers(found, r + 1, np.int32) for r in some]
        share = [_numbers(found, r + 2, np.float32) for r in some]
        links.append((first + owner, np.concatenate([np.empty(0, np.int32), *fathers]),
                      np.concatenate([np.empty(0, np.float32), *share])))  # fmt: skip
        counts, first = counts + n, first + total
        times = {"scale_factor": np.array(_numbers(found, 2, np.float32)),
                 "age": np.array(_numbers(found, 4, np.float32))}  # fmt: skip
    columns = {key: np.concatenate([c[key] for c in columns]) for key in columns[0]}
    owner, father, share = (np.concatenate(v) for v in zip(*links, strict=True))
    step = columns["timestep"].astype(np.int64)
    key = step << 32 | columns["ID"]
    order = np.argsort(key)

    def rows(step, number):
        """Row of a halo by step and number; -1 for number 0, the matter outside halos."""
        wanted = step << 32 | np.maximum(number, 0)
        place = np.minimum(np.searchsorted(key[order], wanted), len(key) - 1)
        return np.where((number > 0) & (key[order[place]] == wanted), order[place], -1)

    if len(key):
        for name in ("host", "hostsub", "nextsub"):
            columns[name] = rows(step, columns[name].astype(np.int64))
        before = rows(step[owner] - 1, father.astype(np.int64))
    else:
        before = np.empty(0, np.int64)
    # The file has mass fractions divided by 100, where percentages were meant.
    share = share.astype(float) * 100
    keep = before >= 0
    owner, before, share = owner[keep], before[keep], share[keep]
    order = np.lexsort((-share, owner))
    owner, before, share = owner[order], before[order], share[order]
    # The descendant is the halo that received most of the mass.
    after = np.full(len(step), -1)
    given = share * columns["mass"][owner]
    order = np.argsort(given, kind="stable")
    after[before[order]] = owner[order]
    notes = [
        "shares of progenitors multiplied by 100: the file divides fractions by 100 instead of multiplying"
    ]
    return columns, (after, group(owner, len(step)), before, share), {"halos": counts, **times}, notes
