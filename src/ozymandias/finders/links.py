"""Merger trees from the particles that halos of consecutive outputs share.

The rules are those of TreeMaker (Tweed et al. 2009), by D. Tweed, J. Devriendt, J. Blaizot, S. Colombi
and others.
"""

import numpy as np

from ..catalog.core import Catalog, Column, Table
from ..catalog.tree import MergerTree, group


def link_halos(catalogs, simplify=True, mass=None, outputs=None, kind="particles", name="halos"):
    """Link the halos of catalogues in order of time, as one catalogue of all of them with a ``tree``.

    The catalogues come from ``find_halos`` or ``open_catalog`` and must list their particles.
    ``mass`` is (identifiers, masses) of the particles; without it all weigh the same.

    A halo's descendant is the one that receives most of its mass. With ``simplify`` its progenitors
    are the halos whose descendant it is, the one that gave most mass first; a subhalo left without any
    takes over a halo that gave it more than half of its mass, if that is not the main progenitor of
    another. The column ``fragment`` marks halos that only came out of others. Without ``simplify``
    every halo that gave mass is a progenitor, and ``tree.shares`` tells the part it gave.
    """
    tables = [getattr(c, name) for c in catalogs]
    if len(tables) == 0:
        raise ValueError("no catalogues to link")
    if outputs is not None and len(outputs) != len(tables):
        raise ValueError("outputs needs one number per catalogue")
    if mass is not None:
        ids, weight = np.asarray(mass[0]), np.asarray(mass[1], float)
        by = np.argsort(ids)
        ids, weight = ids[by], weight[by]
    sizes = np.array([len(t) for t in tables])
    first = np.concatenate([[0], np.cumsum(sizes)])
    total = first[-1]
    level = [np.asarray(t.raw("level")) if "level" in t else np.ones(len(t), int) for t in tables]
    descendant, fragment, accreted = np.full(total, -1), np.zeros(total, bool), np.zeros(total)
    links = []
    seen, before = np.empty(0, np.int64), None
    for step, table in enumerate(tables):
        part = [np.asarray(table.members(i, kind)) for i in range(len(table))]
        owner = np.repeat(np.arange(len(part)), [len(p) for p in part])
        part = np.concatenate(part) if part else np.empty(0, np.int64)
        by = np.argsort(part, kind="stable")
        part, owner = part[by], owner[by]
        if np.any(part[1:] == part[:-1]):
            raise ValueError(f"a particle of catalogue {step} belongs to two objects")
        w = np.ones(len(part))
        if mass is not None:
            at = np.minimum(np.searchsorted(ids, part), len(ids) - 1)
            if np.any(ids[at] != part):
                raise ValueError(f"catalogue {step} has particles without a mass")
            w = weight[at]
        new = ~np.isin(part, seen, assume_unique=True)
        accreted[first[step] : first[step + 1]] = np.bincount(owner, w * new, sizes[step])
        seen = np.union1d(seen, part)
        if before is not None:
            whole = np.bincount(owner, w, sizes[step])
            here = _shared(part, owner, w, *before, sizes[step - 1])
            here = _descend(*here, whole, sizes[step - 1], level[step], simplify)
            (new, old, given), son, gone = here
            links.append((new + first[step], old + first[step - 1], given / whole[new]))
            found = son >= 0
            descendant[first[step - 1] : first[step]][found] = son[found] + first[step]
            fragment[first[step] : first[step + 1]] = _fragments(
                new, old, gone, level[step], fragment[first[step - 1] : first[step]]
            )
        before = part, owner
    if links:
        new, old, share = (np.concatenate(x) for x in zip(*links, strict=True))
    else:
        new, old, share = np.empty(0, int), np.empty(0, int), np.empty(0)
    step = np.repeat(np.arange(1, len(tables) + 1), sizes)
    columns = _columns(tables)
    columns["step"] = Column(lambda: step)
    if all("scale_factor" in c.info for c in catalogs):
        a = np.array([c.info["scale_factor"] for c in catalogs])
        columns["scale_factor"] = Column(lambda: a[step - 1])
    if mass is None:
        columns["accreted_particles"] = Column(lambda: accreted.astype(int))
    else:
        columns["accreted_mass"] = Column(
            lambda: accreted, getattr(mass[1], "units", None) and str(mass[1].units)
        )
    if simplify:
        columns["fragment"] = Column(lambda: fragment)
    number = columns["ID"].read() if "ID" in columns else np.concatenate([np.arange(n) + 1 for n in sizes])
    tree = MergerTree(step, number, descendant, group(new, total), old, share, outputs)
    where = np.repeat(np.arange(len(tables)), sizes)
    kinds = set.intersection(*(set(t._members) for t in tables))
    members = {
        k: lambda i, k=k: tables[where[i]].members(i - first[where[i]], k)
        for k in tables[0]._members
        if k in kinds
    }
    info = dict(simplified=bool(simplify), outputs=None if outputs is None else list(outputs))
    table = Table(name, total, columns, tables[0]._registry, members)
    return Catalog(None, "ozymandias", {name: table}, info, tree=tree)


def _shared(part, owner, weight, old_part, old_owner, olds):
    """(new halo, old halo, mass they share), by new halo and then by falling mass."""
    at = np.minimum(np.searchsorted(old_part, part), max(len(old_part) - 1, 0))
    both = old_part[at] == part if len(old_part) else np.zeros(len(part), bool)
    key, at = np.unique(owner[both] * olds + old_owner[at[both]], return_inverse=True)
    given = np.bincount(at, weight[both], len(key))
    new, old = np.divmod(key, max(olds, 1))
    by = np.lexsort((old, -given, new))
    return new[by], old[by], given[by]


def _descend(new, old, given, whole, olds, level, simplify):
    """((new halo, progenitor, mass), descendant of each old halo, part of each new halo from others)."""
    gone = np.bincount(new, given, len(whole)) / np.where(whole > 0, whole, 1)
    # The descendant takes most of the mass; of equal ones, the first
    by = np.lexsort((new, -given, old))
    top = by[np.concatenate([[True], old[by][1:] != old[by][:-1]])] if len(by) else by
    son = np.full(olds, -1)
    son[old[top]] = new[top]
    if not simplify:
        return (new, old, given), son, gone
    start = group(new, len(whole))

    def dads(i):
        rows = np.arange(start[i], start[i + 1])
        return rows[son[old[rows]] == i]

    count = np.bincount(son[son >= 0], minlength=len(whole))
    todo = [i for i in np.flatnonzero((level > 1) & (count == 0))[::-1]]
    while todo:
        i = todo.pop()
        if len(dads(i)):
            continue
        choice = -1
        for row in range(start[i], start[i + 1]):
            if not given[row] > 0.5 * whole[i] * (1 - 1e-4):
                break
            rival = son[old[row]]
            main = dads(rival)[0]
            if old[main] != old[row] or (given[row] > given[main] and level[rival] >= level[i]):
                choice = row
        if choice < 0:
            continue
        rival = son[old[choice]]
        son[old[choice]] = i
        if level[rival] > 1 and len(dads(rival)) == 0:
            todo.append(rival)
    keep = son[old] == new
    return (new[keep], old[keep], given[keep]), son, gone


def _fragments(new, old, gone, level, before):
    """Halos whose progenitors are all fragments, or that have none but came mostly out of others."""
    count = np.bincount(new, minlength=len(level))
    real = np.bincount(new, ~before[old], len(level)) > 0
    return np.where(count > 0, ~real, (level > 1) | (gone > 0.5))


def _columns(tables):
    """The columns that all tables have, in the units of the first and with lengths in Mpc."""
    out = {}
    for key in tables[0]:
        if not all(key in t for t in tables):
            continue
        unit = tables[0].unit(key)
        if unit == "code_length":
            unit = "Mpc"

        def values(key=key, unit=unit):
            parts = [t.raw(key) if unit is None else t[key].to_value(unit) for t in tables]
            return np.concatenate([np.asarray(p) for p in parts])

        out[key] = Column(values, unit)
    return out
