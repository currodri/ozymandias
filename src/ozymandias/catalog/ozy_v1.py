"""Catalogues written by the Fortran version of Ozymandias (HDF5)."""

import warnings
from collections import defaultdict

import h5py
import numpy as np
import unyt

from .core import Catalog, Column, Result, Table
from .halomaker import MPC

GROUPS = {"halo_data": "halos", "galaxy_data": "galaxies"}
G = 4.30091e-9  # Mpc (km/s)**2 / Msun

# Version 1 copied these numbers from HaloMaker and gave them code units.
HALOMAKER = {
    "radius.total": (MPC, "Mpc"),
    "shape.total": (MPC, "Mpc"),
    "virial_quantities.radius": (MPC, "Mpc"),
    "virial_quantities.cvel": (1.0, "km/s"),
    "virial_quantities.temperature": (1.0, "K"),
    "energies.total_kinetic": (1e11, "Msun*km**2/s**2"),
    "angular_mom.total": (1e11 * MPC, "Msun*Mpc*km/s"),
    "NFW_r_c": (MPC, "Mpc"),
    "NFW_rho0": (1e11 / MPC**3, "Msun/Mpc**3"),
}
COPY = "energies.total_potential"  # holds the kinetic energy


def recognise(path):
    if not h5py.is_hdf5(path):
        return False
    with h5py.File(path) as f:
        return "ozy" in f.attrs and "unit_registry_json" in f.attrs


def _text(value):
    return value.decode() if isinstance(value, bytes) else value


def _unit(attrs):
    return next((_text(attrs[k]) for k in ("unit", "units") if k in attrs), None)


def read(path, correct=True):
    """Halos, galaxies and stored results of a version 1 catalogue.

    Many files label HaloMaker's radii, virial velocity and temperature, energies and angular
    momentum with code units, although they are in Mpc, km/s, K and 1e11 Msun. That is corrected
    where the numbers show it, and listed in ``corrections``. ``correct=False`` keeps the file's labels.
    """
    with h5py.File(path) as f:
        registry = unyt.UnitRegistry.from_json(_text(f.attrs["unit_registry_json"]))
        info = _simulation(f, registry)
        tables, notes = {}, []
        for group, name in GROUPS.items():
            if group in f:
                table = _table(path, f[group], name, registry)
                if correct and _mislabelled(table):
                    notes += _relabel(table)
                tables[name] = table
    if notes:
        warnings.warn(
            f"{path.name}: version 1 gave wrong units to columns copied from HaloMaker; they are corrected "
            "(see .corrections). Apertures that version 1 set in units of Rvir are not.",
            stacklevel=3,
        )
    return Catalog(path, "ozy_v1", tables, info, notes)


def _simulation(f, registry):
    group = f.get("simulation_attributes")
    if group is None:
        return {}
    units = {k: _text(v) for k, v in group["units"].attrs.items()} if "units" in group else {}
    info = {}
    for k, v in group.attrs.items():
        info[k] = unyt.unyt_quantity(v, units[k], registry=registry) if k in units else _text(v)
    if "physics" in group:
        info["physics"] = {k: bool(v) for k, v in group["physics"].attrs.items()}
    return info


def _reader(path, key, part=slice(None)):
    def read():
        with h5py.File(path) as f:
            return f[key][part]

    return read


def _table(path, group, name, registry):
    columns, members = {}, {}
    size = len(group["ID"])
    lists = group.get("lists", {})
    found = {k: v for k, v in group.items() if isinstance(v, h5py.Dataset)}
    found.update(group.get("dicts", {}))
    for k, v in found.items():
        if k.removesuffix("_start").removesuffix("_end") in lists or len(v) != size:
            continue
        columns[k] = Column(_reader(path, v.name), _unit(v.attrs))
    for k, v in lists.items():
        if f"{k}_start" not in found:
            continue
        first, last = found[f"{k}_start"][:], found[f"{k}_end"][:]
        members[k] = lambda i, key=v.name, a=first, b=last: _reader(path, key, slice(a[i], b[i]))()
    results = defaultdict(dict)
    for kind, objects in group.items():
        if kind in ("dicts", "lists") or not isinstance(objects, h5py.Group):
            continue
        for index, stored in objects.items():
            if len(stored):
                results[int(index)][kind] = _Results(path, stored.name, list(stored), registry)
    return Table(name, size, columns, registry, members, dict(results))


class _Results(dict):
    """Results by name, read when used."""

    def __init__(self, path, group, names, registry):
        super().__init__(dict.fromkeys(names))
        self._where = path, group, registry

    def __getitem__(self, name):
        if name not in self:
            raise KeyError(name)
        path, group, registry = self._where
        data = {}

        def visit(key, item):
            if not isinstance(item, h5py.Dataset):
                return
            values, unit = item[()], _unit(item.attrs)
            if h5py.check_string_dtype(item.dtype):
                data[key] = [_text(v) for v in np.ravel(values)]
            else:
                data[key] = values if unit is None else unyt.unyt_array(values, unit, registry=registry)

        with h5py.File(path) as f:
            f[group][name].visititems(visit)
            settings = {k: _text(v) for k, v in f[group][name].attrs.items()}
        return Result(settings, data)

    def values(self):
        return [self[k] for k in self]

    def items(self):
        return [(k, self[k]) for k in self]


def _mislabelled(table):
    """Whether the virial velocity contradicts the virial mass and radius unless it is in km/s."""
    names = [f"virial_quantities.{k}" for k in ("mass", "radius", "cvel")]
    if any(n not in table for n in names) or table.unit(names[2]) != "code_velocity":
        return False
    mass, radius, speed = (table[n] for n in names)
    ok = (mass.v > 0) & (radius.v > 0) & (speed.v > 0)
    if not ok.any():
        return False
    virial = G * mass[ok].to_value("Msun") / radius[ok].to_value("Mpc")
    return np.median(speed[ok].to_value("km/s") ** 2 / virial) > 1e3


def _relabel(table):
    notes, columns = [], table._columns
    kinetic = columns.get("energies.total_kinetic")
    if COPY in columns and kinetic and np.array_equal(columns[COPY].read(), kinetic.read()):
        del columns[COPY]
        notes.append(f"{table.name}: {COPY} was a copy of the kinetic energy and is removed")
    for name, (factor, unit) in HALOMAKER.items():
        old = columns.get(name)
        if old is None or old.unit == unit:
            continue
        columns[name] = Column(lambda read=old.read, factor=factor: read() * factor, unit)
        table._cache.pop(name, None)
        notes.append(f"{table.name}: {name} is in {unit}, not {old.unit or 'without units'}")
    return notes
