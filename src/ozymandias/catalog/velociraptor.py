"""VELOCIraptor catalogues in HDF5: ``NAME.properties``, ``.catalog_groups``, ``.catalog_particles``."""

import re

import h5py
import numpy as np
import unyt

from .core import Catalog, Column, Table

COUNTS = {"File_id", "Num_of_files", "Num_of_groups", "Total_num_of_groups"}
DIMENSIONS = ("Mass", "Length", "Velocity", "Time")
# What VELOCIraptor divides by h, and lengths by the scale factor too, when it writes comoving units
COMOVING = {(1, 0, 0, 0), (0, 1, 0, 0), (1, 1, 1, 0)}


def recognise(path):
    if not h5py.is_hdf5(path):
        return False
    with h5py.File(path, "r") as f:
        return "Num_of_groups" in f and "Num_of_files" in f and "ID" in f


def _parts(path):
    """All files of a catalogue written by several processes, in order."""
    match = re.fullmatch(r"(.*\.properties)(\.\d+)?", path.name)
    if not match:
        raise ValueError(f"{path}: open the file of properties, NAME.properties or NAME.properties.0")
    with h5py.File(path, "r") as f:
        count = int(f["Num_of_files"][0])
    if match[2] is None:
        if count > 1:
            raise ValueError(f"{path} is one of {count} files, but its name has no number")
        return [path]
    files = [path.with_name(f"{match[1]}.{i}") for i in range(count)]
    missing = [f.name for f in files if not f.is_file()]
    if missing:
        raise FileNotFoundError(
            f"{path.parent}: {count} files belong together; missing: {', '.join(missing[:5])}"
        )
    return files


def _number(attributes, *names):
    for name in names:
        if name in attributes:
            value = attributes[name]
            return float(value.decode() if isinstance(value, bytes) else np.ravel(value)[0])
    return None


def read(path, name="halos"):
    """Halos with physical units. Any numbered file opens the whole set.

    If the file says that it uses comoving units with h, masses, lengths and angular momenta are converted to
    physical ones, as listed in ``corrections``; VELOCIraptor leaves energies and other columns physical.
    ``host`` is the row of the host of a subhalo, or -1. Members are the identifiers of ``bound`` and
    ``unbound`` particles.
    """
    files = _parts(path)
    sizes, shapes = [], None
    for file in files:
        with h5py.File(file, "r") as f:
            sizes.append(int(f["Num_of_groups"][0]))
            if shapes is None:
                head = {**f.attrs, **(f["UnitInfo"].attrs if "UnitInfo" in f else {})}
                about = dict(f["SimulationInfo"].attrs) if "SimulationInfo" in f else {}
                shapes = {k: _dimensions(v) for k, v in f.items() if isinstance(v, h5py.Dataset)}
                total = int(f["Total_num_of_groups"][0])
    if sum(sizes) != total:
        raise ValueError(f"{path}: the files hold {sum(sizes)} halos, not {total}")
    units = {
        "Mass": (_number(head, "Mass_unit_to_solarmass"), "Msun"),
        "Length": (_number(head, "Length_unit_to_kpc"), "kpc"),
        "Velocity": (_number(head, "Velocity_unit_to_kms", "Velocity_to_kms"), "km/s"),
    }
    missing = [k for k, (factor, _) in units.items() if not factor]
    if missing:
        raise ValueError(f"{path} does not give its units of {', '.join(missing).lower()}")
    comoving = bool(_number(head, "Comoving_or_Physical"))
    h, a = _number(about, "h_val"), _number(about, "ScaleFactor", "Time")
    a = _number(head, "Time") if a is None else a
    corrections = []
    if comoving:
        if not h or not a:
            raise ValueError(f"{path} uses comoving units, but does not give h and the scale factor")
        corrections.append(f"comoving units converted to physical ones with h = {h:g}, a = {a:g}")
    rates = {
        (1, 0, 0, -1): (_number(head, "SFR_unit_to_solarmassperyear"), "Msun/yr"),
        (0, 0, 0, 1): (_number(head, "Stellar_age_unit_to_yr"), "yr"),
    }

    def join(key):
        parts = []
        for file, n in zip(files, sizes, strict=True):
            with h5py.File(file, "r") as f:
                part = f[key][:]
            if len(part) != n:
                raise ValueError(f"{file}: column {key} has {len(part)} rows, not {n}")
            parts.append(part)
        return np.concatenate(parts)

    def column(key, dims):
        factor, unit = 1.0, None
        if dims in rates and rates[dims][0]:
            factor, unit = rates[dims]
        elif any(dims) and dims[3] == 0 and dims != (4, 0, 0, 0):  # 4: how it marks temperatures
            names = []
            for power, kind in zip(dims, DIMENSIONS[:3], strict=False):
                if power:
                    factor *= units[kind][0] ** power
                    names.append(f"({units[kind][1]})**{power:g}")
            unit = "*".join(names)
            if comoving and dims in COMOVING:
                factor *= (a / h) ** dims[1] / h ** dims[0]
        if unit is None:
            return Column(lambda: join(key))
        return Column(lambda: join(key).astype(float) * factor, str(unyt.Unit(unit)))

    columns = {key: column(key, dims) for key, dims in shapes.items() if key not in COUNTS}
    if "hostHaloID" in columns:
        columns["host"] = Column(lambda: _hosts(join("ID"), join("hostHaloID")))
    info = {
        k: v for k, v in (("scale_factor", a), ("h", h), ("omega_matter", _number(about, "Omega_m"))) if v
    }
    info |= dict(files=len(files), comoving=comoving)
    members = _members(files, sizes)
    table = Table(name, total, columns, unyt.UnitRegistry(), members)
    return Catalog(path, "velociraptor", {name: table}, info, corrections)


def _dimensions(item):
    return tuple(float(_number(item.attrs, f"Dimension_{d}") or 0) for d in DIMENSIONS)


def _hosts(ids, hosts):
    order = np.argsort(ids)
    hosts = hosts.astype(np.int64)
    if len(ids) == 0:
        return hosts
    place = np.minimum(np.searchsorted(ids[order], hosts.astype(ids.dtype)), len(ids) - 1)
    return np.where((hosts > 0) & (ids[order[place]] == hosts.astype(ids.dtype)), order[place], -1)


def _members(files, sizes):
    first = np.concatenate([[0], np.cumsum(sizes)])
    beside = lambda file, kind: file.with_name(file.name.replace(".properties", kind))  # noqa: E731

    def lister(offset, kind):
        def get(i):
            part = int(np.searchsorted(first, i, side="right")) - 1
            k = i - first[part]
            with h5py.File(beside(files[part], ".catalog_groups"), "r") as f:
                begin = int(f[offset][k])
                end = int(f[offset][k + 1]) if k + 1 < sizes[part] else None
            with h5py.File(beside(files[part], kind), "r") as f:
                return f["Particle_IDs"][begin:end]

        return get

    kinds = {
        "bound": ("Offset", ".catalog_particles"),
        "unbound": ("Offset_unbound", ".catalog_particles.unbound"),
    }
    return {
        name: lister(offset, kind)
        for name, (offset, kind) in kinds.items()
        if all(beside(f, k).is_file() for f in files for k in (".catalog_groups", kind))
    }
