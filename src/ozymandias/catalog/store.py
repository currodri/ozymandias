"""One HDF5 file of results, with how each was made. It can be read without the simulation."""

import dataclasses
import datetime
import hashlib
import inspect
import json
import os
import re
from functools import cache
from pathlib import Path

import h5py
import numpy as np
import unyt

from ..rays import cameras
from ..rays.trace import Crossings, RayImage
from ..reduce.bins import Histogram, Profile
from ..reduce.grid import Grid
from ..reduce.maps import Map
from .core import Column, Table

METHODS = (
    "project",
    "grid",
    "slice",
    "trace",
    "radiate",
    "crossings",
    "histogram",
    "profile",
    "sum",
    "mean",
    "flux",
)
CLASSES = {
    c.__name__: c
    for c in (Map, Grid, Histogram, Profile, RayImage, Crossings, cameras.Parallel, cameras.Perspective,
              cameras.Healpix, cameras.Lines)
}  # fmt: skip
IGNORED = ("threads",)  # cannot change a result


class Store:
    """Results by name: ``store.run(...)`` computes one or finds it, ``store["name"]`` reads it."""

    def __init__(self, path):
        self.path = Path(path).expanduser()
        if self.path.exists() and not h5py.is_hdf5(self.path):
            raise ValueError(f"{self.path} is not an HDF5 file")
        if self.path.exists():
            with h5py.File(self.path, "r") as f:
                if "ozymandias_store" not in f.attrs:
                    raise ValueError(f"{self.path} is not a store of results")

    def __repr__(self):
        return f"<store {self.path.name}: {len(self)} results>"

    def __iter__(self):
        if not self.path.exists():
            return iter([])
        with h5py.File(self.path, "r") as f:
            return iter([_plain(k) for k in f["results"]])

    def __len__(self):
        return len(list(iter(self)))

    def __contains__(self, name):
        return name in list(self)

    def _open(self, name):
        if name not in self:
            raise KeyError(f"no result {name!r}; there are: {', '.join(self) or 'none'}")
        return h5py.File(self.path, "r")

    def __getitem__(self, name):
        with self._open(name) as f:
            group = f["results"][_safe(name)]
            registry = unyt.UnitRegistry.from_json(f["registries"][group.attrs["registry"]].asstr()[()])
            return _load(group["value"], registry)

    def about(self, name):
        """How a result was made: method, arguments, selection, definitions, snapshot and version."""
        with self._open(name) as f:
            return json.loads(f["results"][_safe(name)].attrs["recipe"])

    def run(self, name, table, method, *args, **kwargs):
        """``table.method(*args, **kwargs)``, computed only if this store lacks it.

        A stored result is used if everything that made it is the same: snapshot, configuration,
        selection, arguments, the field definitions involved and the version of the code. Otherwise it is
        computed again and replaces the old one.
        """
        recipe = describe(table, method, args, kwargs)
        if name in self and self.about(name).get("key") == recipe["key"]:
            return self[name]
        value = getattr(table, method)(*args, **kwargs)
        self._write(name, value, recipe, table.ds.units)
        return value

    def save(self, name, value, note="", replace=False):
        """Keep any numbers, arrays with units, results or catalogue table, with a note on their origin."""
        if name in self and not replace:
            raise ValueError(f"{name!r} exists; pass replace=True to change it")
        registry = _find_registry(value) or unyt.UnitRegistry()
        self._write(name, value, {"note": note, "version": _version()}, registry)

    def _write(self, name, value, recipe, registry):
        recipe = recipe | {"made": datetime.datetime.now(datetime.UTC).isoformat(timespec="seconds")}
        text = registry.to_json()
        digest = hashlib.sha256(text.encode()).hexdigest()[:16]
        key = _safe(name)
        with h5py.File(self.path, "a") as f:
            f.attrs["ozymandias_store"] = 1
            results, registries = f.require_group("results"), f.require_group("registries")
            if digest not in registries:
                registries[digest] = text
            new = f.create_group("unfinished") if "unfinished" not in f else _empty(f, "unfinished")
            new.attrs["recipe"], new.attrs["registry"] = json.dumps(recipe), digest
            _save(new, "value", value)
            if key in results:
                del results[key]
            f.move("unfinished", f"results/{key}")

    def __delitem__(self, name):
        self._open(name).close()
        with h5py.File(self.path, "a") as f:
            del f["results"][_safe(name)]

    def export(self, path, names=None):
        """Copy results to a new file, for example the data behind one figure."""
        names = [names] if isinstance(names, str) else list(self if names is None else names)
        path = Path(path).expanduser()
        for name in names:
            self._open(name).close()
        with h5py.File(self.path, "r") as old, h5py.File(path, "x") as new:
            new.attrs["ozymandias_store"] = 1
            new.create_group("results"), new.create_group("registries")
            for name in names:
                group = old["results"][_safe(name)]
                old.copy(group, new["results"])
                digest = group.attrs["registry"]
                if digest not in new["registries"]:
                    old.copy(old["registries"][digest], new["registries"])
        return Store(path)


def _safe(name):
    if not isinstance(name, str) or not name or name == ".":
        raise ValueError("the name of a result is text")
    return name.replace("%", "%25").replace("/", "%2F")


def _plain(key):
    return key.replace("%2F", "/").replace("%25", "%")


def _empty(f, name):
    del f[name]
    return f.create_group(name)


def _find_registry(value):
    for name in ("_registry", "registry"):
        if getattr(value, name, None) is not None:
            return getattr(value, name)
    if isinstance(value, unyt.unyt_array):
        return value.units.registry
    if isinstance(value, dict):
        value = list(value.values())
    if isinstance(value, list | tuple):
        return next((r for r in map(_find_registry, value) if r), None)
    return None


# -- writing and reading values ----------------------------------------------------------


def _save(parent, key, value):
    def node(kind):
        group = parent.create_group(key, track_order=True)
        group.attrs["kind"] = kind
        return group

    if isinstance(value, unyt.UnitRegistry):
        node("registry")
    elif value is None or isinstance(value, str | bool | int | float | np.generic):
        value = value.item() if isinstance(value, np.generic) else value
        node("json").attrs["value"] = json.dumps(value)
    elif isinstance(value, np.ndarray):
        plain = np.asarray(value)
        if plain.dtype.kind not in "biufc":
            raise TypeError(f"cannot store an array of {plain.dtype}")
        packed = dict(compression="gzip", compression_opts=4, shuffle=True) if plain.nbytes > 4096 else {}
        item = parent.create_dataset(key, data=plain, **packed)
        item.attrs["kind"] = "array"
        if isinstance(value, unyt.unyt_array):
            item.attrs["unit"] = str(value.units)
            item.attrs["single"] = isinstance(value, unyt.unyt_quantity)
    elif isinstance(value, list | tuple):
        group = node("list" if isinstance(value, list) else "tuple")
        for i, v in enumerate(value):
            _save(group, str(i), v)
    elif isinstance(value, dict):
        group = node("dict")
        group.attrs["keys"] = json.dumps(list(value))
        for i, v in enumerate(value.values()):
            _save(group, str(i), v)
    elif isinstance(value, Table):
        group = node("table")
        group.attrs["name"], group.attrs["size"] = value.name, len(value)
        for name in value:
            column = value[name]
            _save(group, _safe(name), column)
    elif type(value).__name__ in CLASSES and type(value) is CLASSES[type(value).__name__]:
        group = node("object")
        group.attrs["class"] = type(value).__name__
        for name, v in _fields(value).items():
            _save(group, name, v)
    else:
        raise TypeError(f"cannot store a {type(value).__name__}")


def _fields(value):
    if dataclasses.is_dataclass(value):
        return {f.name: getattr(value, f.name) for f in dataclasses.fields(value)}
    return dict(vars(value))


def _load(item, registry):
    kind = item.attrs["kind"]
    if kind == "registry":
        return registry
    if kind == "json":
        return json.loads(item.attrs["value"])
    if kind == "array":
        if "unit" not in item.attrs:
            return item[()] if item.shape else np.asarray(item[()])
        make = unyt.unyt_quantity if item.attrs["single"] else unyt.unyt_array
        return make(item[()], item.attrs["unit"], registry=registry)
    if kind in ("list", "tuple"):
        values = [_load(item[str(i)], registry) for i in range(len(item))]
        return values if kind == "list" else tuple(values)
    if kind == "dict":
        keys = json.loads(item.attrs["keys"])
        return {k: _load(item[str(i)], registry) for i, k in enumerate(keys)}
    if kind == "table":
        columns = {}
        for key in item:
            values = _load(item[key], registry)
            unit = str(values.units) if isinstance(values, unyt.unyt_array) else None
            columns[_plain(key)] = Column(np.asarray(values).view, unit)
        return Table(item.attrs["name"], int(item.attrs["size"]), columns, registry)
    if kind == "object" and item.attrs["class"] in CLASSES:
        return CLASSES[item.attrs["class"]](**{k: _load(item[k], registry) for k in item})
    raise ValueError(f"this file holds a {item.attrs.get('class', kind)!r}, unknown to this version")


# -- what makes a result -----------------------------------------------------------------


def _hash(*parts):
    h = hashlib.sha256()
    for part in parts:
        if isinstance(part, np.ndarray):
            h.update(f"{part.dtype}{part.shape}".encode())
            part = np.ascontiguousarray(part).tobytes()
        h.update(part if isinstance(part, bytes) else str(part).encode())
        h.update(b"\0")
    return h.hexdigest()[:16]


@cache
def _version():
    """Version of the package, and a digest of its code, which changes between releases too."""
    from .. import __version__

    root = Path(__file__).parents[1]
    return f"{__version__} {_hash(*(p.read_bytes() for p in sorted(root.rglob('*.py'))))}"


def _snapshot(ds):
    """What identifies an output wherever it is copied: its name, header, and the files' sizes."""
    if not hasattr(ds, "_identity"):
        path = Path(ds.reader.path)
        files = sorted(f for f in path.rglob("*") if f.is_file())
        found = [(f.relative_to(path).as_posix(), f.stat().st_size) for f in files]
        headers = [f.read_bytes() for f in files if f.name.startswith("info")]
        ds._identity = {"name": path.resolve().name, "time": ds.meta.time, "digest": _hash(found, *headers)}
    return ds._identity


def _describe(value):
    """A value as JSON; long arrays by digest."""
    if value is None or isinstance(value, str | bool | int | float):
        return value
    if isinstance(value, np.generic):
        return value.item()
    if isinstance(value, np.ndarray):
        numbers = np.asarray(value)
        out = {"array": numbers.tolist() if numbers.size <= 32 else _hash(numbers)}
        return out | {"unit": str(value.units)} if hasattr(value, "units") else out
    if isinstance(value, list | tuple):
        return [_describe(v) for v in value]
    if isinstance(value, dict):
        return {str(k): _describe(v) for k, v in value.items()}
    if type(value).__name__ in CLASSES:
        return {"class": type(value).__name__} | {k: _describe(v) for k, v in _fields(value).items()}
    raise TypeError(f"cannot describe a {type(value).__name__} as part of a stored result")


def _selection(table):
    if hasattr(table, "parent"):
        rows = {"rows": len(table), "digest": _hash(np.asarray(table.rows))}
        return _selection(table.parent) | {"where": rows, "frame": _describe(vars(table.frame))}
    region = table.region
    out = {"table": type(table).__name__, "frame": _describe(vars(table.frame))}
    if region is not None:
        out["region"] = {"shape": type(region).__name__} | {k: _describe(v) for k, v in vars(region).items()}
    for name in ("kind", "levelmax", "overlap"):
        if hasattr(table, name):
            out[name] = _describe(getattr(table, name))
    return out


def _texts(value):
    if isinstance(value, str):
        yield value
    elif isinstance(value, dict):
        yield from _texts(list(value.values()))
    elif isinstance(value, list | tuple):
        for v in value:
            yield from _texts(v)


def _ingredients(ds, arguments):
    """Definitions, gravity sources and data files that the arguments refer to, directly or not."""
    known, found, sources, files = ds.fields.definitions, {}, {}, {}
    todo = [(text, Path.cwd()) for text in _texts(arguments)]
    while todo:
        text, folder = todo.pop()
        for file in re.findall(r"""interp\(\s*["']([^"']+)["']""", text):
            files[Path(file).name] = _hash((folder / Path(file).expanduser()).read_bytes())
        for name in set(re.findall(r"[A-Za-z_]\w*", text)):
            if name in ds.sources and name not in sources:
                s = ds.sources[name]
                sources[name] = {"theta": s.theta, "method": s.method, "digest": _hash(s.x, s.mass, s.h)}
            if name not in known or name in found:
                continue
            item = known[name]
            found[name] = {"units": item.units, "params": _describe(item.params)}
            if item.function is None:
                found[name]["expr"] = item.expr
                todo.append((item.expr, item.folder))
            else:
                found[name]["code"] = _code(item.function)
                todo += [(other, Path.cwd()) for other in known]  # it may use any of them
    return {k: v for k, v in (("fields", found), ("sources", sources), ("files", files)) if v}


def _code(function):
    try:
        return inspect.getsource(function)
    except (OSError, TypeError):
        code = function.__code__
        return _hash(code.co_code, repr(code.co_consts), code.co_names)


def describe(table, method, args, kwargs):
    """Everything that determines the result of a method, and a key made from it."""
    if method not in METHODS:
        raise ValueError(f"results of {method!r} are not stored; use one of {', '.join(METHODS)}")
    bound = inspect.signature(getattr(table, method)).bind(*args, **kwargs)
    bound.apply_defaults()
    arguments = {k: _describe(v) for k, v in bound.arguments.items() if k not in IGNORED}
    if "backend" in arguments:
        arguments["backend"] = arguments["backend"] or os.environ.get("OZY_BACKEND") or "cpu"
    recipe = {
        "method": method,
        "arguments": arguments,
        "selection": _selection(table),
        **_ingredients(table.ds, arguments),
        "config": _describe(table.ds.reader.config),
        "snapshot": _snapshot(table.ds),
        "version": _version(),
    }
    return recipe | {"key": _hash(json.dumps(recipe, sort_keys=True))}
