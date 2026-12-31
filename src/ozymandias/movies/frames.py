"""Frames of a movie: maps that RAMSES wrote while running, or views of snapshots."""

import pickle
import re
import warnings
from collections.abc import Mapping
from pathlib import Path

import numpy as np
import unyt

from ..dataset import _registry, load
from ..fields.compiler import evaluate
from ..fields.dimensions import UnitError
from ..fields.registry import FieldSet, MissingField
from ..finders.cosmology import Cosmology
from ..io.base import Field, Metadata
from ..io.ramses import text
from ..io.ramses.layout import Records
from ..reduce.maps import Map
from .camera import MovieCamera

# What movie.f90 writes under each name. "P" is the total energy density, not the pressure, and
# "|v|" is multiplied by the square root of the density.
_UNITS = [
    (r"dens", "code_density"),
    (r"temp|TK", "K"),
    (r"v[xyz]", "code_velocity"),
    (r"P|pmag", "code_pressure"),
    (r"b[xyz][lr]?", "code_magnetic"),
    (r"dm|stars", "code_mass"),  # per pixel
    (r"Z|x(H2|HI|HII|HeII|HeIII)|DTM", "dimensionless"),
    (r"\|v\|", "code_velocity * code_density**0.5"),
]


def _unit(name):
    return next((u for pattern, u in _UNITS if re.fullmatch(pattern, name)), None)


def identifier(name):
    """How expressions call a map whose name is not a word: ``|v|`` is ``_v_``."""
    word = re.sub(r"\W", "_", name)
    return word if not word[:1].isdigit() else "_" + word


def read_map(path):
    """``(time, widths, image)`` of a RAMSES ``.map`` file; the image has shape (ny, nx), y upwards."""
    with Records(path) as f:
        head = f.reals(4)
        nx, ny = (int(n) for n in f.ints())
        data = f.reals(nx * ny)
    return float(head[0]), tuple(float(w) for w in head[1:]), data.reshape(ny, nx)


class _Reader:
    """Lets the field framework treat the pixels of an image like cells."""

    particle_fields = {}

    def __init__(self, units):
        self.cell_fields = {identifier(n): Field(n, "map", i, u) for i, (n, u) in enumerate(units.items())}
        self.cell_fields["pixel_area"] = Field("pixel_area", "map", len(units), "code_length**2")


def _age(meta, cosmology):
    if cosmology is None:
        return meta.time * meta.unit_t
    return cosmology.seconds()


class Frame:
    """One image of a movie, with its time and units.

    ``frame["dens"]`` is a map with units and ``frame.eval("dens / m_p", "cm**-3")`` an expression, which
    may also use ``pixel_area`` and the definitions in ``frame.fields``. ``frame.image`` is the same
    kind of ``Map`` that ``project`` returns.
    """

    def __init__(self, number, image, meta, sinks=None, definitions=()):
        self.number, self.image, self.meta = number, image, meta
        self._sinks = sinks
        self.reader = _Reader(image.units)
        self.units = image.registry
        self.fields = FieldSet(self)
        for files, table in definitions:
            for file in files:
                self.fields.load(file)
            self.fields.define_all(table)

    def __repr__(self):
        ny, nx = self.shape
        return f"<frame {self.number}: {nx} x {ny} pixels, {', '.join(self.image.units)}>"

    @property
    def shape(self):
        return next(iter(self.image.data.values())).shape

    @property
    def time(self):
        return unyt.unyt_quantity(self.meta.time, "code_time", registry=self.units)

    @property
    def cosmology(self):
        return Cosmology.of(self)

    @property
    def redshift(self):
        """None if the simulation does not expand."""
        c = self.cosmology
        return None if c is None else 1 / c.a - 1

    @property
    def age(self):
        """Time since the Big Bang, or the time of the simulation if it does not expand; in seconds."""
        return _age(self.meta, self.cosmology)

    @property
    def widths(self):
        left, right, bottom, top = self.image.extent
        return right - left, top - bottom

    def __getitem__(self, name):
        if name in self.image.units:
            if self.image.units[name] is None:
                return unyt.unyt_array(self.image.data[name], "dimensionless")
            return self.image[name]
        return self.eval(name)

    def eval(self, expression, units=None):
        if self.image.units.get(expression) is not None:  # also names with another meaning, like "level"
            values = self.image[expression]
            try:
                return values.to(units) if units else values
            except unyt.exceptions.UnitConversionError as error:
                raise UnitError(f"{expression!r} has other units: {error}") from None
        fields = self.fields
        raw = self.reader.cell_fields
        if expression in self.image.units:
            expression = identifier(expression)
        if expression in fields.definitions and units is None:
            units = fields.definitions[expression].units
        program = fields.expression(expression, raw, units)
        arrays = [self._array(kind, name) for kind, name in program.arrays]
        if program.params:
            raise MissingField(f"{expression!r} uses the frame of a snapshot, which images do not have")
        n = int(np.prod(self.shape))
        values = evaluate(program, arrays, [], n, threads=1)
        if program.result.vector:
            raise ValueError(f"{expression!r} is a vector; an image needs a number")
        units = units or self.fields.system.name(program.result.dim)
        return unyt.unyt_array(values.reshape(self.shape), units, registry=self.units)

    def unit(self, field):
        """Unit of what ``frame[field]`` gives; None if the file does not say."""
        return self.image.units[field] if field in self.image.units else str(self[field].units)

    def _array(self, kind, name):
        if kind != "raw":
            what = name[0] if isinstance(name, tuple) else name
            raise MissingField(f"images have no {what!r}; for the size of a pixel use 'pixel_area'")
        if name == "pixel_area":
            ny, nx = self.shape
            width, height = self.widths
            return np.full(nx * ny, width * height / (nx * ny))
        return np.ascontiguousarray(self.image.data[self.reader.cell_fields[name].name]).ravel()

    def sinks(self):
        """Sinks inside the view: ``(x, y, mass)`` in code units, x and y from the image centre."""
        found = self._sinks() if callable(self._sinks) else self._sinks
        if found is None:
            return np.empty((0, 3))
        x, y, mass = found
        width, height = self.widths
        keep = (np.abs(x) <= width / 2) & (np.abs(y) <= height / 2)
        return np.stack([x, y, mass], axis=1)[keep]

    def save(self, path, names=None):
        image = self.image
        data = {}
        for name in names or image.data:
            values = np.asarray(image.data[name])
            data[name] = _short(values)
        state = {
            "number": self.number,
            "data": data,
            "units": {n: image.units[n] for n in data},
            "extent": image.extent,
            "meta": self.meta,
            "sinks": self._sinks() if callable(self._sinks) else self._sinks,
        }
        temporary = Path(path).with_suffix(".part")
        with open(temporary, "wb") as f:
            pickle.dump(state, f)
        temporary.replace(path)


def _short(values):
    """Single precision, where its range is enough."""
    size = np.abs(values[np.isfinite(values) & (values != 0)])
    fits = size.size == 0 or (size.max() < 1e37 and size.min() > 1e-37)
    return values.astype("f4") if fits else values


class _Files(Mapping):
    """Maps of one frame, read when used."""

    def __init__(self, paths, read):
        self.paths, self.read = paths, read

    def __iter__(self):
        return iter(self.paths)

    def __len__(self):
        return len(self.paths)

    def __getitem__(self, name):
        if name not in self.read:
            self.read[name] = read_map(self.paths[name])[2]
        return self.read[name]


def _definitions(fields, define):
    files = [fields] if isinstance(fields, str | Path) else list(fields or [])
    return ([Path(f).expanduser().resolve() for f in files], dict(define or {}))


class MovieMaps:
    """The movie of one camera. ``maps[12]`` is frame 12; ``maps.numbers`` lists the frames."""

    def __init__(self, path, camera=1, namelist=None, fields=None, define=None):
        path = Path(path).expanduser()
        inside = path / f"movie{camera}"
        self.path = inside if inside.is_dir() else path
        match = re.fullmatch(r"movie(\d+)", self.path.name)
        self.camera = int(match[1]) if match else camera
        self.files = {}
        for file in self.path.glob("*.map") if self.path.is_dir() else ():
            match = re.fullmatch(r"(.+)_(\d{5,})\.map", file.name)
            if match:
                self.files.setdefault(int(match[2]), {})[match[1]] = file
        if not self.files:
            raise FileNotFoundError(f"no movie maps in {inside} or {path}")
        self.files = {n: dict(sorted(f.items())) for n, f in sorted(self.files.items())}
        self.run = self.path.parent
        self.definitions = [_definitions(fields, define)]
        self._namelist = Path(namelist).expanduser() if namelist else None
        if namelist and not self._namelist.is_file():
            raise FileNotFoundError(f"no namelist at {namelist}")
        self._cameras = {}

    def __repr__(self):
        return f"<movie {self.path}, {len(self)} frames, maps {', '.join(self.names)}>"

    def __len__(self):
        return len(self.files)

    def __iter__(self):
        return (self[n] for n in self.files)

    @property
    def numbers(self):
        return list(self.files)

    @property
    def names(self):
        """Maps that every frame has."""
        return sorted(set.intersection(*(set(f) for f in self.files.values())))

    def _info(self, number):
        own = self.path / f"info_{number:05d}.txt"
        if own.is_file():
            return text.read_info(own), True
        for file in sorted(self.run.glob("output_*/info_[0-9]*.txt")):
            return text.read_info(file), False
        raise FileNotFoundError(f"no info_{number:05d}.txt in {self.path}, nor an output in {self.run}")

    def age(self, number):
        return self[number].age

    def complete(self, expressions):
        """Numbers of the frames that have every map these expressions need."""
        most = sorted({name for paths in self.files.values() for name in paths})
        frame = self[self.numbers[0]]
        frame.reader = _Reader({name: _unit(name) for name in most})
        needed = set()
        for e in expressions:
            e = identifier(e) if e in most else e
            try:
                program = frame.fields.expression(e, frame.reader.cell_fields)
            except MissingField as error:
                raise MissingField(f"{self.path}: {error}") from None
            needed |= {frame.reader.cell_fields[n].name for kind, n in program.arrays if kind == "raw"}
        needed.discard("pixel_area")
        found = [n for n, paths in self.files.items() if needed <= set(paths)]
        if not found:
            raise ValueError(f"no frame in {self.path} has all of {', '.join(sorted(needed))}")
        return found

    def _camera(self, info):
        key = (float(info["boxlen"]), info.get("H0", 1.0) > 1)
        if key not in self._cameras:
            files = sorted(self.run.glob("output_*/namelist.txt"))
            file = self._namelist or (files[0] if files else None)
            read = text.read_namelist(file) if file else {}
            self._cameras[key] = MovieCamera.read(read, self.camera, *key)
        return self._cameras[key]

    def __getitem__(self, number):
        try:
            paths = self.files[number]
        except KeyError:
            raise KeyError(f"no frame {number} in {self.path}") from None
        first = next(iter(paths))
        clock, (dx, dy, dz), values = read_map(paths[first])
        info, own = self._info(number)
        params = dict(info)
        if not own:
            if info.get("H0", 1.0) > 1:
                raise FileNotFoundError(
                    f"{self.path} has no info_{number:05d}.txt, which gives the units of an expanding box"
                )
            params["time"] = clock
        meta = Metadata(
            format="ramses movie",
            ndim=2,
            ndomain=1,
            levelmin=int(info["levelmin"]),
            levelmax=int(info["levelmax"]),
            boxlen=float(info["boxlen"]),
            coarse_size=float(info["boxlen"]),
            ncoarse=(1, 1, 1),
            periodic=(False,) * 3,
            time=float(params["time"]),
            unit_l=float(info["unit_l"]),
            unit_d=float(info["unit_d"]),
            unit_t=float(info["unit_t"]),
            params=params,
        )
        camera = self._camera(info)
        when = float(info["aexp"]) if info.get("H0", 1.0) > 1 else meta.time
        center, basis = camera.at(when) if camera else (None, None)
        image = Map(
            _Files(paths, {first: values}),
            {n: _unit(n) for n in paths},
            (-dx / 2, dx / 2, -dy / 2, dy / 2),
            basis,
            None if center is None else tuple(center.tolist()),
            dz,
            camera.method if camera else None,
            None,
            _registry(meta),
        )
        return Frame(number, image, meta, lambda: self._sinks(number, image, camera, when), self.definitions)

    def _sinks(self, number, image, camera, when):
        """RAMSES writes the sinks for the first camera only."""
        for folder in (self.path, self.run / "movie1"):
            files = [folder / f"sink_{number:05d}.{end}" for end in ("txt", "csv")]
            file = next((f for f in files if f.is_file()), None)
            if file:
                break
        else:
            return None
        x, mass = _sink_table(file)
        if len(x) == 0:
            return None
        if camera is None:
            raise FileNotFoundError(
                f"to place sinks, the view of camera {self.camera} is needed: give namelist='...'"
            )
        seen = (x - image.center) @ image.basis.T
        size = camera.scale(when, seen[:, 2])
        ahead = (size > 0) & (np.abs(seen[:, 2]) <= image.depth / 2)
        return tuple((seen[:, :2] * size[:, None])[ahead].T) + (mass[ahead],)


def _sink_table(path):
    """Positions and masses in code units."""
    try:
        data, _ = text.read_table(path)
    except ValueError:  # older files have no names: number, mass, x, y, z, ...
        rows = np.loadtxt(path, delimiter=",", usecols=range(5), ndmin=2)
        return rows[:, 2:5], rows[:, 1]
    names = {n.strip().lower(): v for n, v in data.items()}
    if not names or len(next(iter(names.values()))) == 0:
        return np.empty((0, 3)), np.empty(0)
    x = np.stack([np.asarray(names[a], float) for a in "xyz"], axis=1)
    return x, np.asarray(names["msink"] if "msink" in names else names["mass"], float)


class Snapshots:
    """A movie of views computed from outputs.

    ``view`` takes a dataset and returns a map, such as ``lambda ds: ds.cells().project("density")``.
    Everything a panel needs must be in that map.
    """

    computed = True  # frames are worth keeping

    def __init__(self, outputs, view, config=None, fields=None, define=None):
        if isinstance(outputs, str | Path):
            outputs = Path(outputs).expanduser()
            found = [outputs] if "output_" in outputs.name else outputs.glob("output_[0-9]*")
            if any(c in outputs.name for c in "*?["):
                found = outputs.parent.glob(outputs.name)
            outputs = found
        self.outputs = {}
        for path in sorted(Path(p).expanduser() for p in outputs):
            match = re.search(r"(\d+)$", path.name)
            if path.is_dir() and match:
                self.outputs[int(match[1])] = path
        if not self.outputs:
            raise FileNotFoundError("no outputs for this movie")
        self.view, self.config, self.fields = view, config, fields
        self.definitions = [([], dict(define or {}))]

    def __len__(self):
        return len(self.outputs)

    def __iter__(self):
        return (self[n] for n in self.outputs)

    @property
    def numbers(self):
        return list(self.outputs)

    def complete(self, expressions):
        return self.numbers

    def age(self, number):
        ds = load(self.outputs[number], self.config)
        return _age(ds.meta, Cosmology.of(ds))

    def __getitem__(self, number):
        ds = load(self.outputs[number], self.config, self.fields)
        image = self.view(ds)
        if not isinstance(image, Map):
            raise TypeError("the view of a snapshot must return a map, as project() or slice() do")
        return Frame(number, image, ds.meta, lambda: _seen(ds, image), self.definitions)


def sinks_of(ds):
    """Positions and masses of the sinks in code units, or None."""
    data, _ = ds.sinks()
    names = {n.lower(): v for n, v in data.items()}
    x = [names.get(a, names.get(f"position_{a}")) for a in "xyz"]
    mass = names.get("msink", names.get("mass"))
    if any(v is None for v in (*x, mass)):
        if data:
            warnings.warn("sinks not drawn: the file does not name x, y, z and msink", stacklevel=2)
        return None
    return np.stack([np.asarray(v, float) for v in x], axis=1), np.asarray(mass, float)


def _seen(ds, image):
    found = sinks_of(ds) if ds.meta.ndim == 3 else None
    if found is None:
        return None
    x, mass = found
    x = x - np.asarray(image.center, float)
    width = np.where(ds.meta.periodic, ds.meta.width, np.inf)
    x -= np.where(np.isfinite(width), width, 0) * np.rint(x / width)
    x = x @ np.asarray(image.basis).T
    near = np.abs(x[:, 2]) <= image.depth / 2 if image.depth else np.ones(len(x), bool)
    return x[near, 0], x[near, 1], mass[near]


class Saved:
    """Frames kept in files, so that slow views are computed once."""

    def __init__(self, folder, numbers, definitions):
        self.folder, self.numbers, self.definitions = Path(folder), list(numbers), definitions

    def file(self, number):
        return self.folder / f"view_{number:05d}.pkl"

    def __getitem__(self, number):
        with open(self.file(number), "rb") as f:
            s = pickle.load(f)
        image = Map(s["data"], s["units"], s["extent"], None, None, None, None, None, _registry(s["meta"]))
        return Frame(s["number"], image, s["meta"], s["sinks"], self.definitions)
