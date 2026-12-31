"""User-defined fields. The package itself defines none."""

import re
import tomllib
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from .compiler import ExpressionError, Program, Translator, Value, literal
from .dimensions import NONE, System, UnitError, multiply

# Physical constants available by name unless a field or parameter uses the name: CODATA 2022, in SI.
# Those of unyt 3.2 are older; its proton mass differs by 7e-7.
CONSTANTS = {
    "k_B": (1.380649e-23, "J/K"),
    "m_p": (1.67262192595e-27, "kg"),
    "m_e": (9.1093837139e-31, "kg"),
    "G": (6.67430e-11, "m**3/kg/s**2"),
    "c_light": (299792458.0, "m/s"),
    "h_planck": (6.62607015e-34, "J*s"),
    "sigma_SB": (5.6703744191844e-8, "W/m**2/K**4"),
}
GEOMETRY = {"level", "dx", "volume", "x", "y", "z", "position"}
FRAME = {"offset", "radius", "rhat", "axis", "bulk_velocity"}
RESERVED = GEOMETRY | FRAME | {"pi"}


class MissingField(KeyError):
    def __str__(self):
        return self.args[0]


@dataclass(frozen=True)
class Definition:
    name: str
    expr: str | None
    units: str | None
    function: object = None
    params: dict = field(default_factory=dict, hash=False)
    folder: Path = Path(".")
    origin: str = "define()"


def _axes(names):
    """Vector name -> component names, from ``v_x`` or ``B_x_left`` patterns."""
    groups = {}
    for name in names:
        match = re.fullmatch(r"(.+)_([xyz])(_.+)?", name)
        if match:
            groups.setdefault(match[1] + (match[3] or ""), {})[match[2]] = name
    return {
        g: [c[a] for a in "xyz"[: len(c)]]
        for g, c in groups.items()
        if g not in names and list(sorted(c)) == list("xyz"[: len(c)])
    }


class FieldSet:
    """All definitions of one dataset."""

    def __init__(self, ds):
        self.ds = ds
        self.system = System(ds.units)
        self.definitions = {}
        self.version = 0  # changes with every definition, so tables can drop old results
        self._loaded = set()

    def __iter__(self):
        return iter(self.definitions)

    # -- adding definitions ----------------------------------------------------------

    def _add(self, new, replace):
        if not re.fullmatch(r"[A-Za-z_]\w*", new.name):
            raise ValueError(f"{new.name!r} is not a valid field name")
        raw = new.name in self.ds.reader.cell_fields
        if raw or new.name in RESERVED:
            kind = "a raw field of this output" if raw else "built-in geometry"
            raise ValueError(f"{new.name!r} is {kind}; choose another name")
        if new.name in self.definitions and not replace:
            old = self.definitions[new.name].origin
            raise ValueError(f"{new.name!r} is already defined by {old}; pass replace=True to change it")
        self.definitions[new.name] = new
        self.version += 1

    def define(self, name, expr, units=None, params=None, replace=False):
        before = dict(self.definitions)
        self._add(Definition(name, expr, units, params=dict(params or {}), folder=Path.cwd()), replace)
        try:
            self.check(name)
        except Exception:
            self.definitions = before
            raise

    def define_all(self, table):
        """Several definitions in any order, ``{name: expression or {"expr": ..., "units": ...}}``.

        As in a field file, those that lack an ingredient are only reported when used.
        """
        before = dict(self.definitions)
        try:
            for name, item in table.items():
                item = {"expr": item} if isinstance(item, str) else item
                params = dict(item.get("params", {}))
                self._add(Definition(name, item["expr"], item.get("units"), params=params), False)
            for name in table:
                try:
                    self.check(name)
                except MissingField:
                    pass
        except Exception:
            self.definitions = before
            raise

    def function(self, name, units=None, replace=False):
        def decorate(f):
            self._add(Definition(name, None, units, function=f, origin="@ds.field"), replace)
            return f

        return decorate

    def load(self, path, replace=False):
        """Read a TOML field file and the files it includes."""
        path = Path(path).expanduser().resolve()
        before, loaded = dict(self.definitions), set(self._loaded)
        try:
            names, _ = self._load(path, replace)
            for name in names:
                try:
                    self.check(name)
                except MissingField:
                    pass  # this output lacks an ingredient; reported if the field is used
        except Exception:
            self.definitions, self._loaded = before, loaded
            raise
        return names

    def _load(self, path, replace):
        if path in self._loaded:
            return [], {}
        self._loaded.add(path)
        with open(path, "rb") as f:
            data = tomllib.load(f)
        unknown = set(data) - {"include", "params", "fields"}
        if unknown:
            raise ValueError(f"{path}: unknown sections {sorted(unknown)}")
        names, params = [], {}
        for other in data.get("include", []):
            more, inherited = self._load((path.parent / other).resolve(), replace)
            names += more
            params |= inherited
        params |= data.get("params", {})
        for name, item in data.get("fields", {}).items():
            if set(item) - {"expr", "units", "description"} or "expr" not in item:
                raise ValueError(f"{path}: field {name!r} takes expr, units and description")
            new = Definition(name, item["expr"], item.get("units"), None, params, path.parent, path.name)
            self._add(new, replace)
            names.append(name)
        return names, params

    def check(self, name):
        """Translate for cells, or for a particle type that has the ingredients."""
        try:
            return self.program(name, self.ds.reader.cell_fields)
        except MissingField as error:
            for fields in self.ds.reader.particle_fields.values():
                try:
                    return self.program(name, fields)
                except MissingField:
                    continue
            raise error from None

    # -- resolving names -------------------------------------------------------------

    def program(self, name, raw):
        """Kernel for a defined field, converted to its declared units."""
        program = Program()
        value = self._defined(program, name, raw, ())
        program.result = self._convert(program, value, self.definitions[name].units, name)
        return program

    def expression(self, text, raw, units=None):
        program = Program()
        scope = Scope(self, raw, Definition("", text, units, folder=Path.cwd()), ())
        value = Translator(program, scope, self.system, text).run()
        program.result = self._convert(program, value, units, text)
        return program

    def _convert(self, program, value, units, label):
        if value.boolean or units is None:
            return value
        factor, dim = self.system.factor(units)
        if value.dim != dim:
            found = self.system.name(value.dim)
            raise UnitError(f"{label!r} is declared in {units!r} but has units of {found}")
        if factor == 1:
            return value
        parts = tuple(program.emit(f"{p} * {1 / factor!r}") for p in value.parts)
        return Value(parts, dim, value.vector)

    def _defined(self, program, name, raw, stack):
        if name in program.fields:
            return program.fields[name]
        if name in stack:
            raise ExpressionError("circular definition: " + " -> ".join((*stack, name)))
        item = self.definitions[name]
        if item.function is not None:
            factor, dim = self.system.factor(item.units)
            code = program.array("function", name)
            value = Value((code if factor == 1 else program.emit(f"{code} * {factor!r}"),), dim)
        else:
            scope = Scope(self, raw, item, (*stack, name))
            value = Translator(program, scope, self.system, item.expr).run()
            self._convert(Program(), value, item.units, name)  # check the declared units
        program.fields[name] = value
        return value


class Scope:
    """Name lookup for one expression: parameters, geometry, raw data, fields, constants."""

    def __init__(self, fields, raw, item, stack):
        self.fields = fields
        self.raw = raw
        self.item = item
        self.stack = stack
        self.ndim = fields.ds.meta.ndim
        self.mesh = "dx" not in raw and not any(k.startswith("position_") for k in raw)

    def path(self, name):
        return Path(name).expanduser() if Path(name).is_absolute() else self.item.folder / name

    def __call__(self, name, program):
        if name in self.item.params:
            return self._parameter(name)
        if name in GEOMETRY or name in FRAME:
            return self._geometry(name, program)
        if name in self.raw:
            return self._raw(name, program)
        vectors = _axes(self.raw)
        if name in vectors:
            parts = [self._raw(c, program) for c in vectors[name]]
            return Value(tuple(p.parts[0] for p in parts), parts[0].dim, True)
        if name in self.fields.definitions:
            return self.fields._defined(program, name, self.raw, self.stack)
        if name == "pi":
            return Value((repr(np.pi),), number=np.pi)
        if name in CONSTANTS:
            number, unit = CONSTANTS[name]
            factor, dim = self.fields.system.factor(unit)
            number = number * factor
            return Value((repr(number),), dim, number=number)
        user = f"needed by {self.item.name!r}: " if self.item.name else ""
        raise MissingField(
            f"{user}{name!r} is not a raw field here and has not been defined. "
            f"Define it with ds.define({name!r}, ...) or load a field file. "
            f"Raw fields: {', '.join(sorted(self.raw))}"
        )

    def _parameter(self, name):
        value = self.item.params[name]
        if isinstance(value, bool) or not isinstance(value, int | float | str):
            raise ExpressionError(f"parameter {name!r} must be a number or text like '15 K'")
        if isinstance(value, str):
            number, _, unit = value.strip().partition(" ")
            try:
                number = float(number)
            except ValueError:
                raise ExpressionError(f"parameter {name!r}: cannot read {value!r}") from None
            factor, dim = self.fields.system.factor(unit)
            return literal(number * factor, dim)
        return literal(float(value))

    def _raw(self, name, program):
        factor, dim = self.fields.system.factor(self.raw[name].unit)
        code = program.array("raw", name)
        return Value((code if factor == 1 else program.emit(f"{code} * {factor!r}"),), dim)

    def _length(self):
        return self.fields.system.factor("code_length")[1]

    def _geometry(self, name, program):
        length, p = self._length(), program
        if name in ("level", "dx", "volume"):
            if not self.mesh:
                raise MissingField(f"{name!r} exists for cells, not particles")
            if name == "level":
                return Value((p.array("mesh", "level"),))
            dx = p.array("mesh", "dx")
            if name == "dx":
                return Value((dx,), length)
            dim = length
            for _ in range(self.ndim - 1):
                dim = multiply(dim, length)
            return Value((p.emit(" * ".join([dx] * self.ndim)),), dim)
        if name in "xyz" and "xyz".index(name) >= self.ndim:
            raise MissingField(f"a {self.ndim}D output has no {name} coordinate")
        if name in "xyz":
            return Value((p.array("position", name),), length)
        if name == "position":
            return Value(tuple(p.array("position", a) for a in "xyz"[: self.ndim]), length, True)
        if name == "axis":
            return Value(tuple(p.param(("axis", a)) for a in range(3)), NONE, True)
        if name == "bulk_velocity":
            dim = self.fields.system.factor("code_velocity")[1]
            return Value(tuple(p.param(("bulk_velocity", a)) for a in range(3)), dim, True)
        parts = []
        for i, a in enumerate("xyz"[: self.ndim]):
            d = p.emit(f"{p.array('position', a)} - {p.param(('center', i))}")
            w = p.param(("wrap", i))
            parts.append(p.emit(f"{d} - {w} * np.rint({d} / {w}) if {w} > 0.0 else {d}"))
        if name == "offset":
            return Value(tuple(parts), length, True)
        square = p.emit(" + ".join(f"{d} * {d}" for d in parts))
        radius = p.emit(f"np.sqrt({square})")
        if name == "radius":
            return Value((radius,), length)
        return Value(tuple(p.emit(f"{d} / {radius} if {radius} > 0.0 else 0.0") for d in parts), NONE, True)


_V1_FILTER = re.compile(r"\s*(\w+)\s*/\s*(<=|>=|==|!=|<|>)\s*/\s*([^/]+?)\s*/\s*(.+?)\s*")


def condition(text):
    """Accept filters of the Fortran version such as ``temperature/</1e5/K``."""
    match = _V1_FILTER.fullmatch(text)
    if not match:
        return text
    name, op, value, unit = match.groups()
    try:
        float(value)
    except ValueError:
        raise ExpressionError(f"cannot read the filter {text!r}; write it as a condition") from None
    return f'{name} {op} {value} * unit("{unit}")'
