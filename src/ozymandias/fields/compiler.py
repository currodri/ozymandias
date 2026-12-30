"""Turn a field expression into a compiled kernel.

An expression is parsed into a syntax tree and only known node types are
translated, so nothing a user writes is ever executed as Python. Translation
tracks units and expands vectors into components. The result is a short list of
scalar assignments for one element, which becomes a Numba loop.
"""

import ast
import hashlib
import importlib.util
import os
import sys
from dataclasses import dataclass, field
from functools import lru_cache
from pathlib import Path

import numpy as np

from .dimensions import NONE, UnitError, multiply, power


class ExpressionError(ValueError):
    """The expression cannot be understood."""


@dataclass(frozen=True)
class Value:
    parts: tuple  # one code fragment per component
    dim: tuple = NONE
    vector: bool = False
    boolean: bool = False
    number: float | None = None  # set when known at compile time


def literal(number, dim=NONE):
    """A known number; negative ones are bracketed so that powers bind correctly."""
    return Value((repr(number) if number >= 0 else f"({number!r})",), dim, number=number)


@dataclass
class Program:
    """A kernel body with the arrays and parameters it needs, in argument order."""

    lines: list = field(default_factory=list)
    arrays: dict = field(default_factory=dict)  # (kind, name) -> argument
    params: dict = field(default_factory=dict)  # argument -> value or ("frame", name, axis)
    tables: dict = field(default_factory=dict)  # argument -> array
    result: Value = None
    fields: dict = field(default_factory=dict)  # defined fields already translated
    _known: dict = field(default_factory=dict)

    def emit(self, code):
        """Assign ``code`` to a temporary, reusing it if already computed."""
        if code not in self._known:
            self._known[code] = f"t{len(self._known)}"
            self.lines.append(f"{self._known[code]} = {code}")
        return self._known[code]

    def array(self, kind, name):
        arg = self.arrays.setdefault((kind, name), f"a{len(self.arrays)}")
        return self.emit(f"float({arg}[i])")

    def param(self, value):
        for arg, known in self.params.items():
            if known == value:
                return arg
        arg = f"p{len(self.params)}"
        self.params[arg] = value
        return arg

    def table(self, array):
        for arg, known in self.tables.items():
            if known is array:
                return arg
        arg = f"q{len(self.tables)}"
        self.tables[arg] = array
        return arg


_BINARY = {ast.Add: "+", ast.Sub: "-", ast.Mult: "*", ast.Div: "/", ast.Mod: "%"}
_COMPARE = {ast.Lt: "<", ast.LtE: "<=", ast.Gt: ">", ast.GtE: ">=", ast.Eq: "==", ast.NotEq: "!="}
_PURE = {n: n for n in "exp log log10 log2 sin cos tan arcsin arccos arctan sinh cosh tanh".split()}
_STENCILS = ("grad", "div", "curl", "neighbours")


class Translator(ast.NodeVisitor):
    """Translates one expression; ``scope`` resolves the names it uses."""

    def __init__(self, program, scope, system, source):
        self.p = program
        self.scope = scope
        self.system = system
        self.source = source

    def run(self):
        try:
            tree = ast.parse(self.source.strip(), mode="eval")
        except SyntaxError as error:
            raise ExpressionError(f"cannot parse {self.source!r}: {error.msg}") from None
        return self.visit(tree.body)

    def fail(self, message, kind=ExpressionError):
        raise kind(f"{message} (in {self.source!r})")

    def generic_visit(self, node):
        self.fail(f"{type(node).__name__} is not allowed in an expression")

    # -- leaves ----------------------------------------------------------------------

    def visit_Constant(self, node):
        if isinstance(node.value, bool) or not isinstance(node.value, int | float):
            self.fail(f"unexpected {node.value!r}")
        value = float(node.value)
        return literal(value)

    def visit_Name(self, node):
        return self.scope(node.id, self.p)

    # -- operators -------------------------------------------------------------------

    def _numeric(self, *values):
        if any(v.boolean for v in values):
            self.fail("a condition cannot be used as a number; use where(condition, a, b)")

    def _spread(self, *values):
        """Components side by side; scalars repeat, short vectors are padded with 0."""
        size = max(len(v.parts) for v in values)
        out = []
        for v in values:
            pad = v.parts * size if not v.vector else v.parts + ("0.0",) * (size - len(v.parts))
            out.append(pad)
        return list(zip(*out, strict=True)), any(v.vector for v in values)

    def _same(self, a, b, what):
        # A literal zero is compatible with everything.
        if a.dim != b.dim and a.number != 0 and b.number != 0:
            left, right = self.system.name(a.dim), self.system.name(b.dim)
            self.fail(f"cannot {what} {left} and {right}", UnitError)
        return b.dim if a.number == 0 else a.dim

    def visit_BinOp(self, node):
        a, b = self.visit(node.left), self.visit(node.right)
        self._numeric(a, b)
        kind = type(node.op)
        if kind is ast.Pow:
            return self._power(a, b)
        if kind not in _BINARY:
            self.fail(f"operator {kind.__name__} is not supported")
        if kind in (ast.Mult, ast.Div):
            if b.vector and (a.vector or kind is ast.Div):
                self.fail("use dot(a, b) or cross(a, b) to multiply vectors")
            dim = multiply(a.dim, b.dim, 1 if kind is ast.Mult else -1)
        else:
            if a.vector != b.vector and 0 not in (a.number, b.number):
                self.fail("cannot combine a vector and a number with + or -")
            dim = self._same(a, b, {ast.Add: "add", ast.Sub: "subtract", ast.Mod: "divide"}[kind])
        pairs, vector = self._spread(a, b)
        number = None
        if a.number is not None and b.number is not None:
            if kind is ast.Div and b.number == 0:
                self.fail("division by zero")
            x, y = a.number, b.number
            number = {"+": x + y, "-": x - y, "*": x * y}.get(_BINARY[kind])
            if number is None:
                number = x / y if kind is ast.Div else x % y
        parts = tuple(self.p.emit(f"{x} {_BINARY[kind]} {y}") for x, y in pairs)
        return Value(parts, dim, vector, number=number)

    def _power(self, a, b):
        if a.vector or b.vector:
            self.fail("cannot raise a vector to a power; use norm(v)**2")
        if b.dim != NONE:
            self.fail("an exponent must be dimensionless", UnitError)
        if b.number is None:
            if a.dim != NONE:
                self.fail("a quantity with units needs a constant exponent", UnitError)
            return Value((self.p.emit(f"{a.parts[0]} ** {b.parts[0]}"),))
        n = b.number
        dim = power(a.dim, n) if a.dim != NONE else NONE
        number = None if a.number is None else a.number**n
        exponent = repr(int(n)) if n == int(n) and abs(n) < 64 else b.parts[0]
        return Value((self.p.emit(f"{a.parts[0]} ** {exponent}"),), dim, number=number)

    def visit_UnaryOp(self, node):
        a = self.visit(node.operand)
        if isinstance(node.op, ast.Not):
            if not a.boolean:
                self.fail("'not' needs a condition")
            return Value((self.p.emit(f"not {a.parts[0]}"),), boolean=True)
        self._numeric(a)
        if isinstance(node.op, ast.UAdd):
            return a
        if not isinstance(node.op, ast.USub):
            self.fail("operator ~ is not supported; use 'not'")
        number = None if a.number is None else -a.number
        return Value(tuple(self.p.emit(f"-{x}") for x in a.parts), a.dim, a.vector, number=number)

    def visit_Compare(self, node):
        values = [self.visit(n) for n in (node.left, *node.comparators)]
        self._numeric(*values)
        tests = []
        for op, a, b in zip(node.ops, values, values[1:], strict=False):
            if type(op) not in _COMPARE:
                self.fail("only <, <=, >, >=, == and != can compare values")
            if a.vector or b.vector:
                self.fail("cannot compare vectors; compare norm(v)")
            self._same(a, b, "compare")
            tests.append(f"{a.parts[0]} {_COMPARE[type(op)]} {b.parts[0]}")
        return Value((self.p.emit(" and ".join(tests)),), boolean=True)

    def visit_BoolOp(self, node):
        values = [self.visit(n) for n in node.values]
        if not all(v.boolean for v in values):
            self.fail("'and' and 'or' join conditions, not numbers")
        word = " and " if isinstance(node.op, ast.And) else " or "
        return Value((self.p.emit(word.join(v.parts[0] for v in values)),), boolean=True)

    def visit_Subscript(self, node):
        a = self.visit(node.value)
        index = node.slice.value if isinstance(node.slice, ast.Constant) else None
        if not a.vector or type(index) is not int or not 0 <= index < len(a.parts):
            self.fail("indexing picks one component of a vector: v[0], v[1] or v[2]")
        return Value((a.parts[index],), a.dim)

    # -- functions -------------------------------------------------------------------

    def visit_Call(self, node):
        if not isinstance(node.func, ast.Name):
            self.fail("only plain function names can be called")
        name = node.func.id
        if name in ("unit", "interp"):
            return getattr(self, f"_{name}")(node)
        if name in _STENCILS:
            return self._stencil(node, name)
        if name in ("accel", "potential"):
            return self._gravity(node, name)
        method = getattr(self, f"_call_{name}", None)
        if node.keywords or (method is None and name not in _PURE):
            self.fail(f"unknown function {name}()" if not node.keywords else f"{name}() has no keywords")
        args = [self.visit(a) for a in node.args]
        if method is None:
            method = lambda x: self._pure(name, x)  # noqa: E731
        elif name != "where":
            self._numeric(*args)
        try:
            return method(*args)
        except TypeError:
            self.fail(f"wrong number of arguments for {name}()")

    def _scalar(self, *values):
        if any(v.vector for v in values):
            self.fail("this function takes numbers, not vectors")

    def _pure(self, name, x):
        self._scalar(x)
        if x.dim != NONE:
            self.fail(f"{name}() needs a dimensionless argument, not {self.system.name(x.dim)}", UnitError)
        return Value((self.p.emit(f"np.{name}({x.parts[0]})"),))

    def _text(self, node, name):
        if not node.args or not isinstance(node.args[0], ast.Constant) or type(node.args[0].value) is not str:
            self.fail(f"the first argument of {name}() is text in quotes")
        return node.args[0].value

    def _unit(self, node):
        if len(node.args) != 1 or node.keywords:
            self.fail('unit() takes one argument, such as unit("km/s")')
        factor, dim = self.system.factor(self._text(node, "unit"))
        return Value((repr(factor),), dim, number=factor)

    def _keywords(self, node, name, **defaults):
        """Constant keyword arguments of a call."""
        for k in node.keywords:
            if k.arg not in defaults or not isinstance(k.value, ast.Constant):
                self.fail(f"{name}() accepts only these keywords, as constants: {', '.join(defaults)}")
            defaults[k.arg] = k.value.value
        return defaults

    def _stencil(self, node, name):
        """Operators on neighbours: the argument becomes a program of its own."""
        from ..mesh.tree import Stencil

        if not self.scope.mesh:
            self.fail(f"{name}() needs cells, not particles")
        if len(node.args) != 1:
            self.fail(f"{name}() takes one expression")
        extra = {"stat": "mean"} if name == "neighbours" else {}
        options = self._keywords(node, name, reach=1, **extra)
        reach, kind = options["reach"], options.get("stat", name)
        if type(reach) is not int or reach < 1:
            self.fail("reach is a whole number of cells, at least 1")
        if name == "neighbours" and kind not in ("mean", "std", "min", "max"):
            self.fail('stat is "mean", "std", "min" or "max"')
        inner = Program()
        value = Translator(inner, self.scope, self.system, self.source).visit(node.args[0])
        self._numeric(value)
        inner.result = value
        if name in ("div", "curl"):
            self._vectors(value)
            if name == "div" and len(value.parts) < self.scope.ndim:
                self.fail(f"div() needs {self.scope.ndim} components")
        else:
            self._scalar(value)
        key = (
            source(inner),
            tuple(inner.arrays),
            tuple(inner.params.values()),
            tuple(id(t) for t in inner.tables.values()),
        )
        stencil = Stencil(kind, reach, inner, key)
        size = {"grad": self.scope.ndim, "curl": 3}.get(name, 1)
        parts = tuple(self.p.array("stencil", (stencil, c)) for c in range(size))
        dim = value.dim
        if name != "neighbours":
            dim = multiply(dim, self.system.factor("code_length")[1], -1)
        return Value(parts, dim, name in ("grad", "curl"))

    def _gravity(self, node, name):
        known = self.scope.fields.ds.sources
        names = [a.value if isinstance(a, ast.Constant) else None for a in node.args]
        if not names or node.keywords or not all(isinstance(n, str) for n in names):
            self.fail(f'{name}() takes names of gravity sources in quotes, such as {name}("gas")')
        for n in names:
            if n not in known:
                have = ", ".join(known) or "none"
                self.fail(f"no gravity source {n!r}; create it with ds.source() (defined: {have})")
        names = tuple(sorted(set(names)))
        square = multiply(*[self.system.factor("code_velocity")[1]] * 2)
        if name == "potential":
            return Value((self.p.array("gravity", (name, names, 0)),), square)
        parts = tuple(self.p.array("gravity", (name, names, c)) for c in range(3))
        return Value(parts, multiply(square, self.system.factor("code_length")[1], -1), True)

    def _interp(self, node):
        from .tables import read_table

        path = self.scope.path(self._text(node, "interp"))
        axes, values = read_table(path)
        unit = "dimensionless"
        for k in node.keywords:
            if k.arg != "units" or not isinstance(k.value, ast.Constant):
                self.fail('interp() only accepts the keyword units="..."')
            unit = k.value.value
        args = [self.visit(a) for a in node.args[1:]]
        self._numeric(*args)
        self._scalar(*args)
        if len(args) != len(axes):
            self.fail(f"the table has {len(axes)} axes but {len(args)} values were given")
        if any(a.dim != NONE for a in args):
            self.fail('table coordinates must be dimensionless; divide by unit("...")', UnitError)
        factor, dim = self.system.factor(unit)
        names = ", ".join([self.p.table(a) for a in (*axes, values)] + [a.parts[0] for a in args])
        return Value((self.p.emit(f"{factor!r} * interp{len(axes)}({names})"),), dim)

    def _call_sqrt(self, x):
        self._scalar(x)
        number = None if x.number is None else x.number**0.5
        return Value((self.p.emit(f"np.sqrt({x.parts[0]})"),), power(x.dim, 0.5), number=number)

    def _call_abs(self, x):
        self._scalar(x)
        return Value((self.p.emit(f"abs({x.parts[0]})"),), x.dim)

    def _call_sign(self, x):
        self._scalar(x)
        return Value((self.p.emit(f"np.sign({x.parts[0]})"),))

    def _call_isfinite(self, x):
        self._scalar(x)
        return Value((self.p.emit(f"np.isfinite({x.parts[0]})"),), boolean=True)

    def _call_arctan2(self, y, x):
        self._scalar(x, y)
        self._same(y, x, "combine")
        return Value((self.p.emit(f"np.arctan2({y.parts[0]}, {x.parts[0]})"),))

    def _extreme(self, name, args):
        self._scalar(*args)
        out = args[0]
        for x in args[1:]:
            dim = self._same(out, x, "compare")
            out = Value((self.p.emit(f"{name}({out.parts[0]}, {x.parts[0]})"),), dim)
        return out

    def _call_min(self, a, b, *more):
        return self._extreme("min", (a, b, *more))

    def _call_max(self, a, b, *more):
        return self._extreme("max", (a, b, *more))

    def _call_clip(self, x, low, high):
        return self._extreme("min", (self._extreme("max", (x, low)), high))

    def _call_where(self, test, a, b):
        self._numeric(a, b)
        if not test.boolean:
            self.fail("the first argument of where() is a condition")
        if a.vector != b.vector:
            self.fail("both choices of where() must be numbers or both vectors")
        dim = self._same(a, b, "choose between")
        pairs, vector = self._spread(a, b)
        parts = tuple(self.p.emit(f"{x} if {test.parts[0]} else {y}") for x, y in pairs)
        return Value(parts, dim, vector)

    def _vectors(self, *values):
        if not all(v.vector for v in values):
            self.fail("this function takes vectors")

    def _call_vec(self, x, y, z=None):
        items = [v for v in (x, y, z) if v is not None]
        self._scalar(*items)
        dim = items[0].dim
        for v in items[1:]:
            dim = self._same(Value((), dim), v, "combine")
        return Value(tuple(v.parts[0] for v in items), dim, True)

    def _call_dot(self, a, b):
        self._vectors(a, b)
        terms = [self.p.emit(f"{x} * {y}") for x, y in zip(a.parts, b.parts, strict=False)]
        return Value((self.p.emit(" + ".join(terms)),), multiply(a.dim, b.dim))

    def _call_norm(self, a):
        self._vectors(a)
        square = self._call_dot(a, a)
        return Value((self.p.emit(f"np.sqrt({square.parts[0]})"),), a.dim)

    def _call_cross(self, a, b):
        self._vectors(a, b)
        x = a.parts + ("0.0",) * (3 - len(a.parts))
        y = b.parts + ("0.0",) * (3 - len(b.parts))
        parts = [self.p.emit(f"{x[j]} * {y[k]} - {x[k]} * {y[j]}") for j, k in ((1, 2), (2, 0), (0, 1))]
        return Value(tuple(parts), multiply(a.dim, b.dim), True)


# -- compiled kernels ------------------------------------------------------------------


def _cache_dir():
    root = os.environ.get("OZY_CACHE_DIR") or Path.home() / ".cache" / "ozymandias"
    path = Path(root) / "kernels"
    path.mkdir(parents=True, exist_ok=True, mode=0o700)
    return path


def source(program):
    """Python source of the kernel: ``kernel(start, stop, out, *arguments)``."""
    args = ["start", "stop", "out", *program.arrays.values(), *program.params, *program.tables]
    value = program.result
    body = [f"        {line}" for line in program.lines]
    for c, part in enumerate(value.parts):
        target = f"out[i, {c}]" if value.vector else "out[i]"
        body.append(f"        {target} = {part}")
    return "\n".join(
        [
            "import numpy as np",
            "from numba import njit",
            "from ozymandias.fields.tables import interp1, interp2, interp3  # noqa: F401",
            "",
            '@njit(cache=True, nogil=True, error_model="numpy")',
            f"def kernel({', '.join(args)}):",
            "    for i in range(start, stop):",
            *body,
            "",
        ]
    )


@lru_cache(maxsize=512)
def build(text):
    """Compile generated source. It is stored as a file so Numba can cache it."""
    name = "ozy_kernel_" + hashlib.sha256(text.encode()).hexdigest()[:20]
    path = _cache_dir() / f"{name}.py"
    if not path.exists() or path.read_text() != text:
        temporary = path.with_suffix(f".{os.getpid()}.tmp")
        temporary.write_text(text)
        os.replace(temporary, path)
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module.kernel


def evaluate(program, arrays, params, n, threads=None, chunk=262144):
    """Run the kernel over ``n`` elements in cache-friendly pieces."""
    from ..parallel import thread_map

    value = program.result
    shape = (n, len(value.parts)) if value.vector else (n,)
    out = np.empty(shape, bool if value.boolean else float)
    if n == 0:
        return out
    kernel = build(source(program))
    arguments = [*arrays, *params, *program.tables.values()]
    kernel(0, 0, out, *arguments)  # compile once before starting threads
    starts = range(0, n, chunk)
    thread_map(lambda s: kernel(s, min(s + chunk, n), out, *arguments), starts, threads)
    return out
