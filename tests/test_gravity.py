"""Gravity against analytic profiles and direct sums."""

import numpy as np
import pytest
from synthetic import Spec, write_ramses

import ozymandias as oz
from ozymandias.fields.compiler import ExpressionError
from ozymandias.fields.dimensions import UnitError

pytest.importorskip("pytreegrav")


@pytest.fixture(autouse=True)
def cache(tmp_path_factory, monkeypatch):
    monkeypatch.setenv("OZY_CACHE_DIR", str(tmp_path_factory.getbasetemp() / "cache"))


UNITS = (3e21, 1e-24, 3e14)  # cm, g/cm**3, s


@pytest.fixture(scope="module")
def ds(tmp_path_factory):
    spec = Spec(fields=["density", "pressure"], levelmin=5, levelmax=5, npart=3000, units=UNITS)
    return oz.load(write_ramses(tmp_path_factory.mktemp("sim"), spec)[0])


@pytest.fixture(scope="module")
def adaptive(tmp_path_factory):
    spec = Spec(fields=["density", "pressure"], levelmin=3, levelmax=6, npart=3000, units=UNITS)
    return oz.load(write_ramses(tmp_path_factory.mktemp("amr"), spec)[0])


PLUMMER = (
    "3 / (4 * pi) * 0.05**2 * (radius**2 / unit('code_length')**2 + 0.05**2)**(-2.5) * unit('code_mass')"
)


def error(a, b):
    return np.linalg.norm(a - b, axis=-1) / np.linalg.norm(b, axis=-1)


def test_plummer_sphere_of_cells(tmp_path):
    worst = []
    for level in (4, 5):
        spec = Spec(fields=["density", "pressure"], levelmin=level, levelmax=level, units=UNITS)
        worst.append(plummer_errors(oz.load(write_ramses(tmp_path / str(level), spec)[0])))
    (a4, p4), (a5, p5) = worst
    assert a5 < 0.03 and p5 < 0.01
    assert a4 > 3 * a5 and p4 > 3 * p5  # second order: the density is sampled at cell centres


def plummer_errors(ds):
    b, edge = 0.1, 0.49
    cells = ds.cells(ds.sphere(ds.center, edge))
    ds.source(
        "star", cells, PLUMMER.replace("0.05", str(b)) + " * volume / unit('code_length')**3", replace=True
    )
    near = cells.where("radius > 0.1 * unit('code_length') and radius < 0.35 * unit('code_length')")
    root = f"sqrt(radius**2 + ({b} * unit('code_length'))**2)"
    a = near.eval("accel('star')", "cm/s**2").v
    want = near.eval(f"-G * unit('code_mass') * offset / {root}**3", "cm/s**2").v
    force = error(a, want).max()
    # Mass beyond the edge pulls equally on all sides but lowers the potential.
    missing = b**2 / (edge**2 + b**2) ** 1.5
    phi = near.eval("potential('star') / (G * unit('code_mass') / unit('code_length'))").v
    want = near.eval(f"-unit('code_length') / {root}").v + missing
    return force, np.abs(phi / want - 1).max()


def test_tree_matches_direct_sum(adaptive):
    ds = adaptive
    cells, stars = ds.cells(), ds.particles()
    # A steep profile, so that forces do not cancel everywhere.
    mass = f"{PLUMMER} * volume / unit('code_length')**3"
    few = cells.where("radius < 0.45 * unit('code_length')")
    errors = []
    for theta in (1.0, 0.7, 0.4):
        ds.source("tree", cells, mass, theta=theta, replace=True)
        ds.source("direct", cells, mass, method="direct", replace=True)
        e = error(few.eval("accel('tree')").v, few.eval("accel('direct')").v)
        errors.append(np.sqrt(np.mean(e**2)))
        p = few.eval("potential('tree') / potential('direct')").v
        assert np.abs(p - 1).max() < 0.02
    print("theta errors", errors)
    assert errors[0] > errors[1] > errors[2]
    assert errors[1] < 0.02 and errors[2] < 0.005
    ds.source("stars", stars, "mass", softening=0.01, theta=0.4, replace=True)
    ds.source("stars_direct", stars, "mass", softening=0.01, method="direct", replace=True)
    for table in (cells, stars):
        a, b = table.eval("accel('stars')").v, table.eval("accel('stars_direct')").v
        assert np.sqrt(np.mean(np.sum((a - b) ** 2, 1)) / np.mean(np.sum(b**2, 1))) < 0.01


def test_components_add_up_and_threads_agree(adaptive):
    ds = adaptive
    cells = ds.cells(ds.sphere(ds.center, 0.2))
    ds.source("gas", ds.cells(), "density * volume", replace=True)
    ds.source("stars", ds.particles(), "mass", softening=(0.01, "code_length"), replace=True)
    for op in ("accel", "potential"):
        both = cells.eval(f"{op}('gas', 'stars')").v
        np.testing.assert_allclose(both, cells.eval(f"{op}('gas') + {op}('stars')").v)
        one = ds.cells(ds.sphere(ds.center, 0.2), threads=1).eval(f"{op}('gas', 'stars')").v
        np.testing.assert_allclose(one, both, rtol=1e-12)
    part = cells.where("level == 4")
    np.testing.assert_allclose(
        part.eval("accel('gas')").v, cells.eval("accel('gas')").v[part.rows], rtol=1e-9
    )
    # The force is minus the slope of the potential.
    a, g = cells.eval("accel('gas')").v, cells.eval("-grad(potential('gas'))").v
    assert np.median(error(g, a)) < 0.05


def test_two_bodies_across_the_periodic_edge(ds):
    """A source near the edge pulls through it."""
    stars = ds.particles().where("identity == 7")
    x = np.array([stars.raw(f"position_{a}")[0] for a in "xyz"])
    ds.source(
        "one", ds.particles(frame=ds.frame(x)).where("identity == 7"), "mass", softening=0.0, replace=True
    )
    source = ds.sources["one"]
    g = source.pull("accel", (x + [[0.3, 0, 0], [-0.3, 0, 0], [0, 0.45, 0]]) % 1.0)
    k = (
        float(ds.particles().eval("G * unit('code_mass')", "code_length**3/code_time**2").v[0])
        * source.mass[0]
    )
    want = k * np.array([[-1 / 0.09, 0, 0], [1 / 0.09, 0, 0], [0, -1 / 0.45**2, 0]])
    np.testing.assert_allclose(g, want, rtol=1e-9, atol=1e-9 * k)


def test_zero_softening_has_no_self_force(ds):
    stars = ds.particles()
    ds.source("sharp", stars, "mass", softening=0.0, replace=True)
    assert np.all(np.isfinite(stars.eval("accel('sharp')").v))
    assert np.all(np.isfinite(stars.eval("potential('sharp')").v))


def test_cell_self_potential(ds):
    """One cube alone: the potential at its centre is -2.38008 G m / dx."""
    cells = ds.cells().where("radius < 0.03 * unit('code_length') and x > y and x > z")
    one = cells.where("x == x")
    one.rows = one.rows[:1]
    ds.source("cube", one, "density * volume", replace=True)
    got = one.eval("potential('cube') / (G * density * volume / dx)").v
    np.testing.assert_allclose(got, -2.3800774, rtol=1e-6)


def test_invalid_sources(ds, tmp_path):
    cells = ds.cells()
    with pytest.raises(UnitError):
        ds.source("bad", cells, "density")
    with pytest.raises(ValueError, match="softening"):
        ds.source("bad", ds.particles(), "mass")
    with pytest.raises(ValueError, match="negative"):
        ds.source("bad", cells, "-density * volume")
    ds.source("good", cells, "density * volume", replace=True)
    with pytest.raises(ValueError, match="exists"):
        ds.source("good", cells, "density * volume")
    with pytest.raises(ExpressionError, match="good"):
        cells.eval("accel('unknown')")
    flat = oz.load(write_ramses(tmp_path, Spec(ndim=2))[0])
    with pytest.raises(ValueError, match="3D"):
        flat.source("gas", flat.cells(), "density")


def test_plain_positions(ds):
    x = np.array([[0.2, 0.5, 0.5], [0.8, 0.5, 0.5]])
    ds.source("sinks", x, ds.quantity([2.0, 1.0], "code_mass"), softening=0.0, replace=True)
    row = ds.cells().at([[0.5, 0.5, 0.5]])
    got = ds.cells().eval("accel('sinks') * unit('code_length')**2 / (G * unit('code_mass'))").v[row[0]]
    d = x - ds.cells().raw("position")[row]
    want = (np.array([2.0, 1.0])[:, None] * d / np.linalg.norm(d, axis=1)[:, None] ** 3).sum(0)
    np.testing.assert_allclose(got, want, rtol=1e-9)
    with pytest.raises(ValueError, match="softening"):
        ds.source("bad", x, 1.0)
    with pytest.raises(ValueError, match="3 columns"):
        ds.source("bad", x[:, :2], 1.0, softening=0.0)
