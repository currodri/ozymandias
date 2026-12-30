"""Neighbours and derivatives against exact answers and a brute-force uniform grid."""

import numpy as np
import pytest
from synthetic import Spec, write_ramses

import ozymandias as oz
from ozymandias.fields.compiler import ExpressionError
from ozymandias.fields.dimensions import UnitError

FIELDS = ["density", "velocity_x", "velocity_y", "velocity_z", "pressure"]


@pytest.fixture(autouse=True)
def cache(tmp_path_factory, monkeypatch):
    monkeypatch.setenv("OZY_CACHE_DIR", str(tmp_path_factory.getbasetemp() / "cache"))


def abrupt(level, x):
    """Refine to the deepest level at once near one corner, so that levels jump."""
    return np.all(x < 0.36 * x.max() + 0.02, axis=1)


@pytest.fixture(scope="module", params=["1D", "2D", "3D", "jumps"])
def ds(request, tmp_path_factory):
    if request.param == "jumps":
        spec = Spec(fields=FIELDS, levelmin=2, levelmax=5, refine=abrupt, ncpu=4, npart=400)
    else:
        spec = Spec(ndim=int(request.param[0]), fields=FIELDS, boxlen=0.7, levelmax=5, npart=400)
    return oz.load(write_ramses(tmp_path_factory.mktemp("sim"), spec)[0])


def raster(cells, values):
    """Leaf values on a uniform grid of the finest level."""
    meta = cells.ds.meta
    top = int(cells.level.max())
    grid = np.empty((2**top,) * meta.ndim)
    for lv, ijk, v in zip(cells.level, cells.ijk, values, strict=True):
        w = 2 ** (top - int(lv))
        grid[tuple(slice(i * w, (i + 1) * w) for i in ijk)] = v
    return grid


# -- tree ----------------------------------------------------------------------------


def test_every_leaf_is_found(ds):
    cells = ds.cells()
    np.testing.assert_array_equal(cells.tree.rows(cells.level, cells.ijk), np.arange(len(cells)))
    assert np.all(cells.tree.rows(cells.level + 1, cells.ijk * 2) == -1)
    assert cells.tree.coarsest >= 1
    # A complete box has one node per refined cell, up to the whole box.
    many = 2**ds.meta.ndim
    assert cells.tree.nodes == len(cells) + (len(cells) - 1) // (many - 1)


def test_point_lookup(ds):
    cells = ds.cells()
    rng = np.random.default_rng(3)
    points = rng.random((2000, ds.meta.ndim)) * ds.meta.width
    rows = cells.at(points)
    assert rows.min() >= 0
    assert np.all(np.abs(points - cells.raw("position")[rows]) <= cells.raw("dx")[rows, None] * 0.5)
    np.testing.assert_array_equal(cells.at(points + ds.meta.width), rows)
    part = ds.cells(ds.box(ds.center, 0.2))
    rows = part.at(points)
    hit = rows >= 0
    np.testing.assert_array_equal(part.raw("density")[rows[hit]], cells.raw("density")[cells.at(points[hit])])
    centres = part.raw("position")
    np.testing.assert_array_equal(part.at(centres), np.arange(len(part)))
    assert cells.at(np.full((1, ds.meta.ndim), np.nan))[0] == -1


def test_nearest(ds):
    p = ds.particles()
    x = np.stack([p.raw(f"position_{a}") for a in "xyz"[: ds.meta.ndim]], 1)
    points = np.random.default_rng(0).random((50, ds.meta.ndim)) * ds.meta.width
    d = np.abs(points[:, None] - x)
    d = np.sqrt((np.minimum(d, ds.meta.width - d) ** 2).sum(-1))
    distance, rows = p.nearest(points, 3)
    np.testing.assert_allclose(distance, np.sort(d, 1)[:, :3])
    np.testing.assert_allclose(np.take_along_axis(d, rows, 1), distance)


# -- derivatives -----------------------------------------------------------------------


@pytest.mark.parametrize("reach", [1, 2, 3])
@pytest.mark.parametrize("n, refine", [(1, None), (2, None), (3, None), (2, abrupt), (3, abrupt)])
def test_linear_fields_are_exact_across_levels(tmp_path, n, refine, reach):
    """Every cell counts: beside finer and coarser cells, and at walls."""
    spec = Spec(ndim=n, fields=FIELDS, levelmax=5, refine=refine, boundary=True, boxlen=0.7)
    ds = oz.load(write_ramses(tmp_path, spec)[0])
    assert not any(ds.meta.periodic)
    cells = ds.cells()
    assert len(np.unique(cells.level)) > 1
    slopes = [3.0, -5.0, 0.7][:n]
    expr = " + ".join(f"{s} * {a}" for s, a in zip(slopes, "xyz", strict=False))
    got = cells.eval(f"grad({expr} + 2 * unit('code_length'), reach={reach})").v
    np.testing.assert_allclose(got, np.tile(slopes, (len(cells), 1)), atol=1e-10)
    if n == 3:
        v = "vec(2*x - y + z, 3*x + 5*y - 4*z, x + 6*y - 9*z)"
        np.testing.assert_allclose(cells.eval(f"div({v}, reach={reach})").v, -2, atol=1e-10)
        curl = cells.eval(f"curl({v}, reach={reach})").v
        np.testing.assert_allclose(curl, np.tile([10, 0, 4], (len(cells), 1)), atol=1e-10)


def test_uniform_grid_gives_central_differences(tmp_path):
    ds = oz.load(write_ramses(tmp_path, Spec(fields=FIELDS, levelmin=4, levelmax=4, boxlen=0.7))[0])
    cells = ds.cells()
    f = raster(cells, cells.raw("density"))
    g = cells.eval("grad(density)").v
    dx = 0.7 / 16
    for a in range(3):
        want = (np.roll(f, -1, a) - np.roll(f, 1, a)) / (2 * dx)
        np.testing.assert_allclose(raster(cells, g[:, a]), want, atol=1e-9)


def test_convergence_on_a_periodic_wave(tmp_path):
    uniform, mixed = [], []
    for level in (3, 4, 5):
        for errors, spec in (
            (uniform, Spec(levelmin=level, levelmax=level)),
            (mixed, Spec(levelmin=level, levelmax=level + 1)),
        ):
            path = tmp_path / f"{level}_{spec.levelmax}"
            cells = oz.load(write_ramses(path, spec)[0]).cells()
            k = "(2 * pi / unit('code_length'))"
            wave = f"sin({k} * x) * cos({k} * y) + sin({k} * z)"
            exact = f"{k} * vec(cos({k}*x)*cos({k}*y), -sin({k}*x)*sin({k}*y), cos({k}*z))"
            errors.append(float(np.abs(cells.eval(f"norm(grad({wave}) - {exact})").v).max()))
    rates = np.log2(np.array([uniform, mixed])[:, :-1] / np.array([uniform, mixed])[:, 1:])
    print("rates", rates)
    assert np.all(rates[0] > 1.8)  # second order
    assert np.all(rates[1] > 0.8)  # at least first order next to coarser cells


# -- regions ----------------------------------------------------------------------------


@pytest.mark.parametrize("overlap", [False, True])
def test_regions_give_the_same_as_the_full_box(ds, overlap):
    n = ds.meta.ndim
    full = ds.cells()
    expressions = ["grad(density)", "grad(density * x, reach=2)", "neighbours(pressure, reach=3, stat='std')",
                   "div(grad(density))", "neighbours(norm(grad(pressure)), stat='max')"]  # fmt: skip
    width = ds.meta.width[0]
    rng = np.random.default_rng(8)
    regions = [ds.sphere(rng.random(n) * width, 0.12 * width) for _ in range(4)]
    regions += [ds.box(rng.random(n) * width, 0.3 * width), ds.sphere(ds.center, 0.45 * width)]
    for region in regions:
        part = ds.cells(region, overlap=overlap)
        if len(part) == 0:
            continue
        rows = full.tree.rows(part.level, part.ijk)
        for e in expressions:
            np.testing.assert_allclose(part.eval(e).v, full.eval(e).v[rows], rtol=1e-9, atol=1e-7, err_msg=e)
        chosen = part.where("density > 0 * density")
        np.testing.assert_array_equal(chosen.eval(expressions[0]).v, part.eval(expressions[0]).v)


def test_small_region_does_not_read_everything(tmp_path):
    spec = Spec(fields=FIELDS, levelmin=5, levelmax=5, ncpu=32)
    ds = oz.load(write_ramses(tmp_path, spec)[0])
    part = ds.cells(ds.sphere([0.3, 0.3, 0.3], 0.05))
    part.eval("grad(density)")
    halo, _ = part._halo(1)
    assert len(part) < len(halo) < 0.1 * 32**3
    assert len(halo.domains) < 32


# -- surroundings ---------------------------------------------------------------------


@pytest.mark.parametrize("reach", [1, 2])
def test_neighbour_statistics_match_a_uniform_grid(ds, reach):
    cells = ds.cells()
    noisy = "sin(1e5 * density / unit('code_density'))"
    fine = raster(cells, cells.eval(noisy).v)
    top = int(cells.level.max())
    call = f"neighbours({noisy}, reach={reach}, stat='%s')"
    got = {s: cells.eval(call % s).v for s in ("mean", "std", "min", "max")}
    rng = np.random.default_rng(1)
    for row in rng.choice(len(cells), min(len(cells), 200), replace=False):
        w = 2 ** (top - int(cells.level[row]))
        axes = [np.arange((i - reach) * w, (i + reach + 1) * w) % 2**top for i in cells.ijk[row]]
        block = fine[np.ix_(*axes)]
        for s in got:
            assert got[s][row] == pytest.approx(getattr(np, s)(block), abs=1e-12), s


def test_nan_spreads_and_std_is_accurate(ds):
    cells = ds.cells()
    bad = f"where(level == {cells.level.max()}, 0 / (level - level), level)"
    for s in ("mean", "min", "max"):
        v = cells.eval(f"neighbours({bad}, reach=1, stat='{s}')")
        assert np.isnan(v[cells.level == cells.level.max()]).all()
    v = cells.eval("neighbours(1e9 + level, stat='std')").v
    want = cells.eval("neighbours(level, stat='std')").v
    np.testing.assert_allclose(v, want, atol=1e-6)


# -- language ---------------------------------------------------------------------------


def test_units_threads_and_redefinition(ds):
    cells = ds.cells()
    assert (
        cells.eval("grad(density)").units.dimensions
        == (cells["density"].units / cells["dx"].units).dimensions
    )
    with pytest.raises(UnitError):
        cells.eval("grad(density) + grad(pressure)")
    one = ds.cells(threads=1).eval("grad(density)").v
    np.testing.assert_array_equal(one, ds.cells(threads=6).eval("grad(density)").v)
    ds.define("a", "density", replace=True)
    ds.define("slope", "norm(grad(a))", replace=True)
    before = cells.raw("slope").copy()
    ds.define("a", "2 * density", replace=True)
    np.testing.assert_allclose(cells.raw("slope"), 2 * before)

    @ds.field("twice", units="code_density", replace=True)
    def twice(d):
        return 2 * d["density"]

    region = ds.cells(ds.sphere(ds.center, 0.1))
    np.testing.assert_allclose(region.eval("norm(grad(twice))").v, region.eval("2 * norm(grad(density))").v)


@pytest.mark.parametrize("bad", ["grad(velocity)", "div(density)", "curl(density)", "grad(density, reach=0)",
                                 "grad(density, reach=1.5)", "grad()", "grad(density, pressure)",
                                 "grad(level > 1)",
                                 "grad(density, stat='std')", "neighbours(density, stat='median')",
                                 "neighbours(density, reach=level)", "accel('gas')", "potential(density)",
                                 "accel()",
                                 ])  # fmt: skip
def test_invalid_use(ds, bad):
    with pytest.raises(ExpressionError):
        ds.cells().eval(bad)


def test_particles_have_no_mesh(ds):
    with pytest.raises(ExpressionError, match="cells"):
        ds.particles().eval("grad(mass)")
