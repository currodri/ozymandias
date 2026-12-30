"""Reading outputs whose content is known exactly."""

import numpy as np
import pytest
import unyt
from synthetic import Spec, value, write_mini, write_ramses

import ozymandias as oz
from ozymandias.io.ramses import text

VARIANTS = {
    "1d": dict(ndim=1, levelmax=7),
    "2d": dict(ndim=2, levelmax=6),
    "3d": dict(),
    "one-cpu": dict(ncpu=1),
    "many-cpus": dict(ncpu=9, levelmax=5),
    "boxlen": dict(boxlen=0.16),
    "single": dict(real="f4"),
    "mixed": dict(hydro="f4"),
    "quad-keys": dict(quadhilbert=True, nlevelmax=24),
    "deep-keys": dict(nlevelmax=24),
    "boundary-1d": dict(ndim=1, boundary=True, levelmax=6),
    "boundary-2d": dict(ndim=2, boundary=True, boxlen=3.0),
    "boundary-3d": dict(boundary=True),
    "legacy": dict(descriptor="legacy", family=False),
    "wrong-nvar": dict(nvar_error=-1),
    "longint": dict(longint=True),
    "grouped": dict(grouped=True, ncpu=4),
}


@pytest.fixture(scope="module", params=VARIANTS, ids=list(VARIANTS))
def case(request, tmp_path_factory):
    spec = Spec(**VARIANTS[request.param])
    path, tree = write_ramses(tmp_path_factory.mktemp("sim"), spec)
    return spec, tree, oz.load(path)


def ordered(level, ijk):
    return np.lexsort((*ijk.T, level))


def compare(cells, tree, spec, mask=None, lmax=None):
    level, ijk, x = tree.leaves(lmax)
    if mask is not None:
        keep = mask(x)
        level, ijk, x = level[keep], ijk[keep], x[keep]
    a, b = ordered(cells.level, cells.ijk), ordered(level, ijk)
    np.testing.assert_array_equal(cells.level[a], level[b])
    np.testing.assert_array_equal(cells.ijk[a], ijk[b])
    np.testing.assert_allclose(cells.raw("position")[a], x[b], rtol=1e-12)
    for k, name in enumerate(spec.fields):
        kind = spec.hydro or spec.real
        assert cells.raw(name).dtype == np.dtype(kind)
        np.testing.assert_array_equal(cells.raw(name)[a], value(k, x, level)[b].astype(kind))
    return len(b)


def test_full_load(case):
    spec, tree, ds = case
    cells = ds.cells()
    compare(cells, tree, spec)
    assert cells.raw("volume").sum() == pytest.approx(spec.boxlen**spec.ndim, rel=1e-12)
    potential = cells.raw("potential")
    kind = spec.hydro or spec.real
    np.testing.assert_array_equal(potential, value(100, cells.raw("position"), cells.level).astype(kind))


def test_levelmax(case):
    spec, tree, ds = case
    for lmax in range(1, spec.levelmax):
        cells = ds.cells(levelmax=lmax)
        compare(cells, tree, spec, lmax=lmax)
        assert cells.raw("volume").sum() == pytest.approx(spec.boxlen**spec.ndim, rel=1e-12)


def distance(x, center, box):
    d = x - center
    return d - box * np.round(d / box)


def test_regions(case):
    """Selected CPUs must never miss a cell, for many sizes and across edges."""
    spec, tree, ds = case
    rng = np.random.default_rng(3)
    box, seen = spec.boxlen, 0
    wrap = np.inf if spec.boundary else box
    for i in range(30):
        center = rng.random(spec.ndim) * box
        size = box * 10 ** rng.uniform(-2.5, -0.35)

        def near(x, c=center):
            return x - c if np.isinf(wrap) else distance(x, c, wrap)

        if i % 2:
            region = ds.sphere(center, size)
            seen += compare(ds.cells(region), tree, spec, lambda x, r=size: (near(x) ** 2).sum(1) <= r**2)
        else:
            region = ds.box(center, 2 * size)
            inside = lambda x: np.all((near(x) >= -size) & (near(x) < size), 1)  # noqa: B023, E731
            seen += compare(ds.cells(region), tree, spec, inside)
    assert seen > 0


def test_tiny_region_in_coarse_cell(case):
    """The cell around a point is found although no cell centre is that close."""
    spec, tree, ds = case
    rng = np.random.default_rng(4)
    for _ in range(40):
        point = rng.random(spec.ndim) * spec.boxlen
        cells = ds.cells(ds.box(point, 1e-6 * spec.boxlen), overlap=True)
        dx = cells.raw("dx")[:, None]
        inside = np.all(np.abs(cells.raw("position") - point) <= 0.5 * dx * (1 + 1e-9), axis=1)
        assert inside.sum() >= 1


def test_particles(case):
    spec, tree, ds = case
    truth = tree.particles
    p = ds.particles()
    order = np.argsort(p.raw("identity"))
    assert p.raw("identity").dtype == np.dtype("i8" if spec.longint else "i4")
    np.testing.assert_array_equal(p.raw("identity")[order], truth["id"])
    np.testing.assert_array_equal(p.raw("position_x")[order], truth["x"][:, 0].astype(spec.real))
    np.testing.assert_array_equal(p.raw("mass")[order], (truth["id"] * 0.5).astype(spec.real))
    assert ("family" in p) == spec.family
    center, r = np.full(spec.ndim, 0.4 * spec.boxlen), 0.3 * spec.boxlen
    near = ds.particles(region=ds.sphere(center, r))
    expected = truth["id"][((truth["x"] - center) ** 2).sum(1) <= r**2]
    np.testing.assert_array_equal(np.sort(near.raw("identity")), expected)
    assert len(near) == len(expected)


def test_selection_is_tight(tmp_path):
    """Few CPUs are read beyond those that really contribute cells."""
    path, _ = write_ramses(tmp_path, Spec(ncpu=64, levelmin=4, levelmax=6))
    ds = oz.load(path)
    regions = [
        ds.sphere([0.3] * 3, 0.02),
        ds.box([0.7, 0.2, 0.6], 0.1),
        ds.cylinder([0.5, 0.5, 0.8], [0, 0, 1], 0.4, 0.01),
        ds.cylinder([0.5, 0.5, 0.5], [1, 1, 1], 0.3, 0.01),
    ]
    for region in regions:
        cells = ds.cells(region, overlap=True)
        assert 0 < len(cells._pieces) <= len(cells.domains) < 64
        assert len(cells.domains) <= 1.5 * len(cells._pieces) + 2


def test_cylinder(tmp_path):
    spec = Spec(ncpu=8, levelmin=3, levelmax=5)
    path, tree = write_ramses(tmp_path, spec)
    ds = oz.load(path)
    axis = np.array([1.0, 2.0, -0.5])
    n = axis / np.linalg.norm(axis)

    def inside(x):
        d = distance(x, np.array([0.4, 0.5, 0.6]), 1.0)
        along = d @ n
        return (abs(along) <= 0.1) & (np.sqrt((d**2).sum(1) - along**2) <= 0.25)

    assert compare(ds.cells(ds.cylinder([0.4, 0.5, 0.6], axis, 0.25, 0.2)), tree, spec, inside) > 0


def test_threads_do_not_change_results(tmp_path):
    path, _ = write_ramses(tmp_path, Spec(ncpu=8))
    a, b = (oz.load(path, threads=n).cells().load(["density", "pressure"]) for n in (1, 8))
    np.testing.assert_array_equal(a.ijk, b.ijk)
    np.testing.assert_array_equal(a.raw("pressure"), b.raw("pressure"))


def test_config(tmp_path):
    path, _ = write_ramses(tmp_path, Spec(descriptor="none"))
    ds = oz.load(path)
    assert "hydro_var_1" in ds.cells()
    config = tmp_path / "run.toml"
    config.write_text(
        '[hydro]\nfields = ["density", "scalar_14", "ekin"]\nunits = {ekin = "code_pressure"}\n'
        'alias = {scalar_14 = "dust_bin01"}\n'
    )
    cells = oz.load(path, config=config).cells()
    assert str(cells["ekin"].units) == "code_pressure"
    np.testing.assert_array_equal(cells.raw("dust_bin01"), ds.cells().raw("hydro_var_2"))
    for bad in (
        {"hydro": {"fields": ["density"]}},
        {"hydro": {"precision": "f4"}},
        {"hydro": {"units": {"typo": "K"}}},
        {"hydra": {}},
    ):
        with pytest.raises(ValueError):
            oz.load(path, config=bad)


def test_units(tmp_path):
    path, _ = write_ramses(tmp_path, Spec(units=(3e18, 1.67e-24, 3e13), fields=["density", "B_x_left"]))
    ds = oz.load(path)
    cells = ds.cells()
    assert float(ds.quantity(1, "code_length").to("cm")) == pytest.approx(3e18)
    assert float(ds.quantity(1, "code_density").to("g/cm**3")) == pytest.approx(1.67e-24)
    assert float(ds.quantity(1, "code_velocity").to("km/s")) == pytest.approx(1.0)
    pressure = 1.67e-24 * 1e10
    assert float(ds.quantity(1, "code_pressure").to("dyne/cm**2")) == pytest.approx(pressure)
    gauss = float(ds.quantity(1, "code_magnetic").to("gauss"))
    assert gauss**2 / (8 * np.pi) == pytest.approx(0.5 * pressure)
    assert float(ds.length((3e13, "km"))) == pytest.approx(1.0)
    assert float(ds.length(unyt.unyt_quantity(3e13, "km"))) == pytest.approx(1.0)
    assert cells["density"].to("g/cm**3").max() > 0


def test_damaged_files_are_reported(tmp_path):
    path, _ = write_ramses(tmp_path, Spec())
    hydro = path / "hydro_00001.out00002"
    data = hydro.read_bytes()
    hydro.write_bytes(data[:-100])
    with pytest.raises(ValueError, match="hydro_00001.out00002"):
        oz.load(path).cells()["density"]
    hydro.unlink()
    with pytest.raises(FileNotFoundError, match=r"\[2\]"):
        oz.load(path)


@pytest.mark.parametrize("ndim", [1, 2, 3])
@pytest.mark.parametrize("bitmask", [True, False])
def test_mini_ramses(tmp_path, ndim, bitmask):
    spec = Spec(ndim=ndim, hydro="f4", levelmax=5)
    path, tree = write_mini(tmp_path, spec, nfile=2, bitmask=bitmask)
    ds = oz.load(path)
    assert ds.meta.format == "mini-ramses"
    compare(ds.cells(), tree, spec)
    compare(ds.cells(levelmax=3), tree, spec, lmax=3)
    c = np.full(ndim, 0.3)
    compare(ds.cells(ds.sphere(c, 0.2)), tree, spec, lambda x: ((x - c) ** 2).sum(1) <= 0.04)
    stars = ds.particles("star")
    np.testing.assert_array_equal(stars.raw("identity"), [0, 1, 2, 3, 4, 10, 11, 12, 13, 14])


def test_unknown_folder(tmp_path):
    with pytest.raises(ValueError, match="not a snapshot"):
        oz.load(tmp_path)


def test_photon_groups(tmp_path):
    path = tmp_path / "info_rt.txt"
    path.write_text(
        "nGroups      =           2\nrt_c_frac    =   0.1D-01  0.2E-01\n\n"
        " Photon group properties------- \n  groupL0  [eV]  =   5.6   13.6\n"
        "  ---Group 1\n  egy      [eV]  =    7.0E+00\n  csn    [cm^2]  = HYDROGEN  0.0  0.0\n"
        "  csn    [cm^2]  = HELIUM  1.0  0.0\n  ---Group 2\n  egy      [eV]  =    2.0E+01\n"
    )
    info = text.read_info(path)
    assert info["rt_c_frac"] == [0.01, 0.02]
    assert info["groupL0  [eV]"] == [5.6, 13.6]
    assert [info["groups"][g]["egy"] for g in (1, 2)] == [[[7.0]], [[20.0]]]
    assert info["groups"][1]["csn"] == [["HYDROGEN", 0.0, 0.0], ["HELIUM", 1.0, 0.0]]
