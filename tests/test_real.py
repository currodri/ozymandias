"""Real outputs, compared with an independent reader that shares no code."""

import os
import shutil
import tomllib
from pathlib import Path

import numpy as np
import pytest
import reference

import ozymandias as oz

ROOT = os.environ.get("OZY_TEST_DATA")
DATA = tomllib.loads((Path(__file__).parent / "datasets.toml").read_text())
pytestmark = pytest.mark.data


def dataset(name):
    if not ROOT:
        pytest.skip("OZY_TEST_DATA is not set")
    path = Path(ROOT) / DATA[name]["path"]
    if not path.is_dir():
        pytest.skip(f"{name} is not available on this machine")
    return path


CLASSIC = [n for n in DATA if n != "sn_mini"]
SMALL = [n for n in CLASSIC if not DATA[n].get("large")]


@pytest.mark.parametrize("name", SMALL)
def test_same_as_reference(name):
    path = dataset(name)
    kinds = [k for k in ("hydro", "grav", "rt") if reference.files(path, k)]
    truth = reference.read(path, kinds)
    ds = oz.load(path)
    cells = ds.cells()
    first = ds.reader._first
    x = (truth["x"] - first) * ds.meta.coarse_size
    a = np.lexsort((*cells.raw("position").round(12).T, cells.level))
    b = np.lexsort((*x.round(12).T, truth["level"]))
    np.testing.assert_array_equal(cells.level[a], truth["level"][b])
    np.testing.assert_allclose(cells.raw("position")[a], x[b], rtol=1e-12, atol=1e-14)
    group = {"hydro": "hydro", "grav": "gravity", "rt": "rt"}
    cells.load(ds.reader.cell_fields)
    for kind in kinds:
        fields = [f for f in ds.reader.cell_fields.values() if f.group == group[kind]]
        assert len(fields) == len(truth[kind])
        for f in fields:
            np.testing.assert_array_equal(cells.raw(f.name)[a], truth[kind][f.column][b])


@pytest.mark.parametrize("name", list(DATA))
def test_volume_and_uniqueness(name):
    ds = oz.load(dataset(name))
    cells = ds.cells()
    box = np.prod(ds.meta.width)
    assert cells.raw("volume").sum() == pytest.approx(box, rel=1e-10)
    assert np.all(cells.ijk >= 0)
    assert np.all(cells.ijk < np.array(ds.meta.ncoarse) * 2 ** cells.level[:, None].astype(int))


@pytest.mark.parametrize("name", list(DATA))
def test_regions_equal_masked_full_load(name):
    ds = oz.load(dataset(name))
    full = ds.cells()
    x, level = full.raw("position"), full.level
    field = next(iter(full.fields))
    rng = np.random.default_rng(5)
    count = 0
    for _ in range(4 if DATA[name].get("large") else 25):
        center = rng.random(ds.meta.ndim) * ds.meta.width
        size = ds.meta.width.min() * 10 ** rng.uniform(-2.5, -0.35)
        region = ds.sphere(center, size)
        keep = region.contains(x)
        part = ds.cells(region)
        a = np.lexsort((*part.ijk.T, part.level))
        b = np.lexsort((*full.ijk[keep].T, level[keep]))
        np.testing.assert_array_equal(part.ijk[a], full.ijk[keep][b])
        np.testing.assert_array_equal(part.raw(field)[a], full.raw(field)[keep][b])
        count += len(part)
    assert count > 0


@pytest.mark.parametrize("name", list(DATA))
def test_particles(name):
    ds = oz.load(dataset(name))
    if not ds.particle_types:
        pytest.skip("no particles")
    p = ds.particles()
    if len(p) == 0:
        pytest.skip("particle files are empty")
    x = np.stack([p.raw(f"position_{a}") for a in "xyz"[: ds.meta.ndim]], 1)
    assert np.all((x >= 0) & (x <= ds.meta.width))
    region = ds.sphere(x[0], 0.1 * ds.meta.width.min())
    near = ds.particles(region=region)
    expected = np.sort(p.raw("identity")[region.contains(x)])
    np.testing.assert_array_equal(np.sort(near.raw("identity")), expected)


def test_sinks():
    data, units = oz.load(dataset("cloud_3d")).sinks()
    assert data["id"].tolist() == [1]
    assert data["msink"][0] == pytest.approx(12.230041033)
    assert units["x"] == "l"


def test_wrong_header_nvar_is_corrected():
    ds = oz.load(dataset("ism_mhd_1d"))
    shape = ds.reader._cell_file("hydro", 0)
    assert (shape.declared, shape.nvar) == (14, 15)
    assert list(ds.reader.cell_fields)[-1] == "velocity_drift_1_x"


@pytest.mark.parametrize("name", list(DATA))
def test_maps_and_histograms_keep_the_total(name):
    ds = oz.load(dataset(name))
    cells = ds.cells()
    field = next(iter(cells.fields))
    mass = float((cells.raw(field).astype(float) * cells.raw("volume")).sum())
    h = cells.histogram("level", bins=np.arange(ds.meta.levelmax + 2) - 0.5, weight=f"{field} * volume")
    assert float(h.values.sum()) == pytest.approx(mass, rel=1e-12)
    if ds.meta.ndim == 1:
        return
    size = ds.meta.width.max() * 1.8
    views = [{}] if ds.meta.ndim == 2 else [dict(los="x"), dict(los=[1, 2, 3], width=size)]
    for view in views:
        for resolution in (100, 733):
            one, many = (cells.project(field, resolution=resolution, threads=n, **view) for n in (1, None))
            image = one.data[field]
            assert image.sum() * one.pixel**2 == pytest.approx(mass, rel=1e-12)
            np.testing.assert_array_equal(many.data[field], image)


@pytest.mark.parametrize("name", list(DATA))
def test_force_is_the_slope_of_the_potential(name):
    """RAMSES derives its force from the potential, so ours must agree away from level changes."""
    ds = oz.load(dataset(name))
    if "potential" not in ds.reader.cell_fields:
        pytest.skip("no gravity")
    cells = ds.cells()
    if not np.any(cells.raw("potential")):
        pytest.skip("gravity is imposed, without a potential")
    if ds.meta.ndim == 1:
        assert np.isfinite(cells.eval("norm(grad(potential))").v).all()
        return
    # Compare where a smooth curve fits: the two codes use different numbers of points.
    smooth = cells.where("neighbours(level, reach=3, stat='std') == 0")
    ours, theirs = smooth.eval("-grad(potential)", "code_length/code_time**2").v, smooth.eval("gravity").v
    error = np.linalg.norm(ours - theirs, axis=1)
    size = np.linalg.norm(theirs, axis=1)
    assert np.median(error) < 0.02 * np.median(size)


def test_tree_gravity_matches_ramses():
    """Gas plus cloud particles, which carry the sinks' mass in this run."""
    pytest.importorskip("pytreegrav")
    ds = oz.load(dataset("gravity_3d"))
    cells, clouds = ds.cells(), ds.particles()
    ds.source("gas", cells, "density * volume")
    ds.source("clouds", clouds, "mass", softening=0.01)
    ours, theirs = cells.eval("accel('gas', 'clouds')").v, cells.eval("gravity").v
    error = np.linalg.norm(ours - theirs, axis=1) / np.linalg.norm(theirs, axis=1)
    distance, _ = clouds.nearest(cells.raw("position"))
    assert np.median(error[distance < 0.3]) < 0.015  # farther out, the open box edges matter


@pytest.mark.parametrize("name", list(DATA))
def test_rays_fill_the_box_and_recover_the_mass(name):
    ds = oz.load(dataset(name))
    cells = ds.cells()
    n, width = ds.meta.ndim, ds.meta.width
    rng = np.random.default_rng(4)
    a, b = rng.random((2, 200, n)) * width
    hits = cells.crossings(oz.Lines(a, b))
    path = np.add.reduceat(hits.length.v, hits.start[:-1])
    full = np.linalg.norm(b - a, axis=1)
    np.testing.assert_allclose(path, full, rtol=1e-10)
    ray = np.repeat(np.arange(200), np.diff(hits.start))
    middle = a[ray] + (b - a)[ray] * ((hits.distance.v + hits.length.v / 2) / full[ray])[:, None]
    solid = hits.length.v > 1e-9 * width.max()
    np.testing.assert_array_equal(cells.at(middle)[solid], hits.rows[solid])
    if n < 3:
        return
    field = next(iter(cells.fields))
    view = oz.Parallel(los=[1, 2, 3], width=1.8 * width.max(), resolution=600)
    image = cells.trace(view, "level / level").data["level / level"]
    assert image.sum() * (1.8 * width.max() / 600) ** 2 == pytest.approx(np.prod(width), rel=1e-3)
    sky = cells.trace(oz.Healpix(128), field, per_solid_angle=True).data[field]
    mass = float((cells.raw(field).astype(float) * cells.raw("volume")).sum())
    assert sky.sum() * 4 * np.pi / len(sky) == pytest.approx(mass, rel=0.02)


@pytest.mark.parametrize("name", ["cloud_3d", "sink_3d", "gravity_3d"])
def test_gpu_rays_match_cpu(name):
    from ozymandias import gpu

    if not (gpu._load("metal")[0] or gpu._load("cuda")[0]):
        pytest.skip("no GPU")
    ds = oz.load(dataset(name))
    cells = ds.cells()
    width = ds.meta.width
    for view in (
        oz.Parallel(los=[1, 2, 3], width=1.7 * width[0], resolution=400),
        oz.Perspective(width * [0.5, 0.5, 2.2], [0, 0, -1], fov=35, resolution=400),
        oz.Healpix(64),
    ):
        want = cells.trace(view, "density").data["density"]
        off = np.abs(cells.trace(view, "density", backend="gpu").data["density"] - want)
        assert np.median(off) < 1e-6 * want.max()
        assert np.mean(off > 1e-4 * want.max()) < 0.01  # rays along faces may pick either side


def test_radiation_without_a_descriptor(tmp_path):
    """Older versions do not list the RT fields: the names come from the number of photon groups."""
    source = dataset("strom_2d")
    copy = tmp_path / source.name
    shutil.copytree(source, copy)
    (copy / "rt_file_descriptor.txt").unlink()
    want, got = oz.load(source), oz.load(copy)
    names = [f.name for f in want.reader.cell_fields.values() if f.group == "rt"]
    assert names == [f.name for f in got.reader.cell_fields.values() if f.group == "rt"]
    a, b = want.cells(), got.cells()
    assert all(np.array_equal(a.raw(n), b.raw(n)) for n in names)
    assert a["photon_flux_01"].units == b["photon_flux_01"].units
