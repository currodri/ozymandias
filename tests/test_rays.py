"""Rays against chords, analytic columns, maps and brute-force point lookup."""

import numpy as np
import pytest
from synthetic import Spec, write_ramses

import ozymandias as oz
from ozymandias.rays import healpix

FIELDS = ["density", "velocity_x", "velocity_y", "velocity_z", "pressure"]


@pytest.fixture(autouse=True)
def cache(tmp_path_factory, monkeypatch):
    monkeypatch.setenv("OZY_CACHE_DIR", str(tmp_path_factory.getbasetemp() / "cache"))


@pytest.fixture(scope="module", params=["periodic", "walls"])
def ds(request, tmp_path_factory):
    spec = Spec(fields=FIELDS, boxlen=0.7, levelmax=5, boundary=request.param == "walls")
    return oz.load(write_ramses(tmp_path_factory.mktemp("sim"), spec)[0])


@pytest.fixture(scope="module")
def fine(tmp_path_factory):
    spec = Spec(fields=FIELDS, levelmin=6, levelmax=6)
    return oz.load(write_ramses(tmp_path_factory.mktemp("fine"), spec)[0])


def chord(origin, d, low, high):
    """Path of each line inside a box, and where it enters."""
    with np.errstate(divide="ignore", invalid="ignore"):
        t = np.sort([(low - origin) / d, (high - origin) / d], axis=0)
    flat = d == 0
    t[0][flat], t[1][flat] = -np.inf, np.inf
    miss = np.any(flat & ((origin < low) | (origin > high)), axis=-1)
    near, far = np.maximum(t[0].max(-1), 0), t[1].min(-1)
    return np.where(miss, 0, np.clip(far - near, 0, None)), near


# -- traversal --------------------------------------------------------------------------


@pytest.mark.parametrize(
    "los", ["x", "z", [0, 0, -1], [1, 2, 3], [1, 1, 0], [1, 1, 1], [-3, 0.001, 1]], ids=str
)
def test_lengths_add_up_to_the_chord(ds, los):
    """Pixel centres often fall exactly on cell faces here."""
    cells = ds.cells()
    view = oz.Parallel(los=los, width=1.2, resolution=48)
    image = cells.trace(view, "level / level")
    aim = view.aim(cells)
    o, d, _, _ = aim.rays(0, 48 * 48)
    want, _ = chord(o, d, 0.0, 0.7)
    np.testing.assert_allclose(image.data["level / level"].ravel(), want, atol=1e-13)


def test_crossings_match_point_lookup(ds):
    cells = ds.cells()
    rng = np.random.default_rng(2)
    a, b = rng.random((2, 60, 3)) * 0.7
    a[:3], b[:3] = [0.7 / 8] * 3, [0.7 * 7 / 8] * 3  # through cell corners
    a[3], b[3] = [0.0, 0.35, 0.35], [0.7, 0.35, 0.35]  # along an edge
    hits = cells.crossings(oz.Lines(a, b))
    assert len(hits) == 60
    for r in range(60):
        rows, distance, length = (np.asarray(v) for v in hits[r])
        full = np.linalg.norm(b[r] - a[r])
        assert length.sum() == pytest.approx(full, rel=1e-12)
        np.testing.assert_allclose(distance[1:], distance[:-1] + length[:-1], atol=1e-14)
        middle = a[r] + np.outer((distance + length / 2) / full, b[r] - a[r])
        solid = length > 1e-12
        inside = np.abs(middle - cells.raw("position")[rows]) <= cells.raw("dx")[rows, None] / 2 * (1 + 1e-9)
        assert inside[solid].all()
        assert len(np.unique(rows[solid])) == solid.sum()


@pytest.mark.parametrize("n", [1, 2])
def test_lines_in_fewer_dimensions(tmp_path, n):
    ds = oz.load(write_ramses(tmp_path, Spec(ndim=n, fields=FIELDS, levelmax=5))[0])
    cells = ds.cells()
    a, b = np.array([0.13, 0.9])[:n], np.array([0.81, 0.2])[:n]
    rows, distance, length = cells.line(a, b)
    full = np.linalg.norm(b - a)
    assert float(length.sum()) == pytest.approx(full, rel=1e-13)
    middle = a + np.outer((distance.v + length.v / 2) / full, b - a)
    np.testing.assert_array_equal(cells.at(middle), rows)
    with pytest.raises(ValueError, match="3D"):
        cells.trace(oz.Parallel(), "density")


def test_lines_cross_periodic_edges(ds):
    cells = ds.cells()
    a, b = np.array([0.1, 0.3, 0.2]), np.array([-0.9, 0.5, 1.7])
    rows, distance, length = cells.line(a, b)
    full = np.linalg.norm(b - a)
    if ds.meta.periodic[0]:
        assert float(length.sum()) == pytest.approx(full, rel=1e-12)
        middle = a + np.outer((distance.v + length.v / 2) / full, b - a)
        solid = length.v > 1e-12
        np.testing.assert_array_equal(cells.at(middle)[solid], rows[solid])
    else:
        want, _ = chord(a[None], ((b - a) / full)[None], 0.0, 0.7)
        assert float(length.sum()) == pytest.approx(want[0], rel=1e-12)


def test_regions_and_filters_leave_gaps(ds):
    full = ds.cells()
    width = 1.2
    for part in (ds.cells(ds.sphere([0.2, 0.3, 0.3], 0.15)), full.where("level == 5"),
                 ds.cells(ds.box(ds.center, 0.3)).where("x > 0.33 * unit('code_length')")):  # fmt: skip
        view = oz.Parallel(los=[1, 2, 3], width=width, resolution=40)
        got = part.trace(view, "density").data["density"]
        # The same rays through the whole box, counting only the chosen cells.
        frame = ds.cells(frame=part.frame)
        level, ijk = part._leaves()
        chosen = np.zeros(len(frame))
        chosen[frame.tree.rows(level, ijk)] = 1

        @ds.field("chosen", units="code_density", replace=True)
        def pick(d, chosen=chosen):
            return ds.quantity(chosen * d.raw("density"), "code_density")

        want = frame.trace(view, "chosen").data["chosen"]
        np.testing.assert_allclose(got, want, rtol=1e-10, atol=1e-10)
        assert got.max() > 0


# -- images ------------------------------------------------------------------------------


def test_uniform_sphere(fine):
    """Column 2 sqrt(R^2 - b^2) of a ball, in parallel and from a distance."""
    radius = 0.3
    cells = fine.cells()
    ball = f"where(radius < {radius} * unit('code_length'), 1.0, 0.0)"
    view = oz.Parallel(los=[1, 2, 3], width=0.8, resolution=64)
    image = cells.trace(view, ball)
    b2 = np.sum(np.square(np.meshgrid(*[(np.arange(64) - 31.5) * 0.8 / 64] * 2)), 0)
    want = 2 * np.sqrt(np.clip(radius**2 - b2, 0, None))
    error = np.abs(image.data[ball] - want)
    assert error.mean() < 0.01 * want.max()
    assert error[b2 < 0.25**2].max() < 0.08 * want.max()
    volume = float(cells.sum(f"{ball} * volume"))  # of the cells that make up the ball
    assert volume == pytest.approx(4 / 3 * np.pi * radius**3, rel=0.01)
    assert image.data[ball].sum() * (0.8 / 64) ** 2 == pytest.approx(volume, rel=2e-3)

    walls = oz.Perspective(position=[0.5, 0.5, 2.5], towards=[0, 0, -1], fov=24, resolution=64)
    image = cells.trace(walls, ball)
    d = walls.aim(cells).rays(0, 64 * 64)[1]
    b2 = 4 * (1 - d[:, 2] ** 2)
    want = 2 * np.sqrt(np.clip(radius**2 - b2, 0, None)).reshape(64, 64)
    assert np.abs(image.data[ball] - want).mean() < 0.01 * want.max()


@pytest.mark.parametrize("los", ["y", [1, 2, 3]], ids=str)
def test_rays_converge_to_the_exact_map(ds, los):
    region = ds.sphere(ds.center, 0.3)
    cells = ds.cells(region)
    want = cells.project("density", los=los, width=0.8, resolution=20, exact=True).data["density"]
    errors = []
    for samples in (1, 4, 16):
        view = oz.Parallel(los=los, width=0.8, resolution=20, samples=samples)
        got = cells.trace(view, "density")
        assert got.extent == pytest.approx((-0.4, 0.4, -0.4, 0.4))
        errors.append(np.abs(got.data["density"] - want).mean() / want.mean())
    assert errors[2] < 0.01
    assert errors[2] < errors[1] < errors[0]


def test_weights_maximum_depth_and_units(ds):
    cells = ds.cells()
    view = oz.Parallel(los=[1, 2, 3], width=1.2, resolution=30)
    m = cells.trace(view, ["density", "2 * level / level"], weight="pressure")
    seen = m.weights > 0
    assert seen.any() and not seen.all()
    np.testing.assert_allclose(m.data["2 * level / level"][seen], 2)
    assert np.isnan(m.data["density"][~seen]).all()
    column = cells.trace(view, "density")
    assert column["density"].to("g/cm**2").min() >= 0
    top = cells.trace(view, "density", operation="max")
    assert np.nanmax(top.data["density"]) <= cells.raw("density").max()
    assert np.nanmin(top.data["density"] - m.data["density"]) >= -1e-9
    slab = oz.Parallel(los="z", width=0.5, resolution=10, depth=0.2)
    np.testing.assert_allclose(cells.trace(slab, "level / level").data["level / level"], 0.2, rtol=1e-12)
    one, many = (cells.trace(view, "density", threads=n).data["density"] for n in (1, 6))
    np.testing.assert_array_equal(one, many)


# -- sky ------------------------------------------------------------------------------------


@pytest.mark.parametrize("nested", [False, True])
@pytest.mark.parametrize("nside", [1, 2, 4, 32, 1024])
def test_healpix_directions_match_astropy(nside, nested):
    reference = pytest.importorskip("astropy_healpix")
    rng = np.random.default_rng(0)
    total = 12 * nside**2
    pixel = np.arange(total) if total < 20000 else np.unique(rng.integers(0, total, 20000))
    pixel = np.union1d(pixel, [0, total - 1])
    sky = reference.HEALPix(nside, order="nested" if nested else "ring")
    lon, lat = sky.healpix_to_lonlat(pixel)
    want = np.stack([np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)], 1)
    np.testing.assert_allclose(healpix.directions(nside, pixel, nested), np.asarray(want), atol=1e-14)
    # Parts of a pixel lie in that pixel.
    from astropy import units

    d = healpix.directions(nside, pixel, nested, samples=3)
    np.testing.assert_allclose(np.linalg.norm(d, axis=1), 1, rtol=1e-14)
    lon, lat = np.arctan2(d[:, 1], d[:, 0]) * units.rad, np.arcsin(d[:, 2]) * units.rad
    np.testing.assert_array_equal(sky.lonlat_to_healpix(lon, lat), np.repeat(pixel, 9))


def test_healpix_recovers_mass_and_volume(ds):
    """Mass per steradian, summed over the sky, is the mass within the radius."""
    cells = ds.cells()
    sky = oz.Healpix(32, far=0.3)
    m = cells.trace(sky, ["density", "level / level"], per_solid_angle=True)
    solid = 4 * np.pi / (12 * 32**2)
    np.testing.assert_allclose(m.data["level / level"], 0.3**3 / 3, rtol=1e-12)
    # Brute force: mass within the radius from many points.
    x = (np.random.default_rng(1).random((400000, 3)) - 0.5) * 0.6
    x = x[(x**2).sum(1) < 0.09] + ds.center
    want = cells.raw("density")[cells.at(x)].mean() * 4 / 3 * np.pi * 0.3**3
    assert m.data["density"].sum() * solid == pytest.approx(want, rel=1e-3)
    assert m["density"].to("g").min() > 0
    # The whole box from an off-centre place.
    if not ds.meta.periodic[0]:
        total = float(cells.sum("density * volume"))
        m = cells.trace(oz.Healpix(32, position=[0.2, 0.31, 0.5], samples=2), "density", per_solid_angle=True)
        assert m.data["density"].sum() * solid == pytest.approx(total, rel=2e-3)
    else:  # any observer in a periodic box sees one full box around them
        total = float(cells.sum("density * volume"))
        m = cells.trace(
            oz.Healpix(32, position=[0.05, 0.31, 0.6], samples=2), "density", per_solid_angle=True
        )
        assert m.data["density"].sum() * solid == pytest.approx(total, rel=2e-3)


# -- light -----------------------------------------------------------------------------------


def test_transfer_through_a_uniform_medium(ds):
    """I = B exp(-tau) + (j / k) (1 - exp(-tau)), whatever the cells."""
    cells = ds.cells()
    view = oz.Parallel(width=0.5, resolution=8, depth=0.4)
    ds.define("j", "3 * unit('erg/s/cm**3') * level / level", replace=True)
    for k in (0.0, 1e-9, 2.5, 4000.0):
        ds.define("k", f"{k} * unit('1/code_length') * level / level", replace=True)
        back = ds.quantity(2.0, "erg/s/cm**3*code_length")
        m = cells.radiate(view, "j", "k", background=back)
        tau = 0.4 * k
        want = 2 * np.exp(-tau) + (3 / k * -np.expm1(-tau) if k else 3 * 0.4)
        np.testing.assert_allclose(m["j"].to_value("erg/s/cm**3*code_length"), want, rtol=1e-9)
        np.testing.assert_allclose(m.optical_depth["j"], tau, atol=1e-12)


def test_transfer_order_and_channels(ds):
    """An opaque layer hides what lies behind it from one side only."""
    cells = ds.cells()
    far_side = "where(z < 0.35 * unit('code_length'), 1.0, 0.0)"
    wall = "where(z > 0.35 * unit('code_length'), 1e4, 0.0) / unit('code_length')"
    clear = "0.0 / unit('code_length') * level"
    front = cells.radiate(
        oz.Parallel("z", width=0.5, resolution=6), [far_side, "level / level"], [wall, clear]
    )
    back = cells.radiate(oz.Parallel([0, 0, -1], width=0.5, resolution=6), far_side, wall)
    assert front.data[far_side].max() < 1e-12
    np.testing.assert_allclose(back.data[far_side], 0.35, rtol=1e-12)
    np.testing.assert_allclose(front.data["level / level"], 0.7, rtol=1e-12)


def test_invalid_use(ds):
    cells = ds.cells()
    view = oz.Parallel(resolution=4)
    for call in (
        lambda: cells.trace(view, "velocity"),
        lambda: cells.trace(view, "density", operation="median"),
        lambda: cells.trace(view, "density", weight="density", operation="max"),
        lambda: cells.trace(oz.Parallel(samples=0), "density"),
        lambda: cells.trace(oz.Healpix(3, nested=True), "density"),
        lambda: cells.trace(oz.Healpix(4, near=0.5, far=0.1), "density"),
        lambda: cells.trace(oz.Perspective([0, 0, 0], [0, 0, 1], fov=180), "density"),
        lambda: cells.trace(oz.Parallel(depth=-1), "density"),
        lambda: cells.radiate(view, "density", "density"),
        lambda: cells.radiate(view, "density", "-1 / dx"),
        lambda: cells.radiate(view, "density", "1 / dx", background=3.0),
        lambda: cells.line([0, 0, 0], [0, 0, 0]),
        lambda: cells.crossings(oz.Healpix(2, samples=2)),
        lambda: ds.particles().trace(view, "mass"),
    ):
        with pytest.raises(ValueError):
            call()
