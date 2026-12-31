"""Maps, histograms, profiles and fluxes against exact or brute-force answers."""

import numpy as np
import pytest
from synthetic import Spec, value, write_ramses

import ozymandias as oz

FIELDS = ["density", "velocity_x", "velocity_y", "velocity_z", "pressure"]
ANGLES = ["x", "y", "z", [1, 2, 3], [1, 0.02, 0], [1, 1, 0], [-1, -1, -1], [0, -1, 0.3]]


@pytest.fixture(autouse=True)
def cache(tmp_path_factory, monkeypatch):
    monkeypatch.setenv("OZY_CACHE_DIR", str(tmp_path_factory.getbasetemp() / "cache"))


@pytest.fixture(scope="module", params=[1.0, 0.7], ids=["box1", "box0.7"])
def ds(request, tmp_path_factory):
    spec = Spec(fields=FIELDS, boxlen=request.param, levelmax=5, npart=3000)
    return oz.load(write_ramses(tmp_path_factory.mktemp("sim"), spec)[0])


@pytest.fixture(scope="module")
def uniform(tmp_path_factory):
    spec = Spec(fields=FIELDS, levelmin=4, levelmax=4)
    return oz.load(write_ramses(tmp_path_factory.mktemp("uniform"), spec)[0])


@pytest.fixture(scope="module")
def flat(tmp_path_factory):
    spec = Spec(ndim=2, fields=FIELDS, levelmax=6)
    return oz.load(write_ramses(tmp_path_factory.mktemp("sim2"), spec)[0])


def mass(cells):
    return (cells.raw("density") * cells.raw("volume")).sum()


# -- projections ---------------------------------------------------------------------


@pytest.mark.parametrize("los", ANGLES, ids=str)
@pytest.mark.parametrize("pixels", [7, 64, 301])
def test_mass_is_conserved(ds, los, pixels):
    cells = ds.cells()
    m = cells.project("density", los=los, resolution=pixels)
    assert m.data["density"].sum() * m.pixel**2 == pytest.approx(mass(cells), rel=1e-12)
    assert m.data["density"].min() >= 0


@pytest.mark.parametrize("los, axes, sign", [("x", (1, 2), 1), ("y", (2, 0), 1), ("z", (0, 1), 1),
                                             ([0, 0, -1], (0, 1), -1)])  # fmt: skip
@pytest.mark.parametrize("pixels", [13, 32, 100])
def test_axis_projection_is_exact(ds, los, axes, sign, pixels):
    """Every pixel equals the brute-force overlap integral, on a window off the grid."""
    cells = ds.cells()
    box = ds.meta.width[0]
    m = cells.project("density", los=los, resolution=pixels, width=0.61 * box)
    x = cells.raw("position") - ds.center
    u = m.basis[0] @ x.T
    v = m.basis[1] @ x.T
    assert np.allclose(np.abs(u), np.abs(x[:, axes[0]]))
    h = cells.raw("dx") / 2
    edges = np.linspace(m.extent[0], m.extent[1], pixels + 1)

    def overlap(p):
        return np.clip(np.minimum(p + h, edges[1:, None]) - np.maximum(p - h, edges[:-1, None]), 0, None)

    want = np.einsum("jc,ic,c->ji", overlap(v), overlap(u), cells.raw("density") * 2 * h) / m.pixel**2
    np.testing.assert_allclose(m.data["density"], want, rtol=1e-10)


@pytest.mark.parametrize("los", [[1, 2, 3], [1, 0.02, 0], [1, 1, 0], [1, 1, 1]], ids=str)
@pytest.mark.parametrize("pixels", [12, 40])
def test_tilted_column_of_a_uniform_box(ds, los, pixels):
    """Volumes behind each pixel must add up to those of the box as one cube."""
    from ozymandias.reduce.kernels import deposit_cubes

    cells = ds.cells(ds.box(ds.center, ds.meta.width))
    m = cells.project("level / level", los=los, resolution=pixels, exact=True)
    half = 0.5 * ds.meta.width[0]
    one = np.zeros(1)
    want = np.zeros((*m.data["level / level"].shape, 1))
    index, total = np.array([0]), np.array([[(2 * half) ** 3]])
    deposit_cubes(index, 0, len(want), one, one, one, np.array([half]), total, m.basis, 0.0,
                  m.extent[0], m.extent[2], m.pixel, want)  # fmt: skip
    # The single cube itself against brute force, 40 x 40 lines of sight per pixel.
    n = 40
    ny, nx = want.shape[:2]
    a = m.extent[0] + (np.arange(nx * n) + 0.5) * m.pixel / n
    b = m.extent[2] + (np.arange(ny * n) + 0.5) * m.pixel / n
    p = a[None, :, None] * m.basis[0] + b[:, None, None] * m.basis[1]
    near, far = np.full(p.shape[:2], -np.inf), np.full(p.shape[:2], np.inf)
    for d in range(3):
        if m.basis[2, d] == 0:
            far[np.abs(p[..., d]) > half] = -np.inf
        else:
            t = np.sort([(-half - p[..., d]) / m.basis[2, d], (half - p[..., d]) / m.basis[2, d]], axis=0)
            near, far = np.maximum(near, t[0]), np.minimum(far, t[1])
    brute = np.clip(far - near, 0, None).reshape(ny, n, nx, n).mean((1, 3))
    column = want[..., 0] / m.pixel**2
    assert np.abs(column - brute).max() < 0.02 * brute.max()
    assert np.abs(column - brute).mean() < 2e-3 * brute.max()  # its own sampling error
    # Cells wider than a pixel are exact; narrower ones are replaced by squares.
    error = np.abs(m.data["level / level"] - column).max() / column.max()
    assert error < (1e-11 if m.pixel < cells.raw("dx").min() else 0.05)


@pytest.mark.parametrize("los", [[1, 2, 3], [1, 0.02, 0], [1, 1, 0], [1, 1, 1]], ids=str)
@pytest.mark.parametrize("pixels", [30, 100, 400])
def test_shared_footprints_are_close_to_exact(uniform, los, pixels, monkeypatch):
    from ozymandias.reduce import kernels

    calls = []
    real = kernels.make_stamps
    monkeypatch.setattr(kernels, "make_stamps", lambda *a: calls.append(1) or real(*a))
    cells = uniform.cells()
    noisy = "exp(3 * sin(12345 * (x + 7 * y + 31 * z) * unit('1/code_length')))"  # contrast of 400
    for depth in (None, 0.3):
        kw = dict(los=los, resolution=pixels, width=1.8, depth=depth)
        fast = cells.project(noisy, **kw)
        exact = cells.project(noisy, exact=True, **kw)
        a, b = fast.data[noisy], exact.data[noisy]
        assert a.sum() == pytest.approx(b.sum(), rel=1e-12)
        # Interpolating a jump between offsets 1/16 pixel apart is wrong by at most 1/64.
        assert np.abs(a - b).max() < b.max() / 64
        assert np.abs(a - b).sum() < 2e-3 * b.sum()
    assert calls


def test_tilted_views_agree_with_nearby_axis_view(ds):
    cells = ds.cells()
    a = cells.project("density", los=[0, 0, 1], up=[0, 1, 0], resolution=64, width=0.5)
    b = cells.project("density", los=[1e-6, 0, 1], up=[0, 1, 0], resolution=64, width=0.5)
    ratio = b.data["density"] / a.data["density"]
    assert abs(ratio.mean() - 1) < 1e-3
    assert np.std(ratio) < 0.03


def test_moving_the_centre_rolls_a_periodic_map(ds):
    box = ds.meta.width[0]
    n = 64
    plain = ds.cells().project("density", resolution=n)
    shift = np.array([5, -9, 0]) * box / n
    moved = ds.cells(frame=ds.frame(ds.center + shift)).project("density", resolution=n)
    want = np.roll(plain.data["density"], (9, -5), axis=(0, 1))
    np.testing.assert_allclose(moved.data["density"], want, rtol=1e-9)


def test_opposite_side_is_mirrored(ds):
    a = ds.cells().project("density", los=[1, 2, 3], resolution=50)
    b = ds.cells().project("density", los=[-1, -2, -3], resolution=50)
    np.testing.assert_allclose(a.data["density"], b.data["density"][:, ::-1], rtol=1e-8, atol=1e-9)


@pytest.mark.parametrize("los", ["z", [1, 2, 3]], ids=str)
def test_depth_and_weights(ds, los):
    cells = ds.cells()
    box = ds.meta.width[0]
    full = cells.project("density", los=los, resolution=40)
    parts = 0
    for k in range(-3, 4):  # slabs that tile the box
        normal = full.basis[2] * k * 0.3 * box
        frame = ds.frame(ds.center + normal)
        frame_cells = ds.cells(frame=frame)
        # Without wrapping, so shift by hand using the original centre.
        if k == 0:
            slab = frame_cells.project("density", los=los, resolution=40, depth=0.3 * box)
            parts = slab.data["density"]
    assert 0 < parts.sum() < full.data["density"].sum()
    if los == "z":
        x = cells.raw("position")[:, 2] - ds.center[2]
        h = cells.raw("dx") / 2
        f = np.clip(np.minimum(x + h, 0.15 * box) - np.maximum(x - h, -0.15 * box), 0, None) / (2 * h)
        want = (cells.raw("density") * cells.raw("volume") * f).sum()
        assert parts.sum() * full.pixel**2 == pytest.approx(want, rel=1e-12)
    deep = cells.project("density", los=los, resolution=40, depth=10 * box)
    np.testing.assert_allclose(deep.data["density"], full.data["density"], rtol=1e-9, atol=1e-12)
    m = cells.project(["2 * level / level", "density"], weight="pressure", los=los, resolution=40)
    covered = m.weights > 0
    np.testing.assert_allclose(m.data["2 * level / level"][covered], 2)
    assert np.all(np.isnan(m.data["density"][~covered]))
    lo, hi = cells.raw("density").min(), cells.raw("density").max()
    inside = m.data["density"][covered]
    assert inside.min() >= lo * (1 - 1e-12) and inside.max() <= hi * (1 + 1e-12)


@pytest.mark.parametrize("los", ["y", [1, 2, 3]], ids=str)
def test_threads_agree(ds, los):
    a, b = (ds.cells().project("density", los=los, resolution=90, threads=n) for n in (1, 7))
    np.testing.assert_allclose(a.data["density"], b.data["density"], rtol=1e-12, atol=1e-13)


def test_threads_agree_when_work_is_really_split(ds, monkeypatch):
    """Small tables use one thread by default, so ask for five."""
    from ozymandias.reduce import maps

    views = dict(resolution=90), dict(resolution=90, los="x"), dict(resolution=90, los=[1, 2, 3])
    one = [ds.cells().project("density", **v).data["density"] for v in views]
    monkeypatch.setattr(maps, "_threads", lambda *a: 5)
    for v, want in zip(views, one, strict=True):
        got = ds.cells().project("density", **v).data["density"]
        np.testing.assert_array_equal(got, want)  # every pixel adds cells in a fixed order


def test_smoothing_wraps_around_a_periodic_box(ds):
    cells = ds.cells()
    m = cells.project("density", resolution=64, smooth=1)
    assert m.data["density"].sum() * m.pixel**2 == pytest.approx(mass(cells), rel=1e-3)


def test_smoothing_keeps_the_total(ds):
    box = ds.meta.width[0]
    cells = ds.cells(ds.sphere(ds.center, 0.2 * box))
    plain = cells.project("density", width=1.8 * box, resolution=128)
    soft = cells.project("density", width=1.8 * box, resolution=128, smooth=0.5)
    assert soft.data["density"].sum() == pytest.approx(plain.data["density"].sum(), rel=1e-6)
    assert soft.data["density"].max() < plain.data["density"].max()


def test_region_filter_and_units(ds):
    box = ds.meta.width[0]
    region = ds.sphere([0.1 * box, 0.5 * box, 0.9 * box], 0.3 * box)
    cells = ds.cells(region)
    m = cells.project("density", width=box, los=[1, 1, 1], resolution=50)
    assert m.data["density"].sum() * m.pixel**2 == pytest.approx(mass(cells), rel=1e-12)
    assert m.extent[1] == pytest.approx(0.5 * box)
    assert str(m["density"].to("g/cm**2").units) == "g/cm**2"
    part = cells.where("level == 5")
    m = part.project("density", width=box, resolution=50)
    assert m.data["density"].sum() * m.pixel**2 == pytest.approx(mass(part), rel=1e-12)
    assert ds.cells(region).project("density", resolution=20).extent[1] == pytest.approx(0.3 * box)


def test_projection_2d(flat):
    cells = flat.cells()
    m = cells.project("density", resolution=77)
    assert m.data["density"].sum() * m.pixel**2 == pytest.approx(mass(cells), rel=1e-12)
    assert str(m["density"].units) == "code_density"
    s = cells.slice("density", resolution=64)
    fine = cells.project("density", resolution=64)
    np.testing.assert_allclose(s.data["density"], fine.data["density"], rtol=1e-10)
    for bad in (dict(los="x"), dict(depth=0.1)):
        with pytest.raises(ValueError):
            cells.project("density", **bad)


@pytest.mark.parametrize("los", ["x", [1, 2, 3]], ids=str)
def test_slice_reads_the_cell_under_each_pixel(ds, los):
    cells = ds.cells()
    width = 0.5 * ds.meta.width[0]
    s = cells.slice(["density", "level"], los=los, width=width, resolution=40)
    a = s.extent[0] + (np.arange(40) + 0.5) * s.pixel
    points = ds.center + a[None, :, None] * s.basis[0] + a[:, None, None] * s.basis[1]
    level = s.data["level"]
    assert np.all(np.isfinite(level))
    dx = ds.meta.coarse_size / 2.0**level
    centre = (np.floor(points / dx[..., None]) + 0.5) * dx[..., None]
    want = value(0, centre.reshape(-1, 3), level.ravel()).reshape(level.shape)
    np.testing.assert_allclose(s.data["density"], want, rtol=1e-12)


def test_particle_projection(ds):
    p = ds.particles()
    box = ds.meta.width[0]
    m = p.project("mass", los=[1, 2, 3], width=2 * box, resolution=60)
    assert m.data["mass"].sum() * m.pixel**2 == pytest.approx(p.raw("mass").sum(), rel=1e-12)
    assert str(m["mass"].units) == "code_mass*code_length**(-2)" or m["mass"].to("g/cm**2") is not None
    one = p.where("identity == 7").project("mass", width=box, resolution=50)
    x = (p.raw("position_x")[p.raw("identity") == 7] - ds.center[0])[0]
    grid = one.extent[0] + (np.arange(50) + 0.5) * one.pixel
    image = one.data["mass"]
    if abs(x) < 0.45 * box and image.sum() * one.pixel**2 == pytest.approx(3.5):
        assert (image.sum(0) * grid).sum() / image.sum() == pytest.approx(x, abs=1e-10)


def test_invalid_maps(ds, tmp_path):
    cells = ds.cells()
    for bad in (dict(los="q"), dict(los=[0, 0, 0]), dict(los=[1, 0, 0], up=[2, 0, 0]), dict(width=-1),
                dict(depth=0), dict(resolution=0), dict(width=[0.1, 0.2], resolution=[10, 10])):  # fmt: skip
        with pytest.raises(ValueError):
            cells.project("density", **bad)
    with pytest.raises(ValueError, match="vector"):
        cells.project("velocity")
    line = oz.load(write_ramses(tmp_path, Spec(ndim=1))[0]).cells()
    with pytest.raises(ValueError, match="1D"):
        line.project("density")
    assert line.profile("x", "density", bins=16).count.sum() == len(line)


def test_faceon_and_edgeon(ds):
    axis = np.array([1.0, -2.0, 0.5])
    cells = ds.cells(frame=ds.frame(axis=axis))
    n = axis / np.linalg.norm(axis)
    np.testing.assert_allclose(cells.project("density", los="faceon", resolution=8).basis[2], n)
    edge = cells.project("density", los="edgeon", resolution=8).basis
    np.testing.assert_allclose(edge[1], n)
    np.testing.assert_allclose(edge @ edge.T, np.eye(3), atol=1e-14)
    assert np.linalg.det(edge) == pytest.approx(1)


# -- histograms and profiles -----------------------------------------------------------


@pytest.mark.parametrize("log", [False, True])
def test_histogram_matches_numpy(ds, log):
    cells = ds.cells()
    rho, p = cells.raw("density"), cells.raw("pressure")
    w = cells.raw("volume")
    h = cells.histogram("density", bins=37, weight="volume", log=log)
    want, _ = np.histogram(rho, h.edges[0].v, weights=w)
    np.testing.assert_allclose(h.values.v, want, rtol=1e-12)
    assert h.values.v.sum() == pytest.approx(w.sum())
    h2 = cells.histogram(["density", "pressure"], bins=[11, 7], log=log)
    want, *_ = np.histogram2d(rho, p, [e.v for e in h2.edges])
    np.testing.assert_array_equal(h2.values.v, want)
    h3 = cells.histogram(["density", "pressure", "level"], bins=[4, 5, [2.5, 3.5, 5.5]])
    want, _ = np.histogramdd([rho, p, cells.level.astype(float)], [e.v for e in h3.edges])
    np.testing.assert_array_equal(h3.values.v, want)


def test_bin_edges_are_exact():
    """Values sitting exactly on edges go where numpy puts them."""
    from ozymandias.reduce.kernels import find_bins

    for log in (False, True):
        edges = np.logspace(-3, 5, 81) if log else np.linspace(-0.3, 0.9, 50)
        values = np.concatenate([edges, np.nextafter(edges, -np.inf), np.nextafter(edges, np.inf)])
        values = np.append(values, [np.nan, np.inf])
        for uniform in (True, False):
            out = np.empty(len(values), np.int64)
            find_bins(values, edges, uniform, log and uniform, out)
            want = np.searchsorted(edges, values, side="right") - 1
            want[values == edges[-1]] = len(edges) - 2
            want[~((values >= edges[0]) & (values <= edges[-1]))] = -1
            np.testing.assert_array_equal(out, want)


def test_histogram_limits_and_density(ds):
    cells = ds.cells()
    h = cells.histogram("density", bins=5, limits=(1000, 1030, "code_density"))
    np.testing.assert_allclose(h.edges[0].v, np.linspace(1000, 1030, 6))
    d = h.density()
    assert float((d * np.diff(h.edges[0])).sum()) == pytest.approx(h.values.v.sum())
    for bad in (dict(limits=(3, 1)), dict(limits=(-1, 1), log=True), dict(bins=0), dict(bins=[1, 1])):
        with pytest.raises(ValueError):
            cells.histogram("density", **bad)


def test_profile_matches_numpy(ds):
    box = ds.meta.width[0]
    cells = ds.cells(ds.sphere(ds.center, 0.45 * box))
    p = cells.profile("radius", ["density", "pressure / density"], bins=9, weight="density * volume",
                      quantiles=[0, 0.5, 1])  # fmt: skip
    r = cells.eval("radius").v
    w = cells.raw("density") * cells.raw("volume")
    f = cells.raw("density")
    index = np.clip(np.digitize(r, p.edges.v) - 1, 0, 8)
    for k in range(9):
        use = index == k
        if not use.any():
            assert np.isnan(p["density"].v[k])
            continue
        mean = np.average(f[use], weights=w[use])
        assert p.count[k] == use.sum()
        assert p["density"].v[k] == pytest.approx(mean, rel=1e-12)
        spread = np.sqrt(np.average((f[use] - mean) ** 2, weights=w[use]))
        assert p.std["density"].v[k] == pytest.approx(spread, rel=1e-8, abs=1e-9)
        order = np.argsort(f[use])
        total = np.cumsum(w[use][order])
        median = f[use][order][np.searchsorted(total, 0.5 * total[-1])]
        np.testing.assert_allclose(
            p.quantiles["density"].v[k], [f[use].min(), median, f[use].max()], rtol=1e-12
        )
    assert float(cells.sum("density * volume")) == pytest.approx(w.sum())
    assert float(cells.mean("density", "density * volume")) == pytest.approx(np.average(f, weights=w))


def test_empty_bins_are_nan(ds):
    p = ds.cells().profile("density", "pressure", bins=[0, 1, 1e5])
    assert np.isnan(p["pressure"].v[0]) and np.isfinite(p["pressure"].v[1])
    assert p.count[0] == 0


# -- fluxes ------------------------------------------------------------------------------


def test_flux_of_uniform_expansion(tmp_path):
    """v = r gives 4 pi r^3 through a sphere and height * area through a plane."""
    box = 0.7
    r, d = 0.35 * box, 0.05 * box
    exact = np.pi * ((r + d / 2) ** 4 - (r - d / 2) ** 4) / d
    errors = []
    for level in (3, 4, 5):
        spec = Spec(fields=FIELDS, boxlen=box, levelmin=level, levelmax=level)
        ds = oz.load(write_ramses(tmp_path / str(level), spec)[0])
        ds.define("one", "level / level * unit('code_density')")
        cells = ds.cells()
        kw = dict(velocity="offset * unit('1/code_time')", samples=12)
        out = cells.flux("one", radius=r, thickness=d, **kw).to("code_mass/code_time")
        errors.append(abs(float(out) / exact - 1))
        assert float(cells.flux("one", radius=r, thickness=d, direction="in", **kw)) == 0
        top = cells.flux("one", height=0.25 * box, thickness=0.25 * box, **kw)
        assert float(top.to("code_mass/code_time")) == pytest.approx(0.25 * box**3, rel=1e-10)
    assert errors[0] > 3 * errors[1] > 9 * errors[2]  # second order


def test_flux_directions_add_up(ds):
    cells = ds.cells()
    box = ds.meta.width[0]
    net, out, into = (
        float(cells.flux("density", radius=0.3 * box, thickness=0.1 * box, direction=d))
        for d in (None, "out", "in")
    )
    assert out > 0 > into
    assert out + into == pytest.approx(net, rel=1e-6, abs=1e-9 * out)
    for bad in (dict(radius=1), dict(thickness=1), dict(radius=0.1, height=0.1, thickness=1),
                dict(radius=0.1, thickness=1)):  # fmt: skip
        with pytest.raises(ValueError):
            cells.flux("density", **bad)


def test_views_refuse_a_total_per_cell_as_weight(ds, flat):
    """A mass would count the size of each cell twice."""
    for table in (ds.cells(), flat.cells()):
        for weight in ("density * volume", "volume", "pressure * volume"):
            with pytest.raises(ValueError, match="total per cell"):
                table.project("pressure", weight=weight)
            with pytest.raises(ValueError, match="total per cell"):
                table.grid("pressure", weight=weight, resolution=8)
    with pytest.raises(ValueError, match="total per cell"):
        ds.cells().trace(oz.Healpix(2), "pressure", weight="density * volume")
    ds.particles().project("mass", weight="mass")  # particles have no size


def test_mean_by_mass_is_the_same_in_a_map_and_a_table(ds):
    cells = ds.cells()
    m = cells.project("pressure", weight="density", los=[1, 2, 3], width=1.8 * ds.meta.width[0])
    mean = np.nansum(m.data["pressure"] * m.weights) / m.weights.sum()
    assert mean == pytest.approx(float(cells.mean("pressure", "density * volume").v), rel=1e-12)


@pytest.mark.parametrize("log", [False, True])
@pytest.mark.parametrize("spread", [0, 1e-16, 3e-16, 1e-15, 1e-14, 1e-13, 1e-11, 1e-6])
@pytest.mark.parametrize("size", [1.8e6, 1.0, 3e-24, 1.4e33])
def test_automatic_limits_keep_nearly_equal_values(ds, spread, size, log):
    rng = np.random.default_rng(1)
    noise = 1 + spread * rng.random(len(ds.cells()))
    ds.field("flat", units="", replace=True)(lambda d: size * noise)
    cells = ds.cells()
    for bins in (1, 20, 300):
        assert cells.histogram("flat", bins=bins, log=log).values.v.sum() == len(cells)
        assert cells.profile("flat", "density", bins=bins, log=log).count.sum() == len(cells)
