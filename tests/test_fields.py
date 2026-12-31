"""The framework for user-defined fields, filters and frames."""

import os
import time
from pathlib import Path

import h5py
import numpy as np
import pytest
import unyt
from numba import njit
from synthetic import Spec, write_ramses

import ozymandias as oz
from ozymandias.fields.compiler import ExpressionError
from ozymandias.fields.dimensions import UnitError
from ozymandias.fields.registry import CONSTANTS, MissingField

M_P = unyt.unyt_quantity(CONSTANTS["m_p"][0], "kg")
K_B = unyt.unyt_quantity(CONSTANTS["k_B"][0], "J/K")

RECIPES = Path(__file__).parents[1] / "recipes"
FIELDS = ["density", "velocity_x", "velocity_y", "velocity_z", "B_x_left", "B_y_left", "B_z_left"]
FIELDS += ["B_x_right", "B_y_right", "B_z_right", "non_thermal_pressure_01", "pressure", "metallicity"]
UNITS = (3.1e21, 1.7e-24, 3.2e13)


@pytest.fixture(autouse=True)
def cache(tmp_path_factory, monkeypatch):
    monkeypatch.setenv("OZY_CACHE_DIR", str(tmp_path_factory.getbasetemp() / "cache"))


@pytest.fixture(scope="module")
def output(tmp_path_factory):
    spec = Spec(fields=FIELDS, units=UNITS, boxlen=0.7)
    return write_ramses(tmp_path_factory.mktemp("sim"), spec)[0]


@pytest.fixture
def ds(output):
    return oz.load(output)


def test_no_field_is_built_in(ds):
    assert list(ds.fields) == []
    cells = ds.cells()
    for name in ("mass", "temperature", "speed", "sound_speed", "magnetic_field", "mu"):
        assert name not in cells
        with pytest.raises(MissingField, match="has not been defined"):
            cells[name]


@pytest.mark.parametrize(
    "expr, by_hand",
    [
        ("density + 2 * pressure / pressure * density", lambda c: 3 * c["density"]),
        ("(density > 3000 * unit('code_density')) and not (level == 3)", None),
        ("-density**2 / density", lambda c: -c["density"]),
        ("where(level >= 3, density, 0)", lambda c: np.where(c["level"] >= 3, c["density"], 0)),
        ("clip(density, 1010 * unit('code_density'), 1020 * unit('code_density'))",
         lambda c: np.clip(c["density"], 1010, 1020)),
        ("log10(density / unit('code_density'))", lambda c: np.log10(c["density"])),
        ("norm(velocity)", lambda c: np.sqrt(sum(c[f"velocity_{a}"] ** 2 for a in "xyz"))),
        ("dot(velocity, vec(1, 0, 2))", lambda c: c["velocity_x"] + 2 * c["velocity_z"]),
        ("cross(velocity, vec(0, 0, 1))[0]", lambda c: c["velocity_y"]),
        ("max(velocity_x, velocity_y, velocity_z)", lambda c: c["velocity_z"]),
        ("sqrt(pressure / density)", lambda c: np.sqrt(c["pressure"] / c["density"])),
        ("density * volume", lambda c: c["density"] * c["volume"]),
        ("arctan2(y, x)", lambda c: np.arctan2(c["y"], c["x"])),
        ("2 ** (metallicity / 1e4)", lambda c: 2 ** (c["metallicity"] / 1e4)),
    ],
)  # fmt: skip
def test_expressions_match_numpy(ds, expr, by_hand):
    cells = ds.cells()
    c = {n: cells.raw(n).astype(float) for n in [*FIELDS, "x", "y", "volume", "level"]}
    got = np.asarray(cells.eval(expr))
    if by_hand is None:
        want = (c["density"] > 3000) & (c["level"] != 3)
    else:
        want = by_hand(c)
    np.testing.assert_allclose(got, want, rtol=1e-13)


def test_units_are_converted(ds):
    ds.define("mu", "0.6")
    ds.define("temperature", "pressure / density * mu * m_p / k_B", "K")
    ds.define("mass", "density * volume", "Msun")
    cells = ds.cells()
    p, rho, v = cells["pressure"], cells["density"], cells["volume"]
    want = (p / rho * 0.6 * M_P / K_B).to_value("K")
    np.testing.assert_allclose(cells["temperature"].to_value("K"), want, rtol=1e-12)
    np.testing.assert_allclose(cells["mass"].to_value("g"), (rho * v).to_value("g"), rtol=1e-12)
    assert str(cells["mass"].units) == "Msun"


def test_wrong_units_are_rejected_before_reading(ds, monkeypatch):
    monkeypatch.setattr(ds.reader, "read_cells", lambda *a: pytest.fail("data was read"))
    for expr, units in [
        ("density + pressure", None),
        ("density * volume", "K"),
        ("log(density)", None),
        ("where(level > 2, density, pressure)", None),
        ("density > pressure", None),
        ("density ** level", None),
        ("density", "nonsense"),
        ("density", "degC"),
    ]:
        with pytest.raises(UnitError):
            ds.define("wrong", expr, units)
        assert "wrong" not in ds.fields


@pytest.mark.parametrize(
    "expr",
    ["density.real", "__import__('os')", "(lambda: 1)()", "[density]", "density if 1 else 2", "'text'",
     "velocity * velocity", "velocity > 1", "velocity[3]", "velocity[-1]", "density[0]", "sqrt(1, 2)",
     "density +", "f(1)", "where(1, 2, 3)", "1 / 0", "(level > 1) + 1", "not level", "True",
     "grad(velocity)"],
)  # fmt: skip
def test_invalid_expressions(ds, expr):
    with pytest.raises(ExpressionError):
        ds.define("wrong", expr)


def test_negative_parameters(ds):
    ds.define("a", "n**2", params={"n": -3})
    ds.define("b", "-3**2")
    ds.define("t", "floor", "K", params={"floor": "-15 K"})
    c = ds.cells()
    assert (c.raw("a")[0], c.raw("b")[0], c.raw("t")[0]) == (9, -9, -15)


def test_redefinition(ds):
    cells = ds.cells()
    ds.define("a", "k * density", params={"k": 2})
    ds.define("b", "a + density")
    before = cells.raw("a").copy()
    with pytest.raises(ValueError, match="already defined"):
        ds.define("a", "density")
    ds.define("a", "k * density", params={"k": 3}, replace=True)
    np.testing.assert_allclose(cells.raw("a"), 1.5 * before)
    np.testing.assert_allclose(cells.raw("b"), 2 * before)
    for name in ("density", "x", "rhat", "2x"):
        with pytest.raises(ValueError):
            ds.define(name, "1")


def test_dependent_fields_update(ds):
    """A field computed before its ingredient was redefined must not be stale."""
    cells = ds.cells()
    ds.define("a", "2 * density")
    ds.define("b", "a + density")
    assert cells.raw("b")[0] == pytest.approx(3 * cells.raw("density")[0])
    ds.define("a", "3 * density", replace=True)
    assert cells.raw("b")[0] == pytest.approx(4 * cells.raw("density")[0])


def test_circular_definition(tmp_path, ds):
    file = tmp_path / "loop.toml"
    file.write_text('[fields.a]\nexpr = "b"\n[fields.b]\nexpr = "a + 1"\n')
    with pytest.raises(ExpressionError, match="a -> b -> a"):
        ds.fields.load(file)
    assert list(ds.fields) == []


def test_field_files(tmp_path, output):
    (tmp_path / "base.toml").write_text(
        '[params]\nf = 2\n[fields.twice]\nexpr = "f * density"\nunits = "g/cm**3"\n'
        '[fields.needs_dust]\nexpr = "dust_density * volume"\n'
    )
    mine = tmp_path / "mine.toml"
    mine.write_text('include = ["base.toml"]\n[fields.six]\nexpr = "3 * twice / f * f"\nunits = "g/cm**3"\n')
    ds = oz.load(output, fields=mine)
    cells = ds.cells()
    np.testing.assert_allclose(cells["six"], 6 * cells["density"].to("g/cm**3"), rtol=1e-13)
    with pytest.raises(MissingField, match="needed by 'needs_dust'.*dust_density"):
        cells["needs_dust"]
    mine.write_text('[fields.bad]\nexpr = "density + pressure"\n')
    with pytest.raises(UnitError):
        oz.load(output, fields=mine)


def test_python_functions(ds):
    @ds.field("ratio", units="km**2/s**2")
    def ratio(d):
        return d["pressure"] / d["density"]

    ds.define("root", "sqrt(ratio)", "km/s")
    cells = ds.cells()
    want = np.sqrt((cells["pressure"] / cells["density"]).to_value("km**2/s**2"))
    np.testing.assert_allclose(cells["root"].to_value("km/s"), want, rtol=1e-12)


def test_frame_and_periodic_offset(ds):
    box = ds.meta.width[0]
    center = np.array([0.02, 0.5, 0.95]) * box
    region = ds.sphere(center, 0.3 * box)
    frame = ds.frame(center, axis=[0, 2, 0], bulk_velocity=([10, 0, 0], "km/s"))
    cells = ds.cells(region, frame=frame)
    d = cells.raw("position") - center
    d -= box * np.round(d / box)
    r = np.sqrt((d**2).sum(1))
    np.testing.assert_allclose(cells.eval("radius"), r, rtol=1e-12)
    assert r.max() <= 0.3 * box
    np.testing.assert_allclose(cells.eval("dot(offset, axis)"), d[:, 1], atol=1e-14)
    v = np.stack([cells[f"velocity_{a}"].to_value("km/s") for a in "xyz"], 1) - [10, 0, 0]
    got = cells.eval("dot(velocity - bulk_velocity, rhat)", "km/s")
    np.testing.assert_allclose(got, (v * d).sum(1) / r, rtol=1e-9)
    assert ds.cells(region).frame.center == tuple(center)  # regions set the origin


def test_filters(ds):
    cells = ds.cells()
    rho = cells["density"].to_value("g/cm**3")
    cut = float(np.median(rho))
    new = cells.where(f"density > {cut!r} * unit('g/cm**3')")
    old = cells.where(f"density/>/{cut!r}/g/cm**3")
    assert 0 < len(new) < len(cells)
    np.testing.assert_array_equal(new.raw("density"), cells.raw("density")[rho > cut])
    np.testing.assert_array_equal(new.rows, old.rows)
    ds.define("mass", "density * volume")
    both = new.where("level == 4")
    want = cells.raw("mass")[(rho > cut) & (cells.level == 4)]
    np.testing.assert_allclose(both.raw("mass"), want)
    with pytest.raises(ValueError):
        cells.where("density")


def test_particles(ds):
    p = ds.particles()
    ds.define("energy", "0.5 * mass * norm(velocity)**2", "erg")
    v2 = sum(p[f"velocity_{a}"] ** 2 for a in "xyz")
    np.testing.assert_allclose(p["energy"], (0.5 * p["mass"] * v2).to_value("erg"), rtol=1e-12)
    want = np.sqrt(((p.eval("position").v - ds.center) ** 2).sum(1))
    np.testing.assert_allclose(p.eval("radius"), want, rtol=1e-12)
    with pytest.raises(MissingField):
        p.eval("volume")


def test_tables(tmp_path, ds):
    x, y = np.linspace(2, 5, 7), np.linspace(-1, 1, 5)
    with h5py.File(tmp_path / "t.h5", "w") as f:
        f["axis0"], f["axis1"], f["values"] = x, y, 3 * x[:, None] - 2 * y
    np.savez(tmp_path / "one.npz", axis0=x, values=x**2)
    path = tmp_path / "t.h5"
    cells = ds.cells()
    lg = np.log10(cells.raw("density"))
    got = cells.eval(f'interp("{path}", log10(density / unit("code_density")), 0.3, units="erg/s")', "erg/s")
    np.testing.assert_allclose(got, 3 * lg - 0.6, rtol=1e-12)
    clamped = cells.eval(f'interp("{path}", 99, -99)')
    np.testing.assert_allclose(clamped, 3 * 5 + 2)
    file = tmp_path / "f.toml"
    file.write_text("[fields.sq]\nexpr = 'interp(\"one.npz\", 3.0)'\n")
    ds.fields.load(file)
    np.testing.assert_allclose(cells.raw("sq"), 9.0)
    with pytest.raises(UnitError):
        cells.eval(f'interp("{path}", density, 1)')
    with pytest.raises(ExpressionError):
        cells.eval(f'interp("{path}", 1)')


@pytest.mark.parametrize("ndim", [1, 2])
def test_lower_dimensions(tmp_path, ndim):
    names = ["density", "velocity_x", "velocity_y", "velocity_z"]
    ds = oz.load(write_ramses(tmp_path, Spec(ndim=ndim, fields=names))[0])
    cells = ds.cells()
    want = np.sqrt(sum(cells.raw(f"velocity_{a}") ** 2 for a in "xyz"))
    np.testing.assert_allclose(cells.eval("norm(velocity)"), want)
    x = cells.raw("position") - ds.center
    radial = (x * np.stack([cells.raw(f"velocity_{a}") for a in "xyz"[:ndim]], 1)).sum(1)
    np.testing.assert_allclose(cells.eval("dot(velocity, offset)"), radial, atol=1e-9)
    with pytest.raises(UnitError):
        ds.define("mass", "density * volume", "Msun")
    with pytest.raises(MissingField):
        cells.eval("z")


def test_recipes(output):
    ds = oz.load(output, fields=RECIPES / "magnetic_and_cosmic_rays.toml")
    cells = ds.cells()
    for name in ds.fields:
        assert np.all(np.isfinite(cells[name])), name
    b = np.stack([(cells[f"B_{a}_left"] + cells[f"B_{a}_right"]).to_value("G") / 2 for a in "xyz"], 1)
    want = (b**2).sum(1) / (8 * np.pi)
    np.testing.assert_allclose(cells["magnetic_pressure"].to_value("erg/cm**3"), want, rtol=1e-12)
    va = np.sqrt((b**2).sum(1) / (4 * np.pi * cells["density"].to_value("g/cm**3"))) / 1e5
    np.testing.assert_allclose(cells["alfven_speed"].to_value("km/s"), va, rtol=1e-12)
    ecr = 3 * cells["non_thermal_pressure_01"].to_value("erg/cm**3")
    n_e = 0.88 * cells["density"].to_value("g/cm**3") / M_P.to_value("g")
    slope = cells.eval("grad(non_thermal_pressure_01)", "erg/cm**4").v
    streaming = np.abs((b * slope).sum(1)) / np.sqrt(4 * np.pi * cells["density"].to_value("g/cm**3"))
    np.testing.assert_allclose(cells["cosmic_ray_streaming_heating"].v, streaming, rtol=1e-9)
    want = ecr / (7.51e-16 * n_e * ecr + streaming)
    np.testing.assert_allclose(cells["cosmic_ray_loss_time"].to_value("s"), want, rtol=1e-6)
    p, pcr, rho = (cells.raw(k) for k in ("pressure", "non_thermal_pressure_01", "density"))
    speed = np.sqrt(sum(cells.raw(f"velocity_{a}") ** 2 for a in "xyz"))
    want = speed / np.sqrt((5 / 3 * p + 4 / 3 * pcr) / rho)
    np.testing.assert_allclose(cells["effective_mach_number"], want, rtol=1e-9)


def test_speed_close_to_hand_written(ds):
    """Generated kernels cost at most 20% more than ones written by hand."""
    from ozymandias.fields.compiler import build, source

    ds.define("ke", "0.5 * density * norm(velocity)**2 * volume")
    program = ds.fields.program("ke", ds.reader.cell_fields)
    kernel = build(source(program))
    n = 400_000
    rng = np.random.default_rng(0)
    data = {name: rng.random(n) for name in ("density", "velocity_x", "velocity_y", "velocity_z", "dx")}
    arrays = [data[name] for _, name in program.arrays]

    @njit(nogil=True, error_model="numpy")
    def by_hand(start, stop, out, rho, u, v, w, dx):
        for i in range(start, stop):
            s = np.sqrt(u[i] * u[i] + v[i] * v[i] + w[i] * w[i])
            out[i] = 0.5 * rho[i] * s**2 * (dx[i] * dx[i] * dx[i])

    a, b = np.empty(n), np.empty(n)
    ours = lambda: kernel(0, n, a, *arrays)  # noqa: E731
    hand = lambda: by_hand(0, n, b, *data.values())  # noqa: E731
    ours(), hand()
    np.testing.assert_allclose(a, b, rtol=1e-13)
    times = {ours: [], hand: []}
    for _ in range(60):
        for f, record in times.items():
            start = time.perf_counter()
            f()
            record.append(time.perf_counter() - start)
    assert min(times[ours]) <= 1.2 * min(times[hand])


REAL = """
[params]
X_H = 0.76
[fields.temperature]
expr = "pressure / density * 4 / (3 + 5 * X_H) * m_p / k_B"
units = "K"
[fields.cr_energy]
expr = "non_thermal_pressure_01 / (4 / 3 - 1) * volume"
units = "erg"
[fields.dust]
expr = "density * DUST"
units = "g/cm**3"
[fields.photon_density]
expr = "photon_flux_01 / (c_light * 1e-3)"
units = "1/cm**3"
"""


def test_v1_variables_can_be_rebuilt_on_real_data(tmp_path):
    """Temperature, cosmic rays, dust and radiation, from a user file alone."""
    root = os.environ.get("OZY_TEST_DATA")
    if not root:
        pytest.skip("OZY_TEST_DATA is not set")
    path = Path(root) / "cloud_3d/output_00002"
    names = list(oz.load(path).reader.cell_fields)
    dust = next(n for n in names if "PAH" in n or "dust" in n.lower() or "Small" in n)
    file = tmp_path / "mine.toml"
    file.write_text(REAL.replace("DUST", dust))
    config = {"hydro": {"units": {dust: "dimensionless"}}}
    ds = oz.load(path, fields=file, config=config)
    c = ds.cells()
    rho = c["density"]
    t = (c["pressure"] / rho * M_P / K_B * 4 / 6.8).to_value("K")
    np.testing.assert_allclose(c["temperature"], t, rtol=1e-12)
    want = (3 * c["non_thermal_pressure_01"] * c["volume"]).to_value("erg")
    np.testing.assert_allclose(c["cr_energy"], want, rtol=1e-12)
    np.testing.assert_allclose(c["dust"], (rho * c.raw(dust)).to_value("g/cm**3"), rtol=1e-12)
    want = c.raw("photon_flux_01") * ds.meta.params["rt"]["unit_pf"] / 2.99792458e7
    np.testing.assert_allclose(c["photon_density"], want, rtol=1e-9)


def test_cooling_recipe(tmp_path):
    """A table in the RAMSES layout, converted and used through interp()."""
    import shutil
    import subprocess
    import sys

    def record(a):
        a = np.asarray(a)
        size = np.int32(a.nbytes).tobytes()
        return size + a.tobytes(order="F") + size

    n, t = np.linspace(-10, 6, 9), np.linspace(-2, 9, 12)
    tables = [np.asfortranarray(-25 + k + 0.1 * n[:, None] + 0.2 * t) for k in range(11)]
    tables[10] = np.full((9, 12), 0.6, order="F")
    species = np.stack([n[:, None] - k + 0 * t for k in range(6)], 2)
    body = record(np.array([9, 12], np.int32)) + record(n) + record(t) + b"".join(map(record, tables))
    body += record(np.asfortranarray(species))
    (tmp_path / "cooling_00001.out").write_bytes(body)
    script = str(RECIPES / "convert_cooling.py")
    subprocess.run(
        [sys.executable, script, tmp_path / "cooling_00001.out", tmp_path / "cooling_tables"], check=True
    )
    shutil.copy(RECIPES / "cooling.toml", tmp_path)
    names = ["density", "pressure", "metallicity"]
    path = write_ramses(tmp_path, Spec(fields=names, units=(3e21, 1e-27, 3e14)))[0]
    cells = oz.load(path, fields=tmp_path / "cooling.toml").cells()
    n_h = 0.76 * cells["density"].to_value("g/cm**3") / M_P.to_value("g")
    t = (cells["pressure"] / cells["density"] * M_P / K_B).to_value("K")
    slope = 0.1 * np.log10(n_h) + 0.2 * np.log10(t)
    zsun = cells.raw("metallicity") / 0.02
    want = n_h**2 * 10**slope * (1e-25 + zsun * 1e-21 - 1e-24 + (1e-23 - 1e-22) / n_h)
    np.testing.assert_allclose(cells["net_cooling_rate"].v, want, rtol=1e-9)
    np.testing.assert_allclose(cells["neutral_fraction"], 0.1, rtol=1e-9)
    np.testing.assert_allclose(cells["temperature"].to_value("K"), 0.6 * t, rtol=1e-9)
    # The coldest cells can be raised to a chosen T/mu
    text = (tmp_path / "cooling.toml").read_text()
    floor = float(np.median(t))
    (tmp_path / "floor.toml").write_text(text.replace("coldest = 0 ", f"coldest = {floor!r} "))
    warm = oz.load(path, fields=tmp_path / "floor.toml").cells()
    np.testing.assert_allclose(warm["temperature"].to_value("K"), 0.6 * np.maximum(t, floor), rtol=1e-9)
    # Shielded gas is looked up at a higher density, up to the edge of the table
    (tmp_path / "shielded.toml").write_text(text.replace("self_shielding = 0", "self_shielding = 1"))
    shielded = oz.load(path, fields=tmp_path / "shielded.toml").cells()
    seen = np.minimum(n_h / np.maximum(np.exp(-n_h / 0.01), 1e-20), 1e6)
    assert seen.max() > 1.1 * n_h[np.argmax(seen)]
    np.testing.assert_allclose(shielded["net_cooling_rate"].v, want * (seen / n_h) ** 0.1, rtol=1e-9)
    np.testing.assert_allclose(shielded["neutral_fraction"], 0.1, rtol=1e-9)


def test_force_recipe(tmp_path):
    names = ["density", "velocity_x", "velocity_y", "velocity_z", "pressure"]
    ds = oz.load(write_ramses(tmp_path, Spec(fields=names))[0], fields=RECIPES / "forces.toml")
    cells = ds.cells()
    for name in ("pressure_acceleration", "local_dispersion", "vorticity", "compression"):
        assert np.all(np.isfinite(cells[name])), name
    # Written out by hand: outward pressure force over inward gravity, along the radius.
    rhat, slope = cells.eval("rhat").v, cells.eval("grad(pressure)").v
    pull = np.sum(cells.eval("gravity").v * rhat, axis=1)
    want = np.sum(slope * rhat, axis=1) / cells.raw("density") / pull
    np.testing.assert_allclose(cells["pressure_support"].v, want, rtol=1e-9)


def test_constants_are_up_to_date(ds):
    from scipy import constants

    names = dict(k_B="k", m_p="m_p", m_e="m_e", G="G", c_light="c", h_planck="h", sigma_SB="sigma")
    for ours, (number, _) in CONSTANTS.items():
        assert number == pytest.approx(getattr(constants, names[ours]), rel=1e-8), ours
    t = ds.cells().eval("m_p / m_p * m_p", "g")
    assert np.allclose(np.unique(t.v), 1.67262192595e-24, rtol=1e-12)
