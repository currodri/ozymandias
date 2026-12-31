"""Sample outputs, the converter for old settings, and what other packages can add."""

import numpy as np
import pytest

import ozymandias as oz
from ozymandias import samples
from ozymandias.cli import main


@pytest.fixture(autouse=True)
def cache(tmp_path_factory, monkeypatch):
    monkeypatch.setenv("OZY_CACHE_DIR", str(tmp_path_factory.getbasetemp() / "cache"))


@pytest.fixture(scope="module")
def folder(tmp_path_factory):
    return tmp_path_factory.mktemp("samples")


def test_tube_solves_the_shock(folder):
    """Conserved totals of the solution match those of the start plus what the ends push in."""
    x = (np.arange(200000) + 0.5) / 200000
    density, velocity, pressure = samples.shock_tube(x)
    assert np.isclose(density.mean(), 0.5625, atol=2e-5)
    assert np.isclose((density * velocity).mean(), 0.2 * (1 - 0.1), atol=2e-5)
    energy = pressure / 0.4 + 0.5 * density * velocity**2
    assert np.isclose(energy.mean(), 0.5 * (1 + 0.1) / 0.4, atol=5e-5)
    cells = oz.load(samples.write("tube", folder)).cells()
    assert len(cells) < 200 and cells.level.max() == 10
    assert np.isclose((cells.eval("density * volume").v).sum(), 0.5625, atol=1e-3)


def test_vortex_has_its_spin(folder):
    cells = oz.load(samples.write("vortex", folder)).cells()
    r = np.hypot(*(cells.raw("position") - 0.5).T)
    spin = cells.eval("curl(velocity)[2]").d
    assert np.allclose(spin[r < 0.19], 10, atol=0.01)
    middle = (r > 0.22) & (r < 0.38)
    assert np.allclose(spin[middle], 2 / r[middle] - 10, atol=0.3)
    assert np.allclose(spin[r > 0.42], 0, atol=1e-9)


def test_galaxy_is_in_balance(folder):
    ds = oz.load(samples.write("galaxy", folder))
    cells = ds.cells(ds.sphere(ds.center, (15, "kpc")))
    pull = np.linalg.norm(cells.eval("gravity + grad(potential)", "km/s/Gyr").d, axis=1)
    assert np.median(pull / np.linalg.norm(cells.eval("gravity", "km/s/Gyr").d, axis=1)) < 0.01
    stars = ds.particles("star")
    assert np.isclose(stars["mass"].to("Msun").sum(), 4e10, rtol=1e-3) and len(ds.particles("dm")) == 0
    assert len(stars) == samples.STARS
    age = (ds.time - stars["birth_time"]).to("Gyr").d
    assert age.min() >= 0 and age.max() < 8
    with pytest.raises(ValueError, match="gas"):
        ds.particles("gas")


def test_split_cells_hold_averages(folder):
    ds = oz.load(samples.write("galaxy", folder))
    whole, coarse = ds.cells(), ds.cells(levelmax=6)
    for expression in ("density * volume", "density * volume * velocity_y"):
        assert np.isclose(whole.eval(expression).v.sum(), coarse.eval(expression).v.sum(), rtol=1e-9)


def test_sample_command_keeps_what_is_there(tmp_path, capsys):
    main(["sample", "tube", "--folder", str(tmp_path)])
    path = tmp_path / "tube" / "output_00001"
    before = (path / "info_00001.txt").stat().st_mtime_ns
    main(["sample", "tube", "vortex", "--folder", str(tmp_path)])
    assert (path / "info_00001.txt").stat().st_mtime_ns == before
    assert capsys.readouterr().out.count("output_00001") == 3
    with pytest.raises(ValueError, match="tube"):
        samples.write("cube", tmp_path)


OLD = """
import seaborn as sns
raise SystemExit("this file must not run")
hydro_variables_ordering = {"density": 1, "velocity_x": 2, "thermal_pressure": 4, "xHII": 5, "H_02": 5}
part_variables_ordering = {"x": 1}
raw_gas_variables = dict(
    density={"cmap": sns.color_palette("x"), "code_units": "code_density"},
    xHII={"code_units": "dimensionless"},
)
"""


def test_old_settings_become_toml(tmp_path, capsys):
    old = tmp_path / "ozy_settings.py"
    old.write_text(OLD)
    new = tmp_path / "run.toml"
    main(["convert-settings", str(old), "-o", str(new)])
    notes = capsys.readouterr().err
    assert "variables 3" in notes and "H_02 is another name of xHII" in notes
    ds = oz.load(samples.write("tube", tmp_path), config=None)
    assert "pressure" in ds.reader.cell_fields
    config = oz.config.load_config(new)
    assert config["hydro"]["fields"] == ["density", "velocity_x", "unnamed_3", "thermal_pressure", "xHII"]
    assert config["hydro"]["units"] == {"xHII": "dimensionless"}
    with pytest.raises(SystemExit, match="exists"):
        main(["convert-settings", str(old), "-o", str(new)])
    for wrong in ("a = 1", "hydro_variables_ordering = make()", "hydro_variables_ordering = {'a': 0}"):
        old.write_text(wrong)
        with pytest.raises(SystemExit, match="hydro_variables_ordering"):
            main(["convert-settings", str(old)])


class Point:
    def __init__(self, name, thing):
        self.name, self.load = name, lambda: thing


def test_other_packages_can_add_catalogues_and_backends(tmp_path, monkeypatch):
    import importlib.metadata
    import types

    from ozymandias import catalog, gpu

    path = tmp_path / "groups.mine"
    path.write_text("mine")
    mine = types.SimpleNamespace(
        recognise=lambda p: p.suffix == ".mine", read=lambda p: catalog.Catalog(p, "mine", {})
    )
    device = types.SimpleNamespace(check=lambda: None)
    points = {"ozymandias.catalogs": [Point("mine", mine)], "ozymandias.backends": [Point("device", device)]}
    monkeypatch.setattr(importlib.metadata, "entry_points", lambda group: points.get(group, []))
    monkeypatch.setattr(catalog, "READERS", dict(catalog.READERS))
    assert oz.open_catalog(path).format == "mine"
    gpu._others.cache_clear()
    gpu._load.cache_clear()
    try:
        assert gpu.choose("device", 1, 1, True) is device
        with pytest.raises(ValueError, match="device"):
            gpu.choose("other", 1, 1, True)
    finally:
        gpu._others.cache_clear()
        gpu._load.cache_clear()
