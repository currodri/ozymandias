"""Ages of stars, and particles of outputs older than the family column."""

import numpy as np
import pytest

import ozymandias as oz
from ozymandias.clock import Background
from ozymandias.samples.writer import Spec, write_ramses


def cosmological(folder, born, a=0.25, omega_m=1.0, omega_l=0.0, namelist=None, extra="", identity=None):
    """An output at scale factor ``a`` whose particles have the given birth times."""
    born = np.asarray(born, float)
    x = np.full((len(born), 3), 0.5) + 1e-3 * np.arange(len(born))[:, None]
    stars = {"x": x, "velocity": 0 * x, "mass": np.ones(len(born)), "birth_time": born}
    spec = Spec(npart=len(born), particles=lambda rng: dict(stars), family=False)
    path = write_ramses(folder, spec)[0]
    info = next(path.glob("info_0*.txt"))
    new = {"aexp": a, "H0": 70.0, "omega_m": omega_m, "omega_l": omega_l}
    lines = [
        f"{k:<12}={new[k]:23.15E}" if (k := line.split("=")[0].strip()) in new else line
        for line in info.read_text().splitlines()
    ]
    info.write_text(extra + "\n".join(lines) + "\n")
    if namelist:
        (path / "namelist.txt").write_text(namelist)
    return oz.load(path)


HUBBLE_GYR = 977.7922216807892 / 70  # 1 / H0


def test_ages_match_exact_solution(tmp_path):
    """Einstein-de Sitter: proper time 2/3 (a**1.5 - 1) and conformal time 2 (1 - a**-0.5)."""
    a = np.array([0.05, 0.1, 0.2, 0.249])
    want = 2 / 3 * (0.25**1.5 - a**1.5) * HUBBLE_GYR
    for clock, born in (("conformal", 2 * (1 - a**-0.5)), ("proper", 2 / 3 * (a**1.5 - 1))):
        ds = cosmological(tmp_path / clock, born)
        stars = ds.particles("star")
        assert len(stars) == 4
        np.testing.assert_allclose(ds.age(stars["birth_time"]).to_value("Gyr"), want, rtol=2e-5)
        np.testing.assert_array_equal(ds.age(born), ds.age(born, clock))


def test_flat_universe_with_lambda():
    m, lam = 0.3, 0.7
    history = Background(m, lam)
    for a in (0.01, 0.3, 1.0):
        exact = 2 / (3 * np.sqrt(lam)) * np.arcsinh(np.sqrt(lam / m) * a**1.5)
        assert history.at(a)[1] + history.today == pytest.approx(exact, rel=1e-7)
        tau, t = history.at(a)
        assert history.proper(tau) == pytest.approx(t, abs=1e-7)


def test_namelist_settles_an_unclear_clock(tmp_path):
    # At a = 0.95 a star of a moment ago has nearly the same number on both clocks
    born = [2 * (1 - 0.9499**-0.5) - 0.001]
    a = cosmological(tmp_path / "a", born, a=0.95)
    b = cosmological(tmp_path / "b", born, a=0.95, namelist="&RT_PARAMS\nrt_star=.true.\n/\n")
    c = cosmological(tmp_path / "c", born, a=0.95, namelist="&RUN_PARAMS\nuse_proper_time=.true.\n/\n")
    assert a.age(born) == a.age(born, "conformal")
    assert b.age(born) == b.age(born, "proper") == c.age(born)
    assert a.age(born) != b.age(born)


def test_unborn_and_wrong_clock(tmp_path):
    ds = cosmological(tmp_path, [0.0, 2 * (1 - 0.1**-0.5)])
    age = ds.age(ds.particles()["birth_time"])
    assert np.isnan(age[0]) and age[1] > 0
    with pytest.raises(ValueError, match="other clock"):
        ds.age(ds.particles()["birth_time"], "proper")
    with pytest.raises(ValueError, match="clock"):
        ds.age([1.0], "tau")
    assert len(ds.age([])) == 0


def test_age_without_expansion(tmp_path):
    ds = oz.load(write_ramses(tmp_path, Spec(units=(3e18, 1e-24, 3.15576e13), time=5.0))[0])
    np.testing.assert_allclose(ds.age([1.0, 5.0]).to_value("Myr"), [4, 0], atol=1e-9)

    @ds.field("age", units="Myr")
    def age(p):
        return ds.age(p["birth_time"])

    stars = ds.particles()
    assert len(stars.where("age > 1 * unit('Myr')")) == len(stars)


def test_kinds_without_families(tmp_path):
    ds = cosmological(tmp_path, [0.0, 0.0, -5.0])
    assert len(ds.particles("dm")) == 2 and len(ds.particles("star")) == 1
    assert len(ds.particles("cloud")) == 0
    with pytest.raises(ValueError, match="no particle type"):
        ds.particles("debris")


def test_extra_line_in_the_header(tmp_path):
    """SPHINX and later codes write the precision before the levels."""
    ds = cosmological(tmp_path, [0.0], extra="U_precision =          4\n")
    assert ds.meta.params["U_precision"] == 4 and ds.meta.levelmin >= 1


def test_rows_by_identity_and_outside(tmp_path):
    ds = oz.load(write_ramses(tmp_path, Spec())[0])
    p = ds.particles()
    chosen = p.raw("identity")[::3]
    few = p.where(np.isin(p.raw("identity"), chosen))
    assert set(few.raw("identity")) == set(chosen)
    with pytest.raises(ValueError, match="condition"):
        p.where(np.array([True]))
    with pytest.raises(ValueError, match="condition"):
        p.where(np.arange(len(p)))
    cells = ds.cells()
    # The second ball crosses the periodic edge
    balls = [ds.sphere(ds.center, 0.2), ds.sphere([0.0, 0.5, 0.5], 0.15)]
    rest = cells.outside(balls)
    inside = sum(len(ds.cells(b)) for b in balls)
    assert 0 < inside and len(rest) + inside == len(cells)
    assert len(cells.outside([])) == len(cells)
    assert len(cells.outside(balls[0])) == len(cells) - len(ds.cells(balls[0]))
    apart = rest.sum("volume") + sum(ds.cells(b).sum("volume") for b in balls)
    np.testing.assert_allclose(apart, cells.sum("volume"))
