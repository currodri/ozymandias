"""Catalogue readers, on files written here from the published layouts."""

import os
from pathlib import Path

import h5py
import numpy as np
import pytest
import unyt
from synthetic import Spec, write_ramses

import ozymandias as oz
from ozymandias.catalog.halomaker import MPC

G = 4.30091e-9  # Mpc (km/s)**2 / Msun
REAL = Path(os.environ.get("OZY_TEST_DATA", "/nowhere")) / "catalogs"


def record(f, *arrays):
    data = b"".join(np.asarray(a).tobytes() for a in arrays)
    f.write(np.int32(len(data)).tobytes() + data + np.int32(len(data)).tobytes())


def halos(n, spread=0.4, seed=3):
    rng = np.random.default_rng(seed)
    return [
        dict(
            ids=rng.integers(1, 10**6, rng.integers(1, 30)).astype(np.int32),
            links=np.array([1, i + 1, 0, 2, -1], np.int32),
            m=rng.random(), x=rng.uniform(-spread, spread, 3), v=rng.normal(size=3), L=rng.normal(size=3),
            r=rng.random(4), e=rng.normal(size=3), spin=rng.random(), vir=rng.random(4), nfw=rng.random(2),
        )
        for i in range(n)
    ]  # fmt: skip


def write_bricks(path, items, subs=1, real=np.float32, vector=np.float64, stars=False, flag=False):
    with open(path, "wb") as f:
        record(f, np.int32(12345))
        for v in (0.001, 0.25, 0.3, 1.5):
            record(f, real(v))
        record(f, np.int32([len(items) - subs, subs]))
        for i, h in enumerate(items):
            record(f, np.int32(len(h["ids"])))
            record(f, h["ids"])
            if stars:
                for k in (1.0, 2.0, 3.0):
                    record(f, k * np.arange(len(h["ids"]), dtype=np.float64))
                record(f, h["ids"] + np.int32(7))
            record(f, np.int32(i + 1))
            record(f, np.int32(10))
            record(f, h["links"])
            record(f, real(h["m"]))
            for k in "xvL":
                record(f, h[k].astype(vector))
            for k in ("r", "e", "spin", "vir", "nfw"):
                record(f, np.asarray(h[k], real))
            if flag:
                record(f, np.int32(i % 2))
    return path


@pytest.mark.parametrize("stars", [False, True])
@pytest.mark.parametrize("flag", [False, True])
@pytest.mark.parametrize("real,vector", [(np.float32, np.float64), (np.float64,) * 2, (np.float32,) * 2])
def test_halomaker(tmp_path, stars, flag, real, vector):
    items = halos(9)
    path = write_bricks(tmp_path / "tree_bricks010", items, real=real, vector=vector, stars=stars, flag=flag)
    cat = oz.open_catalog(path)
    table = cat.galaxies if stars else cat.halos
    assert cat.format == "halomaker" and len(table) == 9 and cat.info["subhalos"] == 1
    near = dict(rtol=3e-7)
    np.testing.assert_allclose(table["mass"].to_value("Msun"), [h["m"] * 1e11 for h in items], **near)
    np.testing.assert_allclose(table["position"], [h["x"] for h in items], **near)
    np.testing.assert_allclose(table["velocity"].to_value("km/s"), [h["v"] for h in items], **near)
    np.testing.assert_allclose(
        table["virial_radius"].to_value("cm"), [h["vir"][0] * 3.08e24 for h in items], **near
    )
    np.testing.assert_allclose(table["virial_velocity"].v, [h["vir"][3] for h in items], **near)
    np.testing.assert_allclose(table["axes"].v / MPC, [h["r"][1:] for h in items], **near)
    np.testing.assert_allclose(table["potential_energy"].v / 1e11, [h["e"][1] for h in items], **near)
    np.testing.assert_allclose(table["spin"], [h["spin"] for h in items], **near)
    np.testing.assert_array_equal(table["ID"], np.arange(9) + 1)
    np.testing.assert_array_equal(table["host"], np.arange(9) + 1)
    np.testing.assert_array_equal(table["nextsub"], -1)
    np.testing.assert_array_equal(table["npart"], [len(h["ids"]) for h in items])
    for i, h in enumerate(items):
        np.testing.assert_array_equal(table.members(i, "particles"), h["ids"])
        if stars:
            np.testing.assert_array_equal(table.members(i, "identifiers"), h["ids"] + 7)
            np.testing.assert_array_equal(table.members(i, "age"), 2.0 * np.arange(len(h["ids"])))
    assert ("contaminated" in table) == flag
    if flag:
        np.testing.assert_array_equal(table["contaminated"], np.arange(9) % 2)


def test_halomaker_positions_in_the_box(tmp_path):
    ds = oz.load(write_ramses(tmp_path, Spec(units=(3e24, 1e-30, 3e17), boxlen=2.0))[0])
    items = halos(5)
    path = write_bricks(tmp_path / "tree_bricks001", items)
    x = np.array([h["x"] for h in items])
    with pytest.raises(ValueError, match="positions='box' or 'Mpc'"):
        oz.open_catalog(path, ds=ds)
    got = oz.open_catalog(path, ds=ds, positions="box").halos["position"].to_value("code_length")
    np.testing.assert_allclose(got, 1 + 2 * x)
    got = oz.open_catalog(path, ds=ds, positions="Mpc").halos["position"].to_value("code_length")
    np.testing.assert_allclose(got, 1 + x * 3.08 / 3)
    path = write_bricks(tmp_path / "wide", halos(5, spread=0.9))
    assert oz.open_catalog(path, ds=ds).halos.unit("position") == "code_length"


def test_halomaker_without_halos_and_broken_files(tmp_path):
    empty = oz.open_catalog(write_bricks(tmp_path / "empty", [], subs=0))
    assert len(empty.halos) == 0 and empty.halos["position"].shape == (0, 3)
    path = write_bricks(tmp_path / "cut", halos(4))
    whole = path.read_bytes()
    for cut, message in ((36, "complete"), (40, "do not fit")):  # inside a record, and between two
        path.write_bytes(whole[:-cut])
        with pytest.raises(ValueError, match=message):
            oz.open_catalog(path)
    (tmp_path / "text").write_text("not a catalogue")
    with pytest.raises(ValueError, match="no known"):
        oz.open_catalog(tmp_path / "text")
    with pytest.raises(FileNotFoundError):
        oz.open_catalog(tmp_path / "nothing")


def write_v1(path, box=2.5, right=False, n=6):
    """A version 1 file, with HaloMaker's numbers under code units unless ``right``."""
    reg = unyt.UnitRegistry()
    reg.add("code_length", box * 3.0857e22, unyt.dimensions.length)
    reg.add("code_mass", 1e44, unyt.dimensions.mass)
    reg.add("code_velocity", 1e7, unyt.dimensions.velocity)
    reg.add("code_temperature", 1e10, unyt.dimensions.temperature)
    rng = np.random.default_rng(1)
    msun, mpc = rng.uniform(1e9, 1e12, n), rng.uniform(0.01, 0.1, n)
    speed = np.sqrt(G * msun / mpc)
    kinetic = rng.random(n).astype("f4")
    columns = {
        "virial_quantities.mass": (msun * 1.98841e30 / 1e44, "code_mass"),
        "virial_quantities.radius": (mpc, "Mpc" if right else "code_length"),
        "virial_quantities.cvel": (speed, "km/s" if right else "code_velocity"),
        "virial_quantities.temperature": (35.9 * speed**2, "K" if right else "code_temperature"),
        "energies.total_kinetic": (kinetic, "code_mass*code_velocity**2"),
        "energies.total_potential": (kinetic, "code_mass*code_velocity**2"),
    }
    with h5py.File(path, "w") as f:
        f.attrs["ozy"] = 315
        f.attrs["unit_registry_json"] = reg.to_json().encode()
        sim = f.create_group("simulation_attributes")
        sim.attrs.update(redshift=4.0, boxsize=box * 1e3)
        sim.create_group("units").attrs["boxsize"] = b"kpc"
        sim.create_group("physics").attrs["rt"] = False
        g = f.create_group("halo_data")
        g["ID"] = np.arange(n) + 10
        g["list_start"], g["list_end"] = np.arange(n) * 2, np.arange(n) * 2 + 2
        g["lists/list"] = np.arange(2 * n)
        for k, (v, unit) in columns.items():
            g.create_group("dicts") if "dicts" not in g else None
            g["dicts"][k] = v
            g["dicts"][k].attrs["unit"] = unit.encode()
        p = g.create_group("profiles/3/r|none")
        p.attrs["nbins"] = 4
        p["xdata"] = np.arange(4.0)
        p["xdata"].attrs["units"] = "code_length"
        p["conditions"] = np.array([b"T>0"], dtype=h5py.string_dtype())
    return path, msun, mpc, speed


def test_version_1_with_wrong_labels(tmp_path):
    path, msun, mpc, speed = write_v1(tmp_path / "ozy_00001.hdf5")
    with pytest.warns(UserWarning, match="wrong units"):
        cat = oz.open_catalog(path)
    h = cat.halos
    np.testing.assert_allclose(h["virial_quantities.mass"].to_value("Msun"), msun, rtol=1e-4)
    np.testing.assert_allclose(h["virial_quantities.radius"].to_value("Mpc"), mpc, rtol=2e-3)
    np.testing.assert_allclose(h["virial_quantities.cvel"].to_value("km/s"), speed)
    assert "energies.total_potential" not in h and any("copy" in c for c in cat.corrections)
    np.testing.assert_array_equal(h.members(2), [4, 5])
    assert "list_start" not in h
    result = h.results[3]["profiles"]["r|none"]
    assert result.settings["nbins"] == 4 and result["conditions"] == ["T>0"]
    assert str(result["xdata"].units) == "code_length"
    assert cat.info["boxsize"].to_value("Mpc") == pytest.approx(2.5) and cat.info["physics"] == {"rt": False}
    kept = oz.open_catalog(path, correct=False)
    assert not kept.corrections and kept.halos.unit("virial_quantities.radius") == "code_length"


def test_version_1_with_right_labels_is_left_alone(tmp_path, recwarn):
    cat = oz.open_catalog(write_v1(tmp_path / "a.hdf5", right=True)[0])
    assert not cat.corrections and not recwarn.list and "energies.total_potential" in cat.halos


def test_tables(tmp_path):
    table = oz.open_catalog(write_bricks(tmp_path / "b", halos(8))).halos
    big = table[table["npart"] > 10]
    np.testing.assert_array_equal(big["ID"], table["ID"][table["npart"] > 10])
    np.testing.assert_array_equal(big.members(0), table.members(big.rows[0]))
    last = big[-1]
    assert len(last) == 1 and last["ID"][0] == big["ID"][-1]
    assert set(table.row(2)) == set(table.keys()) and table.row(2)["ID"] == 3
    with pytest.raises(KeyError, match="similar: virial_radius|similar: radius"):
        table["x.radius"]
    with pytest.raises(ValueError, match="no members"):
        table.members(0, "stars")


@pytest.mark.data
@pytest.mark.parametrize("name", ["test_00010", "test_00012", "test_00035"])
def test_real_version_1_files(name):
    path = REAL / f"{name}.hdf5"
    if not path.exists():
        pytest.skip(f"{name} is not available on this machine")
    with pytest.warns(UserWarning, match="wrong units"):
        cat = oz.open_catalog(path)
    changed = {c.split(": ")[1].split()[0] for c in cat.corrections}
    seen = 0
    with h5py.File(path) as f:
        for table, group in ((cat.halos, f["halo_data"]), (cat.galaxies, f["galaxy_data"])):
            assert len(table) == len(group["ID"])
            for k in table:
                data = group[k] if k in group else group["dicts"][k]
                if k not in changed:
                    np.testing.assert_array_equal(table.raw(k), data[()])
                    unit = data.attrs.get("unit")
                    assert table.unit(k) == (unit.decode() if isinstance(unit, bytes) else unit)
                seen += 1
            ids = np.concatenate([table.members(i) for i in range(len(table))])
            np.testing.assert_array_equal(ids, next(iter(group["lists"].values()))[()])
    assert seen > 80
    g = cat.galaxies
    speed = np.sqrt(
        G * g["virial_quantities.mass"].to_value("Msun") / g["virial_quantities.radius"].to_value("Mpc")
    )
    np.testing.assert_allclose(np.median(g["virial_quantities.cvel"].to_value("km/s") / speed), 1, atol=5e-3)
