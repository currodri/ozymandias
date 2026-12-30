"""Merger trees and VELOCIraptor catalogues.

The files in OZY_TEST_DATA/treemaker were written by TreeMaker itself from real halos. No VELOCIraptor
file was available: those here are written as in its source code.
"""

import os
from pathlib import Path

import h5py
import numpy as np
import pytest
from synthetic import Spec, write_ramses
from test_catalog import record

import ozymandias as oz

REAL = Path(os.environ.get("OZY_TEST_DATA", "/nowhere")) / "treemaker"
FULL = ["full/tree_file_013.001", "full/tree.dat"]
SIMPLE = ["one/tree_file_013.001", "three/tree_file_013.002"]


def real(name, bricks=REAL / "bricks"):
    if not (REAL / name).is_file():
        pytest.skip("no TreeMaker files on this machine")
    return oz.open_catalog(REAL / name, lengths="Mpc", bricks=bricks)


# -- a small tree, written by hand ---------------------------------------------------------
# step 1: halos 1, 2, 3; step 2: 1 (from 2 and 1), 2 (from 3); step 3: 1 (from 1 and 2)


def small(folder, files=1):
    folder.mkdir(exist_ok=True)
    # bush, tree, id, number, step, first, next, descendant, last, hosts
    ids = np.array([
        [1, 0, 2, 1, 1, -1, -1, 1, 2, 2, 2, -1], [1, 0, 1 + 0, 2, 1, -1, 2, 1, 1, 1, 1, -1],
        [1, 0, 4, 3, 1, -1, -1, 3, 4, 4, 4, -1], [1, 0, 1, 1, 2, 1, 3, 0, 2, 1, 1, -1],
        [1, 0, 3, 2, 2, 4, -1, 0, 4, 1, 1, -1], [1, 0, 0, 1, 3, 1, -1, -1, 4, 0, 0, -1],
    ])  # fmt: skip
    ids[[0, 1, 2], 2] = [3, 2, 5]  # depth first: root 0, its main 1 (2, 3), then 4 (5)
    ids[[3, 4, 5], 2] = [1, 4, 0]
    # me, descendant, progenitors, first, next, host, hostsub, nextsub, level
    links = np.array([
        [1, 1, 0, -1, -1, 1, -1, -1, 1], [2, 1, 0, -1, 1, 2, -1, -1, 1], [3, 2, 0, -1, -1, 3, -1, -1, 1],
        [1, 1, 2, 2, 2, 1, -1, 2, 1], [2, 1, 1, 3, -1, 1, 1, -1, 2], [1, -1, 2, 1, -1, 1, -1, -1, 1],
    ], np.int32)  # fmt: skip
    n = np.int32([3, 2, 1])
    edge = np.cumsum([0, *n])
    props = np.arange(6 * 21, dtype=np.float32).reshape(6, 21)
    with open(folder / "tree_file_003.001", "wb") as f:
        record(f, np.int32([3, 12, 9]))
        record(f, n)
        for a, b in zip(edge[:-1], edge[1:], strict=True):
            record(f, ids[a:b])
            record(f, links[a:b])
    with open(folder / "props_003.001", "wb") as f:
        record(f, np.int32([3, 21]))
        record(f, n)
        for a, b in zip(edge[:-1], edge[1:], strict=True):
            record(f, props[a:b])
    with open(folder / "tstep_file_003.001", "wb") as f:
        record(f, np.int32(3))
        record(f, n)
        record(f, np.float32([0.2, 0.4, 0.8]))
        record(f, np.float32([1, 4, 9]))
    return folder / "tree_file_003.001", props


def test_small_tree(tmp_path):
    path, props = small(tmp_path / "t")
    cat = oz.open_catalog(path, lengths="Mpc", outputs=[5, 7, 8])
    tree = cat.tree
    assert cat.format == "treemaker" and len(cat.halos) == 6 and len(cat.steps) == 3
    assert tree.progenitors(3).tolist() == [1, 0] and tree.progenitors(5).tolist() == [3, 4]
    assert tree.descendant.tolist() == [3, 3, 4, 5, 5, -1]
    assert tree.main_branch(5).tolist() == [5, 3, 1] and tree.descendants(2).tolist() == [2, 4, 5]
    assert sorted(tree.history(5)) == list(range(6)) and tree.history(4).tolist() == [4, 2]
    assert tree.row(2, output=7) == tree.row(2, step=2) == 4
    assert cat.halos["host"].tolist() == [0, 1, 2, 3, 3, 5] and cat.halos["hostsub"][4] == 3
    np.testing.assert_allclose(cat.halos["mass"].to_value("Msun"), props[:, 6] * 1e11)
    np.testing.assert_allclose(cat.halos["scale_factor"], [0.2, 0.2, 0.2, 0.4, 0.4, 0.8])
    assert cat.halos["output"].tolist() == [5, 5, 5, 7, 7, 8]
    main = cat.halos[tree.main_branch(5)]
    assert main["age"].to_value("Gyr").tolist() == [9, 4, 1]


def test_tree_mistakes(tmp_path):
    path, _ = small(tmp_path / "t")
    with pytest.raises(ValueError, match="3 steps"):
        oz.open_catalog(path, lengths="Mpc", outputs=[1])
    tree = oz.open_catalog(path, lengths="Mpc").tree
    with pytest.raises(ValueError, match="unknown"):
        tree.row(1, output=7)
    with pytest.raises(ValueError, match="does not store"):
        tree.shares(5)
    raw = path.read_bytes()
    path.write_bytes(raw[:-40])
    with pytest.raises(ValueError, match="complete"):
        oz.open_catalog(path, lengths="Mpc")


@pytest.mark.parametrize("name", SIMPLE + FULL)
def test_real_trees_agree_with_the_halo_files(name):
    """Properties, against the HaloMaker files that TreeMaker read."""
    cat = real(name)
    t = cat.halos
    for output in range(10, 14):
        bricks = oz.open_catalog(REAL / f"bricks/tree_bricks0{output}", lengths="Mpc").halos
        rows = np.flatnonzero(t["output"] == output)
        at = t["ID"][rows] - 1
        if "three" not in name:  # sets of several files leave out halos outside any tree
            assert len(rows) == len(bricks)
        keys = ["mass", "radius", "kinetic_energy", "potential_energy", "total_energy", "spin", "level"]
        for key in [*keys, "position", "velocity", "angular_momentum", "virial_mass", "virial_velocity"]:
            found, expected = np.asarray(t[key][rows]), np.asarray(bricks[key][at])
            np.testing.assert_allclose(found, expected, rtol=1e-12, err_msg=key)


@pytest.mark.parametrize("name", SIMPLE)
def test_real_links_agree_with_the_identifiers(name):
    cat = real(name)
    t, tree = cat.halos, cat.tree
    after = tree.descendant
    ids, last = t["halo_id"], t["last_progenitor"]
    assert len(np.unique(ids)) == len(ids)
    assert np.array_equal(np.where(after >= 0, ids[after], -1), t["descendant"])
    assert np.all(t["timestep"][after[after >= 0]] == t["timestep"][after >= 0] + 1)
    for i in range(len(t)):
        rows = tree.progenitors(i)
        assert (ids[rows[0]] if len(rows) else -1) == t["first_progenitor"][i]
        # A tree is stored depth first, so its identifiers are contiguous.
        assert np.array_equal(np.sort(ids[tree.history(i)]), np.arange(ids[i], last[i] + 1))
    assert np.array_equal(ids[t["host"]], t["host_id"])


@pytest.mark.parametrize("name", FULL)
def test_real_shares_agree_with_the_particles(name):
    """Shares recomputed from the particles that two outputs have in common."""
    cat = real(name)
    tree = cat.tree
    checked = 0
    for output in (11, 12, 13):
        before = oz.open_catalog(REAL / f"bricks/tree_bricks0{output - 1}", lengths="Mpc")
        after = oz.open_catalog(REAL / f"bricks/tree_bricks0{output}", lengths="Mpc")
        old, new, new_mass = before.halos, after.halos, after.info["particle_mass"] * 1e11
        owner = np.zeros(23_000_000, np.int32)
        for i in range(len(old)):
            owner[old.members(i)] = i + 1
        for i in range(len(new)):
            count = np.bincount(owner[new.members(i)], minlength=len(old) + 1)
            row = tree.row(i + 1, output=output)
            before = tree.progenitors(row)
            number = cat.halos["ID"][before]
            assert set(number) == set(np.flatnonzero(count[1:]) + 1)
            if len(number):
                # Relative to the whole mass, although these halo files list dark matter only.
                mass = count[number] * new_mass
                np.testing.assert_allclose(tree.shares(row), mass / new["mass"].v[i], rtol=1e-4)
                assert count[number[0]] == count[1:].max()
                checked += 1
    assert checked > 150


def test_real_layouts_agree():
    one, many, full = (real(n) for n in (*SIMPLE, FULL[0]))
    assert one.halos["ID"].tolist() == full.halos["ID"].tolist()
    # Simplifying keeps one descendant, usually the one that received most of the mass.
    both = (one.tree.descendant >= 0) & (full.tree.descendant >= 0)
    assert both.sum() > 900 and np.mean(one.tree.descendant[both] == full.tree.descendant[both]) > 0.9
    at = {(s, n): i for i, (s, n) in enumerate(zip(one.tree.step, one.tree.number, strict=True))}
    rows = np.array([at[k] for k in zip(many.tree.step, many.tree.number, strict=True)])
    assert np.array_equal(one.halos["bush"][rows], many.halos["bush"]) and np.all(many.halos["bush"] >= 0)
    link = many.tree.descendant
    assert np.array_equal(np.where(link >= 0, rows[link], -1), one.tree.descendant[rows])


@pytest.mark.parametrize("name", [SIMPLE[0], FULL[0]])
def test_tree_lengths_in_units_of_the_box(name, tmp_path):
    """The same corrections as for the halo file of each output, with the box growing in time."""
    real(name)
    spec = Spec(units=(3.0857e25, 1e-30, 1e17), boxlen=1.0)
    ds = oz.load(write_ramses(tmp_path, spec)[0])
    trees = [None, None]
    for k, a in enumerate((0.08, 0.1)):  # any output will do
        ds.meta.params["aexp"] = a
        ds.units.modify("code_length", float(ds.meta.unit_l * 1e-2 * a))
        trees[k] = oz.open_catalog(REAL / name, lengths="box", ds=ds, bricks=REAL / "bricks").halos
        np.testing.assert_allclose(trees[k]["radius"].v, trees[0]["radius"].v, rtol=1e-6)
    a = trees[0]["scale_factor"]
    rows = np.flatnonzero(trees[0]["output"] == 12)
    ds.meta.params["aexp"] = float(a[rows[0]])
    ds.units.modify("code_length", float(ds.meta.unit_l * 1e-2 * a[rows[0]]))
    bricks = oz.open_catalog(REAL / "bricks/tree_bricks012", lengths="box", ds=ds).halos
    for key in ("radius", "virial_radius", "angular_momentum", "virial_velocity", "virial_temperature",
                "potential_energy", "total_energy", "spin", "mass"):  # fmt: skip
        unit = trees[0][key].units if hasattr(trees[0][key], "units") else None
        expected = bricks[key] if unit is None else bricks[key].to(unit)
        np.testing.assert_allclose(
            np.asarray(trees[0][key][rows]), np.asarray(expected), rtol=1e-5, err_msg=key
        )


@pytest.mark.parametrize("name", [SIMPLE[0], FULL[0]])
def test_misread_vectors_are_removed(name):
    with pytest.warns(UserWarning, match="misread"):
        cat = real(name, bricks=None)
    assert "position" not in cat.halos and "velocity" not in cat.halos and "mass" in cat.halos
    assert any("misread" in c for c in cat.corrections)
    with pytest.raises((ValueError, FileNotFoundError)):
        real(name, bricks=REAL / "full")


# -- VELOCIraptor --------------------------------------------------------------------------


def write_velociraptor(folder, files=1, comoving=False, h=0.7, a=0.5, n=9, unit=1e10):
    """``n`` halos; the last two are subhalos of the first and the second."""
    folder.mkdir(exist_ok=True)
    rng = np.random.default_rng(1)
    snap = 12 * 10**12
    truth = dict(
        ID=snap + np.arange(n, dtype=np.uint64) + 1,
        hostHaloID=np.array([-1] * (n - 2) + [snap + 1, snap + 2], np.int64),
        npart=rng.integers(3, 9, n).astype(np.uint64),
        Mass_tot=rng.random(n), R_200crit=rng.random(n), Xc=rng.random(n), VXc=rng.normal(size=n),
        Lx=rng.random(n), Epot=-rng.random(n), T_gas=rng.random(n), SFR_gas=rng.random(n),
    )  # fmt: skip
    dims = dict(Mass_tot=(1, 0, 0, 0), R_200crit=(0, 1, 0, 0), Xc=(0, 1, 0, 0), VXc=(0, 0, 1, 0),
                Lx=(1, 1, 1, 0), Epot=(1, 0, 2, 0), T_gas=(4, 0, 0, 0), SFR_gas=(1, 0, 0, -1))  # fmt: skip
    scale = dict.fromkeys(truth, 1.0)
    if comoving:
        scale |= dict(Mass_tot=h, R_200crit=h / a, Xc=h / a, Lx=h * h / a)
    bound = [rng.integers(1, 10**9, k) for k in rng.integers(1, 7, n)]
    unbound = [rng.integers(1, 10**9, k) for k in rng.integers(0, 3, n)]
    edges = np.linspace(0, n, files + 1).astype(int)
    if files > 2:
        edges[1] = edges[2]  # one file without halos
    for i in range(files):
        s = slice(edges[i], edges[i + 1])
        end = f".{i}" if files > 1 else ""
        head = dict(
            File_id=[i], Num_of_files=[files], Num_of_groups=[s.stop - s.start], Total_num_of_groups=[n]
        )
        with h5py.File(folder / f"snap.properties{end}", "w") as f:
            for k, v in head.items():
                f[k] = v
            f.attrs.update(Comoving_or_Physical=int(comoving), Length_unit_to_kpc=1000.0, Velocity_to_kms=1.0,
                           Mass_unit_to_solarmass=unit, SFR_unit_to_solarmassperyear=2.0, Time=a)  # fmt: skip
            f.create_group("SimulationInfo").attrs.update(h_val=str(h), ScaleFactor=str(a), Omega_m="0.3")
            f.create_group("Configuration")
            for k, v in truth.items():
                f[k] = v[s] * scale[k] if scale[k] != 1 else v[s]
                for d, power in zip(
                    ("Mass", "Length", "Velocity", "Time"), dims.get(k, (0,) * 4), strict=True
                ):
                    f[k].attrs[f"Dimension_{d}"] = np.float32(power)
        with h5py.File(folder / f"snap.catalog_groups{end}", "w") as f:
            for key, lists in (("Offset", bound), ("Offset_unbound", unbound)):
                sizes = [len(x) for x in lists[s]]
                f[key] = np.cumsum([0, *sizes])[: len(sizes)].astype(np.uint64)
        for kind, lists in (("", bound), (".unbound", unbound)):
            with h5py.File(folder / f"snap.catalog_particles{kind}{end}", "w") as f:
                f["Particle_IDs"] = np.concatenate([np.empty(0, np.int64), *lists[s]])
    return folder / f"snap.properties{'.0' if files > 1 else ''}", truth, bound, unbound


@pytest.mark.parametrize("files", [1, 4])
@pytest.mark.parametrize("comoving", [False, True])
def test_velociraptor(tmp_path, files, comoving):
    path, truth, bound, unbound = write_velociraptor(tmp_path / "v", files, comoving)
    cat = oz.open_catalog(path)
    t = cat.halos
    assert cat.format == "velociraptor" and len(t) == 9 and bool(cat.corrections) == comoving
    np.testing.assert_allclose(t["Mass_tot"].to_value("Msun"), truth["Mass_tot"] * 1e10)
    np.testing.assert_allclose(t["Xc"].to_value("Mpc"), truth["Xc"])
    np.testing.assert_allclose(t["VXc"].to_value("km/s"), truth["VXc"])
    np.testing.assert_allclose(t["Lx"].to_value("Msun*Mpc*km/s"), truth["Lx"] * 1e10)
    np.testing.assert_allclose(t["Epot"].to_value("Msun*km**2/s**2"), truth["Epot"] * 1e10)
    np.testing.assert_allclose(t["SFR_gas"].to_value("Msun/yr"), truth["SFR_gas"] * 2)
    assert not hasattr(t["T_gas"], "units") and np.array_equal(t["ID"], truth["ID"])
    assert t["host"].tolist() == [-1] * 7 + [0, 1]
    for i in range(9):
        assert np.array_equal(t.members(i, "bound"), bound[i])
        assert np.array_equal(t.members(i, "unbound"), unbound[i])


def test_velociraptor_missing_parts(tmp_path):
    path, *_ = write_velociraptor(tmp_path / "v", 4)
    (tmp_path / "v/snap.catalog_particles.unbound.2").unlink()
    assert oz.open_catalog(path).halos.members(0) is not None  # only one kind is left
    (tmp_path / "v/snap.properties.3").unlink()
    with pytest.raises(FileNotFoundError, match=r"snap\.properties\.3"):
        oz.open_catalog(path)
