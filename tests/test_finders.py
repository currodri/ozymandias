"""Halo finders and merger trees, against the Fortran programs and against halos of known properties."""

import os
from pathlib import Path

import numpy as np
import pytest
import unyt
from numpy.testing import assert_allclose, assert_array_equal

import ozymandias as oz
from ozymandias.dataset import Dataset
from ozymandias.finders import HALOMAKER, find_halos, link_halos
from ozymandias.finders.cosmology import Cosmology
from ozymandias.finders.density import Octree, densities
from ozymandias.finders.fof import friends
from ozymandias.finders.peaks import adaptahop
from ozymandias.finders.properties import Background, G, measure
from ozymandias.io.base import Field, Metadata

MPC = float(unyt.unyt_quantity(1, "Mpc").to_value("cm"))
SUN = float(unyt.unyt_quantity(1, "Msun").to_value("g"))
COSMOLOGY = dict(aexp=0.5, H0=70.0, omega_m=0.3, omega_l=0.7)
SETTINGS = dict(neighbours=20, hops=16, threshold=80, members=20, fudge=4, peak=1)


class Memory:
    """Particles in memory that act as an output. Lengths in boxes, masses in units of all matter."""

    cell_fields = {}

    def __init__(self, x, v, mass, box, params, periodic=True, density=None):
        a = params.get("aexp", 1.0)
        if density is None:  # as HaloMaker rounds it, in 1e11 Msun / Mpc**3
            density = 2.78782 * params["omega_m"] * (params["H0"] / 100) ** 2 / a**3
        self.density = density
        self.meta = Metadata("memory", 3, 1, 8, 10, 1.0, 1.0, (1, 1, 1), (periodic,) * 3, 0.0, box * MPC,
                             density * 1e11 * SUN / MPC**3, 1.0, params)  # fmt: skip
        self.columns = {f"position_{c}": x[:, k] for k, c in enumerate("xyz")}
        self.columns |= {f"velocity_{c}": v[:, k] for k, c in enumerate("xyz")}
        self.columns |= {"mass": mass, "identity": np.arange(1, len(x) + 1)}
        units = dict(position="code_length", velocity="km/s", mass="code_mass", identity="dimensionless")
        self.particle_fields = {
            "dm": {k: Field(k, "particles", 0, units[k.split("_")[0]]) for k in self.columns}
        }

    def read_particles(self, species, domain, names):
        return {n: self.columns[n] for n in names}


def table(*args, **options):
    return Dataset(Memory(*args, **options)).particles("dm")


@pytest.fixture(scope="module")
def ref():
    return dict(np.load(Path(__file__).parent / "data" / "halomaker_reference.npz"))


def groups(owner):
    return {frozenset(np.flatnonzero(owner == i).tolist()) for i in range(owner.max() + 1)}


def ball(rng, n, radius):
    d = rng.normal(size=(n, 3))
    return d / np.linalg.norm(d, axis=1)[:, None] * radius * rng.random(n)[:, None]


# -- against the Fortran --------------------------------------------------------------------


@pytest.mark.parametrize("method", ["MSM", "DPM", "HOP", "BHM"])
@pytest.mark.parametrize("threads", [1, 5])
def test_same_halos_as_halomaker(ref, method, threads):
    x = ref["x2" if method == "BHM" else "x"]
    previous = (ref["MSM_owner"].astype(int), ref["MSM_level"]) if method == "BHM" else None
    n = len(x)
    s = adaptahop(x, ref["mass"], 20.0, method=method, previous=previous, lone_halo=False, threads=threads,
                  smallest=1e-6 * 20 / n ** (1 / 3), **SETTINGS)  # fmt: skip
    assert_array_equal(s.owner, ref[f"{method}_owner"])
    assert_array_equal(s.level, ref[f"{method}_level"])
    sub = s.level > 1
    assert sub.sum() == (0 if method == "HOP" else len(s) - s.halos)
    assert_array_equal(s.mother[sub] + 1, ref[f"{method}_host"][sub])


def test_previous_output_matters(ref):
    assert np.any(
        ref["BHM_owner"] != adaptahop(ref["x2"], ref["mass"], 20.0, lone_halo=False, **SETTINGS).owner
    )


def test_same_friends_as_halomaker(ref):
    x, m = ref["x"], ref["mass"]
    s = friends(x, 0.2 * 20 * (m.min() / m.sum()) ** (1 / 3), 20.0, 20)
    assert groups(s.owner) == groups(ref["FOF_owner"])
    assert np.all(np.diff(np.bincount(s.owner[s.owner >= 0])) <= 0)


def test_same_properties_as_halomaker(ref):
    x = ref["x"].astype(float) / 20 + 0.5
    p = table(x, ref["v"], ref["mass"].astype(float), 10.0, COSMOLOGY)
    reference = (p.ds.reader.density, "1e11*Msun/Mpc**3")
    cat = find_halos(p, reference=reference, overdensity=float(ref["overdensity"]), **SETTINGS, **HALOMAKER)
    h = cat.halos
    assert len(h) == len(ref["MSM_level"])
    assert_array_equal(h["level"], ref["MSM_level"])
    assert_array_equal(h["hostsub"], ref["MSM_host"])
    assert_array_equal(h["contaminated"], ref["halo_contaminated"] > 0)
    for i in (0, len(h) - 1):
        assert_array_equal(np.sort(h.members(i, "particles")), np.flatnonzero(ref["MSM_owner"] == i) + 1)
        assert_array_equal(h.members(i, "rows"), h.members(i, "particles") - 1)
    assert_allclose(h["position"].to_value("Mpc") - 5, ref["halo_position"], atol=2e-5)
    assert_allclose(np.sort(h["axes"].to_value("Mpc")), np.sort(ref["halo_axes"]), rtol=3e-4)
    for name, unit, tolerance in [
        ("mass", "1e11*Msun", 1e-6), ("velocity", "km/s", 1e-5), ("radius", "Mpc", 3e-4),
        ("kinetic_energy", "1e11*Msun*km**2/s**2", 1e-5), ("potential_energy", "1e11*Msun*km**2/s**2", 2e-2),
        ("virial_mass", "1e11*Msun", 5e-2), ("virial_radius", "Mpc", 5e-2), ("virial_velocity", "km/s", 3e-2),
    ]:  # fmt: skip
        assert_allclose(h[name].to_value(unit), ref[f"halo_{name}"], rtol=tolerance, err_msg=name)
    assert_allclose(h["spin"], ref["halo_spin"], rtol=1e-2)
    size = np.linalg.norm(ref["halo_angular_momentum"], axis=1)
    difference = h["angular_momentum"].to_value("1e11*Msun*Mpc*km/s") - ref["halo_angular_momentum"]
    assert np.all(np.linalg.norm(difference, axis=1) < 1e-3 * size)


# -- known answers --------------------------------------------------------------------------


@pytest.mark.parametrize("periodic", [True, False])
def test_neighbours_by_brute_force(periodic):
    rng = np.random.default_rng(1)
    x = np.concatenate([rng.random((400, 3)) - 0.5, 0.49 + 0.01 * rng.random((200, 3))])
    x = np.where(periodic, (x + 0.5) % 1 - 0.5, x)
    size = np.full(3, 1.0 if periodic else np.inf)
    tree = Octree(x, 1.0 if periodic else 2.0)
    assert_array_equal(tree.x, x[tree.order])
    d, rows, near = densities(tree, np.full(600, 1 / 600), size, 12, 12, -1.0)
    assert_array_equal(rows, np.arange(600))
    r = tree.x[:, None] - tree.x[None]
    if periodic:
        r -= np.round(r)
    r = np.sqrt((r**2).sum(-1))
    np.fill_diagonal(r, np.inf)
    assert_array_equal(near, np.argsort(r, axis=1)[:, :12])
    h = np.sort(r, axis=1)[:, 11] / 2
    u = np.sort(r, axis=1)[:, :11] / h[:, None]
    w = np.where(u <= 1, 1 - 1.5 * u**2 + 0.75 * u**3, 0.25 * np.clip(2 - u, 0, None) ** 3)
    assert_allclose(d, (1 + w.sum(1)) / 600 / (np.pi * h**3), rtol=1e-8)


@pytest.mark.parametrize("periodic", [True, False])
def test_friends_by_brute_force(periodic):
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components

    rng = np.random.default_rng(2)
    x = np.concatenate([rng.random((1500, 3)), (1 + 0.06 * rng.normal(size=(500, 3))) % 1])
    size = 1.0 if periodic else np.inf
    r = x[:, None] - x[None]
    if periodic:
        r -= np.round(r)
    i, j = np.nonzero((r**2).sum(-1) <= 0.05**2)
    _, label = connected_components(coo_matrix((np.ones(len(i)), (i, j))))
    truth = {g for g in groups(label) if len(g) >= 5}
    assert len(truth) > 5
    assert groups(friends(x, 0.05, size, 5, threads=3).owner) == truth


def test_one_halo():
    rng = np.random.default_rng(3)
    x = np.concatenate([rng.random((2000, 3)), (0.02 * rng.normal(size=(1000, 3))) % 1])
    x = x.astype("f4") - np.float32(0.5)
    m = np.full(3000, 1 / 3000)
    found = adaptahop(x, m, 1.0, threshold=80, members=50)
    assert (len(found), found.halos) == (1, 1)
    assert np.mean(found.owner[2000:] == 0) > 0.7 and np.mean(found.owner[:2000] == 0) < 0.02
    assert len(adaptahop(x, m, 1.0, threshold=80, members=50, lone_halo=False)) != 1  # HaloMaker misses it
    assert len(adaptahop(x, m, 1.0, threshold=1e9)) == 0
    assert len(adaptahop(x[:10], m[:10], 1.0)) == 0


@pytest.mark.parametrize("center", ["mass", "density", "shrinking"])
def test_uniform_sphere(center):
    """Radius, shape, energies and spin of a rotating sphere, across the edge of the box."""
    n = 40000
    rng = np.random.default_rng(4)
    d = rng.normal(size=(n, 3))
    d *= (rng.random(n) ** (1 / 3) / np.linalg.norm(d, axis=1))[:, None]
    d[0] = 0
    omega, bulk = 30.0, np.array([100.0, 0, -50])
    v = np.stack([-omega * d[:, 1], omega * d[:, 0], 0 * d[:, 0]], 1) + bulk
    x = (d + 4.9 + 5) % 10 - 5
    density = np.exp(-((d**2).sum(1)))
    mass, none = np.full(n, 1 / n), Background(0.0, 0.0)
    out, start, member = measure(np.zeros(n, int), 1, x, v, mass, 10.0, none, center, density)
    assert_array_equal(start, [0, n])
    loose = 0.2 if center == "shrinking" else 0.05  # noise moves the centre of a sphere without a peak
    assert np.linalg.norm((out["position"][0] - 4.9 + 5) % 10 - 5) < loose
    assert_allclose(out["mass"], 1)
    assert_allclose(out["velocity"][0], bulk, atol=0.5)
    assert_allclose(out["radius"], 1, atol=loose)
    assert_allclose(out["axes"][0], np.sqrt(0.2), rtol=0.05)
    assert_allclose(out["angular_momentum"][0], [0, 0, 0.4 * omega], atol=0.2)
    assert_allclose(out["kinetic_energy"], 0.2 * omega**2, rtol=0.02)
    # HaloMaker's estimate, 0.3 G M**2 / (rms axis), is 12% more than the exact 0.6 G M**2 / R
    assert_allclose(out["potential_energy"], -0.6 * G * 1.118, rtol=0.05)


def test_potential_of_few():
    x = np.array([[0.0, 0, 0], [3, 4, 0], [0, 0, 1]])
    m = np.array([1.0, 2, 3])
    out, *_ = measure(np.zeros(3, int), 1, x, np.zeros((3, 3)), m, np.inf, Background(0.0, 0.0))
    exact = -G * (2 / 5 + 3 / 1 + 6 / np.sqrt(26))
    assert_allclose(out["potential_energy"], exact)
    soft, *_ = measure(
        np.zeros(3, int), 1, x, np.zeros((3, 3)), m, np.inf, Background(0.0, 0.0), softening=0.5
    )
    assert_allclose(soft["potential_energy"], exact)  # further than twice the softening
    soft, *_ = measure(
        np.zeros(3, int), 1, x, np.zeros((3, 3)), m, np.inf, Background(0.0, 0.0), softening=0.6
    )
    assert exact < soft["potential_energy"][0]
    lone, *_ = measure(np.zeros(1, int), 1, x[:1], x[:1], m[:1], np.inf, Background(0.0, 0.0))
    assert lone["radius"][0] == 0 and np.isnan(lone["virial_radius"][0])


def test_overdensities():
    flat = Cosmology(1.0, 70.0, 1.0, 0.0)
    assert_allclose([flat.tophat(), flat.bryan_norman()], 18 * np.pi**2, rtol=1e-4)
    now, early = Cosmology(1.0, 70.0, 0.3, 0.7), Cosmology(0.05, 70.0, 0.3, 0.7)
    assert_allclose(early.tophat(), 18 * np.pi**2, rtol=2e-3)  # as without a cosmological constant
    assert_allclose(now.tophat() * 0.3, now.bryan_norman(), rtol=0.03)
    assert_allclose(now.age(), 0.9641, rtol=1e-3)


def test_choices_and_errors(ref):
    x, v, m = ref["x"].astype(float) / 20 + 0.5, ref["v"], ref["mass"].astype(float)
    p = table(x, v, m, 10.0, COSMOLOGY)
    a = find_halos(p, **SETTINGS)
    b = find_halos(p, mass="2 * mass", threshold="bryan-norman", overdensity="bryan-norman", members=20)
    assert len(a.halos) > 5 and len(b.halos) > 5
    assert repr(a).startswith("<ozymandias catalogue")
    inside = m[ref["MSM_owner"] >= 0].sum()
    assert_allclose(a.halos["mass"].sum().to_value("code_mass"), inside, rtol=0.02)
    walk, i = [], 1
    while i > 0:  # every subhalo of the first halo, once
        walk.append(i)
        i = a.halos["nextsub"][i - 1]
    assert sorted(walk) == (np.flatnonzero(a.halos["host"] == 1) + 1).tolist()
    plain = table(x, v, m, 10.0, dict(aexp=1.0, H0=1.0, omega_m=1.0, omega_l=0.0), density=1.0)
    with pytest.raises(ValueError, match="not cosmological"):
        find_halos(plain)
    with pytest.raises(ValueError, match="needs a cosmological"):
        find_halos(plain, reference=(1.0, "1e11*Msun/Mpc**3"))
    c = find_halos(plain, reference=(1.0, "1e11*Msun/Mpc**3"), overdensity=200, **SETTINGS)
    assert len(c.halos) == len(a.halos)
    for bad in (
        dict(method="X"),
        dict(precision="f2"),
        dict(center="X"),
        dict(fudge=0),
        dict(hops=30),
        dict(mass="-mass"),
    ):
        with pytest.raises(ValueError):
            find_halos(p, **(dict(overdensity=200.0) | bad))


# -- merger trees ---------------------------------------------------------------------------


def catalogue(parts, level=None):
    from ozymandias.catalog.core import Catalog, Column, Table

    level = np.ones(len(parts), int) if level is None else np.array(level)
    columns = {"level": Column(lambda: level), "npart": Column(lambda: np.array([len(p) for p in parts]))}
    members = {"particles": lambda i: np.array(parts[i])}
    return Catalog(None, "test", {"halos": Table("halos", len(parts), columns, None, members)}, {})


def test_links():
    r = np.arange
    first = catalogue([r(0, 100), r(100, 130), r(200, 210)])
    second = catalogue([np.concatenate([r(0, 60), r(100, 130)]), r(60, 100), r(300, 320)])
    cat = link_halos([first, second], outputs=[4, 5])
    tree = cat.tree
    assert_array_equal(tree.descendant, [3, 3, -1, -1, -1, -1])
    assert_array_equal(tree.progenitors(3), [0, 1])
    assert_allclose(tree.shares(3), [60 / 90, 30 / 90])
    assert len(tree.progenitors(4)) == 0
    assert_array_equal(cat.halos["fragment"], [False, False, False, False, True, False])
    assert_array_equal(cat.halos["accreted_particles"], [100, 30, 10, 0, 0, 20])
    assert tree.row(2, output=5) == 4
    assert_array_equal(cat.halos.members(4), r(60, 100))
    whole = link_halos([first, second], simplify=False).tree
    assert_array_equal(whole.progenitors(4), [0])
    assert_allclose(whole.shares(4), 1)
    weights = np.where(r(400) < 60, 0.1, 1.0)
    heavy = link_halos([first, second], mass=(r(400), weights)).tree
    assert_array_equal(heavy.descendant[:3], [4, 3, -1])


def test_subhalo_takes_over():
    r = np.arange
    # Halo 0 gives more to the host, but the host came mainly from halo 1: the subhalo takes halo 0
    first = catalogue([r(0, 100), r(100, 300)])
    parts = [np.concatenate([r(0, 60), r(100, 300)]), r(60, 100)]
    assert_array_equal(link_halos([first, catalogue(parts, [1, 2])]).tree.descendant, [3, 2, -1, -1])
    assert_array_equal(link_halos([first, catalogue(parts, [1, 1])]).tree.descendant, [2, 2, -1, -1])


def test_link_errors():
    a = catalogue([[1, 2], [2, 3]])
    with pytest.raises(ValueError, match="two objects"):
        link_halos([a])
    with pytest.raises(ValueError, match="no catalogues"):
        link_halos([])
    with pytest.raises(ValueError, match="without a mass"):
        link_halos([catalogue([[1, 2]])], mass=([1], [1.0]))


def test_same_tree_as_treemaker():
    folder = Path(os.environ.get("OZY_TEST_DATA", "/nowhere")) / "treemaker"
    if not folder.is_dir():
        pytest.skip("no trees")
    cats = [oz.open_catalog(f, lengths="Mpc") for f in sorted((folder / "bricks").glob("tree_bricks*"))]
    for simplify, file in ((True, "one/tree_file_013.001"), (False, "full/tree.dat")):
        ours = link_halos(cats, simplify)
        with pytest.warns(UserWarning, match="misread"):
            theirs = oz.open_catalog(folder / file, lengths="Mpc")
        a, b = ours.tree, theirs.tree
        row = {k: i for i, k in enumerate(zip(b.step.tolist(), b.number.tolist(), strict=True))}
        row = np.array([row[k] for k in zip(a.step.tolist(), a.number.tolist(), strict=True)])
        assert len(np.unique(row)) == len(b.step) == 1398
        later = a.descendant >= 0
        assert_array_equal(b.descendant[row] >= 0, later)
        assert_array_equal(b.descendant[row[later]], row[a.descendant[later]])
        for i in range(len(row)):
            old, true = row[a.progenitors(i)], b.progenitors(row[i])
            assert set(old) == set(true) and np.array_equal(old[:1], true[:1])
            if not simplify and len(old):  # TreeMaker gives every particle the mass of the lightest
                light = cats[0].info["particle_mass"] * 1e11 * ours.halos["npart"][i]
                share = np.sort(a.shares(i)) * light / ours.halos["mass"][i].to_value("Msun")
                assert_allclose(np.sort(b.shares(row[i])), share, rtol=1e-3)
        if simplify:
            assert_array_equal(ours.halos["fragment"], theirs.halos["fragment"][row] > 0)
