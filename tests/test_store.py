"""Stored results: same values back, reused only when nothing that made them changed."""

import dataclasses
import shutil

import h5py
import numpy as np
import pytest
import unyt
from synthetic import Spec, write_ramses

import ozymandias as oz


@pytest.fixture(autouse=True)
def cache(tmp_path_factory, monkeypatch):
    monkeypatch.setenv("OZY_CACHE_DIR", str(tmp_path_factory.getbasetemp() / "cache"))


@pytest.fixture
def ds(tmp_path):
    ds = oz.load(write_ramses(tmp_path / "sim", Spec(units=(3e24, 1e-30, 3e17), fields=FIELDS))[0])
    ds.define("mass", "density * volume", "Msun")
    ds.define("half", "mass * f", "Msun", params={"f": 0.5})
    return ds


FIELDS = ["density", "velocity_x", "velocity_y", "velocity_z", "pressure"]


def same(a, b):
    if isinstance(a, float | np.integer):  # NumPy scalars come back as Python numbers
        assert a == b
        return
    assert type(a) is type(b)
    if isinstance(a, unyt.unyt_array):
        assert a.units == b.units and a.dtype == b.dtype
        np.testing.assert_array_equal(a.v, b.v)
        np.testing.assert_array_equal(a.in_cgs().v, b.in_cgs().v)
    elif isinstance(a, np.ndarray):
        assert a.dtype == b.dtype
        np.testing.assert_array_equal(a, b)
    elif isinstance(a, dict):
        assert list(a) == list(b)
        [same(a[k], b[k]) for k in a]
    elif isinstance(a, list | tuple):
        assert len(a) == len(b)
        [same(x, y) for x, y in zip(a, b, strict=True)]
    elif dataclasses.is_dataclass(a) or isinstance(a, oz.Lines):
        [same(v, vars(b)[k]) for k, v in vars(a).items() if k != "registry"]
    else:
        assert a == b


CALLS = {
    "map": ("project", ["density", "mass"], dict(weight="dx", los=[1, 2, 3], width=0.5, resolution=20)),
    "slice": ("slice", "density", dict(resolution=10)),
    "histogram": ("histogram", ["density", "dx"], dict(bins=5, weight="mass", log=[True, False])),
    "profile": ("profile", "radius", dict(fields=["density"], bins=4, quantiles=(0.5,))),
    "sky": ("trace", oz.Healpix(4, near=(0.01, "Mpc")), dict(fields="density")),
    "light": ("radiate", oz.Parallel(resolution=8), dict(emission="density", absorption="1 / dx")),
    "lines": ("crossings", oz.Lines([[0.1, 0.2, 0.3]], [[0.9, 0.8, 0.7]]), {}),
    "sum": ("sum", "mass", {}),
    "flux": ("flux", "density", dict(radius=0.2, thickness=0.1)),
}  # fmt: skip


@pytest.mark.parametrize("name", CALLS)
def test_values_come_back_without_the_simulation(ds, tmp_path, name):
    method, first, kw = CALLS[name]
    store = oz.Store(tmp_path / "r.h5")
    made = store.run(name, ds.cells(), method, first, **kw)
    shutil.rmtree(tmp_path / "sim")
    again = oz.Store(tmp_path / "r.h5")
    same(made, again[name])
    about = again.about(name)
    assert about["method"] == method and about["snapshot"]["name"] == "output_00001"
    if name == "map":
        assert about["fields"]["mass"]["expr"] == "density * volume" and "half" not in about["fields"]
        same(made["mass"], again[name]["mass"])


def counted(monkeypatch):
    calls = []
    from ozymandias.dataset import _Table

    old = _Table.sum
    monkeypatch.setattr(_Table, "sum", lambda self, name: calls.append(name) or old(self, name))
    return calls


def test_reused_only_if_nothing_changed(ds, tmp_path, monkeypatch):
    calls = counted(monkeypatch)
    store = oz.Store(tmp_path / "r.h5")
    run = lambda table, name="half": store.run("m", table, "sum", name)  # noqa: E731

    def expect(new, *args):
        before = len(calls)
        value = run(*args)
        assert len(calls) - before == new
        return value

    first = expect(1, ds.cells())
    expect(0, ds.cells())
    expect(0, ds.cells(threads=2))
    ds.define("other", "2 * density")  # not involved
    expect(0, ds.cells())
    expect(1, ds.cells(), "mass")
    expect(1, ds.cells())
    expect(1, ds.cells(levelmax=2))
    expect(1, ds.cells(overlap=True))
    expect(1, ds.cells(ds.sphere(ds.center, 0.3)))
    expect(0, ds.cells(ds.sphere(ds.center, 0.3)))
    expect(1, ds.cells(ds.sphere(ds.center, 0.31)))
    expect(1, ds.cells(frame=ds.frame([0.1, 0.1, 0.1])))
    expect(1, ds.cells().where("density > 0"))
    expect(0, ds.cells().where("volume > 0"))  # the same rows
    expect(1, ds.cells().where("x > 0.5 * unit('code_length')"))
    expect(1, ds.cells())
    ds.define("half", "mass * f", "Msun", params={"f": 0.25}, replace=True)
    assert expect(1, ds.cells()) == pytest.approx(first / 2)
    ds.define("mass", "2 * density * volume", "Msun", replace=True)  # an ingredient
    assert expect(1, ds.cells()) == pytest.approx(first)
    from ozymandias.catalog import store as module

    monkeypatch.setattr(module, "_version", lambda: "another")
    expect(1, ds.cells())
    assert len(store) == 1


def test_function_tables_and_sources_count(ds, tmp_path, monkeypatch):
    calls = counted(monkeypatch)
    store = oz.Store(tmp_path / "r.h5")
    ds.field("odd", units="g/cm**3")(eval("lambda d: 1 * d['density']"))
    store.run("a", ds.cells(), "sum", "odd * volume")
    store.run("a", ds.cells(), "sum", "odd * volume")
    assert len(calls) == 1
    ds.field("odd", units="g/cm**3", replace=True)(eval("lambda d: 3 * d['density']"))
    store.run("a", ds.cells(), "sum", "odd * volume")
    assert len(calls) == 2
    for k in (1.0, 2.0):
        table = tmp_path / "t.h5"
        with h5py.File(table, "w") as f:
            f["axis0"], f["values"] = np.arange(3.0), k * np.arange(3.0)
        store.run("b", ds.cells(), "sum", f"interp('{table}', level)")
    assert len(calls) == 4
    for x in (0.2, 0.3):
        ds.source("star", [[x, 0.5, 0.5]], 1.0, softening=0.01, replace=True)
        store.run("c", ds.cells(), "sum", "potential('star')")
    assert len(calls) == 6


def test_snapshot_identity(tmp_path, monkeypatch):
    calls = counted(monkeypatch)
    spec = Spec(units=(3e24, 1e-30, 3e17))
    path = write_ramses(tmp_path / "a", spec)[0]
    store = oz.Store(tmp_path / "r.h5")
    store.run("m", oz.load(path).cells(), "sum", "density")
    (tmp_path / "b").mkdir()
    moved = shutil.copytree(path, tmp_path / "b" / "output_00001")
    store.run("m", oz.load(moved).cells(), "sum", "density")
    assert len(calls) == 1  # a copy elsewhere is the same snapshot
    store.run(
        "m", oz.load(moved, config={"hydro": {"units": {"density": "g/cm**3"}}}).cells(), "sum", "density"
    )
    assert len(calls) == 2
    other = write_ramses(tmp_path / "c", dataclasses.replace(spec, levelmax=3))[0]
    store.run("m", oz.load(other).cells(), "sum", "density")
    assert len(calls) == 3


def test_save_export_delete(ds, tmp_path):
    store = oz.Store(tmp_path / "r.h5")
    values = {
        "a/b": ds.quantity([1.0, 2.0], "code_mass"),
        "n": 3,
        "t": ("x", None, True),
        "e": np.empty((0, 3)),
    }
    store.save("odd / name %", values, note="by hand")
    same(values, store["odd / name %"])
    assert store.about("odd / name %")["note"] == "by hand" and list(store) == ["odd / name %"]
    with pytest.raises(ValueError, match="replace"):
        store.save("odd / name %", 1)
    store.run("m", ds.cells(), "sum", "mass")
    part = store.export(tmp_path / "figure.h5", ["m"])
    assert list(part) == ["m"] and part["m"] == store["m"] and part.about("m") == store.about("m")
    with pytest.raises(FileExistsError):
        store.export(tmp_path / "figure.h5")
    del store["m"]
    assert "m" not in store and "m" in part
    with pytest.raises(KeyError, match="no result"):
        store["m"]
    with pytest.raises(TypeError, match="cannot store"):
        store.save("bad", object())
    assert len(store) == 1  # a failed write leaves the rest
    store.save("good", 1)
    assert store["good"] == 1
    with pytest.raises(ValueError, match="not stored"):
        store.run("x", ds.cells(), "eval", "density")
    assert str(tmp_path).encode() not in (tmp_path / "figure.h5").read_bytes()
    (tmp_path / "t.txt").write_text("no")
    with pytest.raises(ValueError, match="HDF5"):
        oz.Store(tmp_path / "t.txt")


def test_catalogue_tables(tmp_path):
    from test_catalog import halos, write_bricks

    table = oz.open_catalog(write_bricks(tmp_path / "b", halos(8)), lengths="Mpc").halos
    store = oz.Store(tmp_path / "r.h5")
    store.save("big", table[table["npart"] > 10])
    back = store["big"]
    assert back.keys() == table.keys() and len(back) == np.sum(table["npart"] > 10)
    for name in table:
        same(table[table["npart"] > 10][name], back[name])
