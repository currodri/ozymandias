"""Uniform grids and files for other programs, read back by VTK or by parsers written
from the source code of SKIRT and DisPerSE."""

import re
import struct

import numpy as np
import pytest
from synthetic import Spec, write_ramses
from test_real import dataset

import ozymandias as oz

FIELDS = ["density", "velocity_x", "velocity_y", "velocity_z", "pressure"]
KPC = 3.0857e21


@pytest.fixture(autouse=True)
def cache(tmp_path_factory, monkeypatch):
    monkeypatch.setenv("OZY_CACHE_DIR", str(tmp_path_factory.getbasetemp() / "cache"))


def make(factory, ndim=3, **kwargs):
    fields = ["density", *[f"velocity_{a}" for a in "xyz"[:ndim]], "pressure"]
    spec = Spec(
        ndim=ndim, fields=fields, boxlen=0.7, levelmax=5, npart=2000, units=(KPC, 1e-24, 3e13), **kwargs
    )
    return oz.load(write_ramses(factory.mktemp("sim"), spec)[0])


@pytest.fixture(scope="module", params=[1, 2, 3], ids=["1d", "2d", "3d"])
def any_ds(request, tmp_path_factory):
    return make(tmp_path_factory, request.param)


@pytest.fixture(scope="module")
def ds(tmp_path_factory):
    return make(tmp_path_factory)


def total(grid, name):
    return np.nansum(grid.data[name] * grid.filled) * grid.pixel ** len(grid.shape)


# -- grids ---------------------------------------------------------------------------


@pytest.mark.parametrize("how", [{"resolution": 7}, {"resolution": 45}, {"level": 3}, {"level": 6}, {}])
def test_grid_keeps_the_mass(any_ds, how):
    cells = any_ds.cells()
    g = cells.grid(["density", "level"], **how)
    mass = (cells.raw("density") * cells.raw("volume")).sum()
    assert total(g, "density") == pytest.approx(mass, rel=1e-12)
    np.testing.assert_allclose(g.filled, 1, rtol=1e-12)
    assert len(g.shape) == any_ds.meta.ndim


def test_grid_equals_brute_force(ds):
    """Off the grid of cells, across a periodic edge, with and without weight."""
    cells = ds.cells()
    center, width, n = np.array([0.02, 0.33, 0.61]), 0.31, 6
    g = cells.grid("pressure", center=center, width=width, resolution=n)
    w = cells.grid("pressure", weight="density", center=center, width=width, resolution=n)
    x, h = cells.raw("position"), 0.5 * cells.raw("dx")
    rho, p = cells.raw("density"), cells.raw("pressure")
    box, px = ds.meta.width[0], width / n
    parts = []
    for a in range(3):
        edge = center[a] - width / 2 + np.arange(n) * px
        share = 0
        for m in (-1, 0, 1):
            y = x[:, a, None] + m * box
            low, high = np.maximum(y - h[:, None], edge), np.minimum(y + h[:, None], edge + px)
            share = share + np.maximum(high - low, 0)
        parts.append(share)
    v = np.einsum("ci,cj,ck->cijk", *parts)
    np.testing.assert_allclose(g.data["pressure"], np.tensordot(p, v, 1) / px**3, rtol=1e-10)
    expected = np.tensordot(p * rho, v, 1) / np.tensordot(rho, v, 1)
    np.testing.assert_allclose(w.data["pressure"], expected, rtol=1e-10)


def test_grid_at_a_level_copies_the_cells(any_ds):
    cells = any_ds.cells()
    g = cells.grid("density", level=any_ds.meta.levelmax)
    axes = np.meshgrid(*[g.centers(a).v for a in range(any_ds.meta.ndim)], indexing="ij")
    rows = cells.at(np.stack([a.ravel() for a in axes], axis=1))
    np.testing.assert_allclose(g.data["density"].ravel(), cells.raw("density")[rows], rtol=1e-13)


def test_grid_does_not_depend_on_threads(ds):
    runs = [ds.cells().grid("density", resolution=50, threads=t).data["density"] for t in (1, 3, 8)]
    assert all(np.array_equal(runs[0], r) for r in runs[1:])


def test_grid_of_a_sphere_has_gaps(ds):
    cells = ds.cells(ds.sphere(ds.center, 0.2))
    g = cells.grid("density", resolution=40)
    assert np.isnan(g.data["density"][0, 0, 0]) and g.filled[0, 0, 0] == 0
    assert np.isfinite(g.data["density"][20, 20, 20])
    everything = cells.grid("density", width=0.5, resolution=40)
    assert total(everything, "density") == pytest.approx(
        (cells.raw("density") * cells.raw("volume")).sum(), rel=1e-12
    )


def test_grid_of_particles(any_ds):
    p = any_ds.particles()
    g = p.grid("mass", resolution=16)
    assert g.data["mass"].sum() * g.pixel**any_ds.meta.ndim == pytest.approx(p.raw("mass").sum(), rel=1e-12)
    assert g["mass"].units.dimensions == (any_ds.quantity(1, f"code_mass/code_length**{any_ds.meta.ndim}")
                                          ).units.dimensions  # fmt: skip


def test_grid_mistakes(ds):
    cells = ds.cells()
    with pytest.raises(ValueError, match="wider"):
        cells.grid("density", width=0.9)
    with pytest.raises(ValueError, match="cubic"):
        cells.grid("density", resolution=(8, 8, 9))
    with pytest.raises(ValueError, match="either"):
        cells.grid("density", resolution=8, level=3)


def test_grid_can_be_stored(ds, tmp_path):
    store = oz.Store(tmp_path / "s.h5")
    g = store.run("g", ds.cells(), "grid", "density", resolution=9)
    again = store["g"]
    assert np.array_equal(again["density"], g["density"]) and again.pixel == g.pixel


# -- ParaView ------------------------------------------------------------------------


def read_vtk(path):
    vtk = pytest.importorskip("vtk")
    from vtkmodules.util.numpy_support import vtk_to_numpy

    reader = vtk.vtkHDFReader()
    assert reader.CanReadFile(str(path))
    reader.SetFileName(str(path))
    reader.Update()
    out = reader.GetOutput()
    pick = lambda d: {d.GetArrayName(i): vtk_to_numpy(d.GetArray(i)) for i in range(d.GetNumberOfArrays())}  # noqa: E731
    return out, pick(out.GetCellData()), pick(out.GetPointData())


def cell_sizes(data):
    vtk = pytest.importorskip("vtk")
    from vtkmodules.util.numpy_support import vtk_to_numpy

    f = vtk.vtkCellSizeFilter()
    f.SetInputData(data)
    f.Update()
    name = {1: "Length", 2: "Area", 3: "Volume"}[data.GetCell(0).GetCellDimension()]
    return vtk_to_numpy(f.GetOutput().GetCellData().GetArray(name))


def test_vtk_cells(any_ds, tmp_path):
    cells = any_ds.cells()
    path = oz.export.vtk(
        tmp_path / "a.vtkhdf", cells, {"density": "g/cm**3", "velocity": "km/s"}, length="kpc"
    )
    out, data, _ = read_vtk(path)
    ndim = any_ds.meta.ndim
    assert out.GetNumberOfCells() == len(cells)
    np.testing.assert_allclose(cell_sizes(out), cells["volume"].to_value(f"kpc**{ndim}"), rtol=1e-9)
    np.testing.assert_allclose(data["density"], cells["density"].to_value("g/cm**3"), rtol=1e-6)
    assert data["velocity"].shape == (len(cells), 3)
    x = cells["position"].to_value("kpc")
    for row in np.linspace(0, len(cells) - 1, 50).astype(int):
        b = np.array(out.GetCell(row).GetBounds()).reshape(3, 2).mean(1)
        np.testing.assert_allclose(b[:ndim], x[row], rtol=1e-9)
    assert out.GetNumberOfPoints() < 0.6 * len(cells) * 2**ndim or ndim == 1  # corners are shared


def test_vtk_grid(any_ds, tmp_path):
    g = any_ds.cells().grid(["density", "pressure"], resolution=12)
    out, data, _ = read_vtk(oz.export.vtk(tmp_path / "g.vtkhdf", g, length="pc"))
    ndim = any_ds.meta.ndim
    assert out.GetNumberOfCells() == 12**ndim
    index = tuple([3, 5, 7][:ndim])
    row = sum(i * 12**a for a, i in enumerate(index))
    assert data["density"][row] == pytest.approx(g.data["density"][index], rel=1e-6)
    b = np.array(out.GetCell(row).GetBounds()).reshape(3, 2).mean(1)[:ndim]
    np.testing.assert_allclose(b, [g.centers(a)[i].to_value("pc") for a, i in enumerate(index)], rtol=1e-9)


def test_vtk_particles(any_ds, tmp_path):
    p = any_ds.particles()
    out, _, data = read_vtk(oz.export.vtk(tmp_path / "p.vtkhdf", p, "mass"))
    assert out.GetNumberOfCells() == out.GetNumberOfPoints() == len(p)
    np.testing.assert_allclose(data["mass"], p.raw("mass"), rtol=1e-6)
    np.testing.assert_allclose(out.GetPoint(7)[0], p.raw("position_x")[7])


def test_vtk_region_across_the_edge_is_in_one_piece(ds, tmp_path):
    cells = ds.cells(ds.sphere([0.0, 0.35, 0.35], 0.2))
    out, *_ = read_vtk(oz.export.vtk(tmp_path / "a.vtkhdf", cells, "density"))
    low, high = np.array(out.GetBounds()).reshape(3, 2).T
    assert np.all(high - low < 0.6) and low[0] < 0 < high[0]
    np.testing.assert_allclose(cell_sizes(out).sum(), cells.raw("volume").sum(), rtol=1e-9)


def test_large_numbers_keep_double_precision(ds, tmp_path):
    cells = ds.cells()
    ds.define("huge", "density * 1e300", replace=True)
    _, data, _ = read_vtk(oz.export.vtk(tmp_path / "a.vtkhdf", cells, ["huge", "density"]))
    assert data["huge"].dtype == np.float64 and data["density"].dtype == np.float32
    np.testing.assert_allclose(data["huge"], cells.raw("huge"))


# -- SKIRT ---------------------------------------------------------------------------


def read_skirt(path):
    """Column titles, units and values, by the rules of SKIRT's TextInFile."""
    titles, rows = [], []
    for line in path.read_text().splitlines():
        if line.startswith("#"):
            found = re.match(r"#\s*column\s*(\d*)\s*:([^()]*)\(([^()]*)\)\s*$", line, re.I)
            if found:
                assert int(found[1]) == len(titles) + 1
                titles.append((found[2].strip(), found[3].strip()))
        elif line.strip():
            rows.append([float(v) for v in line.split()])
    rows = np.array(rows)
    assert rows.shape[1] == len(titles)
    return titles, rows


def test_skirt_medium(ds, tmp_path):
    cells = ds.cells()
    ds.define("t", "pressure / density * m_p / k_B", units="K", replace=True)
    columns = {
        "velocity": "velocity",
        "temperature": "t",
        "mass density": "density",
        "metallicity": "0.1 * x / x",
    }
    titles, rows = read_skirt(oz.export.skirt(tmp_path / "gas.txt", cells, columns, note="hello"))
    names = [f"box {a}{s}" for s in ("min", "max") for a in "xyz"]
    names += ["mass density", "metallicity", "temperature", "velocity x", "velocity y", "velocity z"]
    assert titles == list(zip(names, ["pc"] * 6 + ["Msun/pc3", "1", "K"] + ["km/s"] * 3, strict=True))
    volume = np.prod(rows[:, 3:6] - rows[:, :3], axis=1)
    mass = (cells["density"] * cells["volume"]).sum().to_value("Msun")
    assert (volume * rows[:, 6]).sum() == pytest.approx(mass, rel=1e-6)
    np.testing.assert_allclose(rows[:, 8], cells.raw("t"), rtol=1e-9)
    middle = 0.5 * (rows[:, :3] + rows[:, 3:6])
    expected = (cells["position"] - ds.quantity(ds.center, "code_length")).to_value("pc")
    np.testing.assert_allclose(middle, expected, atol=1e-5)


def test_skirt_source(ds, tmp_path):
    stars = ds.particles()
    columns = {
        "initial mass": "mass",
        "metallicity": "0.02 * mass / mass",
        "age": "1e6 * unit('yr') * mass / mass",
        "covering": ("0.3 * mass / mass", "1"),
        "velocity": "velocity",
    }
    path = oz.export.skirt(tmp_path / "stars.txt", stars, columns, size="0.01 * unit('kpc') * mass / mass")
    titles, rows = read_skirt(path)
    names = [f"position {a}" for a in "xyz"] + ["size h"] + [f"velocity {a}" for a in "xyz"]
    assert [t for t, _ in titles] == [*names, "initial mass", "metallicity", "age", "covering"]
    np.testing.assert_allclose(rows[:, 3], 10)
    np.testing.assert_allclose(rows[:, 7], stars["mass"].to_value("Msun"), rtol=1e-9)
    np.testing.assert_allclose(rows[:, 9], 1e6, rtol=1e-9)


def test_skirt_mistakes(ds, tmp_path):
    cells, stars = ds.cells(), ds.particles()
    skirt = oz.export.skirt
    with pytest.raises(ValueError, match="does not convert"):
        skirt(tmp_path / "a", cells, {"mass density": "pressure"})
    with pytest.raises(ValueError, match="only one"):
        skirt(tmp_path / "a", cells, {"mass density": "density", "mass": "density * volume"})
    with pytest.raises(ValueError, match="size"):
        skirt(tmp_path / "a", stars, {"initial mass": "mass"})
    with pytest.raises(ValueError, match="no standard column"):
        skirt(tmp_path / "a", cells, {"colour": "density"})
    with pytest.raises(ValueError, match="not finite"):
        skirt(tmp_path / "a", cells, {"mass density": "density * sqrt(-x / x)"})
    assert not (tmp_path / "a").exists()
    (tmp_path / "b").write_text("precious")
    with pytest.raises(FileExistsError):
        skirt(tmp_path / "b", cells, {"mass density": "density"})
    assert (tmp_path / "b").read_text() == "precious"


# -- DisPerSE and tables -------------------------------------------------------------


def read_ndfield(path):
    """Header and values, by the rules of DisPerSE's Load_NDfield."""
    raw, records, at = path.read_bytes(), [], 0
    while at < len(raw):
        n = struct.unpack_from("<i", raw, at)[0]
        records.append(raw[at + 4 : at + 4 + n])
        assert struct.unpack_from("<i", raw, at + 4 + n)[0] == n
        at += n + 8
    tag, header, values = records
    assert len(tag) == 16 and tag.rstrip(b"\0") == b"NDFIELD" and len(header) == 652
    ndim, *dims, coordinates, kind = struct.unpack_from("<23i", header, 80)
    x0 = np.frombuffer(header, "<f8", 20, 80 + 92)[:ndim]
    delta = np.frombuffer(header, "<f8", 20, 80 + 92 + 160)[:ndim]
    assert kind == 512 and header[79] == 0
    return dims[:ndim], coordinates, x0, delta, np.frombuffer(values, "<f8")


def test_disperse_grid(any_ds, tmp_path):
    g = any_ds.cells().grid(["density", "pressure"], resolution=10)
    dims, coordinates, x0, delta, v = read_ndfield(
        oz.export.disperse(tmp_path / "g.ND", g, "density", length="kpc")
    )
    ndim = any_ds.meta.ndim
    assert dims == [10] * ndim and coordinates == 0
    np.testing.assert_allclose(x0, 0, atol=1e-12)
    np.testing.assert_allclose(delta, any_ds.quantity(0.7, "code_length").to_value("kpc"))
    index = (2, 4, 9)[:ndim]
    assert v[sum(i * 10**a for a, i in enumerate(index))] == g.data["density"][index]


def test_disperse_particles(ds, tmp_path):
    p = ds.particles()
    dims, coordinates, x0, delta, v = read_ndfield(oz.export.disperse(tmp_path / "p.ND", p, length="kpc"))
    assert dims == [3, len(p), 0] and coordinates == 1
    x = v.reshape(-1, 3)
    np.testing.assert_allclose(x[:, 1], p["position_y"].to_value("kpc"))
    assert np.all(x >= x0) and np.all(x <= x0 + delta)
    some = [oz.export.disperse(tmp_path / f"{i}.ND", p, fraction=0.3) for i in range(2)]
    dims = read_ndfield(some[0])[0]
    assert 0.25 < dims[1] / len(p) < 0.35 and some[0].read_bytes() == some[1].read_bytes()


def test_disperse_text_names_the_columns_first(ds, tmp_path):
    p = ds.particles(region=ds.sphere([0.0, 0.3, 0.3], 0.2))
    lines = (
        oz.export.disperse(tmp_path / "p.txt", p, text=True, length="code_length").read_text().splitlines()
    )
    assert lines[0].strip("# ").split() == ["px", "py", "pz"]
    x = np.array([[float(v) for v in line.split()] for line in lines[1:]])
    assert len(x) == len(p) and np.all(np.linalg.norm(x - [0.0, 0.3, 0.3], axis=1) < 0.2001)


def test_disperse_refuses_gaps(ds, tmp_path):
    g = ds.cells(ds.sphere(ds.center, 0.2)).grid("density", resolution=20)
    with pytest.raises(ValueError, match="empty"):
        oz.export.disperse(tmp_path / "g", g)


def test_text_keeps_whole_numbers(ds, tmp_path):
    p = ds.particles()
    path = oz.export.text(tmp_path / "t.txt", p, {"identity": None, "mass": "Msun", "velocity": "km/s"})
    lines = path.read_text().splitlines()
    assert lines[0] == "# column 1: identity (dimensionless)" and "velocity z (km/s)" in lines[4]
    table = np.loadtxt(path)
    assert np.array_equal([int(line.split()[0]) for line in lines[5:]], p.raw("identity"))
    np.testing.assert_allclose(table[:, 1], p["mass"].to_value("Msun"), rtol=1e-9)


# -- real outputs --------------------------------------------------------------------


@pytest.mark.data
@pytest.mark.parametrize("name", ["levgas_2d", "strom_2d", "sink_3d", "cloud_3d", "gravity_3d"])
def test_real_outputs(name, tmp_path):
    ds = oz.load(dataset(name))
    cells = ds.cells()
    mass = (cells.raw("density").astype(float) * cells.raw("volume")).sum()
    g = cells.grid("density", resolution=100)
    assert total(g, "density") == pytest.approx(mass, rel=1e-11)
    if len(cells) > 3_000_000:
        return
    out, data, _ = read_vtk(oz.export.vtk(tmp_path / "a.vtkhdf", cells, "density"))
    assert out.GetNumberOfCells() == len(cells)
    size = cell_sizes(out)
    np.testing.assert_allclose(size, cells.raw("volume"), rtol=1e-7)
    assert (data["density"].astype(float) * size).sum() == pytest.approx(mass, rel=1e-6)
