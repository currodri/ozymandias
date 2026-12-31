"""Pictures: which map each panel shows, colours, and what is written on them."""

import numpy as np
import pytest

import ozymandias as oz

matplotlib = pytest.importorskip("matplotlib")
pytest.importorskip("matplotlib.pyplot")
matplotlib.use("Agg")

from ozymandias import samples  # noqa: E402
from ozymandias.fields.registry import MissingField  # noqa: E402
from ozymandias.plots import _apart, brightness, ink_on, number_text, ticks, unit_text  # noqa: E402


@pytest.fixture(scope="module")
def ds(tmp_path_factory):
    ds = oz.load(samples.write("galaxy", tmp_path_factory.mktemp("picture")))
    ds.define("n_H", "0.76 * density / m_p", "cm**-3")
    return ds


@pytest.fixture(scope="module")
def rows(ds):
    gas = ds.cells(ds.sphere(ds.center, (12, "kpc")))
    out = []
    for los, width in (("faceon", (20, 20)), ("edgeon", (20, 10))):
        view = dict(los=los, width=(width, "kpc"), resolution=40)
        out.append([gas.project("n_H", **view), gas.project(["n_H", "velocity_x"], weight="density", **view)])
    return out


@pytest.fixture(autouse=True)
def close():
    yield
    matplotlib.pyplot.close("all")


def same(image, values):
    """Zero is drawn in the lowest colour of a logarithmic scale."""
    seen = values > 0
    np.testing.assert_allclose(np.asarray(image.get_array())[seen], values[seen], rtol=1e-6)


def texts(ax):
    return [t.get_text() for t in ax.texts]


def test_rows_share_colours_and_bars(rows):
    fig = oz.picture(rows, ["gas [cm**-2]=n_H", "velocity_x:RdBu_r:lin"], labels=["face-on", "edge-on"])
    top, bottom = fig.axes[:2], fig.axes[2:]
    assert len(bottom) == 2
    for a, b in zip(top, bottom, strict=True):
        assert a.images[0].get_clim() == b.images[0].get_clim()
        assert len(a.child_axes) == 1 and not b.child_axes
        assert a.get_position().height == pytest.approx(2 * b.get_position().height)
    assert texts(top[0]) == ["gas [cm⁻²]", "t = 8 Gyr", "5 kpc"]
    assert texts(top[1])[1:] == ["face-on"]
    assert texts(bottom[0]) == [] and texts(bottom[1]) == ["edge-on"]  # the same moment and scale
    low, high = top[1].images[0].get_clim()
    assert low == -high


def test_units_of_what_is_drawn(rows):
    column = rows[0][0]
    image = oz.picture(column).axes[0].images[0]  # no unit asked: cgs
    same(image, column["n_H"].to_value("cm**-2"))
    panel = oz.Panel("n_H * 2", "twice", "pc/cm**3", limits=(1, 100))
    fig = oz.picture(column, panel)
    same(fig.axes[0].images[0], 2 * column["n_H"].to_value("pc/cm**3"))
    assert "twice [pc cm⁻³]" in texts(fig.axes[0])


def test_same_field_in_two_maps(rows):
    fig = oz.picture([rows[0]])
    first, second, third = (ax.images[0] for ax in fig.axes)
    same(first, rows[0][0]["n_H"].to_value("cm**-2"))
    same(second, np.nan_to_num(rows[0][1]["n_H"].to_value("cm**-3")))
    assert third.get_array().min() < 0


def test_wrapped_panels_have_a_bar_each(rows):
    fig = oz.picture([rows[0]], columns=2, clock="none", scale_bar=(2, "kpc"))
    assert [len(ax.child_axes) for ax in fig.axes] == [1, 1, 1]
    assert "2 kpc" in texts(fig.axes[0]) and len(texts(fig.axes[1])) == 1
    line = fig.axes[0].lines[0].get_xdata()
    assert line[1] - line[0] == pytest.approx(0.1)  # of 20 kpc


def test_circles(ds, rows):
    away = ds.center + np.array([3.0, 0, 0])
    marks = [(5, "kpc"), {"radius": (1, "kpc"), "center": away, "edgecolor": "red"}]
    fig = oz.picture([r[0] for r in rows], circles=marks)
    big, small = fig.axes[0].patches
    kpc = float(ds.length((1, "kpc")))
    assert big.get_radius() == pytest.approx(5 * kpc) and big.center == pytest.approx((0, 0))
    expected = rows[0][0].basis[:2] @ (away - np.asarray(rows[0][0].center))
    assert small.center == pytest.approx(expected) and np.linalg.norm(expected) == pytest.approx(3.0)


def test_perspective_and_what_cannot_be_drawn(ds, rows):
    camera = oz.Perspective(ds.center + np.array([9.0, 0, 1]), towards=(-1, 0, 0), resolution=(30, 20))
    view = ds.cells().trace(camera, "n_H")
    fig = oz.picture(view)
    assert texts(fig.axes[0])[1:] == ["t = 8 Gyr"]  # nothing has one scale in perspective
    with pytest.raises(ValueError, match="perspective"):
        oz.picture(view, circles=(1, "kpc"))
    with pytest.raises(ValueError, match="whole sky"):
        oz.picture(ds.cells().trace(oz.Healpix(2, position=ds.center), "n_H"))
    with pytest.raises(ValueError, match="labels"):
        oz.picture(rows, "n_H", labels=["one"])
    with pytest.raises(MissingField):
        oz.picture(rows[0][0], "nothing")


def test_redshift(rows):
    from dataclasses import replace

    later = replace(rows[0][0], when={"time": 6.6e16, "redshift": 3.154})
    assert "z = 3.15" in texts(oz.picture(later).axes[0])
    assert any("Gyr" in t for t in texts(oz.picture(later, clock="time").axes[0]))
    fig = oz.picture([later, rows[0][0]])
    assert "t = 8 Gyr" in texts(fig.axes[1])  # rows of different times say so


def test_three_fields_make_one_image(rows):
    panel = oz.Panel(("n_H", "n_H", "n_H"), "a, b, c")
    ax = oz.picture(rows[0][0], panel).axes[0]
    assert ax.images[0].get_array().shape == (40, 40, 3) and texts(ax)[:3] == ["a", "b", "c"]
    assert not ax.child_axes


def test_numbers_in_the_bar():
    assert [w for _, w in ticks("log", 1e19, 1e23, 2.6)] == ["10²⁰", "10²¹", "10²²"]
    assert [v for v, _ in ticks("linear", -200, 200, 2.6)] == [-100, 0, 100]
    for low, high in ((1.1, 1.3), (3e4, 5e4), (1e-30, 1e10), (2e-16, 7e-14), (1.0, 9.0)):
        for scale in ("log", "linear"):
            found = ticks(scale, low, high, 2.6)
            assert 1 <= len(found) <= 7 and all(low <= v <= high for v, _ in found)
    assert number_text(2e18) == "2×10¹⁸" and number_text(0.01) == "0.01" and number_text(1000.0) == "1000"


@pytest.mark.parametrize(
    "unit, text",
    [("erg/cm**3", "erg cm⁻³"), ("cm**(-2)", "cm⁻²"), ("Msun/pc**2", "M⊙ pc⁻²"),
     ("1/cm", "cm⁻¹"), ("g*cm/s**2", "g cm s⁻²"), ("(a+b)**2", "(a+b)**2")],
)  # fmt: skip
def test_units_as_text(unit, text):
    assert unit_text(unit) == text


def test_time_is_stored_with_a_map(rows, tmp_path):
    store = oz.Store(tmp_path / "maps.h5")
    store.save("map", rows[0][0])
    assert (
        store["map"].when
        == rows[0][0].when
        == {"time": pytest.approx(8 * 3.15576e16, rel=1e-3), "redshift": None}
    )


def test_text_is_dark_on_bright_images_and_has_no_outline(rows):
    from dataclasses import replace

    for value, ink in ((1.0, "white"), (99.0, "#14110f")):
        flat = replace(rows[0][0], data={"n_H": np.full((40, 40), value)}, units={"n_H": "cm**-2"})
        ax = oz.picture(flat, "n_H:magma:lin:0:100").axes[0]
        assert {t.get_color() for t in ax.texts} == {ink} and not any(t.get_path_effects() for t in ax.texts)
    assert ink_on(brightness([[1, 1, 1]])) != ink_on(brightness([[0, 0, 0]]))


def test_style_and_plots(caplog):
    plt = matplotlib.pyplot
    before = dict(matplotlib.rcParams)
    with plt.rc_context():
        oz.use_style()
        fig, (a, b) = plt.subplots(1, 2, figsize=(8, 3))
        for y in (1.0, 1.01, 5.0):
            a.plot([1, 2], [1, y], label=f"to {y}")
        a.plot([1, 2], [3, 3])  # no label
        names = oz.label_lines(a)
        assert [n.get_text() for n in names] == ["to 1.0", "to 1.01", "to 5.0"]
        image = b.imshow(np.geomspace(1, 1e4, 16).reshape(4, 4), norm=matplotlib.colors.LogNorm())
        bar = oz.colorbar(image, "mass [M⊙]")
        assert [t.get_text() for t in bar.texts] == ["10", "100", "1000"]
        fig.canvas.draw()
        first, second = (n.get_window_extent() for n in names[:2])
        assert first.y1 <= second.y0 + 1  # names do not overlap
        assert "FiraSans" in matplotlib.font_manager.findfont("Fira Sans")
    assert dict(matplotlib.rcParams) == before
    assert not caplog.records  # Matplotlib found every font
    np.testing.assert_allclose(_apart(np.array([0.0, 0.0, 9.0]), 2.0), [-1, 1, 9])


def test_scale_without_units(tmp_path):
    """Tests in code units have no astronomical scale."""
    ds = oz.load(samples.write("vortex", tmp_path))
    ax = oz.picture(ds.cells().project(["density", "level"], resolution=32), size=3).axes[0]
    assert "0.2" in texts(ax)
