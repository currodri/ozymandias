"""The 3D viewer against the ray tracer, the cells themselves and plain geometry."""

import json
from dataclasses import replace

import numpy as np
import pytest
from synthetic import Spec, write_ramses

import ozymandias as oz
from ozymandias.viewer import Look, Path3D, View
from ozymandias.viewer.look import between, load, save

FIELDS = ["density", "velocity_x", "pressure"]
SIZE = (90, 60)
CORNER = View((0.35, 0.35, 0.35), 1.4, (-0.5, 0.8, -0.35), (0, 0, 1))
VIEWS = {
    "corner": CORNER,
    "inside": View((0.2, 0.2, 0.2), 0.05, (0.3, -1, 0.2), (0, 0, 1), 80),
    "along an axis": View((0.351, 0.352, 0.35), 1.1, (0, 0, -1), (0, 1, 0)),
}


@pytest.fixture(autouse=True)
def cache(tmp_path_factory, monkeypatch):
    monkeypatch.setenv("OZY_CACHE_DIR", str(tmp_path_factory.getbasetemp() / "cache"))


@pytest.fixture(scope="module")
def gpu():
    pytest.importorskip("wgpu")
    from ozymandias.viewer.gpu import device

    try:
        return device()
    except RuntimeError as error:
        pytest.skip(str(error))


@pytest.fixture(scope="module", params=["periodic", "walls"])
def folder(request, tmp_path_factory):
    spec = Spec(fields=FIELDS, boxlen=0.7, levelmax=5, boundary=request.param == "walls")
    return write_ramses(tmp_path_factory.mktemp("sim"), spec)[0]


@pytest.fixture
def ds(folder):
    ds = oz.load(folder)
    ds.define("height", "z", units="code_length")
    return ds


@pytest.fixture
def scene(gpu, ds):
    return oz.viewer.Scene(ds, Look("height", log=False, weight_log=False, limits=(0, 0.7), colormap="gray"))


def close(a, b, share=1e-5, odd=0.004):
    """Equal, except for a few rays that graze the edge of a cell."""
    top = np.nanmax(np.abs(b))
    assert np.mean(~np.isclose(a, b, rtol=0, atol=share * top, equal_nan=True)) <= odd


# -- pictures as numbers ------------------------------------------------------------------


@pytest.mark.parametrize("mode", ["column", "max", "mean"])
@pytest.mark.parametrize("name", VIEWS)
def test_modes_agree_with_the_tracer(scene, name, mode):
    scene.look = Look("density", mode=mode, weight="pressure" if mode == "mean" else None)
    ours = scene.numbers(VIEWS[name], SIZE)
    options = {"column": {}, "max": {"operation": "max"}, "mean": {"weight": "pressure"}}[mode]
    theirs = scene.table.trace(VIEWS[name].camera(SIZE), "density", **options)["density"]
    close(ours.to_value(theirs.units), theirs.d)


def test_parallel_view_agrees_with_the_tracer(scene):
    scene.look = Look("density", mode="column")
    view = replace(CORNER, parallel=True)
    ours = scene.numbers(view, SIZE)
    camera = oz.Parallel(los=view.basis[2], up=view.up, width=(view.width, view.width / 1.5), resolution=SIZE)
    theirs = scene.table.trace(camera, "density")["density"]
    close(ours.to_value(theirs.units), theirs.d)


@pytest.mark.parametrize("name", VIEWS)
def test_light_agrees_with_the_tracer(scene, ds, name):
    """Grey levels are the scaled field, so emission and absorption can be written as expressions."""
    scene.look = scene.look.change(curve=((0, 0), (1, 1)), strength=3.0)
    side = {"side": "0.7 code_length"}
    ds.define("kappa", "3 * height / side**2", units="1/code_length", params=side)
    ds.define("shine", "kappa * height / side", units="1/code_length", params=side)
    ours = scene.numbers(VIEWS[name], SIZE)
    theirs = scene.table.radiate(VIEWS[name].camera(SIZE), "shine", "kappa")["shine"].d
    close(ours[..., 0], theirs, 2e-4)
    depth = scene.table.trace(VIEWS[name].camera(SIZE), "kappa")["kappa"].d
    close(ours[..., 3], np.exp(-np.nan_to_num(depth)), 2e-4)


def rays(view, size):
    """Origin and direction of the pixels, (height, width, 3) from the bottom up."""
    half = np.tan(np.radians(view.fov) / 2)
    x = ((np.arange(size[0]) + 0.5) / size[0] * 2 - 1) * half
    y = ((np.arange(size[1]) + 0.5) / size[1] * 2 - 1) * half * size[1] / size[0]
    d = x[None, :, None] * view.basis[0] + y[:, None, None] * view.basis[1] - view.basis[2]
    return view.position, d / np.linalg.norm(d, axis=-1, keepdims=True)


@pytest.mark.parametrize("normal", [(0, 0, 1), (1, -2, 0.5)])
@pytest.mark.parametrize("cut", [True, False])
def test_slice_shows_the_cells_it_passes(scene, normal, cut):
    part = {"normal": normal, "position": 0.05, "opacity": 1.0, "cut": cut}
    scene.look = scene.look.change(strength=0.0, slice=part)
    ours = scene.numbers(CORNER, SIZE)
    start, d = rays(CORNER, SIZE)
    n = np.array(normal) / np.linalg.norm(normal)
    t = (0.35 * n.sum() + 0.05 - start @ n) / (d @ n)
    x = start + t[..., None] * d
    inside = np.all((x > 0) & (x < 0.7), axis=-1) & (t > 0)
    assert inside.sum() > 300
    cells = scene.table
    level, ijk = cells.level, cells.ijk
    want = np.full(inside.shape, np.nan)
    size = 0.7 / 2.0**level
    for p in np.argwhere(inside):
        at = np.all(np.floor(x[tuple(p)] / size[:, None]) == ijk, axis=1)
        want[tuple(p)] = (ijk[at, 2][0] + 0.5) * size[at][0] / 0.7
    close(np.where(inside, ours[..., 0], np.nan), want, 1e-4, 0.01)
    assert np.mean((ours[..., 3] < 0.5) != inside) < 0.005


def test_cut_removes_one_side(scene, ds):
    ds.define("one", "density / density", units="")
    part = {"normal": (1, 2, 0), "position": 0.0}
    scene.look = Look("one", mode="column", log=False, weight_log=False, limits=(0, 2), slice=part)
    ours = scene.numbers(CORNER, SIZE).d
    start, d = rays(CORNER, SIZE)
    t = np.sort([(0 - start) / d, (0.7 - start) / d], axis=0)
    near, far = np.maximum(t[0].max(-1), 0), t[1].min(-1)
    n = np.array([1, 2, 0]) / 5**0.5
    plane = (0.35 * n.sum() - start @ n) / (d @ n)
    far = np.where(d @ n > 0, np.minimum(far, plane), far)
    near = np.where(d @ n < 0, np.maximum(near, plane), near)
    close(ours, np.clip(far - near, 0, None), 1e-5)


def test_surface_is_where_the_value_is_crossed(scene):
    scene.look = scene.look.change(strength=0.0, surface={"value": 0.3, "opacity": 1.0})
    ours = scene.numbers(CORNER, SIZE)
    crossings = scene.table.crossings(CORNER.camera(SIZE))
    z = np.asarray(scene.table["height"])
    want = np.array([len(np.unique(z[crossings[i][0]] < 0.3)) == 2 for i in range(len(crossings))])
    assert 0.05 < want.mean() < 0.95
    assert np.mean((ours[..., 3].ravel() < 0.5) != want) < 0.004


def test_detail_keeps_the_sum(scene):
    scene.look = Look("density", mode="column", weight_log=False)
    view = replace(View((0.35, 0.35, 0.35), 1.2, (0, 0, -1), (0, 1, 0)), parallel=True)
    exact = scene.numbers(view, (64, 64)).d
    coarse = scene.numbers(view, (64, 64), detail=12).d
    assert not np.allclose(exact, coarse, rtol=1e-6)
    assert np.isclose(exact.sum(), coarse.sum(), rtol=1e-5)
    assert np.allclose(exact, coarse, rtol=0.05, atol=1e-6)


def test_region_shows_only_its_cells(gpu, ds):
    region = ds.box((0.2, 0.2, 0.2), 0.2)
    scene = oz.viewer.Scene(ds, Look("density", mode="column"), region=region)
    assert np.isclose(scene.width, 0.2)
    ours = scene.numbers(CORNER, SIZE)
    assert len(scene.table) < len(ds.cells())
    theirs = scene.table.trace(CORNER.camera(SIZE), "density")["density"]
    close(ours.to_value(theirs.units), theirs.d)


# -- points -----------------------------------------------------------------------------------


@pytest.mark.parametrize("parallel", [False, True])
def test_points_are_in_their_place(scene, parallel):
    view = replace(CORNER, parallel=parallel)
    x = np.array([[0.1, 0.6, 0.3], [0.65, 0.2, 0.5], [np.nan, 0, 0]])
    scene.look = scene.look.change(strength=0.0, box=False)
    scene.add_points("p", x, "red", size=5)
    picture = scene.image(view, (300, 200), samples=1)
    seen = np.argwhere(picture[..., 0] > 128)
    assert 30 < len(seen) < 50 and picture[..., 1:].max() == 0
    away = x[:2] - view.position
    depth = np.full(2, view.distance) if parallel else -away @ view.basis[2]
    half = depth * np.tan(np.radians(20))
    column = (away @ view.basis[0] / half + 1) * 150
    row = 100 - away @ view.basis[1] / half * 150
    for c, r in zip(column, row, strict=True):
        near = np.hypot(seen[:, 1] + 0.5 - c, seen[:, 0] + 0.5 - r) < 6
        assert near.sum() >= 15
        assert np.allclose(seen[near].mean(0) + 0.5, (r, c), atol=0.6)
    scene.show_points("p", False)
    assert scene.image(view, (300, 200), samples=1).max() == 0


def test_gas_hides_what_is_behind_it(scene):
    scene.look = scene.look.change(curve=((0, 1), (1, 1)), strength=1e4, colormap="Blues_r", box=False)
    view = View((0.35, 0.35, 0.35), 2, (0, 0, -1), (0, 1, 0))
    scene.add_points("behind", [[0.35, 0.35, 0.01]], "red", 9)
    middle = scene.image(view, (60, 60), 1)[25:35, 25:35]
    assert not np.any((middle[..., 0] > 200) & (middle[..., 1] < 50))
    scene.add_points("front", [[0.35, 0.35, 0.7 - 1e-8]], "red", 9)
    middle = scene.image(view, (60, 60), 1)[25:35, 25:35]
    assert np.any((middle[..., 0] > 200) & (middle[..., 1] < 50))


def test_particles(scene):
    kind = next(k for k in scene.ds.particle_types if len(scene.ds.particles(k)))
    assert 0 < scene.add_particles(kind, by="mass", most=20) <= 20


# -- the look ----------------------------------------------------------------------------------


def test_look_changes_without_new_data(scene):
    scene.image(size=(32, 32), samples=1)
    before = scene._pair
    scene.look = scene.look.change(limits=(0.1, 0.5), colormap="magma", strength=2.0)
    assert scene._pair is before and scene.limits == ((0.1, 0.5), (0.1, 0.5))
    scene.look = scene.look.change(limits=None, log=True, weight_log=True)
    low, high = scene.limits[0]
    assert 0 < low < high <= 0.7
    fresh = oz.viewer.Scene(scene.ds, scene.look)
    fresh._ready()
    assert np.allclose(fresh.limits, scene.limits)
    scene.look = scene.look.change(field="density")
    assert scene.limits[0][0] > 900


@pytest.mark.parametrize(
    "wrong",
    [
        dict(mode="fog"),
        dict(limits=(2, 1)),
        dict(limits=(-1, 1)),
        dict(curve=((0.5, 0), (0.1, 1))),
        dict(slice={"axis": 1}),
        dict(surface={"opacity": 1}),
        dict(strength=-1),
    ],
)
def test_wrong_looks_are_refused(wrong):
    with pytest.raises(ValueError):
        Look("density", **wrong)


def test_only_3d(gpu, tmp_path):
    flat = oz.load(write_ramses(tmp_path, Spec(ndim=2, fields=FIELDS))[0])
    with pytest.raises(ValueError, match="3D"):
        oz.viewer.Scene(flat)


# -- cameras -------------------------------------------------------------------------------------


def test_turning_goes_round():
    v = CORNER.turned(0.3, 0)
    assert np.isclose(np.linalg.norm(v.position - v.target), 1.4)
    assert (v.position - CORNER.position) @ CORNER.basis[0] > 0  # to the right
    up = CORNER.turned(0, 0.2)
    assert (up.position - CORNER.position) @ CORNER.basis[1] > 0
    for _ in range(4):
        v = v.turned(np.pi / 2, 0, (0, 0, 1))
    assert np.allclose(v.basis, CORNER.turned(0.3, 0).basis)
    steep = CORNER.turned(0, 9, (0, 0, 1))
    assert 0.999 < steep.basis[2][2] < 1  # stops short of the pole


def test_paths_pass_their_views(tmp_path):
    a = CORNER
    b = View((0.1, 0.2, 0.3), 0.1, (1, 0.2, 0), (0, 0, 1), 60)
    for s, v in ((0, a), (1, b)):
        got = between(a, b, s)
        assert np.allclose(got.basis, v.basis) and np.isclose(got.distance, v.distance)
        assert np.allclose(got.target, v.target) and np.isclose(got.fov, v.fov)
    assert np.isclose(between(a, b, 0.5).distance, (1.4 * 0.1) ** 0.5)
    opposite = replace(a, towards=tuple(-np.array(a.towards)))
    assert np.allclose(between(a, opposite, 1).basis[2], opposite.basis[2])
    path = Path3D().add(a).add(b, 2.0).add(a, 4.0)
    assert path.length == 6
    assert np.allclose(path.at(2.0).target, b.target) and np.allclose(path.at(99).target, a.target)
    turn = Path3D.around(a, (0, 0, 1), 8.0)
    assert turn.length == 8 and np.allclose(turn.at(8).basis, a.basis)
    assert np.allclose(turn.at(4).basis[2][:2], -a.basis[2][:2])
    look = Look("a*b", weight="c", limits=(1, 2), slice={"normal": np.array([0, 0, 1.0])})
    save(tmp_path / "x.json", look, b, path)
    look2, view2, path2 = load(tmp_path / "x.json")
    assert view2 == b and path2.views == path.views and path2.seconds == path.seconds
    assert look2.slice == {"normal": (0.0, 0.0, 1.0)} and look2.change(slice=None) == look.change(slice=None)
    data = json.loads((tmp_path / "x.json").read_text())
    data["look"]["colour"] = 1
    (tmp_path / "x.json").write_text(json.dumps(data))
    with pytest.raises(ValueError, match="colour"):
        load(tmp_path / "x.json")


# -- files, commands and the window ---------------------------------------------------------------


def test_files_and_command(scene, folder, tmp_path, capsys):
    import matplotlib.image

    from ozymandias.cli import main

    picture = scene.image(size=(64, 48), samples=2)
    scene.save(tmp_path / "a.png", size=(64, 48), samples=2)
    back = matplotlib.image.imread(tmp_path / "a.png")
    assert np.allclose(back[..., :3] * 255, picture, atol=0.6)
    scene.flight = Path3D.around(scene.view, (0, 0, 1), 0.2)
    scene.save(tmp_path / "a.json")
    with pytest.raises(ValueError):
        scene.save(tmp_path / "a.gif")
    out = [f"--picture={tmp_path / 'b.png'}", f"--movie={tmp_path / 'b.mp4'}", "--size=64x48"]
    fields = tmp_path / "f.toml"
    fields.write_text('[fields.height]\nexpr = "z"\nunits = "code_length"\n')
    assert not main(["view", str(folder), "--open", str(tmp_path / "a.json"), "--fields", str(fields), *out])
    assert "b.mp4" in capsys.readouterr().out
    assert (tmp_path / "b.mp4").stat().st_size > 500
    again = matplotlib.image.imread(tmp_path / "b.png")
    assert again.shape[:2] == (48, 64) and np.abs(again[..., :3] - back[..., :3]).mean() < 0.02


@pytest.fixture
def window(gpu, ds):
    pytest.importorskip("imgui_bundle")
    from rendercanvas.offscreen import RenderCanvas

    from ozymandias.viewer.window import Window

    w = Window(oz.viewer.Scene(ds), RenderCanvas(size=(640, 480), pixel_ratio=1))
    settle(w)
    return w


def settle(w):
    """Draw until all is read and the averaging is over."""
    from ozymandias.viewer.window import STILL

    for _ in range(3000):
        picture = np.asarray(w.canvas.draw())
        if w.job:
            w.job.join()
        elif not w.levels and w.frames >= STILL:
            return picture
    raise AssertionError("the window never came to rest")


def send(w, kind, **event):
    w.canvas.submit_event({"event_type": kind, "modifiers": (), **event})
    w.canvas._process_events()
    w.canvas.draw()


def test_window_reads_and_answers(window):
    w, s = window, window.scene
    assert len(s.table) == len(s.ds.cells()) and not w.error
    w.shown = False
    picture = settle(w)[..., :3]
    assert picture.max() > 60
    view = s.view
    send(w, "pointer_down", x=450, y=200, button=1)
    send(w, "pointer_move", x=500, y=200, button=0)
    send(w, "pointer_up", x=500, y=200, button=1)
    # the scene follows the mouse: the camera goes the other way
    assert (s.view.position - view.position) @ view.basis[0] < 0
    send(w, "pointer_down", x=450, y=200, button=2)
    send(w, "pointer_move", x=514, y=200, button=0)
    send(w, "pointer_up", x=514, y=200, button=2)
    assert not np.allclose(s.view.target, view.target)
    before = s.view.distance
    send(w, "wheel", x=450, y=200, dx=0, dy=-100)
    assert s.view.distance < before
    send(w, "key_down", key="r")
    assert s.view == view
    send(w, "double_click", x=320, y=240, button=1)  # the panel is hidden
    assert np.linalg.norm(np.cross(np.subtract(s.view.target, view.position), view.basis[2])) < 1e-6
    send(w, "key_down", key="c")
    top = np.asarray(s.table["density"]).argmax()
    assert np.allclose(s.view.target, np.asarray(s.table["position"])[top])
    send(w, "key_down", key="2")
    settle(w)
    assert s.look.mode == "max" and not w.error


def test_window_changes_the_look(window):
    w, s = window, window.scene
    w._try(field="pressure")
    settle(w)
    assert s.look.field == "pressure" and s._pair[0].units and not w.error
    w._try(field="nothing_like_this")
    settle(w)
    assert "nothing_like_this" in w.error and w.look.field == "pressure"
    w._try(limits=(3, 1))
    assert "limits" in w.error
    w._try(slice={"normal": (0, 0, 1)}, surface={"value": 3050.0})
    s.add_points("p", [[0.3, 0.3, 0.3]])
    settle(w)
    assert s.look.slice and not w.error
    send(w, "key_down", key="k")
    s.view = s.view.zoomed(3)
    send(w, "key_down", key="k")
    assert len(s.flight.views) == 2
    send(w, "key_down", key=" ")
    assert w.playing is not None
    w.playing -= 100
    settle(w)
    assert w.playing is None and s.view == s.flight.views[-1]


def test_every_part_of_the_panel(window, monkeypatch):
    from imgui_bundle import imgui

    w, s = window, window.scene
    monkeypatch.setattr(imgui, "collapsing_header", lambda *a: True)
    box = {}
    button = imgui.invisible_button

    def remember(name, size, flags):
        corner = imgui.get_cursor_screen_pos()
        box[name] = corner.x, corner.y, *size
        return button(name, size, flags)

    monkeypatch.setattr(imgui, "invisible_button", remember)
    s.add_points("p", [[0.3, 0.3, 0.3]])
    s.flight = Path3D.around(s.view)
    w._try(slice={"normal": (0, 0, 1)}, surface={"value": 1030.0}, weight="pressure", weight_log=False)
    settle(w)
    assert not w.error
    x, y, width, height = box["curve"]
    n = len(w.look.curve)

    def mouse(kind, a, b, button=0):
        send(w, kind, x=x + a * width, y=y + (1 - b) * height, button=button)

    mouse("pointer_move", 0.5, 0.8)
    mouse("pointer_down", 0.5, 0.8, 1)
    assert len(w.look.curve) == n + 1
    mouse("pointer_move", 0.6, 0.3)
    mouse("pointer_up", 0.6, 0.3, 1)
    settle(w)
    assert np.isclose(w.look.curve, (0.6, 0.3), atol=0.02).all(axis=1).any()
    assert s.look is w.look and s.view == w.home  # the mouse did not turn the scene
    mouse("pointer_down", 0.6, 0.3, 2)
    mouse("pointer_up", 0.6, 0.3, 2)
    assert len(w.look.curve) == n


@pytest.mark.data
@pytest.mark.parametrize("name", ["cloud_3d", "sink_3d", "amr_3d"])
def test_real_outputs_agree_with_the_tracer(gpu, name):
    from test_real import dataset

    scene = oz.viewer.Scene(oz.load(dataset(name)))
    scene.image(size=(64, 48), samples=1)
    top = scene.table.raw("position")[np.argmax(np.asarray(scene.table["density"]))]
    near = replace(scene.view, target=tuple(top.tolist()), distance=0.2 * scene.width)
    for view in (scene.view, near):
        for mode, options in (("column", {}), ("max", {"operation": "max"})):
            scene.look = Look("density", mode=mode)
            ours = scene.numbers(view, (150, 100))
            theirs = scene.table.trace(view.camera((150, 100)), "density", **options)["density"]
            close(ours.to_value(theirs.units), theirs.d, 2e-5, 0.002)


def test_missing_library_is_explained(monkeypatch):
    import sys

    monkeypatch.setitem(sys.modules, "ozymandias.viewer.scene", None)
    monkeypatch.delitem(sys.modules, "ozymandias.viewer.scene")
    monkeypatch.delitem(sys.modules, "ozymandias.viewer.gpu", raising=False)
    monkeypatch.setitem(sys.modules, "wgpu", None)
    with pytest.raises(ImportError, match=r"ozymandias-ramses\[viewer\]"):
        oz.viewer.Scene  # noqa: B018
