"""Flights through one output."""

import json
import subprocess

import numpy as np
import pytest
from synthetic import Spec, write_ramses

import ozymandias as oz
from ozymandias.cli import main
from ozymandias.movies import Flight, Panel, fly_through, make_movie
from ozymandias.movies import flight as module
from ozymandias.movies.flight import place
from ozymandias.movies.render import ffmpeg

needs_ffmpeg = pytest.mark.skipif(ffmpeg() is None, reason="no ffmpeg")
SMALL = dict(resolution=(32, 18), backend="cpu", samples=1)
START, END, CORE = (0.1, 0.15, 0.9), (0.45, 0.4, 0.55), (0.6, 0.5, 0.4)


@pytest.fixture(scope="module")
def output(tmp_path_factory):
    units = (3.0856775814913673e18, 1.66e-24, 3.15576e13)
    return write_ramses(tmp_path_factory.mktemp("sim"), Spec(units=units))[0]


@pytest.fixture(scope="module")
def ds(output):
    return oz.load(output)


def places(flight):
    return np.array([c.position for c in flight.cameras])


def test_goes_from_start_to_end_looking_at_the_target(ds):
    f = Flight(ds, [START, END], "density", look_at=CORE, seconds=2, fps=10, **SMALL)
    x = places(f)
    assert len(f) == 20
    np.testing.assert_allclose(x[[0, -1]], [START, END], atol=1e-12)
    for p, camera, d in zip(x, f.cameras, f.distances, strict=True):
        np.testing.assert_allclose(p + d * np.array(camera.towards), CORE, atol=1e-12)
    steps = np.linalg.norm(np.diff(x, axis=0), axis=1)
    assert steps[0] < 0.3 * steps[10] and steps[-1] < 0.3 * steps[10]
    even = Flight(ds, [START, END], "density", look_at=CORE, seconds=2, fps=10, pace="even", **SMALL)
    steps = np.diff(places(even), axis=0)
    np.testing.assert_allclose(steps, np.tile(np.subtract(END, START) / 19, (19, 1)), atol=1e-6)


def test_ahead_and_through_points(ds):
    f = Flight(ds, [START, END], "density", seconds=1, fps=10, **SMALL)
    ahead = np.subtract(END, START) / np.linalg.norm(np.subtract(END, START))
    np.testing.assert_allclose([c.towards for c in f.cameras], np.broadcast_to(ahead, (10, 3)), atol=1e-12)
    between = (0.3, 0.1, 0.8)
    f = Flight(ds, [START, between, END], "density", seconds=20, fps=20, pace="even", **SMALL)
    x = places(f)
    assert np.linalg.norm(x - between, axis=1).min() < 2e-3
    steps = np.linalg.norm(np.diff(x, axis=0), axis=1)
    np.testing.assert_allclose(steps, steps.mean(), rtol=1e-3)
    move = np.diff(x, axis=0)[200] / steps[200]
    np.testing.assert_allclose(f.cameras[200].towards, move, atol=0.01)


def test_zoom_changes_the_distance_by_equal_factors(ds):
    toward = np.subtract(START, CORE)
    f = Flight(ds, [START, CORE + 0.01 * toward], "density", look_at=CORE, seconds=1, fps=21, pace="zoom",
               **SMALL)  # fmt: skip
    assert f.distances[10] == pytest.approx(0.1 * f.distances[0], rel=1e-3)
    np.testing.assert_allclose(f.distances[4] * f.distances[16], f.distances[10] ** 2, rtol=1e-3)


def test_a_turn_on_the_spot(ds):
    f = Flight(ds, [START, START], "density", look_at=[(0.9, 0.2, 0.8), CORE], seconds=1, fps=20, **SMALL)
    np.testing.assert_allclose(places(f), np.broadcast_to(START, (20, 3)))
    a, b = f.cameras[0].towards, f.cameras[-1].towards
    assert np.dot(a, b) < 0.95
    np.testing.assert_allclose(np.cross(b, np.subtract(CORE, START)), 0, atol=1e-12)


def test_looks_at_each_target_when_its_point_is_reached(ds):
    way = [START, (0.2, 0.2, 0.8), (0.5, 0.3, 0.6), END]
    other = (0.9, 0.9, 0.2)
    f = Flight(
        ds, way, "density", look_at=[CORE, CORE, other, other], seconds=20, fps=20, pace="even", **SMALL
    )
    x = places(f)
    seen = x + np.array(f.distances)[:, None] * np.array([c.towards for c in f.cameras])
    reached = [int(np.linalg.norm(x - p, axis=1).argmin()) for p in way]
    np.testing.assert_allclose(seen[: reached[1]], np.tile(CORE, (reached[1], 1)), atol=1e-9)
    np.testing.assert_allclose(seen[reached[2] + 1 :], np.tile(other, (399 - reached[2], 1)), atol=1e-9)


def test_frames_are_what_the_rays_give(ds):
    cells = ds.cells()
    methods = {"density": "column", "pressure": "mean", "norm(velocity)": "max", "density**2": "light"}
    dust = "density / code_density / code_length"
    try:
        cells[dust]
    except Exception:
        dust = "density * 1e-1 * unit('cm**2/g')"
    f = Flight(cells, [START, END], list(methods), methods, "density", dust, look_at=CORE, seconds=1, fps=4,
               **SMALL)  # fmt: skip
    frame, camera = f[2], f.cameras[2]
    want = cells.trace(camera, "density")["density"]
    np.testing.assert_array_equal(frame["density"].d, want.d)
    assert frame["density"].units == want.units
    mean = cells.trace(camera, "pressure", weight="density")["pressure"]
    np.testing.assert_array_equal(frame["pressure"].d, mean.d)
    top = cells.trace(camera, "norm(velocity)", operation="max")["norm(velocity)"]
    np.testing.assert_array_equal(frame["norm(velocity)"].d, top.d)
    light = cells.radiate(camera, "density**2", dust)["density**2"]
    np.testing.assert_array_equal(frame["density**2"].d, light.d)


def test_lengths_hold_at_the_target(ds, monkeypatch):
    """A sink beside the target appears where the scale of the image says; one behind the camera does not."""
    f = Flight(ds, [START, END], "density", look_at=CORE, seconds=1, fps=4, **SMALL)
    right, up, back = f.bases[1]
    x = np.array([CORE + 0.02 * right - 0.01 * up, np.array(f.cameras[1].position) + 0.1 * back])
    monkeypatch.setattr(module, "sinks_of", lambda ds: (x, np.array([5.0, 6.0])))
    np.testing.assert_allclose(f[1].sinks(), [[0.02, -0.01, 5.0]], atol=1e-12)
    assert f[1].widths[0] == pytest.approx(2 * f.distances[1] * np.tan(np.radians(30)))


@pytest.mark.parametrize("change, words", [
    (dict(path=[START]), "at least two"),
    (dict(path=[START, START]), "same place"),
    (dict(path=[START, START], look_at=CORE), "would not move"),
    (dict(path=[START, START, END]), "two points in a row"),
    (dict(look_at=END), "reach the point"),
    (dict(path=[(0.2, 0.5, 0.5), (0.8, 0.5, 0.5)], look_at=(0.5, 0.501, 0.5)), "would turn by"),
    (dict(look_at=[CORE, CORE, CORE]), "look_at is one position"),
    (dict(pace="zoom"), "needs look_at"),
    (dict(pace="fast"), "pace is one of"),
    (dict(method="mean"), "needs its weight"),
    (dict(method="light"), "needs its absorption"),
    (dict(method="sum"), "method is one of"),
    (dict(method={"pressure": "max"}), "no panel shows pressure"),
    (dict(fps=0), "positive"),
], ids=lambda v: v if isinstance(v, str) else "")  # fmt: skip
def test_mistakes(ds, change, words):
    with pytest.raises(ValueError, match=words):
        Flight(ds, **{"path": [START, END], "fields": "density"} | SMALL | change)


def test_places(ds):
    cells = ds.cells()
    np.testing.assert_allclose(place(cells, "0.1,-0.2,3"), [0.1, -0.2, 3])
    np.testing.assert_allclose(place(cells, "0.1,0.2,0.3 pc"), ds.length(((0.1, 0.2, 0.3), "pc")))
    row = int(np.argmax(cells["density"]))
    np.testing.assert_allclose(place(cells, "max:density"), [cells[a].d[row] for a in "xyz"])
    for text in ("1,2", "here", "1,2,x"):
        with pytest.raises(ValueError, match="a position is"):
            place(cells, text)


def size_of(film):
    text = subprocess.run([ffmpeg(), "-i", str(film)], capture_output=True, text=True).stderr
    return next(line for line in text.splitlines() if "Video:" in line)


@needs_ffmpeg
def test_films(ds, tmp_path):
    options = dict(look_at=CORE, seconds=0.5, fps=8, processes=1, backend="cpu", samples=1)
    film = fly_through(ds, [START, END], "density", tmp_path / "a.mp4", resolution=(320, 180),
                       frames=tmp_path / "f", **options)  # fmt: skip
    assert "320x180" in size_of(film) and "8 fps" in size_of(film)
    assert len(list((tmp_path / "f").glob("frame_*.png"))) == 4
    panels = [Panel("density"), Panel("pressure", colormap="viridis")]
    film = fly_through(ds, [START, END], panels, tmp_path / "b.mp4", resolution=(200, 100), quality=40,
                       method={"pressure": "max"}, **options)  # fmt: skip
    assert "400x100" in size_of(film)
    with pytest.raises(ValueError, match="streamlines"):
        fly_through(ds, [START, END], Panel("density", streamlines=("a", "b")), "c.mp4")
    flights = {w: Flight(ds, [START, END], "density", look_at=CORE, seconds=0.5, fps=8, fov=v, **SMALL)
               for w, v in (("wide", 80), ("narrow", 30))}  # fmt: skip
    make_movie(flights, "density", tmp_path / "d.mp4", processes=1)


@needs_ffmpeg
def test_command_and_path_of_the_viewer(ds, output, tmp_path, capsys):
    from ozymandias.viewer.look import Look, Path3D, View, save

    out = tmp_path / "x.mp4"
    common = ["--panel", "density", "--size", "64x36", "--fps", "8", "--backend", "cpu", "-o", str(out)]
    more = ["--seconds", "0.5", "--option", "processes=1"]
    way = ["--from=0.1,0.15,0.9", "--to", "0.45,0.4,0.55", "--via", "0.2,0.3,0.7", "--look-at", "max:density"]
    main(["fly", str(output), *way, *common, *more, "--method", "max"])
    assert "wrote" in capsys.readouterr().out and "64x36" in size_of(out)

    path = Path3D().add(View(CORE, 0.5, (0, 1, 0), (0, 0, 1))).add(View(CORE, 0.2, (1, 1, 0), (0, 0, 1)), 1.0)
    save(tmp_path / "path.json", Look(), flight=path)
    json.loads((tmp_path / "path.json").read_text())
    main(["fly", str(output), "--path", str(tmp_path / "path.json"), *common, *more])
    f = Flight(ds, path, "density", fps=8, **SMALL)
    assert len(f) == 8 and f.distances[0] == pytest.approx(0.5) and f.distances[-1] == pytest.approx(0.2)
    np.testing.assert_allclose(f.cameras[0].position, path.at(0).position)
    with pytest.raises(ValueError, match="own look_at"):
        Flight(ds, path, "density", look_at=CORE)
    for bad in (["--from", "0,0,0"], [], [*way, "--path", "x"]):
        with pytest.raises(SystemExit, match="ozy: "):
            main(["fly", str(output), *bad, *common])
