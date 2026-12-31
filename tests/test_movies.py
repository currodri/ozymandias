import json
import os
import struct
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest
from synthetic import Spec, write_ramses

import ozymandias as oz
from ozymandias.cli import main
from ozymandias.fields.registry import MissingField
from ozymandias.movies import MovieMaps, Panel, Snapshots, make_movie, read_map
from ozymandias.movies.camera import MovieCamera, _values
from ozymandias.movies.figure import images, round_length, time_unit
from ozymandias.movies.render import _moments, _smooth, ffmpeg
from ozymandias.movies.settings import from_settings

UNIT_L, UNIT_D, UNIT_T = 3.0856775814913673e18, 1.66e-24, 3.15576e13  # pc, about 1 / cm3, Myr
NAMELIST = """&MOVIE_PARAMS
movie=.true.
proj_axis='zxy'
tendmov=10.
xcentre_frame=1.0,0.1,0.,0., 0.,0.,0.,0., 0.5,0.,0.,0.
ycentre_frame(1:4)=1.0,0.,0.01,0.
theta_camera=30.,0.,20.
phi_camera(3)=40.
dtheta_camera=90.
/
"""


def record(*arrays):
    data = b"".join(np.asarray(a).tobytes() for a in arrays)
    return struct.pack("<i", len(data)) + data + struct.pack("<i", len(data))


def image(k, n, shape):
    """Different in every direction, map and frame."""
    ny, nx = shape
    y, x = np.mgrid[:ny, :nx]
    return (1 + k + 10 * n + x + 100 * y).astype("f4")


def write_movie(run, numbers=(1, 2, 3), names=("dens", "temp", "|v|"), shape=(6, 8), camera=1, dt=1.0,
                cosmo=False, info=True, sinks=None, namelist=NAMELIST):  # fmt: skip
    folder = run / f"movie{camera}"
    folder.mkdir(parents=True)
    ny, nx = shape
    for n in numbers:
        a = 0.1 * n if cosmo else 1.0
        time = -1.0 / n if cosmo else n * dt
        for k, name in enumerate(names):
            head = np.array([a if cosmo else time, 1.6, 1.6 * ny / nx, 2.0])
            data = record(head) + record(np.array([nx, ny], "<i4")) + record(image(k, n, shape))
            (folder / f"{name}_{n:05d}.map").write_bytes(data)
        text = dict(levelmin=3, levelmax=5, boxlen=2.0, time=time, aexp=a)
        text |= dict(H0=70.0, omega_m=0.3, omega_l=0.7) if cosmo else dict(H0=1.0, omega_m=1.0, omega_l=0.0)
        text |= dict(unit_l=UNIT_L * a, unit_d=UNIT_D / a**3, unit_t=UNIT_T * a**2)
        words = "".join(f"{key} = {value}\n" for key, value in text.items())
        if info:
            (folder / f"info_{n:05d}.txt").write_text(words)
        if sinks is not None and camera == 1:
            rows = "".join(f"{i},{m},{x},{y},{z}\n" for i, (m, x, y, z) in enumerate(sinks, 1))
            (folder / f"sink_{n:05d}.txt").write_text(" # id,msink,x,y,z\n # 1,m,l,l,l\n" + rows)
    output = run / "output_00001"
    output.mkdir(exist_ok=True)
    (output / "info_00001.txt").write_text(words)
    if namelist:
        (output / "namelist.txt").write_text(namelist)
    return run


# -- reading ---------------------------------------------------------------------------


def test_map_orientation_and_units(tmp_path):
    m = MovieMaps(write_movie(tmp_path))
    assert m.numbers == [1, 2, 3] and m.names == ["dens", "temp", "|v|"]
    f = m[2]
    assert f.shape == (6, 8)
    np.testing.assert_array_equal(f["dens"].d, image(0, 2, (6, 8)))
    np.testing.assert_allclose(f["dens"].to_value("g/cm**3"), image(0, 2, (6, 8)) * UNIT_D, rtol=3e-7)
    np.testing.assert_allclose(f["|v|"].d, image(2, 2, (6, 8)))
    np.testing.assert_allclose(f.eval("_v_ / sqrt(dens)").to_value("cm/s"),
                               f["|v|"].d / np.sqrt(f["dens"].d) * UNIT_L / UNIT_T, rtol=3e-7)  # fmt: skip
    assert f.time.to_value("Myr") == pytest.approx(2)
    assert f.image.extent_in("pc") == pytest.approx((-0.8, 0.8, -0.6, 0.6))
    assert f.redshift is None and f.image.weight == "mean_mass"


def test_reads_the_movie_folder_itself_and_reports_missing(tmp_path):
    write_movie(tmp_path / "run")
    assert MovieMaps(tmp_path / "run" / "movie1").numbers == [1, 2, 3]
    with pytest.raises(FileNotFoundError, match="movie2"):
        MovieMaps(tmp_path / "run", camera=2)
    with pytest.raises(KeyError, match="no frame 9"):
        MovieMaps(tmp_path / "run")[9]


def test_broken_map(tmp_path):
    file = write_movie(tmp_path) / "movie1" / "dens_00001.map"
    file.write_bytes(file.read_bytes()[:-9])
    with pytest.raises(ValueError, match="broken record"):
        read_map(file)


def test_expressions(tmp_path):
    fields = tmp_path / "f.toml"
    fields.write_text('[params]\nX = 0.76\n[fields.n_H]\nexpr = "dens * X / m_p"\nunits = "cm**-3"\n'
                      '[fields.other]\nexpr = "absent * 2"\n')  # fmt: skip
    define = {"later": "double + dens", "double": "dens * 2", "lost": "absent"}
    f = MovieMaps(write_movie(tmp_path / "run"), fields=fields, define=define)[1]
    np.testing.assert_allclose(f["n_H"].d, f["dens"].to_value("g/cm**3") * 0.76 / 1.67262192e-24, rtol=1e-6)
    np.testing.assert_allclose(f["later"].d, 3 * f["dens"].d)
    assert f.eval("dens * pixel_area", "g/cm").units.is_code_unit is False
    np.testing.assert_allclose(f["pixel_area"].to_value("pc**2"), 0.04)
    for bad in ("lost", "absent", "dx * dens", "radius"):
        with pytest.raises(MissingField):
            f[bad]
    with pytest.raises(ValueError):
        f.eval("dens", "K")


def test_expanding_box(tmp_path):
    m = MovieMaps(write_movie(tmp_path, cosmo=True))
    f = m[2]
    assert f.redshift == pytest.approx(4)
    np.testing.assert_allclose(
        f["dens"].to_value("g/cm**3"), image(0, 2, (6, 8)) * UNIT_D / 0.2**3, rtol=3e-7
    )
    assert f.image.extent_in("pc")[1] == pytest.approx(0.8 * 0.2)
    from scipy.integrate import quad

    age = quad(lambda a: 1 / np.sqrt(0.3 / a + 0.7 * a * a), 0, 0.2)[0] / 70 * 977.79222e9 * 3.15576e7
    assert f.age == pytest.approx(age, rel=1e-6)


def test_units_without_info_files(tmp_path):
    m = MovieMaps(write_movie(tmp_path / "a", info=False))
    assert m[2].time.to_value("Myr") == pytest.approx(2)  # the map's own, not the output's
    with pytest.raises(FileNotFoundError, match="expanding"):
        MovieMaps(write_movie(tmp_path / "b", info=False, cosmo=True))[1]


# -- cameras ---------------------------------------------------------------------------


def test_namelist_arrays():
    p = {"a": "1.,2.", "a(4)": 4, "b(2:3)": "2*0.5", "c": "'zx'", "d": True}
    assert _values(p, "a", 5, 0) == [1.0, 2.0, 0, 4, 0]
    assert _values(p, "b", 3, 9) == [9, 0.5, 0.5]
    assert _values(p, "c", 1, "") == ["zx"] and _values(p, "d", 2, False) == [True, False]


def fortran(x, axis, center, theta, phi, distance, focal, perspective):
    """The particle loop of output_frame, line by line; relative to the frame centre."""
    xpf, ypf, zpf = x - center
    xtmp = np.cos(theta) * xpf + np.sin(theta) * ypf
    ytmp = np.cos(theta) * ypf - np.sin(theta) * xpf
    xpf, ypf = xtmp, ytmp
    ytmp = np.cos(phi) * ypf + np.sin(phi) * zpf
    ztmp = np.cos(phi) * zpf - np.sin(phi) * ypf
    if axis == "x":
        xpf, ypf, zpf = ytmp, ztmp, xtmp
    elif axis == "y":
        xpf, ypf, zpf = xtmp, ztmp, ytmp
    else:
        xpf, ypf, zpf = xtmp, ytmp, ztmp
    if perspective:
        xpf *= focal / (distance - zpf)
        ypf *= focal / (distance - zpf)
    return xpf, ypf, zpf


@pytest.mark.parametrize("perspective", [False, True])
@pytest.mark.parametrize("axis", "xyz")
def test_camera_follows_the_fortran(axis, perspective):
    rng = np.random.default_rng(1)
    p = {"proj_axis": "z" + axis, "tstartmov": 2.0, "tendmov": 12.0}
    p |= {"xcentre_frame(5:8)": "1.,.1,.02,.003", "ycentre_frame(5)": 0.7, "deltax_frame": "1,0,1,0"}
    p |= {"theta_camera(2)": 25.0, "dtheta_camera(2)": 180.0, "tstart_theta_camera(2)": 3.0}
    p |= {"phi_camera(2)": -10.0, "dphi_camera(2)": 45.0, "tend_phi_camera(2)": 1.5}
    p |= {"dist_camera(2)": 5.0, "focal_camera(2)": 2.5, "ddist_camera(2)": 10.0}
    p |= {"perspective_camera(2)": perspective}
    camera = MovieCamera.read({"MOVIE_PARAMS": p}, 2, 2.0, False)
    t = 5.0
    center, basis = camera.at(t)
    np.testing.assert_allclose(center, (1 + 0.5 + 0.5 + 0.375, 0.7, 1.0))
    theta = np.radians(25 + min(t - 3, 12) * 180 / 10)
    phi = np.radians(-10 + min(t, 1.5) * 45 / 10)
    distance = 5 + min(t - 3, 12) * 10 / 10
    for x in rng.uniform(0, 2, (20, 3)):
        want = fortran(x, axis, center, theta, phi, distance, 2.5, perspective)
        seen = basis @ (x - center)
        size = camera.scale(t, seen[2])
        np.testing.assert_allclose((*seen[:2] * size, seen[2]), want, atol=1e-13)
    assert camera.scale(t, distance + 1) == 0


def test_sinks_of_every_camera(tmp_path):
    sinks = [(2.0, 1.2, 1.1, 1.0), (3.0, 1.3, 0.9, 1.4), (4.0, 0.0, 0.0, 0.0)]
    plain = "&MOVIE_PARAMS\nproj_axis='zx'\n/\n"
    write_movie(tmp_path, sinks=sinks, namelist=plain)
    write_movie(tmp_path, sinks=sinks, camera=2, namelist=plain)
    s = MovieMaps(tmp_path, 1)[1].sinks()  # the third is outside the image
    np.testing.assert_allclose(s, [(0.2, 0.1, 2), (0.3, -0.1, 3)], atol=1e-12)
    s = MovieMaps(tmp_path, 2)[1].sinks()
    np.testing.assert_allclose(s, [(0.1, 0.0, 2), (-0.1, 0.4, 3)], atol=1e-12)


def test_sinks_need_a_camera(tmp_path):
    write_movie(tmp_path, sinks=[(1.0, 1.0, 1.0, 1.0)], namelist=None)
    with pytest.raises(FileNotFoundError, match="namelist"):
        MovieMaps(tmp_path)[1].sinks()
    (tmp_path / "my.nml").write_text(NAMELIST)
    assert len(MovieMaps(tmp_path, namelist=tmp_path / "my.nml")[1].sinks()) == 1
    write_movie(tmp_path / "none", sinks=[])
    assert len(MovieMaps(tmp_path / "none")[1].sinks()) == 0


def test_old_sink_files(tmp_path):
    run = write_movie(tmp_path, namelist="&MOVIE_PARAMS\n/\n")
    (run / "movie1" / "sink_00001.txt").write_text("1, 5.0, 1.1, 1.0, 1.0, 0.0\n")
    np.testing.assert_allclose(MovieMaps(run)[1].sinks(), [(0.1, 0.0, 5.0)], atol=1e-12)


# -- pieces of the figure ----------------------------------------------------------------


def test_panel_text():
    p = Panel.parse("n [cm**-3]=dens / m_p:viridis:lin:1:1e3")
    assert (p.field, p.label, p.units) == ("dens / m_p", "n [cm**-3]", "cm**-3")
    assert (p.colormap, p.scale, p.limits) == ("viridis", "linear", (1.0, 1000.0))
    assert Panel.parse("dens").field == "dens" and Panel.parse("dens").limits is None
    assert Panel.parse("where(dens >= 2, 1, 0)").field == "where(dens >= 2, 1, 0)"
    for bad in (
        "dens:magma:log:1",
        "dens:magma:cube",
        "dens:magma:log:-1:1",
        "dens:m:lin:2:1",
        "a:b:c:d:e:f",
    ):
        with pytest.raises(ValueError):
            Panel.parse(bad)


@pytest.mark.parametrize(
    "width, text",
    [
        (1.0, "0.2 pc"),
        (12, "2 pc"),
        (3000, "500 pc"),
        (2e4, "5 kpc"),
        (5e6, "1 Mpc"),
        (1.0e6, "200 kpc"),
        (0.001, "50 AU"),
    ],
)
def test_scale_bar(width, text):
    length, words = round_length(width * UNIT_L)
    assert words == text and 0.1 < length / UNIT_L / width <= 0.3 * (1 + 1e-9)


def test_time_units():
    assert [time_unit(t) for t in (3.2e16, 1e15, 1e11, 1e8, 5.0)] == ["Gyr", "Myr", "kyr", "yr", "s"]


def test_blur_keeps_the_sum(tmp_path):
    f = MovieMaps(write_movie(tmp_path, shape=(60, 60)))[1]
    f.image.data.read["dens"] = np.zeros((60, 60))
    f.image.data.read["dens"][30, 30] = 5
    out = images(f, Panel("dens", blur=2))[0]
    assert out.sum() == pytest.approx(5) and out.max() < 0.3


def test_smooth_limits_follow_a_drift():
    at = np.arange(0, 100, 5)
    drift = 1 + 2 * np.linspace(0, 1, 100) ** 2
    noise = np.random.default_rng(0).normal(0, 0.05, len(at))
    out = _smooth(at, np.stack([drift[at] + noise, drift[at] + 3], -1)[:, None], 100)
    assert np.abs(out[:96, 0, 0] - drift[:96]).max() < 0.1
    np.testing.assert_allclose(out[:96, 0, 1], drift[:96] + 3, atol=1e-9)


def test_moments_match_times():
    class Times:
        def __init__(self, *t):
            self.t = dict(enumerate(t, 1))

        def age(self, n):
            return self.t[n]

    a, b = Times(0, 1, 2, 3, 10), Times(0.9, 2.1, 3.0)
    assert _moments([a, b], [[1, 2, 3, 4, 5], [1, 2, 3]], [1, 2, 3, 4, 5]) == [
        (1, 1), (2, 1), (3, 2), (4, 3), (5, None)
    ]  # fmt: skip


# -- whole movies --------------------------------------------------------------------------

pytest.importorskip("matplotlib")
needs_ffmpeg = pytest.mark.skipif(ffmpeg() is None, reason="no ffmpeg")


def pixels(file):
    from matplotlib.image import imread

    return imread(file)[..., :3]


@needs_ffmpeg
def test_movie_file(tmp_path):
    m = MovieMaps(write_movie(tmp_path / "run", numbers=range(1, 8), sinks=[(1.0, 1.2, 1.0, 1.0)]))
    seen = []
    out = make_movie(m, [Panel("dens", limits=(1, 1e3)), "temp"], tmp_path / "m.mp4", every=2, sinks=True,
                     frames=tmp_path / "f", processes=2, progress=lambda *a: seen.append(a))  # fmt: skip
    assert out == tmp_path / "m.mp4" and out.stat().st_size > 1000
    assert out.read_bytes()[4:8] == b"ftyp"
    assert sorted(p.name for p in (tmp_path / "f").iterdir()) == [f"frame_{n:05d}.png" for n in (1, 3, 5, 7)]
    assert sorted(seen) == [(i, 4) for i in (1, 2, 3, 4)]
    before = {p: p.stat().st_mtime_ns for p in (tmp_path / "f").iterdir()}
    (tmp_path / "f" / "frame_00003.png").unlink()
    more = dict(frames=tmp_path / "f", resume=True, processes=1)
    make_movie(m, [Panel("dens", limits=(1, 1e3)), "temp"], tmp_path / "m.gif", every=2, **more)
    changed = [p.name for p, t in before.items() if p.stat().st_mtime_ns != t]
    assert changed == ["frame_00003.png"]
    assert (tmp_path / "m.gif").read_bytes()[:3] == b"GIF"


@needs_ffmpeg
def test_colours_of_the_image(tmp_path):
    """The pixels in the file are the colours of the values, the right way up."""
    from matplotlib import colormaps

    run = write_movie(tmp_path / "run", numbers=[1], shape=(4, 4))
    panel = Panel("dens", colormap="viridis", scale="linear", limits=(0, 400))
    style = dict(clock="none", scale_bar=False, size=2, dpi=100)
    make_movie(MovieMaps(run), panel, tmp_path / "m.mp4", frames=tmp_path / "f", processes=1, **style)
    picture = pixels(tmp_path / "f" / "frame_00001.png")
    assert picture.shape == (200, 200, 3)
    values = image(0, 1, (4, 4))
    for row, col in [(1, 0), (1, 3), (2, 1), (3, 3), (3, 0)]:  # above the colour bar
        got = picture[199 - (50 * row + 25), 50 * col + 25]
        np.testing.assert_allclose(got, colormaps["viridis"](values[row, col] / 400)[:3], atol=0.01)


@needs_ffmpeg
def test_every_option_draws(tmp_path):
    a = MovieMaps(write_movie(tmp_path / "a", numbers=range(1, 6), names=("dens", "vx", "vy"), cosmo=True))
    b = MovieMaps(write_movie(tmp_path / "b", numbers=range(1, 4), names=("dens", "vx", "vy"), cosmo=True))
    panels = [
        Panel("dens", limits="follow", streamlines=("vx", "vy")),
        Panel(("dens", "vx", "vy"), "gas, right, up"),
        Panel("vx - vx", "zero", scale="linear"),
    ]
    for i, more in enumerate((dict(clock="time"), dict(title="Both"))):
        make_movie({"one": a, "two": b}, panels, tmp_path / f"{i}.mp4", frames=tmp_path / f"f{i}",
                   processes=2, **more)  # fmt: skip
        shapes = {pixels(p).shape for p in (tmp_path / f"f{i}").iterdir()}
        assert len(shapes) == 1 and len(list((tmp_path / f"f{i}").iterdir())) == 5


def test_colours_of_the_text_do_not_flicker():
    """Brightness on both sides of the limit: each picture alone would choose differently."""
    from ozymandias.drawing import Inks

    pyplot = pytest.importorskip("matplotlib.pyplot")
    seen, alone = [], []
    axes = []
    for value in (0.55, 0.75, 0.6):
        ax = pyplot.figure().add_subplot()
        ax.imshow(np.full((4, 4), value), cmap="gray", vmin=0, vmax=1)
        axes.append(ax)
        seen.append(Inks())
        alone.append(seen[-1]("clock", ax, 0, 1, 0, 1))
    assert len(set(alone)) == 2
    fixed = Inks(seen)
    assert {fixed("clock", ax, 0, 1, 0, 1) for ax in axes} == {"white"}
    pyplot.close("all")


def test_frames_without_the_needed_maps_are_left_out(tmp_path):
    m = MovieMaps(write_movie(tmp_path))
    (tmp_path / "movie1" / "temp_00002.map").unlink()
    m = MovieMaps(tmp_path)
    assert m.names == ["dens", "|v|"]
    assert m.complete(["dens"]) == [1, 2, 3]
    assert m.complete(["dens * 2", "|v|", "temp + unit('K')"]) == [1, 3]
    with pytest.raises(MissingField, match="movie1"):
        m.complete(["nothing"])


def test_mistakes_are_reported_before_drawing(tmp_path):
    m = MovieMaps(write_movie(tmp_path / "run"))
    out = tmp_path / "m.mp4"
    for panels, more, text in [
        ("dens", dict(wrong=1), "unknown movie option wrong"),
        ("dens", dict(clock="noon"), "clock"),
        ("dens", dict(first=9), "no frames"),
        ("dens", dict(resume=True), "frames"),
        ([], {}, "at least one panel"),
        (Panel("dens - 1e9*unit('code_density')"), {}, "nothing to show"),
        (Panel("dens", units="K"), {}, "units"),
        (Panel("dens", colormap="nope"), dict(processes=1), "nope"),
    ]:
        with pytest.raises((ValueError, KeyError), match=text):
            make_movie(m, panels, out, **more)
    with pytest.raises(ValueError, match="mp4"):
        make_movie(m, "dens", tmp_path / "m.avi")
    assert not out.exists()


def test_failure_in_another_process_is_shown(tmp_path):
    m = MovieMaps(write_movie(tmp_path / "run", numbers=range(1, 11)))
    file = tmp_path / "run" / "movie1" / "dens_00002.map"  # not one of those that decide on the colours
    file.write_bytes(file.read_bytes()[:-9])
    with pytest.raises(RuntimeError, match="broken record"):
        make_movie(m, Panel("dens", limits=(1, 2)), tmp_path / "m.mp4", processes=2)


@needs_ffmpeg
def test_snapshots(tmp_path):
    for n in (1, 2):
        write_ramses(tmp_path, Spec(units=(UNIT_L, UNIT_D, UNIT_T)), number=n)
    outputs = sorted(tmp_path.glob("output_*"))
    calls = []

    def view(ds):
        calls.append(ds)
        return ds.cells().project("density", weight="density", resolution=16)

    s = Snapshots(tmp_path / "output_*", view)
    assert s.numbers == [1, 2]
    want = view(oz.load(outputs[0]))["density"]
    np.testing.assert_array_equal(s[1]["density"].d, want.d)
    calls.clear()
    more = dict(frames=tmp_path / "f", processes=2)
    make_movie(s, [Panel("density"), Panel("density / m_p", units="cm**-3")], tmp_path / "s.mp4", **more)
    assert len(calls) == 2
    make_movie(s, Panel("density"), tmp_path / "s.mp4", resume=True, **more)
    assert len(calls) == 2  # kept
    with pytest.raises(TypeError, match="must return a map"):
        Snapshots(outputs, lambda ds: 1)[1]


@needs_ffmpeg
def test_settings_file_and_command(tmp_path, capsys):
    write_movie(tmp_path / "run", names=("dens", "TK", "var81", "var20"), sinks=[(1.0, 1.0, 1.0, 1.0)])
    example = (Path(__file__).parents[1] / "examples" / "movie.toml").read_text()
    (tmp_path / "x").mkdir()
    file = tmp_path / "x" / "movie.toml"
    file.write_text(example)
    source, panels, options = from_settings(file)
    assert source.numbers == [1, 2, 3] and len(panels) == 4 and options["sinks"] is True
    main(["movie", str(file), "--last", "2", "--processes", "1"])
    assert (tmp_path / "x" / "cloud.mp4").exists()
    main(["movie", str(tmp_path / "run")])
    assert "TK, dens, var20, var81" in capsys.readouterr().out
    out = tmp_path / "y.mp4"
    main(
        ["movie", str(tmp_path / "run"), "--panel", "T [K]=TK:inferno", "-o", str(out), "--option", "size=2"]
    )
    assert out.exists()
    for text, words in [("[movie]\n", "run or runs"), ("[moovie]\n", "unknown sections"),
                        ('[movie]\nrun="../run"\n[[panel]]\nfild="dens"\n', "fild")]:  # fmt: skip
        file.write_text(text)
        with pytest.raises(SystemExit, match=words):
            main(["movie", str(file)])


@needs_ffmpeg
def test_a_script_needs_no_main_guard(tmp_path):
    write_movie(tmp_path / "run")
    script = tmp_path / "script.py"
    script.write_text(
        "print('started')\nfrom ozymandias.movies import *\n"
        f"make_movie(MovieMaps({json.dumps(str(tmp_path / 'run'))}), 'dens', "
        f"{json.dumps(str(tmp_path / 'm.mp4'))}, processes=2)\n"
    )
    done = subprocess.run([sys.executable, str(script)], capture_output=True, text=True, timeout=120)
    assert done.stdout == "started\n" and done.returncode == 0, done.stderr


# -- the real thing --------------------------------------------------------------------------


@pytest.mark.data
def test_projection_equals_the_map_that_ramses_wrote():
    root = Path(os.environ.get("OZY_TEST_DATA", "/nonexistent"))
    if not (root / "movie_3d").is_dir() or not (root / "gravity_3d").is_dir():
        pytest.skip("movie_3d is not available on this machine")
    ds = oz.load(root / "gravity_3d" / "output_00017")
    gas = ds.cells()
    mean, most = MovieMaps(root / "movie_3d", 1)[160], MovieMaps(root / "movie_3d", 2)[160]
    assert float(mean.time) == float(ds.time) and most.image.weight == "max"
    view = dict(width=mean.widths[0], resolution=mean.shape[0])
    p = gas.project("density", weight="density", **view)["density"].d
    np.testing.assert_allclose(p, mean["dens"].d, rtol=1e-7)
    p = gas.trace(oz.Parallel("z", **view), "density", operation="max")["density"].d
    np.testing.assert_allclose(p, most["dens"].d, rtol=1e-7)
    data, _ = ds.sinks()
    np.testing.assert_allclose(most.sinks()[:, 0], data["x"] - 1.5, atol=1e-9)
