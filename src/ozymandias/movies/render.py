"""From frames to a movie file. Frames are drawn by several processes."""

import dataclasses
import os
import pickle
import shutil
import subprocess
import sys
import tempfile
import threading
import warnings
from pathlib import Path

import numpy as np

from ..parallel import num_threads, thread_map
from .figure import _TIMES, Panel, Style, extremes, images, text_colours, time_unit
from .frames import Saved
from .worker import arguments, work


def ffmpeg():
    """The encoder in the PATH, or the one that the package ``imageio-ffmpeg`` brings."""
    found = shutil.which("ffmpeg")
    if found:
        return found
    try:
        from imageio_ffmpeg import get_ffmpeg_exe
    except ImportError:
        return None
    return get_ffmpeg_exe()


def make_movie(source, panels, out, columns=None, first=None, last=None, every=1, fps=15, start=0,
               frames=None, resume=False, processes=None, percentiles=(1.0, 99.8), progress=None,
               quality=18, **style):  # fmt: skip
    """Draw a movie and return the path of the file.

    ``source`` is a ``MovieMaps``, ``Snapshots`` or ``Flight``, or ``{name: source}`` to compare several: each
    is then a row, showing its frame nearest in time to the first one's. ``panels`` are ``Panel``
    objects or fields. ``out`` ends in .mp4 or .gif. ``frames`` is a folder in which to keep the images;
    ``resume`` leaves those already there. ``start`` is the time that counts as zero: a number in code
    units or ``(5, "Myr")``. ``quality`` is the CRF of the .mp4: lower is better and larger. Other options
    are those of ``Style``.
    """
    sources = dict(source) if isinstance(source, dict) else {"": source}
    panels = [p if isinstance(p, Panel) else Panel(p) for p in ([panels] if _single(panels) else panels)]
    if not sources or not panels:
        raise ValueError("a movie needs a source and at least one panel")
    out = Path(out).expanduser()
    if out.suffix not in (".mp4", ".gif"):
        raise ValueError(f"write a .mp4 or .gif file, not {out.name!r}")
    if style.get("clock", "auto") not in ("auto", "redshift", "time", "none"):
        raise ValueError("clock must be 'auto', 'redshift', 'time' or 'none'")
    unknown = set(style) - {f.name for f in dataclasses.fields(Style)} | set(style) & {"start"}
    if unknown:
        raise ValueError(f"unknown movie option {', '.join(sorted(unknown))}")
    if processes is not None and processes < 1:
        raise ValueError("processes must be at least 1")
    if every < 1 or fps <= 0:
        raise ValueError("every must be at least 1, and fps positive")
    if resume and frames is None:
        raise ValueError("resume needs the folder of the earlier images: frames='...'")
    needed = sorted({f for p in panels for f in (*p.fields, *(p.streamlines or ()))})
    numbers = [s.complete(needed) for s in sources.values()]
    chosen = [n for n in numbers[0] if (first is None or n >= first) and (last is None or n <= last)][::every]
    if not chosen:
        raise ValueError(
            f"no frames between {first} and {last}; there are {numbers[0][0]} to {numbers[0][-1]}"
        )
    out.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="ozy-movie-") as temporary:
        folder = Path(frames).expanduser() if frames else Path(temporary) / "frames"
        folder.mkdir(parents=True, exist_ok=True)
        moments = _moments(list(sources.values()), numbers, chosen)
        sinks = bool(style.get("sinks"))
        store = folder if frames else Path(temporary)
        prepared = {}
        for i, (name, s) in enumerate(sources.items()):
            used = sorted({m[i] for m in moments if m[i] is not None})
            prepared[name] = _prepared(s, used, store / f"views{i}", resume, sinks)
        sources = prepared
        frame = next(iter(sources.values()))[chosen[0]]
        for f in needed:
            frame[f]  # report mistakes, and compile, before starting processes
        for p in panels:
            images(frame, p)
        if isinstance(start, tuple):
            start = float(start[0]) * float(_seconds(start[1]))
        else:
            start = float(start) * frame.meta.unit_t
        end = next(iter(sources.values()))[chosen[-1]]
        style = Style(**{"time_unit": time_unit(end.age - start), "start": start} | style)
        if style.time_unit not in _TIMES:
            raise ValueError(f"time_unit must be one of {', '.join(_TIMES)}")
        wide, tall = frame.widths
        job = dict(sources=sources, panels=panels, style=style, columns=columns, aspect=tall / wide)
        # Starting a process takes as long as drawing several frames
        count = min(processes or num_threads(), len(chosen) if processes else -(-len(chosen) // 4))
        limits = _limits(job, moments, percentiles)
        tasks = [
            (moment, lim, folder / f"frame_{moment[0]:05d}.png")
            for moment, lim in zip(moments, limits, strict=True)
        ]
        look = np.unique(np.linspace(0, len(tasks) - 1, 5).round().astype(int))
        job["inks"] = text_colours(arguments(job, *tasks[i][:2]) for i in look)
        todo = [t for t in tasks if not (resume and t[2].is_file())]
        _run(job, todo, count, Path(temporary), progress)
        return _encode([t[2] for t in tasks], out, fps, Path(temporary), bool(frames), quality)


def _single(panels):
    return isinstance(panels, str | Panel)


def _seconds(unit):
    import unyt

    return unyt.unyt_quantity(1.0, unit).to_value("s")


def _prepared(source, numbers, folder, resume, sinks):
    """Views and flights are computed here, one after the other with all threads, and kept."""
    if not getattr(source, "computed", False):
        return source
    folder.mkdir(exist_ok=True)
    saved = Saved(folder, numbers, source.definitions)
    for n in numbers:
        if not (resume and saved.file(n).is_file()):
            frame = source[n]
            if not sinks:
                frame._sinks = None
            frame.save(saved.file(n))
    return saved


def _moments(sources, available, chosen):
    """For each frame of the first source, the frame of every source nearest in time."""
    main, *others = sources
    if not others:
        return [(n,) for n in chosen]
    times = np.array([main.age(n) for n in chosen])
    found = []
    for s, numbers in zip(others, available[1:], strict=True):
        numbers = np.array(numbers)
        t = np.array([s.age(int(n)) for n in numbers])
        order = np.argsort(t, kind="stable")
        numbers, t = numbers[order], t[order]
        near = np.abs(t[None] - times[:, None]).argmin(1)
        slack = np.median(np.diff(t)) if len(t) > 1 else 0.0
        away = np.abs(t[near] - times) > np.maximum(slack, 1e-6 * np.abs(times))
        inside = (times >= t[0]) & (times <= t[-1])
        found.append(
            [None if a and not i else int(numbers[k]) for a, i, k in zip(away, inside, near, strict=True)]
        )
    return [(n, *(f[i] for f in found)) for i, n in enumerate(chosen)]


def _limits(job, moments, percentiles):
    """Limits of every panel in every frame."""
    panels = job["panels"]
    free = [i for i, p in enumerate(panels) if p.limits is None or p.limits == "follow"]
    fixed = [None if i in free else np.array(p.limits, float).reshape(-1, 2) for i, p in enumerate(panels)]
    if not free:
        return [fixed] * len(moments)
    sample = np.unique(np.linspace(0, len(moments) - 1, min(len(moments), 48)).round().astype(int))
    sources = list(job["sources"].values())

    def measure(i):
        frames = [s[k] for s, k in zip(sources, moments[i], strict=True) if k is not None]
        out = []
        for k in free:
            pairs = np.array([extremes(f, panels[k], percentiles) for f in frames])
            out.append(np.stack([np.fmin.reduce(pairs[..., 0]), np.fmax.reduce(pairs[..., 1])], -1))
        return out

    found = thread_map(measure, sample)
    result = [list(fixed) for _ in moments]
    for k, i in enumerate(free):
        panel = panels[i]
        log = panel.scale == "log"
        pairs = np.array([f[k] for f in found])  # sample, field, low or high
        if not np.isfinite(pairs).any(axis=(0, 2)).all():
            raise ValueError(
                f"{panel.name}: nothing to show{' on a logarithmic scale' if log else ''}; give limits"
            )
        pairs = np.log10(pairs) if log else pairs
        if panel.limits == "follow" and len(sample) > 3:
            pairs = _smooth(sample, pairs, len(moments))
        else:
            ends = np.nanmin(pairs[..., 0], 0), np.nanmax(pairs[..., 1], 0)
            pairs = np.broadcast_to(np.stack(ends, -1), (len(moments), *pairs.shape[1:])).copy()
        same = pairs[..., 1] - pairs[..., 0] < 1e-6 * np.maximum(
            1e-30 if not log else 1, np.abs(pairs[..., 1])
        )
        pairs[same] += np.array([-0.5, 0.5]) * (1.0 if log else max(np.abs(pairs).max(), 1e-30))
        pairs = 10**pairs if log else pairs
        for m, r in enumerate(result):
            r[i] = pairs[m]
    return result


def _smooth(at, pairs, n):
    """A cubic in the frame number through the limits, so that colours drift but do not flicker."""
    out = np.empty((n, *pairs.shape[1:]))
    x, every = 2 * at / (n - 1) - 1, 2 * np.arange(n) / (n - 1) - 1
    for i in np.ndindex(pairs.shape[1:]):
        y = pairs[(slice(None), *i)]
        good = np.isfinite(y)
        fit = np.polynomial.Polynomial.fit(x[good], y[good], min(3, good.sum() - 1), domain=(-1, 1))
        out[(slice(None), *i)] = fit(np.clip(every, x[good].min(), x[good].max()))
    return out


def _run(job, tasks, count, folder, progress):
    """Share tasks among new Python processes. These do not import the calling script again."""
    if not tasks:
        return
    count = min(count, len(tasks))
    done = 0
    lock = threading.Lock()

    def tick():
        nonlocal done
        with lock:
            done += 1
            if progress:
                progress(done, len(tasks))

    if count == 1:
        work(job, tasks, tick)
        return
    with tempfile.TemporaryDirectory(dir=folder) as own:
        env = dict(os.environ, OZY_NUM_THREADS="1", NUMBA_NUM_THREADS="1", MPLBACKEND="Agg")
        package = str(Path(__file__).parents[2])
        env["PYTHONPATH"] = os.pathsep.join(p for p in (package, env.get("PYTHONPATH")) if p)
        running = []
        try:
            for i in range(count):
                file = Path(own) / f"job{i}.pkl"
                file.write_bytes(pickle.dumps((job, tasks[i::count])))
                errors = open(Path(own) / f"errors{i}.txt", "w+")
                command = [sys.executable, "-m", "ozymandias.movies.worker", str(file)]
                p = subprocess.Popen(command, stdout=subprocess.PIPE, stderr=errors, text=True, env=env)
                reader = threading.Thread(
                    target=lambda p=p: [tick() for line in p.stdout if line == "done\n"]
                )
                reader.start()
                running.append((p, reader, errors))
            for p, reader, errors in running:
                p.wait()
                reader.join()
                if p.returncode:
                    errors.seek(0)
                    lines = errors.read().strip().splitlines() or [f"exit code {p.returncode}"]
                    raise RuntimeError("drawing failed: " + "\n".join(lines[-8:]))
        finally:
            for p, reader, errors in running:
                if p.poll() is None:
                    p.kill()
                    p.wait()
                reader.join()
                p.stdout.close()
                errors.close()


def _encode(files, out, fps, folder, kept, quality):
    tool = ffmpeg()
    if tool is None:
        if not kept:
            raise RuntimeError(
                "no ffmpeg to write the movie: install ffmpeg, or 'pip install imageio-ffmpeg', "
                "or keep the images with frames='folder'"
            )
        warnings.warn(f"no ffmpeg, so no movie; the images are in {files[0].parent}", stacklevel=3)
        return files[0].parent
    links = folder / "sequence"
    links.mkdir()
    for i, file in enumerate(files):
        os.symlink(file.resolve(), links / f"{i:06d}.png")
    even = "crop=trunc(iw/2)*2:trunc(ih/2)*2"
    if out.suffix == ".gif":
        how = ["-vf", "split[a][b];[a]palettegen[p];[b][p]paletteuse", "-loop", "0"]
    else:
        how = [
            "-vf",
            even,
            "-c:v",
            "libx264",
            "-crf",
            str(quality),
            "-pix_fmt",
            "yuv420p",
            "-movflags",
            "+faststart",
        ]
    temporary = folder / f"movie{out.suffix}"
    command = [tool, "-y", "-loglevel", "error", "-framerate", str(fps), "-i", str(links / "%06d.png")]
    result = subprocess.run([*command, *how, str(temporary)], capture_output=True, text=True)
    if result.returncode:
        raise RuntimeError(f"ffmpeg failed: {result.stderr.strip()[-600:]}")
    shutil.move(temporary, out)
    return out
