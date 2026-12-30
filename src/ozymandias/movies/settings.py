"""Movies described by a TOML file or on the command line."""

import tomllib
from pathlib import Path

from .figure import Panel
from .frames import MovieMaps
from .render import make_movie

_SOURCE = {"camera", "namelist"}


def from_settings(path):
    """``(source, panels, options)`` of a settings file. Paths in it are relative to its folder.

    ``[movie]`` holds ``run`` (or ``runs = {name = folder}``), ``out`` and the options of ``make_movie``;
    ``[fields]`` and ``[params]`` definitions; each ``[[panel]]`` the arguments of ``Panel``.
    """
    path = Path(path).expanduser().resolve()
    with open(path, "rb") as f:
        data = tomllib.load(f)
    unknown = set(data) - {"movie", "fields", "params", "panel"}
    if unknown:
        raise ValueError(f"{path.name}: unknown sections {sorted(unknown)}")
    options = dict(data.get("movie", {}))
    files = options.pop("fields", [])
    files = [path.parent / f for f in ([files] if isinstance(files, str) else files)]
    params = data.get("params", {})
    define = {}
    for name, item in data.get("fields", {}).items():
        item = (
            {"expr": item} if isinstance(item, str) else {k: v for k, v in item.items() if k != "description"}
        )
        define[name] = item | {"params": params}
    about = {k: options.pop(k) for k in _SOURCE & set(options)}
    if "namelist" in about:
        about["namelist"] = path.parent / about["namelist"]
    runs, run = options.pop("runs", None), options.pop("run", None)
    if (runs is None) == (run is None):
        raise ValueError(f"{path.name}: [movie] needs either run or runs")
    about |= {"fields": files, "define": define}
    if runs is None:
        source = MovieMaps(path.parent / run, **about)
    else:
        source = {name: MovieMaps(path.parent / folder, **about) for name, folder in runs.items()}
    for name in ("out", "frames"):
        if name in options:
            options[name] = path.parent / options[name]
    options.setdefault("out", path.with_suffix(".mp4"))
    if isinstance(options.get("start"), list):
        options["start"] = tuple(options["start"])
    panels = []
    for item in data.get("panel", []):
        item = {k: _tuples(v) for k, v in item.items()}
        try:
            panels.append(Panel(**item))
        except TypeError as error:
            raise ValueError(f"{path.name}: [[panel]] {error}".replace("Panel.__init__() ", "")) from None
    return source, panels, options


def _tuples(v):
    return tuple(_tuples(x) for x in v) if isinstance(v, list) else v


def movie_from_settings(path, progress=None, **changes):
    source, panels, options = from_settings(path)
    options |= changes
    return make_movie(source, panels, progress=progress, **options)
