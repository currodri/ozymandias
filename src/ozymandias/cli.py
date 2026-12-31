"""Command line: ``ozy info``, ``view``, ``movie``, ``fly``, ``sample`` and ``convert-settings``."""

import argparse
import sys
import tomllib
from pathlib import Path


def info(args):
    from . import load

    ds = load(args.output, config=args.config)
    m = ds.meta
    print(ds)
    print(f"box     {' x '.join(f'{w:g}' for w in m.width)} code_length, periodic: {m.periodic}")
    print(f"time    {m.time:g} code_time")
    print(f"units   length {m.unit_l:g} cm, density {m.unit_d:g} g/cm3, time {m.unit_t:g} s")
    for f in ds.reader.cell_fields.values():
        print(f"  {f.group:<9} {f.column + 1:>3}  {f.name:<28} {f.unit or 'unit unknown'}")
    for kind, fields in ds.reader.particle_fields.items():
        for f in fields.values():
            print(f"  {kind:<9} {f.column + 1:>3}  {f.name:<28} {f.unit or 'unit unknown'}")


def _progress(done, total):
    if sys.stderr.isatty():
        print(f"\rframe {done}/{total}", end="\n" if done == total else "", file=sys.stderr, flush=True)


def movie(args):
    from .movies import MovieMaps, Panel, make_movie, movie_from_settings

    path = Path(args.run)
    changes = dict(args.option or [])
    for name in ("out", "first", "last", "every", "fps", "frames", "resume", "processes"):
        if getattr(args, name) not in (None, False):
            changes[name] = getattr(args, name)
    if path.suffix == ".toml":
        if args.panel or args.fields or args.namelist or args.camera:
            raise ValueError("with a settings file, panels, fields, namelist and camera belong in that file")
        print("wrote", movie_from_settings(path, _progress, **changes))
        return
    maps = MovieMaps(path, args.camera or 1, args.namelist, args.fields)
    if not args.panel:
        print(maps)
        print(f"frames {maps.numbers[0]} to {maps.numbers[-1]}; choose what to show, for example")
        print(f"  ozy movie {args.run} --panel {maps.names[0]}")
        return
    changes.setdefault("out", f"{path.resolve().name}_camera{maps.camera}.mp4")
    print("wrote", make_movie(maps, [Panel.parse(p) for p in args.panel], progress=_progress, **changes))


def fly(args):
    from . import load
    from .movies import Panel, fly_through
    from .movies.flight import place

    if bool(args.path) == bool(args.start or args.end):
        raise ValueError("give either --from and --to, or --path")
    if not args.path and not (args.start and args.end):
        raise ValueError("a flight needs both --from and --to")
    ds = load(args.output, config=args.config, fields=args.fields)
    cells = ds.cells()
    options = dict(args.option or [])
    if args.path:
        from .viewer.look import load as saved

        path = saved(args.path)[2]
    else:
        path = [place(cells, p) for p in (args.start, *(args.via or []), args.end)]
        if args.look_at:
            options["look_at"] = place(cells, args.look_at)
    methods = {}
    for text in args.method or []:
        name, eq, method = text.rpartition("=")
        if not eq and len(args.method) > 1:
            raise ValueError("with several --method, write each as FIELD=METHOD")
        methods[name.strip()] = method.strip()
    if methods:
        options["method"] = methods.get("", methods)
    for name in ("weight", "absorption", "seconds", "fps", "fov", "pace", "backend", "frames", "samples"):
        if getattr(args, name) is not None:
            options[name] = getattr(args, name)
    options["resolution"] = tuple(int(n) for n in args.size.split("x"))
    out = args.out or f"{Path(args.output).resolve().name}_flight.mp4"
    print(
        "wrote",
        fly_through(cells, path, [Panel.parse(p) for p in args.panel], out, progress=_progress, **options),
    )


def view(args):
    from . import load
    from .viewer import Scene

    ds = load(args.output, config=args.config, fields=args.fields)
    region = None
    if args.width:
        number, _, unit = args.width.partition(" ")
        width = (float(number), unit) if unit else float(number)
        center = [float(x) for x in args.center.split(",")] if args.center else ds.center
        region = ds.box(center, width if isinstance(width, float) else (width[0], unit))
    elif args.center:
        raise ValueError("--center needs --width")
    scene = Scene(ds, region=region, levelmax=args.levelmax)
    changes = {"field": args.field, "weight": args.weight, "mode": args.mode, "colormap": args.colormap}
    if args.open:
        scene.open(args.open)
    scene.look = scene.look.change(**{k: v for k, v in changes.items() if v})
    if args.sinks:
        scene.add_sinks()
    for kind in args.particles or []:
        scene.add_particles(kind)
    size = tuple(int(n) for n in args.size.split("x"))
    if args.picture:
        print("wrote", scene.save(args.picture, size=size))
    if args.movie:
        print("wrote", scene.movie(out=args.movie, size=size, progress=_progress))
    if not args.picture and not args.movie:
        scene.show()


def sample(args):
    from .samples import write

    for kind in args.kind:
        print(write(kind, args.folder))


def convert_settings(args):
    from .v1_settings import convert

    text, notes = convert(args.settings)
    if args.out:
        if Path(args.out).exists():
            raise ValueError(f"{args.out} exists already")
        Path(args.out).write_text(text)
        print("wrote", args.out)
    else:
        print(text, end="")
    for note in notes:
        print("note:", note, file=sys.stderr)


def _option(text):
    """NAME=VALUE for the options of make_movie, with the value read as in a TOML file."""
    name, eq, value = text.partition("=")
    if not eq:
        raise argparse.ArgumentTypeError(f"{text!r} is not NAME=VALUE")
    try:
        value = tomllib.loads(f"v = {value}")["v"]
    except tomllib.TOMLDecodeError:
        pass  # plain text needs no quotes
    return name.strip(), tuple(value) if isinstance(value, list) else value


def main(argv=None):
    parser = argparse.ArgumentParser(prog="ozy", description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    p = commands.add_parser("info", help="describe an output")
    p.add_argument("output")
    p.add_argument("--config", help="TOML file with field overrides")
    p.set_defaults(run_command=info)
    p = commands.add_parser("view", help="look at a 3D output in a window, or draw it without one")
    p.add_argument("output")
    p.add_argument("--field", help="field or expression that gives the colour (default density)")
    p.add_argument("--weight", help="field that gives the opacity (default the same)")
    p.add_argument("--mode", choices=("light", "max", "column", "mean"))
    p.add_argument("--colormap")
    p.add_argument("--center", help="x,y,z in code units (default the middle)")
    p.add_argument("--width", help="read only a cube this wide, such as '20 kpc'")
    p.add_argument("--levelmax", type=int, help="finest level to read")
    p.add_argument("--particles", action="append", help="show particles of this type; repeatable")
    p.add_argument("--sinks", action="store_true")
    p.add_argument("--fields", action="append", help="TOML file with field definitions")
    p.add_argument("--config", help="TOML file with field overrides")
    p.add_argument("--open", help="settings saved by the viewer (.json)")
    p.add_argument("--picture", help="write this .png instead of opening a window")
    p.add_argument("--movie", help="write the saved path as this .mp4 instead of opening a window")
    p.add_argument("--size", default="1920x1080", help="pixels of the picture or movie (default 1920x1080)")
    p.set_defaults(run_command=view)
    p = commands.add_parser("movie", help="make a movie from the maps RAMSES writes while running")
    p.add_argument("run", help="run or movie folder, or a .toml file that describes the movie")
    p.add_argument("--camera", type=int, help="number of the camera (default 1)")
    p.add_argument(
        "--panel",
        action="append",
        help="LABEL [UNIT]=FIELD:COLORMAP:log|lin:MIN:MAX, where only FIELD is needed; repeatable",
    )
    p.add_argument("--fields", action="append", help="TOML file with field definitions")
    p.add_argument("--namelist", help="namelist of the run, if its outputs do not have it")
    p.add_argument("-o", "--out", help=".mp4 or .gif file")
    p.add_argument("--first", type=int, help="first frame")
    p.add_argument("--last", type=int, help="last frame")
    p.add_argument("--every", type=int, help="use one frame in this many")
    p.add_argument("--fps", type=float, help="frames per second (default 15)")
    p.add_argument("--frames", help="folder in which to keep the images")
    p.add_argument("--resume", action="store_true", help="do not draw images again that are in --frames")
    p.add_argument("--processes", type=int)
    p.add_argument(
        "--option",
        action="append",
        type=_option,
        help="NAME=VALUE for any other option, such as size=5, sinks=true, title=Name",
    )
    p.set_defaults(run_command=movie)
    p = commands.add_parser("fly", help="make a movie of a flight through a 3D output")
    p.add_argument("output")
    where = "x,y,z in code units, 'x,y,z UNIT', or max:FIELD for the cell with the largest value"
    p.add_argument("--from", dest="start", metavar="PLACE", help=where)
    p.add_argument("--to", dest="end", metavar="PLACE")
    p.add_argument("--via", action="append", metavar="PLACE", help="a place to pass on the way; repeatable")
    p.add_argument("--look-at", metavar="PLACE", help="what to look at (default: ahead)")
    p.add_argument("--path", help="use the path saved by the viewer in this .json file instead")
    p.add_argument("--panel", action="append", required=True, help="as in 'ozy movie'; repeatable")
    p.add_argument(
        "--method", action="append", help="column, mean, max or light; or FIELD=METHOD, repeatable"
    )
    p.add_argument("--weight", help="weight of a mean")
    p.add_argument("--absorption", help="inverse length, for light")
    p.add_argument("--seconds", type=float, help="how long the flight takes (default 10)")
    p.add_argument("--fps", type=float, help="frames per second (default 30)")
    p.add_argument("--pace", choices=("smooth", "even", "zoom"))
    p.add_argument("--fov", type=float, help="angle across the image in degrees (default 60)")
    p.add_argument("--size", default="1280x720", help="pixels of each panel (default 1280x720)")
    p.add_argument("--samples", type=int, help="rays per pixel along each axis (default 2)")
    p.add_argument("--backend", help="auto (default), cpu or gpu")
    p.add_argument("--fields", action="append", help="TOML file with field definitions")
    p.add_argument("--config", help="TOML file with field overrides")
    p.add_argument("--frames", help="folder in which to keep the images")
    p.add_argument("-o", "--out", help=".mp4 or .gif file")
    p.add_argument("--option", action="append", type=_option, help="NAME=VALUE for any other option")
    p.set_defaults(run_command=fly)
    p = commands.add_parser("sample", help="write small outputs to learn with")
    p.add_argument("kind", nargs="+", choices=("tube", "vortex", "galaxy"), help="1D, 2D and 3D")
    p.add_argument("--folder", default=".", help="where to put them (default here)")
    p.set_defaults(run_command=sample)
    p = commands.add_parser(
        "convert-settings", help="turn an ozy_settings.py of the Fortran version into a TOML file"
    )
    p.add_argument("settings")
    p.add_argument("-o", "--out", help="file to write (default: show it)")
    p.set_defaults(run_command=convert_settings)
    args = parser.parse_args(argv)
    try:
        args.run_command(args)
    except (OSError, ValueError, KeyError, RuntimeError) as error:
        sys.exit(f"ozy: {error}")
