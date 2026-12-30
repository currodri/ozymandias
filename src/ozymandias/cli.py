"""Command line: ``ozy info OUTPUT`` shows what an output contains."""

import argparse
import sys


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


def main(argv=None):
    parser = argparse.ArgumentParser(prog="ozy", description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    p = commands.add_parser("info", help="describe an output")
    p.add_argument("output")
    p.add_argument("--config", help="TOML file with field overrides")
    p.set_defaults(run=info)
    args = parser.parse_args(argv)
    try:
        args.run(args)
    except (OSError, ValueError) as error:
        sys.exit(f"ozy: {error}")
