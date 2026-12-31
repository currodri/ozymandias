# Reading outputs

`oz.load(path, config=None, threads=None)` opens a snapshot and reads only its
headers. Data is read when you ask for it.

## Cells

`ds.cells(region=None, levelmax=None, overlap=False)` returns leaf cells.

- `region`: `ds.box(center, widths)`, `ds.sphere(center, radius)` or
  `ds.cylinder(center, axis, radius, height)`. Lengths are code units (the same
  units as positions in the output, from 0 to `boxlen`) or `(value, "kpc")`.
  Regions wrap around periodic edges.
- A cell is selected by its **centre**. Use `overlap=True` for every cell that
  may touch the region; use it for regions smaller than a cell.
- `levelmax` replaces finer cells by the averages RAMSES stores for their parents.

Always available: `level`, `ijk`, `position`, `x`, `y`, `z`, `dx`, `volume`.
Everything else is a raw field under the name the output gives it. No derived
quantities are built in.

## Particles and sinks

`ds.particles(kind=None, region=None)` returns particles; `ds.particle_types` lists the kinds that are stored apart.
RAMSES puts all of them in one file, so there `ds.particles()` gives everything, and `"dm"`, `"star"`, `"cloud"` and
`"debris"` select by the `family` column. Outputs older than that column need a filter of your own, for example
`ds.particles().where("birth_time != 0")` for stars.

`ds.sinks()` gives `(columns, units)` of the sink file.

## When the output does not describe itself

Pass a TOML file (or a dictionary) as `config`:

```toml
[hydro]
fields = ["density", "velocity_x", "velocity_y", "velocity_z", "pressure"]
precision = "auto"                 # or f4 / f8, to insist on one
[hydro.units]
pressure = "code_pressure"
[hydro.alias]
scalar_14 = "dust_bin01"           # name in the file = your name
```

Sections: `hydro`, `gravity`, `rt`, `particles`, `stars`, `sinks`. A field whose
unit is unknown is treated as dimensionless, with a warning.

Precision and the number of variables are measured from the files, because
headers and descriptors are wrong in some RAMSES versions. A file that does not
match its own header raises an error naming the file.

Older RAMSES-RT versions write no list of the RT fields. They are then named from the
number of photon groups: `photon_flux_01` (c N), `photon_flux_01_x` (the flux), and so on.

## Which files are read

RAMSES gives each oct to the CPU that owns the centre of its parent cell. The
reader finds the parent cells that touch the region and looks up their Hilbert
keys, so it opens few unnecessary files and never misses one.

## Known limits

- mini-ramses: every file is read whatever the region.
- Bisection, planar and angular orderings: every file is read.
- Binary sink files are not read yet; `sink_*.csv` files are.
- `birth_time` is returned as stored. In cosmological runs that is conformal time.

## Adding a format

Subclass `ozymandias.io.base.Reader`, decorate it with `register`, or expose it
from another package through the `ozymandias.formats` entry point.
`io/miniramses/reader.py` is a complete example.
