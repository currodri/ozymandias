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
`"debris"` select by the `family` column. In outputs older than that column, stars are the particles with a birth time,
and the clouds around sinks are those with a negative identity.

### Ages and star formation rates

`birth_time` is returned as stored. `ds.age` turns it into an age:

```python
stars = ds.particles("star")
age = ds.age(stars.raw("birth_time"))
rate = stars["mass"][age.to_value("Myr") < 100].sum().to("Msun") / ds.quantity(100, "Myr")
```

Cosmological runs store one of two times: "conformal" by default, or "proper" if the namelist has `use_proper_time` or
`rt_star`. The values themselves usually decide. If they cannot, the namelist does. Pass `clock="proper"` or
`clock="conformal"` to insist on one.

The rate above uses present masses. Stars lose mass to supernovae, so use the column `initial_mass` if your output
has one. If not, a star past its supernova formed with `mass / (1 - eta_sn)`, with `eta_sn` from the namelist.

### Choosing particles by identity, and leaving regions out

```python
followed = stars.where(np.isin(stars.raw("identity"), identities))
smooth = ds.particles("dm", halo).outside([ds.sphere(x, r) for x, r in subhalos])
```

`where` takes a condition or an array with True or False for each row. Both also work on cells.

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

## What differs between simulations

These are cases met so far. Precision, old descriptors and missing columns are handled when reading. The rest is
about what the numbers mean, which no file says.

| Simulation or version | What to know |
|---|---|
| Before particle families, such as NUT and NewHorizon | Stars and dark matter are told apart by birth time |
| NewHorizon | No initial mass of stars: see the rates above |
| SPHINX | Gas and gravity in single precision, and proper birth times |
| NUT | The descriptor calls the pressure `thermal_pressure`, the cosmic-ray pressure `non_thermal_pressure_1`, and gives metallicity no name |
| Runs with cosmic rays | Some cells are spuriously cold, and a few have negative pressure: set `coldest` in `cooling.toml` |
| Runs with two sizes of dust | Some store silicates by their silicon alone: see `dust.toml` |
| Runs with radiation | The reduced speed of light can change with level, as `rt_c_fraction` in `info_rt_*.txt` shows |

For names that differ from those in the [recipes](recipes.md), define the usual one before loading them:

```python
ds.define("pressure", "thermal_pressure", "code_pressure")
ds.fields.load("recipes/gas.toml")
```

## Which files are read

RAMSES gives each oct to the CPU that owns the centre of its parent cell. The
reader finds the parent cells that touch the region and looks up their Hilbert
keys, so it opens few unnecessary files and never misses one.

## Known limits

- mini-ramses: every file is read whatever the region.
- Bisection, planar and angular orderings: every file is read.
- Binary sink files are not read yet; `sink_*.csv` files are.

## Adding a format

Subclass `ozymandias.io.base.Reader`, decorate it with `register`, or expose it
from another package through the `ozymandias.formats` entry point.
`io/miniramses/reader.py` is a complete example.
