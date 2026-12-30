# Defining your own fields

Ozymandias has **no built-in derived quantities**. It gives you raw data, cell
geometry and operators; what a "temperature" is remains your decision.

```python
ds.define("speed", "norm(velocity)", units="km/s")
cells = ds.cells(ds.sphere(center, (20, "kpc")))
cells["speed"]
cells.eval("density * volume", "Msun").sum()          # without naming it
hot = cells.where("speed > 100 * unit('km/s')")       # filter
```

Units are checked when a field is defined, before any data is read.

## Field files

Keep definitions in a TOML file next to your analysis and load it with
`oz.load(path, fields="my_fields.toml")`. See `recipes/` for examples.

```toml
include = ["common.toml"]
[params]
X_H = 0.76
T_floor = "15 K"
[fields.temperature]
expr = "max(pressure / density * m_p / k_B * 4 / (3 + 5 * X_H), T_floor)"
units = "K"
```

Parameters apply to the file that sets them and to files that include it. A field
whose ingredients an output lacks is kept, and explains what is missing if used.
Without `units`, a field has the code units its expression implies.

## What an expression can use

| | |
|---|---|
| Raw fields | the names shown by `ozy info`; `velocity`, `B_left`, ... are vectors made of their components |
| Geometry | `x y z position`, and for cells `dx volume level` |
| Frame | `offset radius rhat axis bulk_velocity` |
| Constants | `pi k_B m_p m_e G c_light h_planck sigma_SB`, `unit("km/s")` |
| Arithmetic | `+ - * / % **`, comparisons, `and or not`, `where(test, a, b)` |
| Functions | `sqrt abs sign exp log log10 log2 sin cos tan arcsin arccos arctan arctan2 sinh cosh tanh min max clip isfinite` |
| Vectors | `vec dot cross norm`, components `v[0]` |
| Neighbours, gravity | `grad div curl neighbours accel potential`: see [neighbours and gravity](neighbours_and_gravity.md) |
| Tables | `interp("table.h5", x, y, units="erg/s")` |

`volume` is a length in 1D and an area in 2D, so `density * volume` is a mass only in 3D.
Fields with an unknown unit count as dimensionless; set it in the config file.

The frame defaults to the centre of the region (or box). Change it with
`ds.cells(region, frame=ds.frame(center, axis=L, bulk_velocity=([10, 0, 0], "km/s")))`.

Tables are HDF5 or `.npz` files with `values` and increasing `axis0`, `axis1`, `axis2`.
Interpolation is linear, and constant beyond the edges. File names are relative to
the field file.

## Python functions

For anything an expression cannot say:

```python
@ds.field("ratio", units="km**2/s**2")
def ratio(d):
    return d["pressure"] / d["density"]
```

The function receives the data table and returns an array with units. Expressions
can use the result.

## How it runs

Expressions are translated, never executed as Python, and compiled with Numba.
Compiled kernels are kept in `~/.cache/ozymandias` (or `$OZY_CACHE_DIR`), so each
expression compiles once.
