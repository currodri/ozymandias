# Ozymandias

Fast, modular analysis of RAMSES simulations in Python. Version 2 is under
development: **reading and user-defined fields work; projections, gradients and the rest do
not exist yet.**
The Fortran version is on the `master` branch.

```bash
pip install -e ".[test]"
ozy info output_00017          # what does this output contain?
```

```python
import ozymandias as oz

ds = oz.load("output_00017")
ball = ds.sphere(ds.center, (20, "kpc"))
cells = ds.cells(ball)                       # reads only the CPU files it needs
cells.load(["density", "velocity_x"])        # several fields in one pass
cells["density"].to("g/cm**3")               # with units
cells.raw("density")                         # plain array in code units
stars = ds.particles(region=ball)

ds.define("mass", "density * volume", "Msun") # nothing derived is built in
cells["mass"].sum()
```

Reads RAMSES and mini-ramses outputs in 1D, 2D and 3D. See [reading](docs/reading.md) and
[defining fields](docs/fields.md).

## Tests

`pytest -n auto` uses small outputs generated on the fly. To include real
outputs, set `OZY_TEST_DATA` to a folder laid out as in `tests/datasets.toml`.
