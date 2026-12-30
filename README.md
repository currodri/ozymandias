# Ozymandias

Fast, modular analysis of RAMSES simulations in Python. Version 2 is under
development: **reading, user-defined fields, maps, profiles, fluxes, gradients, gravity and
ray-tracing work, the last also on Apple and NVIDIA GPUs; so do reading
catalogues, storing results, exporting to other programs, finding halos, merger trees, movies
and a 3D viewer.**
The Fortran version is on the `master` branch.

```bash
pip install -e ".[test]"
ozy info output_00017          # what does this output contain?
ozy movie run --panel dens     # movie from the maps RAMSES wrote
ozy view output_00017          # fly through its cells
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
cells.project("density", los=[1, 2, 3])["density"].to("g/cm**2")
cells.profile("radius", "density", weight="mass")
cells.eval("-grad(pressure) / density", "cm/s**2")
cells.trace(oz.Healpix(64), "density")        # all-sky column density
```

Reads RAMSES and mini-ramses outputs in 1D, 2D and 3D. See [reading](docs/reading.md),
[defining fields](docs/fields.md), [maps and profiles](docs/maps_and_profiles.md),
[neighbours, gradients and gravity](docs/neighbours_and_gravity.md), [rays](docs/rays.md),
[GPUs](docs/gpu.md), [catalogues](docs/catalogues.md), [halo finders and merger trees](docs/halos.md), [movies](docs/movies.md), the [3D viewer](docs/viewer.md) and [exports](docs/exports.md).

## Tests

`pytest -n auto` uses small outputs generated on the fly. To include real
outputs, set `OZY_TEST_DATA` to a folder laid out as in `tests/datasets.toml`.
