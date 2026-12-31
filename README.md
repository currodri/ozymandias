# Ozymandias

Fast, modular analysis of [RAMSES](https://github.com/ramses-organisation/ramses) simulations in Python: 1D, 2D and 3D,
with your own field definitions, maps, profiles, gradients, gravity, ray-tracing (also on GPUs), catalogues, halo
finders, merger trees, movies and a 3D viewer.

**Version 2 has not been released yet.** The Fortran version is on the `master` branch;
[this](https://github.com/currodri/ozymandias/blob/v2/docs/migration.md) is what changed.

```bash
pip install "ozymandias-ramses[movies,viewer] @ git+https://github.com/currodri/ozymandias@v2"
ozy sample galaxy                    # a small output to try things on
ozy info galaxy/output_00001         # what does it contain?
ozy view galaxy/output_00001         # fly through it
ozy movie RUN --panel dens           # movie from the maps that RAMSES wrote
```

`pip install ozymandias` installs an unrelated project.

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

Start with the [tutorial](https://github.com/currodri/ozymandias/blob/v2/docs/tutorials/galaxy.md). Guides: [reading](https://github.com/currodri/ozymandias/blob/v2/docs/reading.md),
[defining fields](https://github.com/currodri/ozymandias/blob/v2/docs/fields.md),
[maps and profiles](https://github.com/currodri/ozymandias/blob/v2/docs/maps_and_profiles.md),
[neighbours, gradients and gravity](https://github.com/currodri/ozymandias/blob/v2/docs/neighbours_and_gravity.md),
[rays](https://github.com/currodri/ozymandias/blob/v2/docs/rays.md),
[GPUs](https://github.com/currodri/ozymandias/blob/v2/docs/gpu.md),
[catalogues and stored results](https://github.com/currodri/ozymandias/blob/v2/docs/catalogues.md),
[halo finders and merger trees](https://github.com/currodri/ozymandias/blob/v2/docs/halos.md),
[movies](https://github.com/currodri/ozymandias/blob/v2/docs/movies.md),
[3D viewer](https://github.com/currodri/ozymandias/blob/v2/docs/viewer.md),
[exports](https://github.com/currodri/ozymandias/blob/v2/docs/exports.md),
[extending it](https://github.com/currodri/ozymandias/blob/v2/docs/extending.md).

## Tests

`pytest -n auto` uses small outputs generated on the fly. To include real
outputs, set `OZY_TEST_DATA` to a folder laid out as in `tests/datasets.toml`.
