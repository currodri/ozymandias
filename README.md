# Ozymandias

Fast, modular analysis of [RAMSES](https://github.com/ramses-organisation/ramses) simulations in Python: 1D, 2D and 3D,
with your own field definitions, maps, profiles, gradients, gravity, ray-tracing (also on GPUs), catalogues, halo
finders, merger trees, movies and a 3D viewer.

**[Documentation](https://currodri.github.io/ozymandias/)**

Version 3 is not on PyPI yet. The Fortran version is version 1.0, on the `v1.0` branch;
[this](https://currodri.github.io/ozymandias/migration.html) is what changed.

```bash
pip install "ozymandias-ramses[movies,viewer] @ git+https://github.com/currodri/ozymandias"
ozy sample galaxy                    # a small output to try things on
ozy info galaxy/output_00001         # what does it contain?
ozy view galaxy/output_00001         # fly through it
ozy movie RUN --panel dens           # movie from the maps that RAMSES wrote
ozy fly output_00017 --from 0,0,0 --to 1,1,1 --panel density   # flight through one output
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

Start with the [tutorial](https://currodri.github.io/ozymandias/tutorials/galaxy.html). Guides: [reading](https://currodri.github.io/ozymandias/reading.html),
[defining fields](https://currodri.github.io/ozymandias/fields.html),
[maps and profiles](https://currodri.github.io/ozymandias/maps_and_profiles.html),
[neighbours, gradients and gravity](https://currodri.github.io/ozymandias/neighbours_and_gravity.html),
[rays](https://currodri.github.io/ozymandias/rays.html),
[GPUs](https://currodri.github.io/ozymandias/gpu.html),
[catalogues and stored results](https://currodri.github.io/ozymandias/catalogues.html),
[halo finders and merger trees](https://currodri.github.io/ozymandias/halos.html),
[movies](https://currodri.github.io/ozymandias/movies.html),
[3D viewer](https://currodri.github.io/ozymandias/viewer.html),
[exports](https://currodri.github.io/ozymandias/exports.html),
[extending it](https://currodri.github.io/ozymandias/extending.html).

## Tests

`pytest -n auto` uses small outputs generated on the fly. To include real
outputs, set `OZY_TEST_DATA` to a folder laid out as in `tests/datasets.toml`.
