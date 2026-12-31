# Ozymandias

Fast analysis of [RAMSES](https://github.com/ramses-organisation/ramses) simulations in Python: 1D, 2D and 3D,
RAMSES and mini-ramses, on laptops and large servers.

```python
import ozymandias as oz

ds = oz.load("output_00017")
gas = ds.cells(ds.sphere(ds.center, (20, "kpc")))       # reads only the files it needs
ds.define("mass", "density * volume", "Msun")           # what you need, in your words
gas.project("density", los=[1, 2, 3])["density"].to("g/cm**2")
gas.profile("radius", "density", weight="mass")
gas.eval("-grad(pressure) / density", "cm/s**2")
```

Three ideas explain most of it:

- **You define the physics.** The package reads raw data and gives you operators: units, gradients, gravity, tables.
  It has no built-in temperature or Mach number, so no assumption is hidden from you.
- **One way of doing things.** Every map, profile, histogram, ray and filter takes any field or expression.
- **Results you can trace.** Kernels are tested against exact solutions, and stored results remember how they were made.

New here? [Install it](install.md), then follow the [3D tutorial](tutorials/galaxy.md). It needs no data of your own.
Coming from the Fortran version? Read [what changed](migration.md).

```{toctree}
:maxdepth: 1
:caption: Start

install
tutorials/galaxy
tutorials/vortex
tutorials/tube
gallery
migration
```

```{toctree}
:maxdepth: 1
:caption: Guides

reading
fields
maps_and_profiles
neighbours_and_gravity
rays
gpu
catalogues
halos
exports
movies
viewer
```

```{toctree}
:maxdepth: 1
:caption: Reference

recipes
api
extending
```
