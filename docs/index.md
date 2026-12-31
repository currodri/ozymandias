---
html_theme.sidebar_secondary.remove: true
---

# Ozymandias

:::::{container} oz-hero
::::{container} oz-hero-text
[Analysis of RAMSES simulations in Python]{.oz-kicker}

[Look on every cell.]{.oz-title}

From raw outputs to maps, gradients, halos and movies, in one, two or three dimensions. You define the physics;
Ozymandias does the reading, the geometry and the arithmetic.

```{button-ref} install
:ref-type: doc
:color: primary
:class: oz-button

Get started
```
```{button-ref} tutorials/index
:ref-type: doc
:color: light
:outline:
:class: oz-button

Tutorials
```
::::
:::::

[Hydrogen in NUT, a cosmological zoom of one galaxy, at z = 1.5: 30 kpc across.]{.oz-caption}

## What it does

::::{grid} 1 2 2 3
:gutter: 3

:::{grid-item-card} Maps at any angle
:img-top: images/card_maps.png
:img-alt: Maps at any angle
:link: maps_and_profiles
:link-type: doc

Any field or expression, seen from any direction. The mass in the map is the mass in the cells.
:::
:::{grid-item-card} Reads only what it needs
:img-top: images/card_mesh.png
:img-alt: Reads only what it needs
:link: reading
:link-type: doc

Ask for a region and only the files that hold it are opened, for uniform or refined meshes.
:::
:::{grid-item-card} Gradients across levels
:img-top: images/card_gradients.png
:img-alt: Gradients across levels
:link: neighbours_and_gravity
:link-type: doc

`grad`, `div`, `curl` and neighbour statistics on any field, exact for linear fields at level changes.
:::
:::{grid-item-card} Rays from anywhere
:img-top: images/card_rays.png
:img-alt: Rays from anywhere
:link: rays
:link-type: doc

Parallel, perspective and all-sky cameras, with emission and absorption, on CPU or GPU.
:::
:::{grid-item-card} A 3D viewer
:img-top: images/card_viewer.png
:img-alt: A 3D viewer
:link: viewer
:link-type: doc

Volumes, surfaces, slices and particles in a window that follows the mouse.
:::
:::{grid-item-card} Movies and halos
:img-top: images/card_movies.png
:img-alt: Movies and halos
:link: movies
:link-type: doc

Turn snapshots or RAMSES movie maps into films, find halos and link them in time.
:::
::::

## From galaxies to collapsing clouds

::::{grid} 1 1 2 2
:gutter: 3

:::{grid-item-card} A galaxy with cosmic rays and radiation
:img-top: images/nut_gas.jpg
:img-alt: Stars, hydrogen and temperature of the galaxy NUT, face-on and edge-on
:link: tutorials/nut
:link-type: doc
:class-card: oz-wide

NUT at z = 3.15: stars, hydrogen and temperature, face-on and edge-on. Its page has the code of every figure.
:::
:::{grid-item-card} A collapsing cloud
:img-top: images/cloud.jpg
:img-alt: Hydrogen around the densest point of a collapsing cloud, from two sides
:link: maps_and_profiles
:link-type: doc
:class-card: oz-wide

The densest point of a cloud and the filaments that feed it, from two sides. Six levels of refinement in one map.
:::
::::

## Your physics, in your words

::::{grid} 1 1 2 2
:gutter: 4

:::{grid-item}
There is no built-in temperature or Mach number, so no assumption is hidden from you. Write an expression with its
unit; it then works in every map, profile, filter and ray.

- Units are checked when you define a field, before any data is read.
- Definitions fit in a small file that you can share with a paper.
- Stored results remember the definitions that made them.

[Defining your own fields](fields.md)
:::
:::{grid-item}
```python
import ozymandias as oz

ds = oz.load("galaxy/output_00001")
gas = ds.cells(ds.sphere(ds.center, (15, "kpc")))

ds.define("mass", "density * volume", "Msun")
ds.define("push", "-grad(pressure) / density", "cm/s**2")

gas.project("density", los=[1, 2, 3])
gas.profile("radius", "norm(push)", weight="mass")
```
:::
::::

## Measured speeds

::::{grid} 1 2 4 4
:gutter: 3
:class-container: oz-speeds

:::{grid-item}
:class: oz-speed

[0.23]{.oz-value} [s]{.oz-unit}

to read 2.1 million cells from 128 files. yt takes 1.33 s and pynbody 1.77 s.
:::
:::{grid-item}
:class: oz-speed

[0.10]{.oz-value} [s]{.oz-unit}

for a 1024-pixel column density map of 0.83 million cells. yt takes 0.18 s.
:::
:::{grid-item}
:class: oz-speed

[0.05]{.oz-value} [s]{.oz-unit}

for the gradient of a field on 0.83 million refined cells.
:::
:::{grid-item}
:class: oz-speed

[29]{.oz-value} [ms]{.oz-unit}

for a million rays through the same cells, on the GPU of a laptop.
:::
::::

The first three on 16 cores of a server (AMD EPYC 9555) with files already in memory and code compiled; the last on an
Apple M4 Max. Conditions and limits are in the
[benchmarks](https://github.com/currodri/ozymandias/blob/master/benchmarks/README.md).

## Try it

```bash
pip install "ozymandias-ramses @ git+https://github.com/currodri/ozymandias"
ozy sample galaxy                    # a small output to try things on
ozy info galaxy/output_00001         # what does it contain?
```

Then follow the [3D tutorial](tutorials/galaxy.md), or see [what changes](migration.md) if you used the Fortran version.

```{toctree}
:hidden:
:maxdepth: 2

Install <install>
Tutorials <tutorials/index>
User guide <guide>
Gallery <gallery>
Reference <reference>
From Fortran <migration>
```
