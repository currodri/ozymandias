# User guide

One page for each thing you may want to do. Start with reading and fields; the others stand alone.

## Read and define

::::{grid} 1 2 2 2
:gutter: 3

:::{grid-item-card} Reading outputs
:link: reading
:link-type: doc

Regions, families of particles, file layouts and settings.
:::
:::{grid-item-card} Defining your own fields
:link: fields
:link-type: doc

Expressions, Python functions, units and field files.
:::
::::

## Measure

::::{grid} 1 2 2 2
:gutter: 3

:::{grid-item-card} Maps, histograms, profiles and fluxes
:link: maps_and_profiles
:link-type: doc

Any field, any angle, weighted as you choose.
:::
:::{grid-item-card} Neighbours, gradients and gravity
:link: neighbours_and_gravity
:link-type: doc

Operators that work across refinement levels.
:::
:::{grid-item-card} Ray-tracing and all-sky maps
:link: rays
:link-type: doc

Cameras, HEALPix, emission and absorption.
:::
:::{grid-item-card} GPUs
:link: gpu
:link-type: doc

Tracing rays on Apple and NVIDIA cards.
:::
::::

## Objects

::::{grid} 1 2 2 2
:gutter: 3

:::{grid-item-card} Finding halos and linking them in time
:link: halos
:link-type: doc

AdaptaHOP, friends-of-friends and merger trees.
:::
:::{grid-item-card} Catalogues and stored results
:link: catalogues
:link-type: doc

Read catalogues, and keep results with their origin.
:::
::::

## Show and share

::::{grid} 1 2 2 2
:gutter: 3

:::{grid-item-card} Movies
:link: movies
:link-type: doc

From RAMSES movie maps or your own views.
:::
:::{grid-item-card} The 3D viewer
:link: viewer
:link-type: doc

Fly through every cell of an output.
:::
:::{grid-item-card} Grids and files for other programs
:link: exports
:link-type: doc

Uniform grids, ParaView, SKIRT and DisPerSE.
:::
::::

```{toctree}
:hidden:
:maxdepth: 1
:caption: Read and define

reading
fields
```

```{toctree}
:hidden:
:maxdepth: 1
:caption: Measure

maps_and_profiles
neighbours_and_gravity
rays
gpu
```

```{toctree}
:hidden:
:maxdepth: 1
:caption: Objects

halos
catalogues
```

```{toctree}
:hidden:
:maxdepth: 1
:caption: Show and share

movies
viewer
exports
```
