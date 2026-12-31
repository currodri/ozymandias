# API

Import the package as `import ozymandias as oz`. Lengths are plain numbers in code units, or pairs such as `(20, "kpc")`.

## Opening things

```{eval-rst}
.. currentmodule:: ozymandias
.. autofunction:: load
.. autofunction:: open_catalog
.. autoclass:: Store
   :members:
```

## A snapshot

```{eval-rst}
.. autoclass:: Dataset
   :members:
   :undoc-members:
   :exclude-members: reader, meta, threads, units, fields, sources
```

## Cells and particles

`ds.cells()`, `ds.particles()` and `table.where(test)` all return tables with these methods. `table["name"]` gives a column with
units, `table.raw("name")` a plain array in code units.

```{eval-rst}
.. autoclass:: ozymandias.dataset.Cells
   :members:
   :inherited-members:
   :undoc-members:
```

## Cameras

```{eval-rst}
.. autoclass:: Parallel
.. autoclass:: Perspective
.. autoclass:: Healpix
.. autoclass:: Lines
```

## Results

```{eval-rst}
.. autoclass:: ozymandias.reduce.maps.Map
   :members:
   :exclude-members: basis, center, data, depth, extent, registry, units, weight, weights
.. autoclass:: ozymandias.reduce.bins.Histogram
   :members:
   :exclude-members: edges, log, names, values, weight
.. autoclass:: ozymandias.reduce.bins.Profile
   :members:
   :exclude-members: count, edges, log, max, mean, min, name, quantiles, std, weight, weights
```

## Halos

```{eval-rst}
.. autofunction:: find_halos
.. autofunction:: link_halos
```

## Catalogues

```{eval-rst}
.. autoclass:: ozymandias.catalog.Table
   :members:
.. autoclass:: ozymandias.catalog.MergerTree
   :members:
.. autofunction:: ozymandias.catalog.assign
.. autofunction:: ozymandias.catalog.nearest
```

## Export

```{eval-rst}
.. autofunction:: ozymandias.export.skirt
.. autofunction:: ozymandias.export.disperse
.. autofunction:: ozymandias.export.vtk
.. autofunction:: ozymandias.export.text
```

## Pictures

```{eval-rst}
.. autofunction:: picture
.. autoclass:: Panel
   :no-index:
.. autofunction:: use_style
.. autofunction:: label_lines
.. autofunction:: colorbar
```

## Movies

```{eval-rst}
.. automodule:: ozymandias.movies
   :members: make_movie, movie_from_settings, MovieMaps, Snapshots, Flight, fly_through, Panel
```

## The viewer

```{eval-rst}
.. autoclass:: ozymandias.viewer.look.Look
.. autoclass:: ozymandias.viewer.look.View
   :members: turned, moved, zoomed, camera
.. autoclass:: ozymandias.viewer.look.Path3D
   :members: add, at, around
```

`Scene`, which draws them, is described in [the viewer](viewer.md).

## Samples

```{eval-rst}
.. autofunction:: ozymandias.samples.write
.. autofunction:: ozymandias.samples.shock_tube
```
