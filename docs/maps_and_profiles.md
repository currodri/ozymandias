# Maps, histograms, profiles and fluxes

Everything here takes field names or expressions, on cells, particles or a filtered part of them.

```python
gas = ds.cells(ds.sphere(center, (20, "kpc")))
m = gas.project(["density", "speed"], weight="density", los=[1, 2, 3], resolution=1024)
plt.imshow(m["speed"].to("km/s"), origin="lower", extent=m.extent_in("kpc"))
```

`examples/projection_modes.py` draws every kind of view of one output.

## Projections

- Without `weight`: the integral along the line of sight for 3D cells, the pixel mean for 2D
  cells, the sum per area for particles. With `weight`: the weighted mean. Pixels without data are NaN.
- Weights of cells are quantities per volume, because a map already counts the size of each cell: a mean by mass is
  `weight="density"`. A total such as `density * volume` is refused. Histograms and profiles are the opposite: there
  each cell is one entry, and a mean by mass is `weight="density * volume"`.
- `los` points towards the observer: a vector, `"x"`, `"y"`, `"z"`, or `"faceon"` / `"edgeon"`
  relative to the frame axis. `up` sets the roll. Images are `(ny, nx)` with y upwards.
- `depth` keeps a slab of that thickness around the centre, cutting cells exactly.
- `smooth=1` blurs each cell by a Gaussian of one cell size. It conserves the total, but in views
  that are not periodic part of it spreads beyond the image.
- Pixels are square; `m.pixel` is their size and `m.weights` the summed weight in each.

| Items | Method | Conserves the total | Error per pixel |
|---|---|---|---|
| Cells, view along the grid | exact overlap | yes | round-off |
| Tilted cells wider than a pixel | shared footprints, interpolated between 1/16 pixel offsets | yes | up to 1/64 of the image maximum next to sharp edges; 0.16% or less on average in tests |
| The same with `exact=True` | exact volume behind each pixel | yes | round-off |
| Tilted cells narrower than a pixel | square of the same mass, centre and second moments | yes | up to 3% in tests with a uniform box, largest for few pixels |
| Particles | cloud in cell | yes | - |

"Conserves" holds when the image contains everything. Results are bit-identical for any number of threads.

In a periodic box, cells are placed at their copy nearest to the centre. Views along the grid no larger
than the box also show the other half of cells that cross its edge. Tilted or larger views do not.

## Slices

`gas.slice("density", los="x")` gives each pixel the value of the cell under its centre.

## Histograms and profiles

```python
h = gas.histogram(["density", "speed"], bins=100, weight="density * volume", log=True)
p = gas.profile(
    "radius", "speed", bins=30, limits=(0, 20, "kpc"), weight="density * volume", quantiles=[0.16, 0.5, 0.84]
)
p["speed"], p.std["speed"], p.quantiles["speed"], p.count
```

Any number of axes works. Bins follow `numpy.histogram`: the last includes its upper edge. With `log=True`,
values of zero or less fall outside, so a sum over the bins can be less than the total. Default profile weights are the
volume for cells and 1 for particles. Empty bins are NaN.
`gas.sum(field)` and `gas.mean(field, weight)` give totals.

## Fluxes

```python
gas.flux("density", radius=(10, "kpc"), thickness=(1, "kpc"), direction="out")
gas.flux("density", height=(5, "kpc"), thickness=(1, "kpc"))  # plane across the frame axis
```

This is the integral of `field * (velocity . normal)` over the layer, divided by its thickness; inflow is
negative. Cells are split into `samples**3` parts, because layers can be thinner than cells, but values are
constant within a cell: for a smooth flow the error falls with the square of the cell size.
