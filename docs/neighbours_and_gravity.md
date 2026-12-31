# Neighbours, gradients and gravity

These are operators of the [expression language](fields.md), so they work in field files,
maps, profiles and filters.

| Operator | Gives |
|---|---|
| `grad(f)`, `div(v)`, `curl(v)` | derivatives; `reach=2` also uses cells two away, for a smoother result |
| `neighbours(f, reach=1, stat="mean")` | `mean`, `std`, `min` or `max` over the block of `2 * reach + 1` cells per axis |
| `accel("gas", "stars")`, `potential("gas")` | gravity of the masses you named |

```python
ds.define("support", "-dot(grad(pressure), rhat) / (density * dot(gravity, rhat))")
gas = ds.cells(ds.sphere(center, (20, "kpc")))
gas.profile("radius", "support", weight="density * volume")
```

The arguments can be any expression, including other derivatives. When you load a region, the
surrounding cells that a result needs are read automatically, so cells at its edge are as good as others.

## How derivatives work

- Slopes are least-squares fits to the neighbours along each axis. On a uniform grid this is the central
  difference, second-order accurate. A linear field is exact everywhere, also next to finer or coarser
  cells; a curved one is at least first order there.
- Finer neighbours enter as their average, coarser ones at their true centre.
- At walls the fit is one-sided. If an axis has no neighbour at all, the result is NaN.
- `x`, `position`, `offset` and `radius` jump across a periodic edge, and so do their derivatives.
- `neighbours` weights by volume. Its block is measured in the size of each cell, so it covers
  different lengths at different levels.

## Gravity

Name your masses, then use them. Install with `pip install "ozymandias-ramses[gravity]"`.

```python
ds.source("gas", ds.cells(), "density * volume")
ds.source("stars", ds.particles("star"), "mass", softening=(20, "pc"))
ds.source("sinks", positions, masses, softening=(5, "pc"))      # plain arrays
gas.eval("accel('gas', 'stars')", "cm/s**2")
gas.eval("0.5 * norm(velocity)**2 + potential('gas', 'stars')")
```

- The sum uses the Barnes-Hut tree of [pytreegrav](https://github.com/mikegrudic/pytreegrav).
  `theta` sets the accuracy (0.5 by default); `method="direct"` sums all pairs.
  The first call in each Python session takes about 15 s longer, while pytreegrav compiles.
- `softening` is the radius beyond which a body acts as a point. It is required for particles. Cells
  default to 1.18 cell sizes, which gives the potential of a uniform cube at its centre.
- A cell feels its own mass in `potential`; a particle does not.
- The masses stand alone in empty space. In periodic boxes each is placed at its copy nearest the source's
  centre: there are no images and no subtracted mean density. Only what you name pulls, so a
  source cut from a region misses everything outside.
- 3D only.

In RAMSES outputs, `gravity` is the acceleration the code used. RAMSES stores its potential divided by the
size of a level-0 cell (normally `boxlen`); Ozymandias puts that factor in the unit of `potential`, so
`-grad(potential)` equals `gravity` for any box. This has not been checked for mini-ramses.

## Looking things up

- `cells.at(points)` gives the row of the cell containing each point, or -1.
- `table.nearest(points, k)` gives distances and rows of the nearest cells or particles.
  `table.kdtree` is the SciPy tree behind it.
