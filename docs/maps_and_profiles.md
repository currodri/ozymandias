# Maps, histograms, profiles and fluxes

Everything here takes field names or expressions, on cells, particles or a filtered part of them.

```python
gas = ds.cells(ds.sphere(center, (20, "kpc")))
m = gas.project(["density", "speed"], weight="density", los=[1, 2, 3], resolution=1024)
oz.picture(m)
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

## Pictures

`oz.picture` draws maps, slices and views of cameras edge to edge, without axes. The redshift (or the time, if the simulation
does not expand), a scale bar and the colour bars are written on the images. It needs Matplotlib and returns a figure.

```python
rows = [gas.project(["density", "speed"], weight="density", los=los, width=(width, "kpc"))
        for los, width in (("faceon", (20, 20)), ("edgeon", (20, 10)))]
fig = oz.picture(rows, [
    oz.Panel("density", "gas", "g/cm**3", "magma"),
    oz.Panel("speed", "speed", "km/s", "viridis", "linear", limits=(0, 300)),
], circles=(8, "kpc"))
fig.savefig("galaxy.png")
```

- The items of `maps` are rows, and a row can be a list of maps: `[[a, b], [c, d]]`. One row of two maps is `[[a, b]]`.
- Rows share the colours of each column, so each bar is drawn once. Heights follow the shape of the maps.
- A panel shows a map or an expression of maps, in any unit. Without `limits`, the colours cover all but the lowest 1% and the
  highest 0.2% of the pixels. Three fields make a red, green and blue image, and `streamlines` draws a vector over a panel.
- Black is where there is no data; on a logarithmic scale zero has the lowest colour.
- `fig.axes` are the panels, in code lengths from the centre, to draw more on them.

The words are white, or dark where the image is bright.

## The style of other plots

Profiles, histograms and spectra are drawn with Matplotlib as usual. The package has a style for them, used only if you ask
for it, and two helpers:

```python
oz.use_style()
fig, ax = plt.subplots()
for name in ("P_thermal", "P_magnetic"):
    ax.loglog(p.centers.to("kpc"), p[name].to("erg/cm**3"), label=name)
oz.label_lines(ax)                        # names at the ends of the lines instead of a legend

fig, ax = plt.subplots()
image = ax.pcolormesh(x, y, mass.T, norm=LogNorm(), cmap="magma_r")
oz.colorbar(image, "mass [M⊙]")           # slim, above the axes, with its numbers inside
```

Axes are open, plots have little empty space, and the first five colours differ for every kind of colour vision. The typeface is
[Fira Sans](https://github.com/mozilla/Fira), which comes with the package under the SIL Open Font License, so figures look the
same on every machine and need no LaTeX. `plt.rcdefaults()` goes back to the usual look.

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
negative. The velocity is the one in the file: for a galaxy that moves through the box, give the frame its motion and
use `velocity="velocity - bulk_velocity"`. Cells are split into `samples**3` parts, because layers can be thinner than cells, but values are
constant within a cell: for a smooth flow the error falls with the square of the cell size.
