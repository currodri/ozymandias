# Ray-tracing and all-sky maps

Choose a camera, then what to do along its rays. Fields can be any expression, on all cells, a region
or a filtered part; space without cells is empty.

```python
import ozymandias as oz

gas = ds.cells(ds.sphere(center, (30, "kpc")))
sky = gas.trace(oz.Healpix(256, position=sun), "density")          # column in every direction
sky["density"].to("g/cm**2")                                       # ring order, as healpy expects
```

`examples/projection_modes.py` draws every kind of view of one output, as a figure to compare and a script to copy.

## Cameras

| Camera | Rays |
|---|---|
| `Parallel(los, up, width, resolution, depth)` | the same view as `project` |
| `Perspective(position, towards, up, fov, resolution, near, far)` | a pinhole camera, also inside the box; `fov` in degrees across the image |
| `Healpix(nside, position, near, far, nested)` | the whole sky in pixels of equal area |
| `Lines(start, end)` | between pairs of points, in 1D, 2D or 3D |

`samples=4` averages 4 x 4 rays per pixel. Distances count from the camera. One ray sees only the cells on
its path, so small cells between rays are missed: raise `samples` or `nside` when totals matter.
For plain column maps `project` is exact. Large images can use a [GPU](gpu.md).

## What to do along the rays

```python
gas.trace(camera, "density")                                   # integral
gas.trace(camera, "temperature", weight="density")             # weighted mean
gas.trace(camera, "density", operation="max")                  # largest value
gas.trace(oz.Healpix(64), "density", per_solid_angle=True)     # mass per steradian
```

**Light.** `radiate` solves emission and absorption from the observer outwards, without scattering. You
define both; within a cell they are constant and the solution is exact.

```python
image = gas.radiate(camera, ["red", "green", "blue"], ["kappa_r", "kappa_g", "kappa_b"])
image["red"], image.optical_depth["red"]
```

**Spectra.** `crossings` lists the cells each ray meets, in order, for your own line profiles.

```python
hits = gas.crossings(oz.Lines(quasar, observer))
rows, distance, length = hits[0]
column = gas["density"][rows] * length
```

## Accuracy

- Path lengths in cells add up to the full path to round-off, also for rays along cell faces and edges.
- Lines through a RAMSES output with levels 6-11 gave the same cells, lengths and densities as yt.
- Results are identical for any number of threads.
- In a periodic box, `Parallel` and `Perspective` show one box centred on the frame, `Healpix` one box centred on
  the observer, and `Lines` continue through as many copies as they cross.
