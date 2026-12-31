# The 3D viewer

Every cell of a 3D output in a window that follows the mouse, drawn on the GPU (Metal on Apple computers, Vulkan or
DirectX elsewhere). Install it with `pip install "ozymandias-ramses[viewer]"`.

```bash
ozy view output_00017                                         # density
ozy view output_00017 --field velocity_z --weight density --colormap RdBu_r --sinks
ozy view output_00017 --center 0.6,0.6,0.57 --width "20 pc"   # read only this cube
ozy view output_00017 --fields my_fields.toml --field temperature
```

The coarse cells appear first and the finer ones follow as they are read. While something moves, the image gets
coarser if the GPU needs that to keep up; at rest it returns to full resolution and its edges are smoothed.

| Mouse and keys | |
|---|---|
| drag | turn |
| right drag, or shift and drag | move |
| wheel | zoom |
| double click | centre on the largest weight behind that place |
| `C`, `R` | centre on the largest weight of all; back to the first view |
| `1` `2` `3` `4` | light, max, column, mean |
| `P` | parallel rays |
| `K`, space | add this view to the path; play the path |
| `S` | save a picture (`ozy_DATE.png`) and all settings (`.json`) in the current folder |
| `H` | hide the panel |

In the panel, fields can be typed as [expressions](fields.md). The opacity curve lies over a histogram of the cells:
click to add a point, drag it, right click to remove it.

## What is drawn

- **light**: each cell shines in the colour of `field` and absorbs by the `weight` (the same field unless given),
  through the opacity `curve`. `strength` is the optical depth across the scene where the curve is 1.
- **max**, **column**, **mean**: the largest value, the integral, and the mean weighted by `weight` along each ray.
- **slice**: a plane, with or without what lies in front of it.
- **surface**: where the weight crosses a value. It follows the faces of the cells and is not interpolated.
- **points**: particles, sinks or any positions, hidden by the gas in front of them.

The rays visit the same cells as those of [`trace` and `radiate`](rays.md), and nothing is resampled to a grid.
Cells smaller than a pixel are replaced by the average of their parent; `detail=0` turns that off.

## Without a window

```python
from ozymandias.viewer import Look, Path3D, Scene, View

scene = Scene(ds)  # or Scene(ds, region=ds.sphere(center, (20, "pc")))
scene.look = Look("velocity_z", weight="density", colormap="RdBu_r", log=False, limits=(-5, 5), units="km/s")
scene.zoom_to(center, (10, "pc"))
scene.save("cloud.png", size=(3840, 2160))
scene.numbers()  # the values behind the image, with units

scene.look = scene.look.change(surface={"value": 1e4}, slice={"normal": (0, 0, 1), "position": 0.1})
scene.add_particles("star", by="mass", log=True)
scene.add_points("mine", x, color="red", size=6)
scene.show()  # a window with all this
```

## Flights

Add views in the window with `K`, press `S`, and then make the movie from the saved file:

```bash
ozy view output_00017 --open ozy_20261231_120000.json --movie flight.mp4 --size 1920x1080
```

or write the path yourself:

```python
path = Path3D().add(scene.view).add(scene.view.zoomed(10), seconds=4)
scene.movie(path, "zoom.mp4")
scene.movie(Path3D.around(scene.view, (0, 0, 1), seconds=12), "turn.mp4")
```

[`ozy fly`](movies.md#flights) follows the same saved path with bars, units and a scale on the film, and with several panels.

## Limits

- 3D outputs only, and one output at a time. Movies of many outputs are described [here](movies.md).
- The cells must fit in the memory of the GPU, at about 14 bytes each; one array
  can take 4 GB on an M4 Max, which is some 450 million cells. Choose a region or `levelmax` for larger outputs.
- The GPU works in 32-bit precision. In our tests its columns, maxima and means agree with `trace` to about 1e-5 of
  the largest value in the image.
- Over a remote connection without a display use `--picture` or `--movie`; these still need a GPU.
