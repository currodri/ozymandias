# Movies

From the maps that RAMSES writes while it runs (`movie1/`, `movie2/`, ...), from views of snapshots, or of a
[flight through one snapshot](#flights). Install
with `pip install "ozymandias-ramses[movies]"`, which adds Matplotlib and an ffmpeg; one in the `PATH` is used first.

```bash
ozy movie RUN                                     # what is there?
ozy movie RUN --panel dens                        # colours chosen for you
ozy movie RUN --camera 2 -o cloud.mp4 --option sinks=true \
    --panel 'nH [cm**-3]=dens*0.76/m_p:magma:log:30:3e4' --panel 'T [K]=TK:inferno:log:3:100'
ozy movie cloud.toml                              # everything in a file: see examples/movie.toml
```

A panel is `LABEL [UNIT]=FIELD:COLORMAP:log|lin:MIN:MAX`, where only `FIELD` is needed.

```python
from ozymandias.movies import MovieMaps, Panel, Snapshots, make_movie

maps = MovieMaps("run", camera=1)
maps[12]["dens"].to("g/cm**3")  # one map, with the units of its own frame
maps[12].eval("dens * 0.76 / m_p", "cm**-3")

make_movie(maps, [Panel("dens", limits=(1, 1e4)), "TK"], "run.mp4", sinks=True)
make_movie({"with": maps, "without": MovieMaps("other")}, ["dens", "TK"], "compare.mp4")
```

Frames look like [pictures](maps_and_profiles.md#pictures): edge to edge, with bars, scale and redshift on the images. In a
comparison each source is a row. Text is white or dark, whichever suits the whole movie, so that nothing flickers.

Fields are [expressions](fields.md) of the maps, and the same field files work. Images also have
`pixel_area`: `Panel("stars / pixel_area", units="Msun/kpc**2", blur=1)`.

## From snapshots

```python
def view(ds):
    return ds.cells().project(["density", "velocity_x", "velocity_y"], weight="density", width=0.5)


make_movie(
    Snapshots("run/output_*", view), Panel("density", streamlines=("velocity_x", "velocity_y")), "s.mp4"
)
```

`view` may return anything `project` or `slice` gives; panels then use the fields in it. Views are computed one
after the other with all threads. With `frames="folder"` they and the images are kept, and `resume=True`
continues from there. It does not notice that settings changed: use a new folder then.

(flights)=
## Flights through a snapshot

Say where the camera starts and ends, what it looks at, and what each panel shows:

```python
from ozymandias.movies import Panel, fly_through

fly_through(
    ds.cells(),
    [start, end],  # more points between them make a curve
    [Panel("n_H", label="hydrogen"), Panel("temperature", colormap="inferno")],
    "flight.mp4",
    look_at=core,
    method={"n_H": "column", "temperature": "mean"},
    weight="density",
    seconds=10,
    fps=30,
)
```

```bash
ozy fly output_00017 --from 0.3,0,1.2 --to '1.9,1.7,1.6 pc' --look-at max:density --pace zoom \
    --panel 'column [g/cm**2]=density' --seconds 10 --fps 30 -o flight.mp4
```

`max:FIELD` is the cell with the largest value. `examples/fly_through.py` made the film in the [gallery](gallery.md).

| | |
|---|---|
| `method` | `"column"`, `"mean"` (by `weight`), `"max"`, or `"light"`: fields are emission, and `absorption` an inverse length |
| `look_at` | a place, or one for each point of the path; without it the camera looks ahead |
| `pace` | `"smooth"` starts and stops gently, `"even"` does not, `"zoom"` also slows down as it comes closer to `look_at` |
| `fov`, `up`, `near`, `far` | angle across the image in degrees; which way is up; nearest and farthest distance that is seen |
| `resolution`, `samples` | pixels of each panel, and rays per pixel along each axis |
| `backend` | `"auto"` uses a [GPU](gpu.md) if there is one |

Options of `make_movie` work too; `quality=25` makes smaller files. A path saved by the [viewer](viewer.md#flights) can
replace the points: `ozy fly OUTPUT --path saved.json --panel density`.

The scale bar holds at the distance of `look_at`: what is nearer looks larger. Close to the camera you see single cells.
In a periodic box the camera sees one box, centred on the frame of the cells.

A flight of 300 frames of 1280 x 720 pixels through 832,000 cells took 39 s on an M4 Max, with 4 rays per pixel.

## Options

| `Panel` | |
|---|---|
| `limits` | two numbers; `"follow"`, a cubic through the limits of the frames; or nothing: the same for all, from the 1st to the 99.8th percentile (`percentiles`) |
| `scale`, `colormap`, `label`, `units` | `"log"` or `"linear"`, any Matplotlib name, ... On a log scale zero has the lowest colour. Black is where there is no data |
| `blur` | Gaussian in pixels, for maps of particles |
| `streamlines` | two components along the image axes |
| `field` | three fields make a red, green and blue composite, with three pairs of `limits` |

| `make_movie` | |
|---|---|
| `first`, `last`, `every`, `fps` | which frames, how fast |
| `clock` | `"auto"`: redshift if the box expands, else time. `"redshift"`, `"time"` (age of the universe), `"none"` |
| `start` | time that counts as zero: `(5, "Myr")` |
| `quality` | CRF of the .mp4, 18 by default; higher numbers make smaller files |
| `sinks`, `scale_bar`, `title`, `columns`, `size`, `dpi`, `processes` | |

`.gif` works as well as `.mp4`. Frames without all the maps that the panels need are left out.
In a comparison, a run without a frame near that time shows an empty row.

Drawing four panels takes about 0.2 s per frame and process, nearly all of it in Matplotlib; starting up adds about
2 s to every movie. 34 frames of 1024² pixels took 5 s on an M4 Max that was also running other work.

## What RAMSES writes

Checked against `amr/movie.f90`. On a real run, Ozymandias' own projection of a snapshot agrees with the map that RAMSES
wrote at the same time to 6e-8, the precision of the file.

- `P` is the **total energy density**, not the pressure, and `|v|` is **√ρ·v**.
- `temp` is T/μ. `dm` and `stars` are masses per pixel. `varNN` has no units here: declare them yourself.
- Cells are averaged with their mass unless `method_frame` says otherwise: `maps[12].image.weight`.
- A `y` camera shows x to the right and z upwards. That is a mirror image; our `los="y"` is not mirrored.
- Units come from the `info` file of the frame, or, without expansion, from an output of the run.
- Sinks need the position of the camera, which is only in the namelist. It is found in the outputs, or give
  `namelist=`. Moving and turning cameras and perspective are followed.
