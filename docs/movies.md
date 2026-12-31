# Movies

From the maps that RAMSES writes while it runs (`movie1/`, `movie2/`, ...) or from views of snapshots. Install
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
