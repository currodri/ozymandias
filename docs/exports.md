# Grids and files for other programs

## Uniform grids

```python
gas = ds.cells(ds.box(center, (50, "kpc")))
g = gas.grid(["density", "temperature"], resolution=256)       # g["density"][i, j, k], x first
g = gas.grid("temperature", weight="density", level=12)        # pixels are the cells of level 12
dm = ds.particles("dm").grid("mass", resolution=256)           # mass per volume
```

Each cell is shared among the pixels it overlaps in proportion to the volume in each, so the mass of a density is kept:
`nansum(g.data["density"] * g.filled) * g.pixel**3`. `filled` is the share of each pixel covered by cells; pixels without any
are NaN. Particles count as clouds one pixel wide. It works in 1D and 2D too, and results can go in a `Store`.

Cells are chosen by their centre, so the edge of a region is ragged. For a grid without gaps, load more than you need
(`ds.cells(region, overlap=True)`) and give `center` and `width`.

## Files for other programs

No function replaces an existing file unless `replace=True`. Fields can be expressions, and units are converted.

### ParaView

```python
oz.export.vtk("gas.vtkhdf", gas, {"density": "g/cm**3", "velocity": "km/s"}, length="kpc")   # the mesh itself
oz.export.vtk("grid.vtkhdf", g, length="kpc")                                                # an image: best for volume rendering
oz.export.vtk("stars.vtkhdf", ds.particles("star"), ["mass"], length="kpc")
```

Numbers are float32, or float64 if their range needs it. Regions across a periodic edge come out in one piece.

### SKIRT 9

```python
oz.export.skirt("gas.txt", gas, {"mass density": "density", "metallicity": "metallicity",
                                 "temperature": "temperature", "velocity": "velocity"})
oz.export.skirt("stars.txt", stars, {"initial mass": "birth_mass", "metallicity": "metallicity", "age": "age"},
                size="50 * unit('pc') * mass / mass")
```

The left side is SKIRT's name for a column, the right side your field. The function knows the order and units of:

| File | Columns |
|---|---|
| medium | one of `mass density`, `mass`, `number density`, `number`; then `metallicity`, `temperature`, `velocity`, `magnetic field` |
| source | `velocity`, `velocity dispersion`, `current mass`, `bias`; then the parameters of the SED family in the order you give them |

Give other parameters as `(expression, unit)`. In SKIRT, turn on the `import...` option of every optional column that you wrote,
and no other. Positions are relative to the centre of the region.

### DisPerSE

```python
oz.export.disperse("dm.ND", ds.particles("dm"), length="Mpc", fraction=0.1)     # for delaunay_3D
oz.export.disperse("density.ND", g, "density", length="Mpc")                    # for mse
```

These are binary NDfield files, which record the box. `text=True` writes a table of positions instead: DisPerSE then takes the
extent of the points as the box, which is wrong for `-periodic`. DisPerSE accepts periodic boundaries only in cubic boxes.

DisPerSE takes the column names from the first line only, and skips rows with another number of columns. The particle files of
version 1 begin with a comment, and their second line has five words for three columns. To use them, replace both lines by
`# px py pz`.

### Tables

`oz.export.text("stars.txt", stars, {"identity": None, "mass": "Msun"})` writes any columns.

### What was checked

VTK 9.7 reads the ParaView files back with the right cells, volumes and values. The SKIRT and DisPerSE files were read by small
parsers written from the source code of those programs (December 2026), **not by the programs themselves**.
