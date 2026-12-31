# From the Fortran version

The Fortran library is version 1.0, on the `v1.0` branch, and is imported as `ozy`. Version 3 is imported as `ozymandias`, needs no
compiler, and shares no code with it. Install them in separate environments.

## What you need to do

1. **Turn your settings into TOML**, if you had an `ozy_settings.py` to name the variables. The file is parsed, not run:

   ```bash
   ozy convert-settings ozy_settings.py -o run.toml
   ```

   and use it with `oz.load("output_00017", config="run.toml")`. Recent outputs describe themselves and need none.
2. **Define your variables.** `gas/temperature` and its 74 companions are gone. Copy the ones you use from the
   [recipes](recipes.md), check their assumptions, and keep them in a field file of your own.
3. **Keep your catalogues.** `oz.open_catalog("ozy_00035.hdf5")` reads the old HDF5 files, with their stored profiles,
   phase diagrams and flows, and [corrects some columns](catalogues.md).

## The same thing in both

| Fortran version | Version 3 |
|---|---|
| `ozy.Snapshot(path)` | `ds = oz.load(path)` |
| `ozy.load("ozy_00035.hdf5")` | `cat = oz.open_catalog("ozy_00035.hdf5")` |
| `obj.galaxies[0].mass["stellar"]` | `cat.galaxies["mass.stellar"][0]` |
| `init_region(group, "sphere", rmax=(0.2, "rvir"))` | `ds.sphere(center, 0.2 * rvir)`, also `ds.box` and `ds.cylinder` |
| filter `"temperature/</1e5/K"` | `gas.where("temperature < 1e5 * unit('K')")`; the old text works too |
| `do_projection(group, ["gas/density"], weight=["gas/density"], pov="faceon")` | `gas.project("density", weight="density", los="faceon")` |
| `do_healpix_projection(group, vars, nside=32)` | `gas.trace(oz.Healpix(32, position), fields)` |
| `compute_profile_hydro(group, file, "r_sphere", ...)` | `gas.profile("radius", fields, weight=...)` |
| `compute_histogram_hydro(...)` | `gas.histogram([x, y], weight=...)` |
| `integrate_hydro(...)` | `gas.sum(field)`, `gas.mean(field, weight)` |
| `sfr_100`, `age` of stars | [`ds.age(stars.raw("birth_time"))`](reading.md#ages-and-star-formation-rates) |
| `remove_subs=True`, tag files | `particles.outside(spheres)`, `particles.where(np.isin(...))` |
| `compute_flows(group, file, "outflow", ...)` | `gas.flux(field, radius, thickness, direction="out")` |
| `unigrid_amr(...)` | `gas.grid(fields, resolution=...)` |
| `export2skirt`, `export2disperse`, `basicexport2txt` | `oz.export.skirt`, `oz.export.disperse`, `oz.export.text` |
| `build_HaloMaker(...)` | `oz.find_halos(ds.particles("dm"), ...)` |
| `run_progen(...)`, TreeMaker | `oz.link_halos(...)` |
| results saved into the catalogue | `oz.Store("results.h5")` |

`gas` stands for `ds.cells(region, frame=ds.frame(center, axis=L, bulk_velocity=v))`. The frame gives `radius`, `rhat`,
`axis` and the directions `"faceon"` and `"edgeon"` their meaning. Set it yourself: the Fortran version
took the velocity and angular momentum of the galaxy for this, unless told otherwise.

## Names

| Fortran version | Version 3 |
|---|---|
| `gas/density`, `star/mass` | `density` on `ds.cells()`, `mass` on `ds.particles("star")` |
| `r_sphere`, `d_euclid` | `radius` |
| `r_cyl` | define `norm(cross(axis, offset))` |
| `v_sphere_r` | define `dot(velocity - bulk_velocity, rhat)` |
| `v_magnitude` | define `norm(velocity - bulk_velocity)` |
| weight `cumulative` | `gas.sum(field)`; a map without `weight` |
| weights `count`, `volume` | `weight="1"`, `weight="volume"` |

## Numbers that will differ

These are errors that the Fortran version had until December 2026. They are now corrected on the `v1.0` branch, except for
all-sky maps, which do not work there. Results made before then keep them. Version 3 is tested against exact solutions instead.

| In the Fortran version | Effect |
|---|---|
| Gradients beside cells of the same level | 1.5 times too small, and with the opposite sign. Ratios of a gradient to gravity keep the factor of 1.5 |
| Star formation rates in recent catalogues | the mass of young stars in code units, labelled as Msun/yr |
| Temperature and entropy without radiation | density and pressure swapped when reading the mean molecular weight |
| `net_cooling`, cooling times | wrong interpolation, and Compton terms from the wrong table |
| Energy densities, cooling and heating rates | a unit 4 pi too large |
| Densities of HI, HII and hydrogen | the hydrogen fraction is missing |
| Maps | cells half a cell off, and columns that smoothing does not conserve |
| `kinetic_energy` | uses the speed instead of its square |
| `grav_magpfrsphere*` | divides by the radial magnetic field |
| `escape_velocity` | not a number where the potential is negative |
| Integrals and profiles that use the cell size | wrong if `boxlen` is not 1 |
| All-sky maps of several variables | weights are added once for each variable |

If a published result rests on one of these, repeat it before you compare.

## Not in version 3

The other plotting functions have no counterpart: maps, profiles and histograms are arrays with units for Matplotlib. For
`plot_single_galaxy_projection` use [`oz.picture`](maps_and_profiles.md#pictures). The cubic interpolation of cooling tables and the
diffusion coefficients of cosmic rays are left to your field files.
