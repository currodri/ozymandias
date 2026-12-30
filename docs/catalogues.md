# Catalogues

```python
cat = oz.open_catalog("Groups/ozy_00035.hdf5")
cat.galaxies["mass.stellar"].to("Msun")              # columns, with units
big = cat.galaxies[cat.galaxies["npart"] > 1000]     # rows, by mask or index
big.members(0)                                       # identifiers of the particles of one object
cat.info["redshift"], cat.halos.keys()
```

| Format | Files | Tested on |
|---|---|---|
| `ozy_v1` | HDF5 catalogues of the Fortran version | three real catalogues |
| `halomaker` | `tree_bricks*`, dark matter or stars, with or without particle lists | six real files |

The format is recognised from the content. Column names are those of the file, or of `halomaker.py` for bricks.

## Stored profiles, histograms and flows

```python
stored = cat.galaxies.results[33]["profiles"]        # galaxy in row 33: name -> result
profile = stored["r_sphere|none|sphere"]
profile.settings, profile["xdata"]
```

## HaloMaker's unit of length

HaloMaker takes positions to be in Mpc from the centre of the box. Some versions, among them the one used with version 1 of
Ozymandias, were given fractions of the box instead. Say which when the positions do not tell:

```python
halos = oz.open_catalog("tree_bricks035", ds=ds, lengths="box").halos     # ds: the matching output
halos = oz.open_catalog("tree_bricks035", lengths="Mpc").halos
```

With `"box"`, lengths become code lengths. The virial velocity and temperature, the potential and total energies
and the spin, which HaloMaker derived from those lengths as if they were Mpc, are corrected by the power of the
box size that this mistake introduced.

This was checked against the particles of two cosmological outputs: the farthest member of a halo lies at the catalogue's
radius to 5 digits, and for halos of dark matter alone the mass, kinetic energy and angular momentum of the members agree
with the file up to one common factor of 1.009 in mass.

## What version 1 got wrong

Masses, positions, velocities, **radii** and thus apertures in units of Rvir are right. These columns are not, and
`open_catalog` corrects them with a warning, listing each change in `cat.corrections`:

| Column | Version 1 says | It is |
|---|---|---|
| `virial_quantities.cvel` | `code_velocity` | km/s, too large by the square root of the box size in Mpc |
| `virial_quantities.temperature` | `code_temperature` | K, too large by the box size in Mpc |
| `energies.total_kinetic` | code energy | 1e11 Msun km²/s² |
| `angular_mom.total` | code units | 1e11 Msun code_length km/s; its direction is right |
| `energies.total_potential` | potential energy | a copy of the kinetic energy; removed |
| `spin` | | derived from the wrong potential energy; left as it is |

`correct=False` gives the file as it is.

## Matching objects

```python
from ozymandias.catalog import assign, nearest
reach = 0.3 * halos["virial_quantities.radius"].v
central = assign(galaxies["position"].v, halos["position"].v, reach, rank=stars, host_rank=mvir, width=1.0)
host = nearest(galaxies["position"].v, halos["position"].v, halos["radius.total"].v, width=1.0)
```

Both give the row of the host of each object, or -1. With `assign`, the largest hosts choose first and take the largest free
object in reach; with `nearest`, each object goes to the closest host that reaches it. `width` makes the box periodic.

# Keeping and sharing results

A `Store` is one HDF5 file of results, each with a record of how it was made.

```python
store = oz.Store("results.h5")
face = store.run("face-on", gas, "project", "density", los=L, width=(40, "kpc"))   # gas.project(...)
store.about("face-on")                      # method, arguments, selection, field definitions, snapshot, version
store.save("sample", cat.galaxies[big], note="more than 1000 particles")
```

`run` computes a result once. Later it is read from the file if everything that made it is the same: the snapshot, its
configuration, the region or filter, the arguments, every field definition, table and gravity source involved, and the
code. If anything changed it is computed again. A copy of the snapshot in another folder counts as the same.
For fields defined by Python functions, the text of the function counts, but not values it takes from outside.

To share the data behind a figure, without the simulation:

```python
store.export("figure2.h5", ["face-on"])
oz.Store("figure2.h5")["face-on"]["density"].to("g/cm**2")       # on another computer
```

The record holds the name of the output folder but not its path. Expressions are kept as you wrote them, so a table given by
its full path in `interp` shows that path.
