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
| `halomaker` | `tree_bricks*`, dark matter or stars, single or double precision | generated files only |

The format is recognised from the content. Column names are those of the file, or of `halomaker.py` for bricks.

## Stored profiles, histograms and flows

```python
stored = cat.galaxies.results[33]["profiles"]        # galaxy in row 33: name -> result
profile = stored["r_sphere|none|sphere"]
profile.settings, profile["xdata"]
```

## Version 1 has wrong units for HaloMaker quantities

`ozy/read_HaloMaker.py` gave code units to numbers that HaloMaker writes in other units:

| Column | Version 1 says | It is |
|---|---|---|
| `radius.total`, `virial_quantities.radius` | `code_length` | physical Mpc |
| `virial_quantities.cvel` | `code_velocity` | km/s |
| `virial_quantities.temperature` | `code_temperature` | K |
| `energies.total_kinetic` | code energy | 1e11 Msun km²/s² |
| `angular_mom.total` | code units | 1e11 Msun Mpc km/s |
| `energies.total_potential` | potential energy | a copy of the kinetic energy |

HaloMaker computes the virial velocity as sqrt(G M / R). For the galaxies in the test files this holds to 0.5% with R in
Mpc, and fails by the size of the box in Mpc with R in code lengths. So **radii are too large by the physical box size in Mpc**, for
example 2.4 times at z = 4.1 in a box of 2.43 Mpc.

`open_catalog` corrects these columns when the numbers show the problem, warns, and lists each change in
`cat.corrections`. `correct=False` gives the file as it is.

**It cannot correct what version 1 computed with those radii**: apertures, profiles and flow surfaces set in units of Rvir
were taken at the wrong radius. In `test_00035`, the flow surface "at 0.2 Rvir" lies at 0.49 Rvir. Compute them again.

## HaloMaker positions

HaloMaker counts from the centre of the box, in Mpc or in fractions of the box depending on the version. Pass the output to
get code lengths from the corner, and the unit when it cannot be told from the numbers:

```python
halos = oz.open_catalog("tree_bricks035", ds=ds, positions="box").halos
```
