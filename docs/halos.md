# Finding halos and linking them in time

```python
ds = oz.load("output_00012")
cat = oz.find_halos(ds.particles("dm"), threshold=178, members=100)

cat.halos["mass"].to("Msun"), cat.halos["virial_radius"].to("kpc"), cat.halos["position"]
cat.halos.members(0, "particles")            # identifiers of the particles of the first halo
cat.halos.members(0, "rows")                 # their rows in the table
```

The result is a catalogue like those that `open_catalog` reads, with the column names of HaloMaker. `ID`, `host`,
`hostsub` and `nextsub` count from 1; `level` is 1 for halos and more for subhalos. The members of a halo do not include those
of its subhalos.

Any table of particles works, also a filtered one, such as the stars of a run for galaxies. Older outputs do not tell stars from
dark matter by name: take `ds.particles().where("birth_time == 0")`. `mass` and `velocity` are
fields or expressions of yours. An output that is not cosmological has no mean density, so give the one that the
thresholds multiply:

```python
galaxies = oz.find_halos(ds.particles("star"), reference=(1e3, "Msun/kpc**3"), threshold=80, overdensity=200)
```

## Methods

| `method` | |
|---|---|
| `"MSM"` (default) | AdaptaHOP; the most massive part of a halo is the halo itself, the others are subhalos |
| `"DPM"` | the same with the densest part |
| `"BHM"` | the same with the part that continues the halo of the `previous` catalogue |
| `"HOP"` | AdaptaHOP without subhalos |
| `"FOF"` | friends of friends, with `linking` in units of the mean separation |

AdaptaHOP and HaloMaker are the work of S. Colombi, D. Tweed, J. Devriendt, J. Blaizot and others, ported with permission.
Please cite Aubert, Pichon & Colombi (2004) and Tweed et al. (2009).

Main settings (`help(oz.find_halos)` has all), with HaloMaker's names:

| Here | `input_HaloMaker.dat` | |
|---|---|---|
| `threshold` | `rhot` | least density of a halo particle; `"bryan-norman"` is what `-DBN98` does |
| `members` | `n` | least number of particles |
| `neighbours`, `hops` | `nvoisins`, `nhop` | particles for the density, and for the climb to its peaks |
| `fudge`, `peak` | `fudge`, `alphap` | significance of a part, and its least contrast |
| `linking` | `b` | |
| `center` | `cdm`, `ssm` | `"mass"`, `"shrinking"` or `"density"` |

There are no compilation options. If particles have different masses, `contaminated` marks the halos that have a heavier one,
themselves or in a relative.

## Compared with HaloMaker

`oz.find_halos(..., **HALOMAKER)`, with `from ozymandias.finders import HALOMAKER`, repeats HaloMaker: single precision, and
its treatment of a lone halo. In the test suite each AdaptaHOP method then gives **every particle the same halo** as the
Fortran, and friends of friends gives the same groups.

Without `HALOMAKER`, and in all other respects, these differences are deliberate:

- **A lone halo is found.** If only one halo of a box passes the criteria, HaloMaker does not record it, and goes on to split
  it at higher densities. This matters for zooms and isolated galaxies. (`lone_halo=False` for the old behaviour.)
- **Shrinking spheres.** When the last particles leave the sphere together, HaloMaker's centre jumps to the first particle in
  the file. Here the search stops with the last good centre.
- **Top-hat overdensity.** HaloMaker's formula has an extra factor (1+z)³ in the term of the cosmological constant. For
  Ωm = 0.3 it gives 226 instead of 201 at z = 1, and 217 instead of 178 at z = 10. It sets the virial radius of halos that do not
  satisfy the virial theorem.
- **Friends of friends** links particles up to the linking length. HaloMaker can link up to twice that in small crowded cells.
- Constants are the current ones; HaloMaker's megaparsec is 0.2% short and its solar mass and critical density are rounded.
- What cannot be defined is NaN, where HaloMaker stops.
- `virial_temperature` is left out, because it assumes a mean molecular weight. Yours is one line from `virial_velocity`.

HaloMaker's estimate of the potential energy of halos with 1000 particles or more is kept: that of an ellipsoid with the same
moments, good to 10–15%. With fewer particles it is summed over all pairs.

A region works too (`ds.particles("dm", region=...)`), but halos cut by its edge are incomplete.

## Merger trees

```python
cats = [oz.find_halos(oz.load(f"output_{n:05d}").particles("dm"), members=100) for n in range(7, 20)]
cat = oz.link_halos(cats, outputs=range(7, 20))
i = cat.tree.row(1, output=19)
main = cat.halos[cat.tree.main_branch(i)]
```

`link_halos` also takes catalogues of HaloMaker files that list their particles. It returns what `open_catalog` gives for a
TreeMaker file: one table with the halos of all outputs, and the links in `tree` (see [catalogues](catalogues.md)).

A halo goes to the halo that receives most of its mass. A subhalo left without a progenitor takes over a halo that gave it more
than half of its mass, if that was not needed elsewhere; `fragment` marks halos that only came out of others. With
`simplify=False` every exchange of mass is kept, and `tree.shares(i)` gives the part of the mass that came from each progenitor.

Particles weigh the same unless you give `mass=(identifiers, masses)`.

On 13 outputs of a cosmological zoom (1398 halos), links, main progenitors and fragments are the same as TreeMaker's.
TreeMaker's options `R_DADLESS_SUB` and `COL_TREE`, which remove subhalos from the tree, are not ported.
