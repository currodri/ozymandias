# Ozymandias 1.0 (legacy)

The Fortran and Python version of Ozymandias, for the analysis of cosmological RAMSES simulations. It is kept
as it was used until 2026, with its known errors corrected, and is no longer developed. For new work use
version 3, rewritten in Python: see its [documentation](https://currodri.github.io/ozymandias/).

This branch also holds what used to be on `sphinx`, `yohan` and `public_ramses`.

## Install

Build the three Fortran modules, then install the package. It was last tested with gfortran, Python 3.10,
NumPy 1.26, f90wrap 0.2.16 (0.3 writes code that Python cannot read) and SciPy below 1.13.

```bash
for d in amr part visualisation; do (cd ozy/$d && make F90=gfortran USE_HEALPIX=0); done
pip install -e .
```

Options of `make`: `UPRE=4` for hydrodynamics and gravity stored in single precision (SPHINX), and `RTPRE=4` or
`8` for the radiation.

## Corrected in December 2026

**Results made before these corrections are affected.** Sums and averages were checked against version 3, on
outputs with known answers and on three real ones: volume, mass and kinetic energy agree to 14 digits.

| Quantity | What was wrong |
|---|---|
| Star formation rates | Recent versions left out the division by time: catalogues hold the mass of young stars in code units, labelled as Msun/yr |
| Star formation rates | Outputs without an initial mass read an unrelated number from memory; now the present mass, plus what supernovae removed after 10 Myr (`eta_sn`) |
| Volumes, masses and all else made from the size of a cell | Too small by `boxlen` cubed when `boxlen` is not 1 |
| Gradients | Reversed sign, wrong spacing next to cells of the same size, and no `boxlen` |
| Pressure support against gravity | Followed the gradients; the magnetic one was divided by the wrong product |
| Kinetic energy | Used the speed, not its square |
| Escape velocity | Not a number wherever the potential is negative |
| Temperature and entropy, without radiation | Density and pressure were swapped when reading the mean molecular weight |
| Net cooling and cooling time | Cubic interpolation used values as slopes; Compton terms read the wrong table |
| HI, HII and hydrogen densities | The hydrogen fraction was missing |
| Magnetic, cosmic ray and thermal energy densities, cooling and heating rates | The unit was 4 pi too large |
| Coldest temperature | The floor of 15 K was applied to every run; now only to those with cosmic rays |
| Maps | Cells half a cell off; smoothing did not conserve the total; points were not scaled by the area of the cell |
| Angular momentum of each gas phase | Its x component was that of all the gas |
| Particle positions | Not found in outputs that call them `position_x` |
| HaloMaker catalogues | Units of virial velocity, temperature, energies and angular momentum |
| Several variables | Crashed because they did not ask for gravity or neighbours |

## Known limits

- Maps count a cell only if its centre is inside the region, so columns are low where large cells cross the edge.
- Gradients next to larger cells ignore that their centres are not aligned: errors of about 1%.
- HEALPix maps do not work.
- The corrected HaloMaker units, and the temperature of runs with radiation, have not been run on data in this version.
