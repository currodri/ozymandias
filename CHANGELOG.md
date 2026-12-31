# Changes

## 3.0.0 (not on PyPI yet)

A new library in Python. It replaces the Fortran version, which is kept as version 1.0 on the `v1.0` branch, and shares no code with it.
See [From the Fortran version](docs/migration.md).

- Reads RAMSES and mini-ramses in 1D, 2D and 3D, with regions, mixed precision and boundaries.
- Fields are defined by the user, with units checked. No derived quantity is built in.
- Maps, slices, grids, histograms, profiles and fluxes; gradients and neighbours across levels; gravity by component.
- `picture` draws maps edge to edge with colour bars, scale and redshift on the images; `use_style`, `label_lines` and `colorbar` give other plots a matching look.
- Rays: parallel, perspective, HEALPix and lines, on the CPU and on Apple and NVIDIA GPUs.
- Catalogues of the Fortran version, HaloMaker, TreeMaker and VELOCIraptor; a store of results that remembers their origin.
- Halo finders (AdaptaHOP and friends-of-friends) and merger trees.
- Movies, a 3D viewer, and files for SKIRT, DisPerSE and ParaView.
- Ages of stars from the birth times of any RAMSES run, particles by identity, and regions without their subhalos.
- Recipes for cooling with self-shielding and Compton terms, cosmic-ray heating and losses, and dust stored as silicon.
