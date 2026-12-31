# Benchmarks

`read.py` measures scaling with threads, `compare_read.py` compares codes.

## Reading, 2026-12-30, megatron (2 x EPYC 9555, ZFS), warm disk cache

3D uniform grid of 2.1 M cells in 128 CPU files (`scaling_3d`), six hydro fields, dataset
reopened each time. All codes returned the same cell count and density sum.

| Code | First | Second |
|---|---|---|
| ozymandias, this version (16 threads) | 0.78 s | 0.23 s |
| yt 4.4.4 | 2.27 s | 1.33 s |
| pynbody 2.8.0 | 2.55 s | 1.77 s |
| osyris 3.2.1 | not recorded | 16.00 s |

One run each, default settings. yt was given the output without its RT files, because
it fails on their `info_rt` text. Ozymandias gains little beyond 2-4 threads at this size.

## Column density maps, 2026-12-30, megatron, 16 cores per code

`compare_maps.py` on `gravity_3d` (0.83 M cells, levels 6-11, full box, 1024 pixels across), data
already in memory, second of two maps in one process. yt, pynbody and osyris read a copy without RT, particle
and sink files: yt and pynbody cannot parse this output's `info_rt` and sink files.

| Code | Along z | Tilted [1,2,3] | Mass in map / mass in cells |
|---|---|---|---|
| ozymandias, 16 threads | 0.10 s | 0.10 s | 1 |
| ozymandias, 1 thread | 0.07 s | 0.20 s | 1 |
| ozymandias `exact=True`, 16 threads | 0.10 s | 0.51 s | 1 |
| yt 4.4.4 | 0.18 s | 0.29 s | 1 |
| pynbody 2.8.0 (SPH smoothing) | 0.43 s | see below | 1.11 |
| osyris 3.2.1 | 2.85 s | see below | 0.95 |

- Along z, ozymandias and yt agree to 6e-16 of the maximum in every pixel. Tilted, yt differs from the
  exact map by 0.6% on average and 3% at most; the shared footprints by 0.003% on average.
- `yt.off_axis_projection` uses one thread by default. Its values scaled with the requested width here,
  and were right only for the box diagonal, which this comparison therefore uses.
- Tilted pynbody and osyris maps gave a mass far from 1 (osyris: an empty map). That may be the way this script
  calls them, so no times are quoted.
- Along z, more threads do not help at this size. The exact tilted map took 3.6 s, 1.0 s, 0.31 s and
  0.16 s with 1, 4, 16 and 64 threads.

## Neighbours and gravity, 2026-12-30, megatron, 16 cores

`gravity_3d` (0.83 M cells, levels 6-11), whole box, kernels already compiled, one run each.

| Operation | Time |
|---|---|
| `grad(potential)`, `div(gravity)` | 0.05 s |
| `neighbours(density, stat="std")`, 27 cells | 0.15 s |
| `neighbours(density, reach=2)`, 125 cells | 0.63 s |
| Neighbour index | 0.03 s |
| `accel("gas")`, 0.83 M sources and targets, theta 0.5, building its tree included | 0.71 s |

The first use on a machine adds a few seconds of compilation. pytreegrav compiles again in every
Python session, which adds about 15 s to its first call.
Not compared with other codes.

Checks on the same output: `-grad(potential)` differs from the force RAMSES stored by 0.07% (median) away from
level changes and 0.4% beside them. Tree gravity of gas and cloud particles differs from it by
0.6-1% (median) within 1 code length of the particles, and by 8% farther out, near the open box edges.

## Ray-tracing, 2026-12-30, megatron

`rays.py` on `gravity_3d` (0.83 M cells, levels 6-11), density along every ray, compiled beforehand.

| View | 1 core | 16 cores | 32 cores |
|---|---|---|---|
| Parallel, tilted, 1024 x 1024, whole box | 3.6 s | 0.24 s | 0.13 s |
| Perspective, 1024 x 1024 | 7.0 s | 0.45 s | 0.24 s |
| HEALPix, nside 256 (0.79 M rays) | 6.9 s | 0.67 s | - |
| Emission and absorption, the parallel view | 3.7 s | 1.15 s | - |

Preparing the cells takes 0.2 s once. The last two rows are single runs at 16 cores, made while tests ran on the
other socket, and may be pessimistic. Three lines through the box (121, 172 and 156 cells) match `ds.ray` of yt: the
same cells in the same order, equal densities, and lengths equal to 6e-16 of the line. Speed was not
compared with yt.

## Ray-tracing on a GPU, 2026-12-30, Apple M4 Max

`rays.py --gpu` on the mesh of `gravity_3d` (0.83 M cells), tracing `level`, through the public functions with every
transfer included. 14 CPU threads in float64 against the GPU in float32, best of 5; the laptop was in normal use.

| View | CPU | GPU | Ratio |
|---|---|---|---|
| Parallel, 100 x 100 | 5 ms | 13 ms | 0.4 |
| Parallel, 200 x 200 | 9 ms | 13 ms | 0.7 |
| Parallel, 400 x 400 | 43 ms | 15 ms | 2.9 |
| Parallel, 1024 x 1024 | 231 ms | 29 ms | 8 |
| Parallel, 2048 x 2048 | 878 ms | 74 ms | 12 |
| Perspective, 1024 x 1024 | 260 ms | 29 ms | 9 |
| HEALPix, nside 256 | 376 ms | 27 ms | 14 |
| Emission and absorption, 1024 x 1024 | 173 ms | 15 ms | 11 |

**Native or Quadrants.** The same marcher written for MLX/Metal took 4.7-6.2 ms per million-ray image, transfers
included, and with Quadrants 1.6 on Metal 14-15 ms, both equally accurate. Kernel time alone favoured native by
1.4-2.2 times. The limit set beforehand was 1.5, so the backends are native. Quadrants was not tried on NVIDIA.

**NVIDIA.** `glamdring_gpu.sh` on one RTX 2080 Ti and 2 cores of a Xeon Platinum 8352Y, on a generated mesh of 1.24 M cells
(levels 5-9). All 24 comparisons with the CPU pass. The CPU column is 2 cores only, so do not compare the ratio with
the table above.

| View | 2 CPU cores | GPU |
|---|---|---|
| Parallel, 400 x 400 | 309 ms | 63 ms |
| Parallel, 1024 x 1024 | 1966 ms | 132 ms |
| Parallel, 2048 x 2048 | 7870 ms | 396 ms |
| Perspective, 1024 x 1024 | 3950 ms | 140 ms |
| HEALPix, nside 256 | 5621 ms | 132 ms |
| Emission and absorption, 1024 x 1024 | 2498 ms | 100 ms |

numba-cuda 0.30 needs
NumPy below 2.5 and is in maintenance mode; its developers point to Numba-CUDA-MLIR for new work.
