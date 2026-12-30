# Benchmarks

`read.py` measures scaling with threads, `compare_read.py` compares codes.

## Reading, 2026-12-30, megatron (2 x EPYC 9555, ZFS), warm disk cache

3D uniform grid of 2.1 M cells in 128 CPU files (`scaling_3d`), six hydro fields, dataset
reopened each time. All codes returned the same cell count and density sum.

| Code | First | Second |
|---|---|---|
| ozymandias 2.0.0.dev0 (16 threads) | 0.78 s | 0.23 s |
| yt 4.4.4 | 2.27 s | 1.33 s |
| pynbody 2.8.0 | 2.55 s | 1.77 s |
| osyris 3.2.1 | not recorded | 16.00 s |

One run each, default settings. yt was given the output without its RT files, because
it fails on their `info_rt` text. Ozymandias gains little beyond 2-4 threads at this size.
