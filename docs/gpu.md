# GPUs

Ray-tracing (`trace` and `radiate`) can run on a GPU. Everything else runs on the CPU.

```python
gas.trace(camera, "density", backend="gpu")     # whichever GPU works, or an error saying why none does
gas.trace(camera, "density", backend="auto")    # the GPU when there are enough rays, else the CPU
```

`OZY_BACKEND=auto` changes the default, which is `"cpu"`.

| Hardware | Install | State |
|---|---|---|
| Apple Silicon | `pip install "ozymandias-ramses[metal]"` (MLX) | tested on an M4 Max |
| NVIDIA, CUDA 12, Linux | `pip install "ozymandias-ramses[cuda]"` (numba-cuda) | tested on an RTX 2080 Ti |
| AMD, Intel | - | not supported |

## Accuracy

GPUs work in float32, the CPU in float64. Rays start in float64 and are then followed by integer cell position
plus position inside the cell, so deep meshes lose no accuracy. Pixels differ from the CPU by about 1e-7 of the
maximum (median). A ray that runs exactly along a cell face may take the cells on its other side; the tests allow
this in 1-2% of pixels. Use the CPU for exact sums.

## Limits

- At most 30 levels between the coarsest and the finest cells (fewer if the box has several coarse cells), and 16 channels in `radiate`. `"auto"` falls back to
  the CPU beyond that.
- `"auto"` needs 20,000 rays plus one for every 20 cells: below that, sending the data costs more than it saves.

## Why only rays

With 14 CPU threads, a 2D histogram of 10 M values took 2.2 ms in float64 on an M4 Max and 7.7 ms on its GPU
with transfers. Exact maps take 40-50 ms for 0.83 M cells. A GPU would add float32 errors without a gain.
