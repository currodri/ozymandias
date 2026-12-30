"""Cost of the exact tilted-cube deposit per cell and pixel, for several cell sizes."""

import time

import numpy as np

from ozymandias.reduce.kernels import deposit_cubes
from ozymandias.reduce.maps import camera

basis = camera([1, 2, 3], None, (0, 0, 1), 3)
rng = np.random.default_rng(1)
for size in (1.0, 3.0, 10.0, 40.0):  # cell size in pixels
    n = int(4e5 / (size + 1) ** 2) + 10
    pos = rng.random((3, n)) * 900 + 50
    half = np.full(n, size / 2)
    img = np.zeros((1000, 1000, 2))
    args = (*pos, half, np.ones((n, 2)), basis, 0.0, 0.0, 0.0, 1.0, img)
    index = np.arange(n)
    deposit_cubes(index[:1], 0, 1000, *args)
    img[:] = 0
    best = np.inf
    for _ in range(3):
        start = time.perf_counter()
        deposit_cubes(index, 0, 1000, *args)
        best = min(best, time.perf_counter() - start)
    pixels = np.ceil(size * np.abs(basis[0]).sum()) * np.ceil(size * np.abs(basis[1]).sum())
    print(f"{size:5.0f} px  {best / n * 1e6:9.2f} us/cell  {best / n / pixels * 1e9:7.0f} ns/pixel"
          f"  total error {abs(img[..., 0].sum() / 3 / n - 1):.1e}")  # fmt: skip
