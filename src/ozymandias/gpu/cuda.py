"""Ray-tracing on NVIDIA GPUs through numba-cuda, from the code in ``march``."""

import numpy as np
from numba import cuda

from . import march
from .march import CHANNELS, DEEPEST  # local arrays need sizes that are globals here

_pixel = cuda.jit(device=True)(march.pixel)


@cuda.jit
def _kernel(pixels, mode, power, samples, nq, finest, size, roots, child, values, back,
            cell, inside, begin, rest, direction, image):  # fmt: skip
    r = cuda.grid(1)
    if r < pixels:
        path = cuda.local.array(DEEPEST, np.int32)
        tau = cuda.local.array(CHANNELS, np.float32)
        _pixel(r, mode, power, samples, nq, finest, size, roots, child, values, back,
               cell, inside, begin, rest, direction, path, tau, image)  # fmt: skip


def check():
    cuda.current_context()


def upload(info, roots, child):
    return int(info[0]), cuda.to_device(info[1:]), cuda.to_device(roots), cuda.to_device(child)


def values(array):
    return cuda.to_device(array)


def run(tree, table, back, rays, mode, power, samples, nq):
    pixels = len(rays[0]) // samples
    image = cuda.device_array((pixels, 2 * nq if mode == march.LIGHT else nq), np.float32)
    blocks = (pixels + 63) // 64
    _kernel[blocks, 64](
        pixels, mode, bool(power), samples, nq, *tree, table, cuda.to_device(back),
        *(cuda.to_device(a) for a in rays), image,
    )  # fmt: skip
    return image.copy_to_host()
