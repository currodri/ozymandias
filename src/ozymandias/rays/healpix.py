"""Directions of HEALPix pixels (Gorski et al. 2005), in ring or nested order."""

import numpy as np
from numba import njit

_ROW = (2, 2, 2, 2, 3, 3, 3, 3, 4, 4, 4, 4)
_COLUMN = (1, 3, 5, 7, 0, 2, 4, 6, 1, 3, 5, 7)


@njit(cache=True, nogil=True)
def _compact(v):
    """Every second bit of ``v``."""
    v = v & 0x5555555555555555
    v = (v | v >> 1) & 0x3333333333333333
    v = (v | v >> 2) & 0x0F0F0F0F0F0F0F0F
    v = (v | v >> 4) & 0x00FF00FF00FF00FF
    v = (v | v >> 8) & 0x0000FFFF0000FFFF
    return (v | v >> 16) & 0x00000000FFFFFFFF


@njit(cache=True, nogil=True)
def _isqrt(v):
    r = np.int64(np.sqrt(float(v)))
    if r * r > v:
        r -= 1
    return r + ((r + 1) * (r + 1) <= v)


@njit(cache=True, nogil=True)
def _face(n, pixel, nested):
    """(face, x, y) of a pixel; x and y count pixels along the edges of the face."""
    if nested:
        inner = pixel % (n * n)
        return pixel // (n * n), _compact(inner), _compact(inner >> 1)
    total, cap = 12 * n * n, 2 * n * (n - 1)
    shift = 0
    if pixel < cap:  # north
        width = ring = (1 + _isqrt(2 * pixel + 1)) >> 1
        phi = pixel + 1 - 2 * ring * (ring - 1)
        face = (phi - 1) // width
    elif pixel >= total - cap:  # south
        width = (1 + _isqrt(2 * (total - pixel) - 1)) >> 1
        ring = 4 * n - width
        phi = 4 * width + 1 - (total - pixel - 2 * width * (width - 1))
        face = (phi - 1) // width + 8
    else:  # belt around the equator
        row, phi = (pixel - cap) // (4 * n), (pixel - cap) % (4 * n) + 1
        ring, width, shift = row + n, n, (row + 2 * n) & 1
        down = (phi - (row + 1) // 2 + n - 1) // n
        up = (phi - (2 * n + 1 - row) // 2 + n - 1) // n
        face = up | 4 if up == down else (up if up < down else down + 8)
    across = ring - _ROW[face] * n + 1
    along = 2 * phi - _COLUMN[face] * width - shift - 1
    if along >= 2 * n:
        along -= 8 * n
    return face, (along - across) >> 1, (-along - across) >> 1


@njit(cache=True, nogil=True)
def _directions(n, pixels, nested, samples):
    out = np.empty((len(pixels) * samples**2, 3))
    r = 0
    for pixel in pixels:
        face, i, j = _face(n, pixel, nested)
        for b in range(samples):
            y = (j + (b + 0.5) / samples) / n
            for a in range(samples):
                x = (i + (a + 0.5) / samples) / n
                row = _ROW[face] - x - y
                if row < 1 or row > 3:
                    near = row if row < 1 else 4 - row
                    z = 1 - near**2 / 3 if row < 1 else near**2 / 3 - 1
                    # sqrt(1 - z**2) without cancellation near the poles
                    s = near * np.sqrt((2 - near**2 / 3) / 3)
                else:
                    near, z = 1.0, (2 - row) * 2 / 3
                    s = np.sqrt(max(1 - z**2, 0.0))
                phi = np.pi / 4 * (_COLUMN[face] * near + x - y) / near
                out[r, 0], out[r, 1], out[r, 2] = s * np.cos(phi), s * np.sin(phi), z
                r += 1
    return out


def directions(nside, pixel, nested=False, samples=1):
    """Unit vectors (n * samples**2, 3): the centres of equal parts of each pixel."""
    return _directions(int(nside), np.asarray(pixel, np.int64), bool(nested), int(samples))
