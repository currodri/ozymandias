"""Directions of HEALPix pixels (Gorski et al. 2005), in ring or nested order."""

import numpy as np

_ROW = np.array([2, 2, 2, 2, 3, 3, 3, 3, 4, 4, 4, 4])
_COLUMN = np.array([1, 3, 5, 7, 0, 2, 4, 6, 1, 3, 5, 7])


def _compact(v):
    """Every second bit of ``v``."""
    v = v & 0x5555555555555555
    for shift, mask in ((1, 0x3333333333333333), (2, 0x0F0F0F0F0F0F0F0F), (4, 0x00FF00FF00FF00FF),
                        (8, 0x0000FFFF0000FFFF), (16, 0x00000000FFFFFFFF)):  # fmt: skip
        v = (v | v >> shift) & mask
    return v


def _isqrt(v):
    r = np.sqrt(v.astype(float)).astype(np.int64)
    r -= r * r > v
    return r + ((r + 1) * (r + 1) <= v)


def _faces(nside, pixel, nested):
    """(face, x, y) of each pixel; x and y count pixels along the edges of the face."""
    n = nside
    pixel = np.asarray(pixel, np.int64)
    if nested:
        inner = pixel % (n * n)
        return pixel // (n * n), _compact(inner), _compact(inner >> 1)
    total, cap = 12 * n * n, 2 * n * (n - 1)
    north, south = pixel < cap, pixel >= total - cap
    # Polar caps
    from_pole = np.where(north, 2 * pixel + 1, 2 * (total - pixel) - 1)
    ring_cap = (1 + _isqrt(np.maximum(from_pole, 1))) >> 1
    before = 2 * ring_cap * (ring_cap - 1)
    phi = np.where(north, pixel + 1 - before, 4 * ring_cap + 1 - (total - pixel - before))
    face = (phi - 1) // ring_cap + np.where(south, 8, 0)
    width, shift = ring_cap, np.zeros_like(pixel)
    ring = np.where(north, ring_cap, 4 * n - ring_cap)
    # Equatorial belt
    belt = ~(north | south)
    row = (pixel - cap) // (4 * n)
    phi_belt = (pixel - cap) % (4 * n) + 1
    down = (phi_belt - (row + 1) // 2 + n - 1) // n
    up = (phi_belt - (2 * n + 1 - row) // 2 + n - 1) // n
    face_belt = np.where(up == down, up | 4, np.where(up < down, up, down + 8))
    face, phi = np.where(belt, face_belt, face), np.where(belt, phi_belt, phi)
    ring, width = np.where(belt, row + n, ring), np.where(belt, n, width)
    shift = np.where(belt, (row + 2 * n) & 1, shift)
    across = ring - _ROW[face] * n + 1
    along = 2 * phi - _COLUMN[face] * width - shift - 1
    along = np.where(along >= 2 * n, along - 8 * n, along)
    return face, (along - across) >> 1, (-along - across) >> 1


def directions(nside, pixel, nested=False, samples=1):
    """Unit vectors (n * samples**2, 3): the centres of equal parts of each pixel."""
    face, x, y = _faces(nside, pixel, nested)
    part = (np.arange(samples) + 0.5) / samples
    x = (x[:, None, None] + part[None, None, :]) / nside
    y = (y[:, None, None] + part[None, :, None]) / nside
    x, y = (v.reshape(-1) for v in np.broadcast_arrays(x, y))
    face = np.repeat(face, samples**2)
    row = _ROW[face] - x - y
    near = np.where(row < 1, row, np.where(row > 3, 4 - row, 1.0))
    z = np.where(row < 1, 1 - near**2 / 3, np.where(row > 3, near**2 / 3 - 1, (2 - row) * 2 / 3))
    # 1 - z**2 without cancellation near the poles
    s = np.where(
        (row < 1) | (row > 3), near * np.sqrt((2 - near**2 / 3) / 3), np.sqrt(np.maximum(1 - z**2, 0))
    )
    phi = np.pi / 4 * (_COLUMN[face] * near + x - y) / near
    return np.stack([s * np.cos(phi), s * np.sin(phi), z], axis=1)
