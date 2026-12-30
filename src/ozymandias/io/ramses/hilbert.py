"""Hilbert keys in the ordering RAMSES uses for its domain decomposition.

Keys may need up to ``ndim * 32`` bits, so kernels return a (high, low) pair of
64-bit words and callers work with exact Python integers.
"""

import numpy as np
from numba import njit

# state -> (next state, output digit) for each input digit (x is the high bit)
_NEXT2 = np.array([[1, 0, 2, 0], [0, 3, 1, 1], [2, 2, 0, 3], [3, 1, 3, 2]], np.int64)
_DIGIT2 = np.array([[0, 1, 3, 2], [0, 3, 1, 2], [2, 1, 3, 0], [2, 3, 1, 0]], np.int64)
_NEXT3 = np.array(
    [
        [1, 2, 3, 2, 4, 5, 3, 5],
        [2, 6, 0, 7, 8, 8, 0, 7],
        [0, 9, 10, 9, 1, 1, 11, 11],
        [6, 0, 6, 11, 9, 0, 9, 8],
        [11, 11, 0, 7, 5, 9, 0, 7],
        [4, 4, 8, 8, 0, 6, 10, 6],
        [5, 7, 5, 3, 1, 1, 11, 11],
        [6, 1, 6, 10, 9, 4, 9, 10],
        [10, 3, 1, 1, 10, 3, 5, 9],
        [4, 4, 8, 8, 2, 7, 2, 3],
        [7, 2, 11, 2, 7, 5, 8, 5],
        [10, 3, 2, 6, 10, 3, 4, 4],
    ],
    np.int64,
)
_DIGIT3 = np.array(
    [
        [0, 1, 3, 2, 7, 6, 4, 5],
        [0, 7, 1, 6, 3, 4, 2, 5],
        [0, 3, 7, 4, 1, 2, 6, 5],
        [2, 3, 1, 0, 5, 4, 6, 7],
        [4, 3, 5, 2, 7, 0, 6, 1],
        [6, 5, 1, 2, 7, 4, 0, 3],
        [4, 7, 3, 0, 5, 6, 2, 1],
        [6, 7, 5, 4, 1, 0, 2, 3],
        [2, 5, 3, 4, 1, 6, 0, 7],
        [2, 1, 5, 6, 3, 0, 4, 7],
        [4, 5, 7, 6, 3, 2, 0, 1],
        [6, 1, 7, 0, 5, 2, 4, 3],
    ],
    np.int64,
)


@njit(cache=True, nogil=True)
def _keys(ijk, nbits, nxt, dig, hi, lo):
    ndim = ijk.shape[1]
    for p in range(ijk.shape[0]):
        state = 0
        h = np.uint64(0)
        low = np.uint64(0)
        for b in range(nbits - 1, -1, -1):
            s = 0
            for d in range(ndim):
                s = (s << 1) | ((ijk[p, d] >> b) & 1)
            digit = np.uint64(dig[state, s])
            state = nxt[state, s]
            h = (h << np.uint64(ndim)) | (low >> np.uint64(64 - ndim))
            low = (low << np.uint64(ndim)) | digit
        hi[p] = h
        lo[p] = low


def hilbert_keys(ijk, nbits):
    """Exact keys of integer positions ``ijk`` (n, ndim) as Python integers."""
    ijk = np.ascontiguousarray(ijk, dtype=np.int64)
    n, ndim = ijk.shape
    if ndim == 1:  # RAMSES uses the coordinate itself, without truncating bits
        return ijk[:, 0].astype(object)
    if nbits <= 0:
        return np.zeros(n, dtype=object)
    hi = np.empty(n, np.uint64)
    lo = np.empty(n, np.uint64)
    tables = (_NEXT2, _DIGIT2) if ndim == 2 else (_NEXT3, _DIGIT3)
    _keys(ijk, nbits, *tables, hi, lo)
    if ndim * nbits <= 63:
        return lo.astype(object)
    return (hi.astype(object) << 64) | lo.astype(object)


def key_bits(ncoarse_x, nlevelmax):
    """Number of bits per dimension RAMSES uses for keys on the finest grid."""
    return int(ncoarse_x).bit_length() - 1 + nlevelmax + 1


def _padded(keys, sign):
    """Allow for double-precision rounding of keys stored in the file."""
    return keys + sign * (keys >> 52)


def domains_for_region(bounds, ncpu, ncoarse, nlevelmax, lmin, lmax, region, scale, max_cells=4096):
    """CPUs (0-based) owning cells of levels ``lmin`` to ``lmax`` that touch ``region``.

    An oct is stored by the CPU owning the centre of its *father* cell. Fathers
    touching the region are visited level by level: on coarse levels each one is
    looked up exactly, and once there are too many the key interval covered by
    each remaining cell is used, which contains all of its descendants.
    """
    ndim = len(ncoarse)
    nfine = nlevelmax + 1
    total = key_bits(ncoarse[0], nlevelmax)
    bounds = np.array([int(b) for b in bounds], dtype=object)
    grid = np.meshgrid(*[np.arange(n) for n in ncoarse], indexing="ij")
    cells = np.stack([g.ravel() for g in grid], axis=1).astype(np.int64)
    kids = np.stack([(np.arange(2**ndim) >> d) & 1 for d in range(ndim)], axis=1)
    found = set()
    # Father centres lie on a corner of the finest grid. RAMSES truncates x / dx,
    # which is exact for box sizes that are powers of two; otherwise roundoff can
    # put the centre on any side of the corner.
    corners = kids[:1] * 0 if np.frexp(scale)[0] == 0.5 else kids
    lmin = min(lmin, lmax)

    def add(lo, hi):
        first = np.searchsorted(bounds, lo, side="right") - 1
        last = np.searchsorted(bounds, hi, side="left") - 1
        for a, b in {(int(a), int(b)) for a, b in zip(first, last, strict=True)}:
            found.update(range(max(a, 0), min(b, len(bounds) - 2) + 1))

    for level in range(lmax):  # level of the father cell
        dx = scale / 2.0**level
        cells = cells[region.touches((cells + 0.5) * dx, 0.5 * dx)]
        if len(cells) == 0:
            break
        width = 1 << (nfine - level)
        if len(cells) * 2**ndim > max_cells and level < lmax - 1:
            shift = ndim * (nfine - level)
            key = hilbert_keys(cells, total - (nfine - level)) << shift
            add(_padded(key, -1), _padded(key + (1 << shift), 1))
            break
        if level + 1 >= lmin:
            centre = cells * width + width // 2
            around = (centre[:, None, :] - corners[None, :, :]).reshape(-1, ndim)
            key = hilbert_keys(around, total)
            add(_padded(key, -1), _padded(key, 1) + 1)
        cells = (2 * cells[:, None, :] + kids[None, :, :]).reshape(-1, ndim)
    return sorted({d % ncpu for d in found})
