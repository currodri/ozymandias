"""Byte layout of RAMSES binary files.

The AMR header stores the number of octs for every (level, domain), which fixes
the position of every later block. Offsets are therefore computed, never found
by walking the file, and the record markers are used to verify the result.
"""

from dataclasses import dataclass

import numpy as np

_MARK = 4  # bytes in a Fortran record marker


class FormatError(ValueError):
    """The file does not match the RAMSES layout it should have."""


class Records:
    """Sequential reader for the small records at the start of a file."""

    def __init__(self, path):
        self.path = path
        self.f = open(path, "rb")

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.f.close()

    @property
    def pos(self):
        return self.f.tell()

    def raw(self):
        head = self.f.read(_MARK)
        if len(head) < _MARK:
            raise FormatError(f"{self.path}: file ends inside its header")
        n = int.from_bytes(head, "little", signed=True)
        data = self.f.read(n) if n >= 0 else b""
        if n < 0 or len(data) < n or self.f.read(_MARK) != head:
            raise FormatError(f"{self.path}: broken record at byte {self.pos}")
        return data

    def skip(self, count=1):
        for _ in range(count):
            head = self.f.read(_MARK)
            n = int.from_bytes(head, "little", signed=True)
            self.f.seek(n, 1)
            if len(head) < _MARK or n < 0 or self.f.read(_MARK) != head:
                raise FormatError(f"{self.path}: broken record near byte {self.pos}")

    def ints(self):
        return np.frombuffer(self.raw(), "<i4")

    def reals(self, count):
        """Reals whose precision follows from the record length."""
        data = self.raw()
        return np.frombuffer(data, float_dtype(len(data), count, self.path))


def float_dtype(nbytes, count, path):
    kinds = {4: "<f4", 8: "<f8"}
    if count == 0 or nbytes % count or nbytes // count not in kinds:
        raise FormatError(f"{path}: {nbytes} bytes cannot hold {count} reals of 4 or 8 bytes")
    return np.dtype(kinds[nbytes // count])


def _quad_to_int(data):
    """Floor of a little-endian IEEE binary128 number (numpy has no portable type)."""
    bits = int.from_bytes(data, "little")
    exponent = (bits >> 112) & 0x7FFF
    if exponent == 0:
        return 0
    mantissa = (bits & ((1 << 112) - 1)) | (1 << 112)
    shift = exponent - 16383 - 112
    value = mantissa << shift if shift >= 0 else mantissa >> -shift
    return -value if bits >> 127 else value


@dataclass
class AmrHeader:
    ncpu: int
    ndim: int
    ncoarse: tuple  # (nx, ny, nz) as stored, boundary cells included
    nlevelmax: int
    nboundary: int
    boxlen: float
    real: np.dtype  # precision of positions
    noct: np.ndarray  # (nlevelmax, ncpu + nboundary)
    ordering: str
    bounds: list | None  # exact integer Hilbert keys, or None for other orderings
    start: np.ndarray  # byte offset of each (level, domain) block
    size: int

    @property
    def oct_bytes(self):
        n, t = self.ndim, 2**self.ndim
        return 12 + n * self.real.itemsize + 4 + 8 * n + 12 * t

    @property
    def oct_records(self):
        return 4 + 3 * self.ndim + 3 * 2**self.ndim


def _starts(first, block):
    """Block offsets from block sizes, with (level, domain) in file order."""
    ends = first + np.cumsum(block.ravel())
    return np.concatenate([[first], ends[:-1]]).reshape(block.shape), int(ends[-1])


def read_amr_header(path):
    with Records(path) as r:
        ncpu = int(r.ints()[0])
        ndim = int(r.ints()[0])
        ncoarse = tuple(int(n) for n in r.ints())
        nlevelmax = int(r.ints()[0])
        r.skip()  # ngridmax
        nboundary = int(r.ints()[0])
        r.skip()  # ngrid_current
        boxlen = r.reals(1)
        r.skip(11)  # times, steps, energies, cosmology, mass_sph
        r.skip(2)  # headl, taill
        noct = r.ints().reshape(nlevelmax, ncpu)
        r.skip()  # numbtot
        if nboundary > 0:
            r.skip(2)
            noct = np.hstack([noct, r.ints().reshape(nlevelmax, nboundary)])
        r.skip()  # free-memory counters
        ordering = r.raw().decode("ascii", "replace").strip()
        if ordering == "bisection":
            r.skip(5)
            bounds = None
        else:
            keys = r.raw()
            bounds = _bounds(keys, ncpu, path) if ordering == "hilbert" else None
        r.skip(3)  # coarse son, flag1, cpu_map
        head = AmrHeader(
            ncpu, ndim, ncoarse, nlevelmax, nboundary, float(boxlen[0]), boxlen.dtype,
            noct.astype(np.int64), ordering, bounds, None, 0,
        )  # fmt: skip
        block = np.where(head.noct > 0, 2 * _MARK * head.oct_records + head.oct_bytes * head.noct, 0)
        head.start, head.size = _starts(r.pos, block)
        check_size(path, head.size)
        return head


def _bounds(data, ncpu, path):
    """Domain bounds; the count is 1 + a multiple of ncpu for 8- or 16-byte keys."""
    options = [w for w in (8, 16) if len(data) % w == 0 and (len(data) // w - 1) % ncpu == 0]
    if not options:
        raise FormatError(f"{path}: Hilbert key table of {len(data)} bytes for {ncpu} CPUs")
    if len(options) == 2:
        # Only ambiguous for odd layouts such as ncpu = 1. Bounds must increase from 0.
        for width in options:
            keys = _decode_keys(data, width)
            if keys[0] == 0 and all(b > a for a, b in zip(keys, keys[1:], strict=False)):
                return keys
    return _decode_keys(data, options[0])


def _decode_keys(data, width):
    if width == 16:
        return [_quad_to_int(data[i : i + 16]) for i in range(0, len(data), 16)]
    values = np.frombuffer(data, "<f8")
    if not np.all(np.isfinite(values)):
        return [0, 0]
    return [int(v) for v in values]


def check_size(path, expected):
    import os

    actual = os.path.getsize(path)
    if actual != expected:
        raise FormatError(f"{path}: expected {expected} bytes from its header, found {actual}")


@dataclass
class CellFile:
    """Layout of a hydro, gravity or RT file: one value per cell and variable."""

    nvar: int
    dtype: np.dtype | None  # None if the file holds no octs
    start: np.ndarray
    declared: int  # variable count claimed by the header, sometimes wrong


def read_cell_header(path, amr, nheader):
    """Find the variable count and precision from record sizes and file length."""
    import os

    with Records(path) as r:
        ncpu = int(r.ints()[0])
        declared = int(r.ints()[0])
        r.skip(nheader - 2)
        first = r.pos
    if ncpu != amr.ncpu:
        raise FormatError(f"{path}: written for {ncpu} CPUs, AMR file has {amr.ncpu}")
    t = 2**amr.ndim
    noct = amr.noct
    overhead = noct.size * 24  # level and count records of every block
    full = noct[noct > 0]
    if len(full) == 0:
        check_size(path, first + overhead)
        return CellFile(declared, None, first + 24 * np.arange(noct.size).reshape(noct.shape), declared)
    lead = first + 24 * (int(np.argmax(noct.ravel() > 0)) + 1)
    with open(path, "rb") as f:
        f.seek(lead)
        mark = int.from_bytes(f.read(_MARK), "little", signed=True)
    dtype = float_dtype(max(mark, 0), int(full[0]), path)
    per_var = t * int(np.sum(2 * _MARK + full * dtype.itemsize))
    nvar, rest = divmod(os.path.getsize(path) - first - overhead, per_var)
    if rest or nvar < 1:
        raise FormatError(f"{path}: size does not match a whole number of variables")
    block = 24 + np.where(noct > 0, t * nvar * (2 * _MARK + noct * dtype.itemsize), 0)
    start, _ = _starts(first, block)
    return CellFile(int(nvar), dtype, start + 24, declared)


def pread(fd, count, offset, path):
    """Read exactly ``count`` bytes at ``offset`` (releases the GIL)."""
    import os

    parts = []
    while count > 0:
        part = os.pread(fd, min(count, 1 << 30), offset)
        if not part:
            raise FormatError(f"{path}: file ends before byte {offset + count}")
        parts.append(part)
        count -= len(part)
        offset += len(part)
    return parts[0] if len(parts) == 1 else b"".join(parts)


def records(buffer, dtype, length, count, offset=0, path=""):
    """View ``count`` equal records as (count, length), checking their markers."""
    kind = np.dtype([("a", "<i4"), ("v", dtype, (length,)), ("b", "<i4")])
    view = np.frombuffer(buffer, kind, count, offset)
    size = length * np.dtype(dtype).itemsize
    if np.any(view["a"] != size) or np.any(view["b"] != size):
        raise FormatError(f"{path}: record markers are not where the header says")
    return view["v"]
