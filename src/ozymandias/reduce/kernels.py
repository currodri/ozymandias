"""Compiled loops for maps and histograms.

Images have shape (ny, nx, nq): ``nq`` quantities are deposited in one pass. Deposits
write to image rows first..last only, so that threads can share an image.
Every deposit shares out a cell's total among pixels, so sums are conserved.
"""

import numpy as np
from numba import njit

_JIT = dict(cache=True, nogil=True, error_model="numpy")


@njit(**_JIT)
def bands(x, y, wide, tall, x0, y0, px, nx, ny, count):
    """Split image rows into ``count`` bands of similar work and list the items of each.

    Item i covers x +- wide, y +- tall. Returns the first row of each band, and the
    items of band b as index[start[b]:start[b + 1]], in their original order.
    """
    n = len(x)
    low, high = np.empty(n, np.int32), np.empty(n, np.int32)
    work = np.zeros(ny + 1)
    for i in range(n):
        a = max(np.floor((x[i] - wide[i] - x0) / px), 0)
        b = min(np.floor((x[i] + wide[i] - x0) / px), nx - 1)
        c = max(np.floor((y[i] - tall[i] - y0) / px), 0)
        d = min(np.floor((y[i] + tall[i] - y0) / px), ny - 1)
        if not (a <= b and c <= d):
            low[i], high[i] = 0, -1
            continue
        low[i], high[i] = int(c), int(d)
        work[low[i]] += b - a + 3
        work[high[i] + 1] -= b - a + 3
    done = np.cumsum(np.cumsum(work[:ny]))
    first = np.empty(count + 1, np.int64)
    first[0], first[count] = 0, ny
    for b in range(1, count):
        first[b] = np.searchsorted(done, done[-1] * b / count)
    owner = np.empty(ny, np.int64)
    for b in range(count):
        owner[first[b] : first[b + 1]] = b
    start = np.zeros(count + 1, np.int64)
    for i in range(n):
        if high[i] >= low[i]:
            for b in range(owner[low[i]], owner[high[i]] + 1):
                start[b + 1] += 1
    start = np.cumsum(start)
    fill = start.copy()
    index = np.empty(start[-1], np.int64)
    for i in range(n):
        if high[i] >= low[i]:
            for b in range(owner[low[i]], owner[high[i]] + 1):
                index[fill[b]] = i
                fill[b] += 1
    return first, start, index


@njit(**_JIT)
def _share(low, high, start, size, k):
    """Fraction of the interval [low, high] inside pixel ``k``."""
    a = start + k * size
    return max(min(high, a + size) - max(low, a), 0.0) / (high - low)


@njit(**_JIT)
def depth_share(z, half, depth):
    """Fraction of a cell lying within ``depth`` around the image plane."""
    return max(min(z + half, 0.5 * depth) - max(z - half, -0.5 * depth), 0.0) / (2 * half)


@njit(**_JIT)
def deposit_squares(index, first, last, x, y, z, half, total, depth, x0, y0, px, img):
    """Exact overlap of axis-aligned squares with pixels."""
    _, nx, nq = img.shape
    for i in index:
        h = half[i]
        f = depth_share(z[i], h, depth) if depth > 0 else 1.0
        if f == 0.0:
            continue
        xl, xh, yl, yh = x[i] - h, x[i] + h, y[i] - h, y[i] + h
        i0, i1 = np.floor((xl - x0) / px), np.floor((xh - x0) / px)
        j0, j1 = np.floor((yl - y0) / px), np.floor((yh - y0) / px)
        if i1 < 0 or j1 < first or i0 >= nx or j0 >= last:
            continue
        for j in range(int(max(j0, first)), int(min(j1, last - 1)) + 1):
            fy = f * _share(yl, yh, y0, px, j)
            for k in range(int(max(i0, 0)), int(min(i1, nx - 1)) + 1):
                w = fy * _share(xl, xh, x0, px, k)
                for q in range(nq):
                    img[j, k, q] += w * total[i, q]


@njit(**_JIT)
def deposit_level(index, first, last, col, row, z, half, total, depth, grid):
    """Add cells of one level to a grid whose elements are those cells' columns."""
    _, nx, nq = grid.shape
    for i in index:
        j, k = row[i], col[i]
        if j < first or k < 0 or j >= last or k >= nx:
            continue
        f = depth_share(z[i], half, depth) if depth > 0 else 1.0
        for q in range(nq):
            grid[j, k, q] += f * total[i, q]


@njit(**_JIT)
def spread_level(first, last, grid, gx0, gy0, dx, x0, y0, px, img):
    """Share grid elements at least one pixel wide among image rows first..last."""
    ny, nx, nq = img.shape
    gy, gx, _ = grid.shape
    for j in range(first, last):
        ylow = y0 + j * px
        r0 = max(int(np.floor((ylow - gy0) / dx)), 0)
        r1 = min(int(np.floor((ylow + px - gy0) / dx)), gy - 1)
        for r in range(r0, r1 + 1):
            fy = _share(gy0 + r * dx, gy0 + (r + 1) * dx, y0, px, j)
            if fy == 0.0:
                continue
            for k in range(nx):
                xlow = x0 + k * px
                c0 = max(int(np.floor((xlow - gx0) / dx)), 0)
                c1 = min(int(np.floor((xlow + px - gx0) / dx)), gx - 1)
                for c in range(c0, c1 + 1):
                    w = fy * _share(gx0 + c * dx, gx0 + (c + 1) * dx, x0, px, k)
                    for q in range(nq):
                        img[j, k, q] += w * grid[r, c, q]


@njit(**_JIT)
def _cut(poly, n, axis, bound, sign, out):
    """Keep the part of a polygon where ``sign * (coordinate - bound) >= 0``.

    Vertices are (u, v, t); t is linear over the polygon and is cut along with it.
    """
    if n == 0:
        return 0
    m = 0
    i = n - 1
    a = sign * (poly[i, axis] - bound)
    for j in range(n):
        b = sign * (poly[j, axis] - bound)
        if (a > 0 and b < 0) or (a < 0 and b > 0):
            f = a / (a - b)
            out[m, 0] = poly[i, 0] + f * (poly[j, 0] - poly[i, 0])
            out[m, 1] = poly[i, 1] + f * (poly[j, 1] - poly[i, 1])
            out[m, 2] = poly[i, 2] + f * (poly[j, 2] - poly[i, 2])
            m += 1
        if b >= 0:
            out[m, 0], out[m, 1], out[m, 2] = poly[j, 0], poly[j, 1], poly[j, 2]
            m += 1
        i, a = j, b
    return m


@njit(**_JIT)
def _integral(poly, n, shift):
    """Integral of (t - shift) over a polygon."""
    out = 0.0
    for i in range(1, n - 1):
        area = (poly[i, 0] - poly[0, 0]) * (poly[i + 1, 1] - poly[0, 1])
        area -= (poly[i + 1, 0] - poly[0, 0]) * (poly[i, 1] - poly[0, 1])
        out += area * ((poly[0, 2] + poly[i, 2] + poly[i + 1, 2]) / 3 - shift)
    return 0.5 * out


@njit(**_JIT)
def _area(poly, n):
    out = 0.0
    for i in range(1, n - 1):
        out += (poly[i, 0] - poly[0, 0]) * (poly[i + 1, 1] - poly[0, 1])
        out -= (poly[i + 1, 0] - poly[0, 0]) * (poly[i, 1] - poly[0, 1])
    return 0.5 * out


@njit(**_JIT)
def _above(poly, n, level, out):
    """Integral of max(t - level, 0) over a polygon."""
    return _integral(out, _cut(poly, n, 2, level, 1.0, out), level)


@njit(**_JIT)
def _faces(h, basis, quad, edge, plane, sign):
    """The six faces of a cube as seen in the image, relative to its centre.

    ``quad``: corners (u, v, t), anticlockwise. ``edge``: inward normals and offsets
    of their sides. ``plane``: t = p0 + p1 u + p2 v. ``sign``: +1 where the line of
    sight leaves the cube, -1 where it enters, 0 for faces seen exactly from the side.
    """
    for f in range(6):
        d = f // 2
        s = 1.0 if f % 2 else -1.0
        e1, e2 = h * basis[:, (d + 1) % 3], h * basis[:, (d + 2) % 3]
        det = e1[0] * e2[1] - e1[1] * e2[0]
        if abs(det) < 1e-15 * h * h:
            sign[f] = 0.0
            continue
        if det < 0:
            e1, e2, det = e2, e1, -det
        sign[f] = 1.0 if s * basis[2, d] > 0 else -1.0
        c = s * h * basis[:, d]
        quad[f, 0], quad[f, 1] = c - e1 - e2, c + e1 - e2
        quad[f, 2], quad[f, 3] = c + e1 + e2, c - e1 + e2
        plane[f, 1] = (e1[2] * e2[1] - e2[2] * e1[1]) / det
        plane[f, 2] = (e1[0] * e2[2] - e2[0] * e1[2]) / det
        plane[f, 0] = c[2] - plane[f, 1] * c[0] - plane[f, 2] * c[1]
        for k in range(4):
            a, b = quad[f, k], quad[f, (k + 1) % 4]
            edge[f, k, 0], edge[f, k, 1] = a[1] - b[1], b[0] - a[0]
            edge[f, k, 2] = -(edge[f, k, 0] * a[0] + edge[f, k, 1] * a[1])


@njit(**_JIT)
def deposit_cubes(index, first, last, x, y, z, half, total, basis, depth, x0, y0, px, img):
    """Tilted cubes at least a pixel wide: exact volume of the cube behind each pixel.

    That volume is the integral of the exit depth minus that of the entry depth. Both
    are linear on the projected faces, which are cut to the pixel.
    """
    _, nx, nq = img.shape
    wx, wy, wz = np.abs(basis[0]).sum(), np.abs(basis[1]).sum(), np.abs(basis[2]).sum()
    quad, edge = np.empty((6, 4, 3)), np.empty((6, 4, 3))
    plane, sign = np.empty((6, 3)), np.empty(6)
    span = np.empty((6, 2))
    one, two = np.empty((16, 3)), np.empty((16, 3))
    three, row = np.empty((16, 3)), np.empty((16, 3))
    volume = np.empty(64)
    done = -1.0
    for i in index:
        h = half[i] / px  # work in pixels
        cu, cv = (x[i] - x0) / px, (y[i] - y0) / px
        i0, i1 = np.floor(cu - h * wx), np.floor(cu + h * wx)
        j0, j1 = np.floor(cv - h * wy), np.floor(cv + h * wy)
        if i1 < 0 or j1 < first or i0 >= nx or j0 >= last:
            continue
        low, high = (-0.5 * depth - z[i]) / px, (0.5 * depth - z[i]) / px
        if depth > 0 and (low >= h * wz or high <= -h * wz):
            continue
        cut = depth > 0 and (low > -h * wz or high < h * wz)
        if h != done:
            _faces(h, basis, quad, edge, plane, sign)
            for f in range(6):
                span[f, 0], span[f, 1] = quad[f, :, 1].min(), quad[f, :, 1].max()
            done = h
        k0, k1 = int(max(i0, 0)), int(min(i1, nx - 1))
        r0, r1 = int(max(j0, first)), int(min(j1, last - 1))
        if volume.size < k1 - k0 + 1:
            volume = np.empty(k1 - k0 + 1)
        norm = 1.0 / (2 * h) ** 3
        for j in range(r0, r1 + 1):
            v = j - cv
            volume[: k1 - k0 + 1] = 0.0
            for f in range(6):
                if sign[f] == 0.0 or span[f, 0] >= v + 1 or span[f, 1] <= v:
                    continue
                # Each face is cut to the row once, then to the pixels it covers there.
                n = _cut(quad[f], 4, 1, v, 1.0, one)
                n = _cut(one, n, 1, v + 1, -1.0, row)
                if n < 3:
                    continue
                left, right = row[0, 0], row[0, 0]
                for e in range(1, n):
                    left, right = min(left, row[e, 0]), max(right, row[e, 0])
                ka = max(int(np.floor(left + cu)), k0)
                kb = min(int(np.floor(right + cu)), k1)
                # Between these limits pixels lie entirely inside the face.
                full0, full1 = -np.inf, np.inf
                for e in range(4):
                    a, b, c = edge[f, e, 0], edge[f, e, 1], edge[f, e, 2]
                    c += min(b * v, b * (v + 1))
                    if a > 0:
                        full0 = max(full0, -c / a)
                    elif a < 0:
                        full1 = min(full1, -c / a)
                    elif c < 0:
                        full1 = -np.inf
                for k in range(ka, kb + 1):
                    u = k - cu
                    if not cut and u >= full0 and u + 1 <= full1:
                        part = plane[f, 0] + plane[f, 1] * (u + 0.5) + plane[f, 2] * (v + 0.5)
                    else:
                        n1, poly = n, row
                        if left < u:
                            n1, poly = _cut(row, n, 0, u, 1.0, one), one
                        if right > u + 1:
                            n1, poly = _cut(poly, n1, 0, u + 1, -1.0, two), two
                        if cut:  # depths are limited to [low, high]
                            part = low * _area(poly, n1)
                            part += _above(poly, n1, low, three) - _above(poly, n1, high, three)
                        else:
                            part = _integral(poly, n1, 0.0)
                    volume[k - k0] += sign[f] * part
            for k in range(k0, k1 + 1):
                if volume[k - k0] > 0.0:
                    w = volume[k - k0] * norm
                    for q in range(nq):
                        img[j, k, q] += w * total[i, q]


@njit(**_JIT)
def make_stamps(h, basis, k):
    """Exact footprints of a cube of half-width ``h`` pixels for (k + 1)**2 positions
    of its centre within a pixel; each adds up to one."""
    ru = int(np.ceil(h * np.abs(basis[0]).sum()))
    rv = int(np.ceil(h * np.abs(basis[1]).sum()))
    out = np.zeros((k + 1, k + 1, 2 * rv + 2, 2 * ru + 2))
    index, one = np.zeros(1, np.int64), np.ones((1, 1))
    zero, half = np.zeros(1), np.full(1, h)
    img = np.empty((2 * rv + 2, 2 * ru + 2, 1))
    for a in range(k + 1):
        for b in range(k + 1):
            img[:] = 0.0
            x, y = np.full(1, ru + b / k), np.full(1, rv + a / k)
            deposit_cubes(index, 0, len(img), x, y, zero, half, one, basis, 0.0, 0.0, 0.0, 1.0, img)
            out[a, b] = img[:, :, 0] / img.sum()
    return out


@njit(**_JIT)
def deposit_stamps(index, first, last, x, y, total, stamps, x0, y0, px, img):
    """Tilted cubes of one size, interpolating between precomputed footprints.

    Linear interpolation keeps the total and the centre of every cell exact.
    """
    _, nx, nq = img.shape
    k = stamps.shape[0] - 1
    sy, sx = stamps.shape[2:]
    line = np.empty(sx)
    for i in index:
        cu, cv = (x[i] - x0) / px, (y[i] - y0) / px
        fu, fv = np.floor(cu), np.floor(cv)
        left, low = int(fu) - (sx // 2 - 1), int(fv) - (sy // 2 - 1)
        gu, gv = (cu - fu) * k, (cv - fv) * k
        a, b = min(int(gv), k - 1), min(int(gu), k - 1)
        tv, tu = gv - a, gu - b
        w00, w01 = (1 - tv) * (1 - tu), (1 - tv) * tu
        w10, w11 = tv * (1 - tu), tv * tu
        k0, k1 = max(left, 0), min(left + sx, nx)
        for j in range(max(low, first), min(low + sy, last)):
            s00, s01 = stamps[a, b, j - low], stamps[a, b + 1, j - low]
            s10, s11 = stamps[a + 1, b, j - low], stamps[a + 1, b + 1, j - low]
            for c in range(sx):
                line[c] = w00 * s00[c] + w01 * s01[c] + w10 * s10[c] + w11 * s11[c]
            for c in range(k0, k1):
                w = line[c - left]
                if w != 0.0:
                    for q in range(nq):
                        img[j, c, q] += w * total[i, q]


@njit(**_JIT)
def deposit_points(index, first, last, x, y, z, total, depth, x0, y0, px, img):
    """Cloud-in-cell: each particle is a square one pixel wide."""
    _, nx, nq = img.shape
    for i in index:
        if depth > 0 and abs(z[i]) > 0.5 * depth:
            continue
        u, v = (x[i] - x0) / px - 0.5, (y[i] - y0) / px - 0.5
        k, j = np.floor(u), np.floor(v)
        if not (-1 <= k < nx and first - 1 <= j < last):
            continue
        fx, fy = u - k, v - j
        for dj in range(2):
            for dk in range(2):
                jj, kk = int(j) + dj, int(k) + dk
                if first <= jj < last and 0 <= kk < nx:
                    w = (fy if dj else 1 - fy) * (fx if dk else 1 - fx)
                    for q in range(nq):
                        img[jj, kk, q] += w * total[i, q]


@njit(**_JIT)
def fill_slice(x, y, z, half, values, basis, x0, y0, px, img):
    """Give each pixel centre on the plane the value of the cell containing it.

    Points on a face belong to the cell on its upper side: all points are moved
    by the same tiny amount, far below the smallest cell.
    """
    nudge = 1e-3 * half.min() if len(half) else 0.0
    ny, nx, nq = img.shape
    ndim = basis.shape[1]
    wx, wy = np.abs(basis[0]).sum(), np.abs(basis[1]).sum()
    wz = np.abs(basis[2]).sum()
    for i in range(len(x)):
        h = half[i]
        if abs(z[i]) > h * wz + 2 * nudge:
            continue
        i0 = max(np.ceil((x[i] - h * wx - 2 * nudge - x0) / px - 0.5), 0)
        i1 = min(np.floor((x[i] + h * wx + 2 * nudge - x0) / px - 0.5), nx - 1)
        j0 = max(np.ceil((y[i] - h * wy - 2 * nudge - y0) / px - 0.5), 0)
        j1 = min(np.floor((y[i] + h * wy + 2 * nudge - y0) / px - 0.5), ny - 1)
        for j in range(int(j0), int(j1) + 1):
            b = y0 + (j + 0.5) * px - y[i]
            for k in range(int(i0), int(i1) + 1):
                a = x0 + (k + 0.5) * px - x[i]
                inside = True
                for d in range(ndim):
                    if abs(a * basis[0, d] + b * basis[1, d] - z[i] * basis[2, d] + nudge) > h:
                        inside = False
                if inside:
                    for q in range(nq):
                        img[j, k, q] = values[i, q]


@njit(**_JIT)
def find_bins(values, edges, uniform, log, out):
    """Bin number of each value, -1 outside. Bins include their lower edge; the last
    also includes its upper edge, as in ``numpy.histogram``."""
    n = len(edges) - 1
    a = np.log10(edges[0]) if log else edges[0]
    b = np.log10(edges[-1]) if log else edges[-1]
    for i in range(len(values)):
        v = values[i]
        if not (edges[0] <= v <= edges[-1]):
            out[i] = -1
            continue
        if uniform:
            k = min(int(((np.log10(v) if log else v) - a) / (b - a) * n), n - 1)
            # Correct the last-digit errors of the direct formula.
            if v < edges[k]:
                k -= 1
            elif k < n - 1 and v >= edges[k + 1]:
                k += 1
        else:
            k = min(np.searchsorted(edges, v, side="right") - 1, n - 1)
        out[i] = k


@njit(**_JIT)
def accumulate(first, last, index, total, out):
    """Sum rows of ``total`` into bins; rows with a negative index are ignored."""
    for i in range(first, last):
        k = index[i]
        if k >= 0:
            for q in range(total.shape[1]):
                out[k, q] += total[i, q]


@njit(**_JIT)
def accumulate_moments(first, last, index, weight, values, w, mean, m2, low, high):
    """Weighted mean and spread per bin, updated stably (West 1979)."""
    for i in range(first, last):
        k = index[i]
        if k < 0:
            continue
        for q in range(values.shape[1]):
            v = values[i, q]
            low[k, q] = min(low[k, q], v)
            high[k, q] = max(high[k, q], v)
            if weight[i] != 0.0:
                new = w[k, q] + weight[i]
                step = v - mean[k, q]
                mean[k, q] += step * weight[i] / new
                m2[k, q] += weight[i] * step * (v - mean[k, q])
                w[k, q] = new


@njit(**_JIT)
def surface_flux(first, last, offset, half, density, velocity, axis, kind, low, high, sign, n):
    """Volume integral of density * (velocity . normal) inside a thin layer.

    Cells are split into n**3 parts because layers can be thinner than cells.
    ``kind`` 0 is a spherical shell, 1 a slab perpendicular to ``axis``.
    """
    out = 0.0
    for i in range(first, last):
        h = half[i]
        reach = h * np.sqrt(3.0)
        if kind == 0:
            s = np.sqrt((offset[i] ** 2).sum())
        else:
            s = offset[i, 0] * axis[0] + offset[i, 1] * axis[1] + offset[i, 2] * axis[2]
        if s + reach < low or s - reach > high:
            continue
        total = 0.0
        for a in range(n):
            px = offset[i, 0] + h * ((2 * a + 1) / n - 1)
            for b in range(n):
                py = offset[i, 1] + h * ((2 * b + 1) / n - 1)
                for c in range(n):
                    pz = offset[i, 2] + h * ((2 * c + 1) / n - 1)
                    if kind == 0:
                        s = np.sqrt(px * px + py * py + pz * pz)
                        vn = (velocity[i, 0] * px + velocity[i, 1] * py + velocity[i, 2] * pz) / s
                    else:
                        s = px * axis[0] + py * axis[1] + pz * axis[2]
                        vn = velocity[i, 0] * axis[0] + velocity[i, 1] * axis[1] + velocity[i, 2] * axis[2]
                    if low <= s < high and (sign == 0 or vn * sign > 0):
                        total += vn
        out += density[i] * total * (2 * h / n) ** 3
    return out
