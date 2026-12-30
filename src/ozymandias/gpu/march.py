"""One pixel in float32, as plain Python.

numba-cuda compiles this for NVIDIA GPUs and Numba for the CPU, where the tests check
it. ``metal.py`` holds the same steps in Metal; keep the two alike.
"""

import math

import numpy as np

INTEGRAL, LARGEST, LIGHT = 0, 1, 2
DEEPEST, CHANNELS = 32, 16


def pixel(r, mode, power, samples, nq, finest, size, roots, child, values, back,
          cell, inside, begin, rest, direction, path, tau, image):  # fmt: skip
    """Follow the rays of pixel ``r`` and write its row of ``image``.

    ``values`` has nq columns; for LIGHT nq of emission, then nq of absorption per finest
    cell, and ``image`` gets intensity, then optical depth.
    """
    f32, i32 = np.float32, np.int32
    zero, one = f32(0), f32(1)
    columns = 2 * nq if mode == LIGHT else nq
    for q in range(columns):
        image[r, q] = f32(-np.inf) if mode == LARGEST else zero
    for ray in range(r * samples, (r + 1) * samples):
        p0, p1, p2 = i32(cell[ray, 0]), i32(cell[ray, 1]), i32(cell[ray, 2])
        f0, f1, f2 = inside[ray, 0], inside[ray, 1], inside[ray, 2]
        d0, d1, d2 = direction[ray, 0], direction[ray, 1], direction[ray, 2]
        left, t = rest[ray], begin[ray]
        if mode == LIGHT:
            for q in range(nq):
                tau[q] = zero
        up = -1
        while left > zero:
            if up < 0:
                lv = 0
                entry = roots[((p2 >> finest) * size[1] + (p1 >> finest)) * size[0] + (p0 >> finest)]
                if entry >= 0:
                    path[0] = entry
            else:
                lv = up
                entry = path[up]
            while entry >= 0:
                s = finest - lv - 1
                entry = child[entry, (p0 >> s & 1) | (p1 >> s & 1) << 1 | (p2 >> s & 1) << 2]
                lv += 1
                if entry >= 0:
                    path[lv] = entry
            s = finest - lv
            whole = i32(1) << s
            wide = f32(whole)
            low0, low1, low2 = (p0 >> s) << s, (p1 >> s) << s, (p2 >> s) << s
            u0, u1, u2 = f32(p0 - low0) + f0, f32(p1 - low1) + f1, f32(p2 - low2) + f2
            # Distance to the far side of the cell along each axis
            go, axis = f32(np.inf), 0
            if d0 != zero:
                go = (wide - u0 if d0 > zero else u0) / abs(d0)
            if d1 != zero:
                g = (wide - u1 if d1 > zero else u1) / abs(d1)
                if g < go:
                    go, axis = g, 1
            if d2 != zero:
                g = (wide - u2 if d2 > zero else u2) / abs(d2)
                if g < go:
                    go, axis = g, 2
            go = max(min(go, left), zero)
            if entry != -1 and go > zero:
                n = -2 - entry
                if mode == INTEGRAL:
                    w = go * (t * t + t * go + go * go / f32(3)) if power else go
                    for q in range(nq):
                        image[r, q] += w * values[n, q]
                elif mode == LARGEST:
                    for q in range(nq):
                        image[r, q] = max(image[r, q], values[n, q])
                else:
                    for q in range(nq):
                        x = values[n, nq + q] * go
                        if x < f32(0.1):  # 1 - exp(-x) would lose digits
                            seen = one - x / f32(2) * (
                                one - x / f32(3) * (one - x / f32(4) * (one - x / f32(5)))
                            )
                        else:
                            seen = (one - math.exp(-x)) / x
                        image[r, q] += math.exp(-tau[q]) * seen * values[n, q] * go
                        tau[q] += x
            left -= go
            t += go
            # Position in the next cell
            v0 = min(max(u0 + d0 * go, zero), wide)
            v1 = min(max(u1 + d1 * go, zero), wide)
            v2 = min(max(u2 + d2 * go, zero), wide)
            c0, c1, c2 = min(i32(v0), whole - 1), min(i32(v1), whole - 1), min(i32(v2), whole - 1)
            f0, f1, f2 = v0 - f32(c0), v1 - f32(c1), v2 - f32(c2)
            q0, q1, q2 = low0 + c0, low1 + c1, low2 + c2
            if axis == 0:
                q0, f0 = (low0 + whole, zero) if d0 > zero else (low0 - 1, one)
                full = size[0] << finest
                if q0 < 0 or q0 >= full:
                    if not size[3]:
                        break
                    q0 += full if q0 < 0 else -full
            elif axis == 1:
                q1, f1 = (low1 + whole, zero) if d1 > zero else (low1 - 1, one)
                full = size[1] << finest
                if q1 < 0 or q1 >= full:
                    if not size[4]:
                        break
                    q1 += full if q1 < 0 else -full
            else:
                q2, f2 = (low2 + whole, zero) if d2 > zero else (low2 - 1, one)
                full = size[2] << finest
                if q2 < 0 or q2 >= full:
                    if not size[5]:
                        break
                    q2 += full if q2 < 0 else -full
            differ = (p0 ^ q0) | (p1 ^ q1) | (p2 ^ q2)
            p0, p1, p2 = i32(q0), i32(q1), i32(q2)
            up = lv - 1
            while up >= 0 and differ >> (finest - up):
                up -= 1
        if mode == LIGHT:
            for q in range(nq):
                image[r, q] += math.exp(-tau[q]) * back[q]
                image[r, nq + q] += tau[q]
    if mode != LARGEST:
        for q in range(columns):
            image[r, q] /= f32(samples)
