"""Ray-tracing on Apple GPUs through MLX. The steps are those of ``march.pixel``."""

import mlx.core as mx
import numpy as np

SOURCE = """
const int F = info[0];
const int3 size = int3(info[1], info[2], info[3]);
const bool3 wraps = bool3(info[4], info[5], info[6]);
const int3 full = size << F;
const uint r = thread_position_in_grid.x;
const int columns = MODE == 2 ? 2 * NQ : NQ;
float result[2 * NQ];
for (int q = 0; q < columns; q++) result[q] = MODE == 1 ? -INFINITY : 0.0f;
int path[32];
for (uint ray = r * SAMPLES; ray < (r + 1) * SAMPLES; ray++) {
    int3 p = int3(cell[3 * ray], cell[3 * ray + 1], cell[3 * ray + 2]);
    float3 f = float3(inside[3 * ray], inside[3 * ray + 1], inside[3 * ray + 2]);
    const float3 d = float3(direction[3 * ray], direction[3 * ray + 1], direction[3 * ray + 2]);
    float left = rest[ray], t = begin[ray];
    float tau[NQ];
    for (int q = 0; q < NQ; q++) tau[q] = 0.0f;
    int up = -1;
    while (left > 0.0f) {
        int lv = max(up, 0), entry;
        if (up < 0) {
            int3 c = p >> F;
            entry = roots[(c.z * size.y + c.y) * size.x + c.x];
            if (entry >= 0) path[0] = entry;
        } else {
            entry = path[up];
        }
        while (entry >= 0) {
            int3 b = (p >> (F - lv - 1)) & 1;
            entry = child[8 * entry + (b.x | b.y << 1 | b.z << 2)];
            lv++;
            if (entry >= 0) path[lv] = entry;
        }
        const int s = F - lv, whole = 1 << s;
        const float wide = float(whole);
        const int3 low = (p >> s) << s;
        const float3 u = float3(p - low) + f;
        float go = INFINITY;
        int axis = 0;
        for (int a = 0; a < 3; a++) {
            if (d[a] != 0.0f) {
                float g = (d[a] > 0.0f ? wide - u[a] : u[a]) / abs(d[a]);
                if (g < go) { go = g; axis = a; }
            }
        }
        go = max(min(go, left), 0.0f);
        if (entry != -1 && go > 0.0f) {
            const int n = (-2 - entry) * columns;
            if (MODE == 0) {
                float w = POWER ? go * (t * t + t * go + go * go / 3.0f) : go;
                for (int q = 0; q < NQ; q++) result[q] += w * values[n + q];
            } else if (MODE == 1) {
                for (int q = 0; q < NQ; q++) result[q] = max(result[q], values[n + q]);
            } else {
                for (int q = 0; q < NQ; q++) {
                    float x = values[n + NQ + q] * go;
                    float seen = x < 0.1f
                        ? 1.0f - x / 2.0f * (1.0f - x / 3.0f * (1.0f - x / 4.0f * (1.0f - x / 5.0f)))
                        : (1.0f - exp(-x)) / x;
                    result[q] += exp(-tau[q]) * seen * values[n + q] * go;
                    tau[q] += x;
                }
            }
        }
        left -= go;
        t += go;
        const float3 v = clamp(u + d * go, 0.0f, wide);
        const int3 c = min(int3(v), whole - 1);
        f = v - float3(c);
        int3 next = low + c;
        const bool forward = d[axis] > 0.0f;
        next[axis] = forward ? low[axis] + whole : low[axis] - 1;
        f[axis] = forward ? 0.0f : 1.0f;
        if (next[axis] < 0 || next[axis] >= full[axis]) {
            if (!wraps[axis]) break;
            next[axis] += next[axis] < 0 ? full[axis] : -full[axis];
        }
        const int3 x = p ^ next;
        const int differ = x.x | x.y | x.z;
        p = next;
        up = lv - 1;
        while (up >= 0 && (differ >> (F - up)) != 0) up--;
    }
    if (MODE == 2) {
        for (int q = 0; q < NQ; q++) {
            result[q] += exp(-tau[q]) * back[q];
            result[NQ + q] += tau[q];
        }
    }
}
for (int q = 0; q < columns; q++)
    image[r * columns + q] = MODE == 1 ? result[q] : result[q] / float(SAMPLES);
"""

_INPUTS = ["info", "roots", "child", "values", "back", "cell", "inside", "begin", "rest", "direction"]
_kernel = None


def check():
    if not mx.metal.is_available():
        raise RuntimeError("no Apple GPU")


def upload(info, roots, child):
    return tuple(mx.array(a) for a in (info, roots, child))


def values(array):
    return mx.array(array)


def run(tree, table, back, rays, mode, power, samples, nq):
    """Image rows, (pixels, columns) in float32, for one batch of rays."""
    global _kernel
    if _kernel is None:  # each creation compiles again, so keep it
        _kernel = mx.fast.metal_kernel(
            name="ozymandias_rays", input_names=_INPUTS, output_names=["image"], source=SOURCE
        )
    pixels = len(rays[0]) // samples
    (image,) = _kernel(
        inputs=[*tree, table, mx.array(back), *(mx.array(a) for a in rays)],
        template=[("MODE", mode), ("POWER", bool(power)), ("SAMPLES", samples), ("NQ", nq)],
        grid=(pixels, 1, 1),
        threadgroup=(min(64, pixels), 1, 1),
        output_shapes=[(pixels, 2 * nq if mode == 2 else nq)],
        output_dtypes=[mx.float32],
    )
    return np.array(image)
