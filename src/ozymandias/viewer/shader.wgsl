// Draws points and lines, then follows one ray per pixel through the cells in front of them.
// The traversal is that of gpu/march.py: integer cell plus position inside it, in units of the finest cells.

struct Settings {
    right: vec4f,       // image axes and direction towards the observer; w: half width, half height, parallel
    up: vec4f,
    back: vec4f,
    eye_cell: vec4i,    // w: number of halvings from the coarsest to the finest cells
    eye_inside: vec4f,  // w: size of a pixel at distance 1 (or anywhere, if parallel) times the detail
    size: vec4i,        // coarse cells; w: leaves
    low: vec4i,         // corner of what is shown; w: mode
    colour: vec4f,      // lower limit, 1 / range, logarithmic
    weight: vec4f,
    plane: vec4f,       // normal, and its distance from the eye
    slice: vec4f,       // drawn, opacity, remove what is in front
    surface: vec4f,     // drawn, value, opacity
    light: vec4f,       // optical depth of one unit of length, x and y shift in pixels, plain numbers
    background: vec4f,
    pixels: vec4f,      // width, height, length of the longest ray, near
};

@group(0) @binding(0) var<uniform> s: Settings;
@group(0) @binding(1) var<storage, read> roots: array<i32>;
@group(0) @binding(2) var<storage, read> child: array<i32>;
@group(0) @binding(3) var<storage, read> values: array<vec2f>;
@group(0) @binding(4) var<storage, read> palette: array<vec4f, 512>;  // colours, then the opacity curve
@group(0) @binding(5) var front_colour: texture_2d<f32>;
@group(0) @binding(6) var front_depth: texture_2d<f32>;

const LIGHT = 0; const LARGEST = 1; const COLUMN = 2; const MEAN = 3;
const EMPTY = -1;
const FAR = 1e30;

// ---- points and lines -------------------------------------------------------------------

struct Marker {
    @location(0) cell: vec3i,
    @location(1) inside: vec3f,
    @location(2) colour: vec4f,  // w: diameter in pixels
};
struct Varying {
    @builtin(position) position: vec4f,
    @location(0) colour: vec3f,
    @location(1) spot: vec2f,
    @location(2) ahead: f32,
    @location(3) pixels: f32,
};
struct Front {
    @location(0) colour: vec4f,
    @location(1) ahead: f32,
};

fn project(cell: vec3i, inside: vec3f) -> vec4f {
    let x = vec3f(cell - s.eye_cell.xyz) + (inside - s.eye_inside.xyz);
    let ahead = -dot(x, s.back.xyz);
    let u = dot(x, s.right.xyz) / s.right.w;
    let v = dot(x, s.up.xyz) / s.up.w;
    if (s.back.w > 0.5) {
        return vec4f(u, v, 1.0 - ahead / s.pixels.z, 1.0);
    }
    return vec4f(u, v, s.pixels.w, ahead);
}

fn shifted(p: vec4f) -> vec4f {
    return vec4f(p.xy - 2.0 * vec2f(s.light.y, -s.light.z) / s.pixels.xy * p.w, p.zw);
}

fn ahead_of(cell: vec3i, inside: vec3f) -> f32 {
    return -dot(vec3f(cell - s.eye_cell.xyz) + (inside - s.eye_inside.xyz), s.back.xyz);
}

@vertex
fn point_vertex(@builtin(vertex_index) i: u32, m: Marker) -> Varying {
    let corner = vec2f(f32(i & 1u), f32(i >> 1u)) * 2.0 - 1.0;
    var p = shifted(project(m.cell, m.inside));
    let wide = max(m.colour.w, 1.0) + 1.0;
    p = vec4f(p.xy + corner * wide / s.pixels.xy * p.w, p.zw);
    return Varying(p, m.colour.rgb, corner * wide * 0.5, ahead_of(m.cell, m.inside), m.colour.w);
}

@fragment
fn point_fragment(v: Varying) -> Front {
    let r = length(v.spot);
    let edge = 0.5 * max(v.pixels, 1.0);
    if (r > edge) { discard; }
    let rim = select(1.0, 0.15, v.pixels > 7.0 && r > edge - 1.5);  // large ones get a dark rim
    return Front(vec4f(v.colour * rim, 1.0), v.ahead);
}

@vertex
fn line_vertex(m: Marker) -> Varying {
    let p = shifted(project(m.cell, m.inside));
    return Varying(p, m.colour.rgb, vec2f(0.0), ahead_of(m.cell, m.inside), 1.0);
}

@fragment
fn line_fragment(v: Varying) -> Front {
    return Front(vec4f(v.colour, 1.0), v.ahead);
}

// ---- cells --------------------------------------------------------------------------------

fn wrapped(c: vec3i) -> i32 {
    let n = s.size.xyz;
    let r = ((c % n) + n) % n;
    return roots[(r.z * n.y + r.y) * n.x + r.x];
}

// Values at a position: colour field and weight. x < -1e29 where there is nothing.
fn sample_at(p: vec3i) -> vec2f {
    let F = u32(s.eye_cell.w);
    var entry = wrapped(p >> vec3u(F));
    var lv = 0u;
    while (entry >= 0 && lv < F) {
        let b = (p >> vec3u(F - lv - 1u)) & vec3i(1);
        entry = child[8 * entry + (b.x | (b.y << 1u) | (b.z << 2u))];
        lv++;
    }
    if (entry == EMPTY) { return vec2f(-FAR); }
    return values[-2 - entry];
}

fn scaled(x: f32, how: vec4f) -> f32 {
    if (how.z > 0.5) {
        if (x <= 0.0) { return -FAR; }
        return (log2(x) - how.x) * how.y;
    }
    return (x - how.x) * how.y;
}

fn look(first: i32, x: f32) -> vec4f {
    let t = clamp(x, 0.0, 1.0) * 255.0;
    let i = min(i32(t), 254);
    return mix(palette[first + i], palette[first + i + 1], t - f32(i));
}

struct Whole { @builtin(position) position: vec4f };

@vertex
fn whole_vertex(@builtin(vertex_index) i: u32) -> Whole {
    return Whole(vec4f(f32(i32(i & 1u) * 4 - 1), f32(i32(i >> 1u) * 4 - 1), 0.0, 1.0));
}

fn facing(p: vec3i, size: i32, axis: i32, d: vec3f) -> vec3f {
    // Direction in which the weight falls, from the cells around
    var n = vec3f(0.0);
    let here = scaled(sample_at(p).y, s.weight);
    for (var a = 0; a < 3; a++) {
        var step = vec3i(0);
        step[a] = size;
        var up = scaled(sample_at(p + step).y, s.weight);
        var down = scaled(sample_at(p - step).y, s.weight);
        if (up < -1e29) { up = here; }
        if (down < -1e29) { down = here; }
        n[a] = clamp(down, -2.0, 2.0) - clamp(up, -2.0, 2.0);
    }
    if (dot(n, n) < 1e-12) { n[axis] = -sign(d[axis]); }
    n = normalize(n);
    return select(n, -n, dot(n, d) > 0.0);
}

@fragment
fn cells_fragment(@builtin(position) at: vec4f) -> @location(0) vec4f {
    let mode = s.low.w;
    let F = u32(s.eye_cell.w);
    let full = s.size.xyz << vec3u(F);
    let xy = (at.xy + s.light.yz) / s.pixels.xy * 2.0 - 1.0;
    let u = xy.x * s.right.w;
    let v = -xy.y * s.up.w;
    let parallel = s.back.w > 0.5;
    var d = -s.back.xyz;
    var origin = s.eye_inside.xyz;
    var along = 1.0;  // length of ray for each unit of depth
    if (parallel) {
        origin += u * s.right.xyz + v * s.up.xyz;
    } else {
        d += u * s.right.xyz + v * s.up.xyz;
        along = length(d);
        d /= along;
    }
    // A zero component would divide by zero
    d = select(d, vec3f(1e-20), abs(d) < vec3f(1e-20));

    let texel = vec2i(at.xy);
    let behind = textureLoad(front_colour, texel, 0);
    var stop = s.pixels.z * 2.0;
    if (behind.a > 0.5) { stop = textureLoad(front_depth, texel, 0).x * along; }
    let base = mix(s.background.rgb, behind.rgb, behind.a);

    // Part of the ray inside the box, and on the side of the plane that is kept
    let t1 = (vec3f(s.low.xyz - s.eye_cell.xyz) - origin) / d;
    let t2 = (vec3f(s.low.xyz + full - s.eye_cell.xyz) - origin) / d;
    let near = min(t1, t2);
    let far = max(t1, t2);
    var t = max(max(near.x, max(near.y, near.z)), 0.0);
    stop = min(stop, min(far.x, min(far.y, far.z)));
    var slice_at = FAR;
    if (s.slice.x > 0.5) {
        let toward = dot(s.plane.xyz, d);
        var h = s.plane.w;
        if (parallel) { h -= dot(s.plane.xyz, u * s.right.xyz + v * s.up.xyz); }
        slice_at = select(h / toward, FAR, abs(toward) < 1e-9);
        if (s.slice.z > 0.5) {
            if (toward > 0.0) { stop = min(stop, max(slice_at, -1.0)); }
            else if (toward < 0.0) { t = max(t, slice_at); }
        }
        if (slice_at < t) { slice_at = select(FAR, t, slice_at > t - 1e-3 * abs(t)); }
        if (slice_at > stop) { slice_at = select(FAR, stop, slice_at < stop * 1.001); }
    }

    var colour = vec3f(0.0);
    var clear = 1.0;  // share of light from behind that still arrives
    var top = -FAR;
    var sum = 0.0;
    var norm = 0.0;
    if (stop > t) {
        let start = origin + d * t;
        var p = clamp(s.eye_cell.xyz + vec3i(floor(start)), s.low.xyz, s.low.xyz + full - 1);
        // Relative to the cell after clamping: a start rounded out of the box is on its face
        var f = clamp(start - vec3f(p - s.eye_cell.xyz), vec3f(0.0), vec3f(1.0));
        var left = stop - t;
        var path: array<i32, 32>;
        var up = -1;
        var before = -FAR;  // weight in the previous cell
        var axis = 0;
        for (var count = 0; count < 65536 && left > 0.0; count++) {
            var lv = u32(max(up, 0));
            var entry: i32;
            if (up < 0) {
                entry = wrapped(p >> vec3u(F));
                path[0] = entry;
            } else {
                entry = path[up];
            }
            let smallest = s.eye_inside.w * select(t, 1.0, parallel);
            while (entry >= 0) {
                if (f32(1u << (F - lv)) <= smallest) { break; }
                let b = (p >> vec3u(F - lv - 1u)) & vec3i(1);
                entry = child[8 * entry + (b.x | (b.y << 1u) | (b.z << 2u))];
                lv++;
                if (entry >= 0) { path[lv] = entry; }
            }
            let shift = F - lv;
            let whole = 1i << shift;
            let wide = f32(whole);
            let low = (p >> vec3u(shift)) << vec3u(shift);
            let x = vec3f(p - low) + f;
            let g = select(x, vec3f(wide) - x, d > vec3f(0.0)) / abs(d);
            var leaves_by = 0;
            var go = g.x;
            if (g.y < go) { go = g.y; leaves_by = 1; }
            if (g.z < go) { go = g.z; leaves_by = 2; }
            go = clamp(go, 0.0, left);
            if (entry != EMPTY) {
                let value = values[select(-2 - entry, s.size.w + entry, entry >= 0)];
                let w = scaled(value.y, s.weight);
                if (s.surface.x > 0.5 && before > -FAR && (before < s.surface.y) != (w < s.surface.y)) {
                    let n = facing(p, whole, axis, d);
                    let shade = 0.25 + 0.75 * abs(dot(n, normalize(s.back.xyz + 0.4 * s.up.xyz - 0.4 * s.right.xyz)));
                    colour += clear * s.surface.z * shade * look(0, scaled(value.x, s.colour)).rgb;
                    clear *= 1.0 - s.surface.z;
                }
                before = max(w, -1e29);
                if (go > 0.0) {
                    if (mode == LIGHT) {
                        let k = look(256, w).x * s.light.x;
                        let c = look(0, scaled(value.x, s.colour)).rgb;
                        if (slice_at >= t && slice_at < t + go) {
                            let front = exp(-k * (slice_at - t));
                            colour += clear * (1.0 - front) * c;
                            clear *= front;
                            colour += clear * s.slice.y * c;
                            clear *= 1.0 - s.slice.y;
                            slice_at = FAR;
                        }
                        let through = exp(-k * go);
                        colour += clear * (1.0 - through) * c;
                        clear *= through;
                        if (clear < 0.002 && s.light.w < 0.5) { clear = 0.0; break; }
                    } else if (mode == LARGEST) {
                        top = max(top, value.x);
                    } else if (mode == COLUMN) {
                        sum += value.x * go;
                        norm += go;
                    } else {
                        sum += value.x * value.y * go;
                        norm += value.y * go;
                    }
                }
            } else {
                before = -FAR;
            }
            left -= go;
            t += go;
            axis = leaves_by;
            let v = clamp(x + d * go, vec3f(0.0), vec3f(wide));
            let c = min(vec3i(v), vec3i(whole - 1));
            f = v - vec3f(c);
            var next = low + c;
            let forward = d[axis] > 0.0;
            next[axis] = select(low[axis] - 1, low[axis] + whole, forward);
            f[axis] = select(1.0, 0.0, forward);
            if (next[axis] < s.low[axis] || next[axis] >= s.low[axis] + full[axis]) { break; }
            let change = p ^ next;
            let differ = u32(change.x | change.y | change.z);
            p = next;
            up = i32(lv) - 1;
            while (up >= 0 && (differ >> (F - u32(up))) != 0u) { up--; }
        }
        // A cut that ends the ray shows the last cell
        if (mode == LIGHT && slice_at < FAR && slice_at >= t * 0.999) {
            let value = sample_at(clamp(p, s.low.xyz, s.low.xyz + full - 1));
            if (value.x > -1e29) {
                colour += clear * s.slice.y * look(0, scaled(value.x, s.colour)).rgb;
                clear *= 1.0 - s.slice.y;
            }
        }
    }
    if (mode != LIGHT) {
        if (s.light.w > 0.5) { return vec4f(top, sum, norm, 1.0); }
        var result = top;
        if (mode == COLUMN) { result = sum; }
        if (mode == MEAN) { result = sum / norm; }
        if (norm > 0.0 || (mode == LARGEST && top > -1e29)) {
            colour += clear * look(0, scaled(result, s.colour)).rgb;
            clear = 0.0;
            // Points in front of the image stay visible
            if (behind.a > 0.5) { clear = 1.0; colour = vec3f(0.0); }
        }
    }
    if (s.light.w > 0.5) { return vec4f(colour, clear); }
    return vec4f(colour + clear * base, 1.0);
}

// ---- to the screen ---------------------------------------------------------------------------

@group(0) @binding(0) var picture: texture_2d<f32>;
@group(0) @binding(1) var picture_sampler: sampler;

struct Corner { @builtin(position) position: vec4f, @location(0) at: vec2f };

@vertex
fn copy_vertex(@builtin(vertex_index) i: u32) -> Corner {
    let p = vec2f(f32(i32(i & 1u) * 4 - 1), f32(i32(i >> 1u) * 4 - 1));
    return Corner(vec4f(p, 0.0, 1.0), vec2f(0.5 + 0.5 * p.x, 0.5 - 0.5 * p.y));
}

@fragment
fn copy_fragment(c: Corner) -> @location(0) vec4f {
    return vec4f(textureSampleLevel(picture, picture_sampler, c.at, 0.0).rgb, 1.0);
}
