#!/usr/bin/env python3
"""
mapgrid: multi-panel movies from RAMSES movie maps (.map files)
===============================================================

A self-contained replacement for the GenerateFrames / map2mp4 pair for the common case: one simulation, one camera,
several quantities side by side, each with its own colour scale, rendered in parallel and encoded with ffmpeg.

    python mapgrid.py <run dir> --cam 1 --preset bake -o bake_cam1.mp4
    python mapgrid.py <run dir> --cam 2 --panel "f_H2=var81/0.7383:viridis:lin:0:1" --panel "T=TK:inferno:log:3:100"

Panels: NAME=EXPR:CMAP:SCALE:VMIN:VMAX, EXPR a numpy expression over map names (dens, TK, var81, G0, ...; any
maps present in movie<cam>/), SCALE lin|log. Presets (PRESETS below) collect panels for a setup.

What it reads (amr/movie.f90): movie<cam>/<var>_<nnnnn>.map, three Fortran records:
    t (or aexp), delx, dely, delz [float64]; nw, nh [int32]; data [float32, nw*nh, x fastest].
With tendmov > 0 the first value is the code time. Units come from the info file of any output in the run
directory (unit_l, unit_d, unit_t); --t0 sets the time origin (code units) of the label.

Encoding: ffmpeg from PATH, or the binary bundled with the imageio-ffmpeg package.
"""
import argparse
import copy
import glob
import os
import re
import shutil
import subprocess
import sys
from multiprocessing import Pool

import numpy as np

MYR = 3.15576e13
PC = 3.0856776e18
MH = 1.6726e-24

# name: list of (label, expression, cmap, scale, vmin, vmax). The expressions see every map of the frame plus
# the constants below; X = 0.7383 is the H mass fraction of W. Yee's turbulent-cloud IC.
CONST = dict(np=np, X=0.7382806659149017, MH=MH)
PRESETS = {
    # the bake-equilibrium study (RAMSES_dev/studies/wonjae_bake_eq_20261128, mk_nml.py --movie)
    "bake": [
        (r"$n_{\rm H}$ [cm$^{-3}$]", "dens*unit_d*X/MH", "magma", "log", 30, 3e4),
        (r"$T$ [K]", "TK", "inferno", "log", 3, 100),
        (r"$G_0$ [Habing]", "G0", "cividis", "log", 1e-3, 1),
        (r"$f_{\rm H_2}$", "var81/X", "viridis", "lin", 0, 1),
        (r"$x_{\rm CO}$ = $n_{\rm CO}/n_{\rm H}$", "var20/28.01*1.008/X", "plasma", "log", 1e-9, 1e-4),
        (r"C$^+$ / C$_{\rm gas}$", "var33/np.maximum(var12, 1e-30)", "BuPu", "lin", 0, 1),
        (r"$T_{\rm d}$, small silicates [K]", "Td3", "turbo", "lin", 3, 20),
        (r"DTM", "DTM", "YlGnBu", "lin", 0, 0.5),
    ],
    # W. Yee's own long bake, from its snapshots (wonjae_bake_eq_20261128/scripts/maps_his.py): no T_dust, no DTM
    "bake_his": [
        (r"$n_{\rm H}$ [cm$^{-3}$]", "dens*unit_d*X/MH", "magma", "log", 30, 3e4),
        (r"$T$ [K]", "TK", "inferno", "log", 3, 100),
        (r"$G_0$ [Habing]", "G0", "cividis", "log", 1e-2, 1),
        (r"LW flux / faces'", "lw", "cividis", "log", 1e-4, 1),
        (r"$f_{\rm H_2}$", "var81/X", "viridis", "lin", 0, 1),
        (r"$x_{\rm CO}$ = $n_{\rm CO}/n_{\rm H}$", "var20/28.01*1.008/X", "plasma", "log", 1e-9, 1e-4),
        (r"gas-phase C (not CO), mass fraction", "var12", "BuPu", "log", 1e-7, 1e-3),
        (r"small grains (C + silicate) / gas", "smallgr", "YlGnBu", "log", 3e-5, 1e-3),
    ],
}


def read_map(path):
    with open(path, "rb") as f:
        def rec(dtype):
            n = np.fromfile(f, np.int32, 1)[0]
            a = np.fromfile(f, dtype, n // np.dtype(dtype).itemsize)
            f.read(4)
            return a
        t, dx, dy, dz = rec(np.float64)
        nw, nh = rec(np.int32)
        data = rec(np.float32).reshape(nh, nw)
    return float(t), (dx, dy, dz), data


def read_units(run):
    infos = sorted(glob.glob(os.path.join(run, "output_*", "info_*.txt")))
    if not infos:
        sys.exit(f"no output_*/info_*.txt in {run}: need unit_l, unit_d, unit_t")
    u = {}
    for line in open(infos[0]):
        m = re.match(r"\s*(unit_[ldt]|boxlen)\s*=\s*(\S+)", line)
        if m:
            u[m.group(1)] = float(m.group(2))
    return u


def parse_panel(s):
    name, rest = s.split("=", 1)
    expr, cmap, scale, vmin, vmax = rest.rsplit(":", 4)
    return (name, expr, cmap, scale, float(vmin), float(vmax))


def frame_numbers(mdir, var):
    fs = glob.glob(os.path.join(mdir, f"{var}_*.map"))
    return sorted(int(f[-9:-4]) for f in fs)


def needed_maps(panels, available):
    names = set()
    for p in panels:
        for tok in re.findall(r"[A-Za-z_][A-Za-z0-9_]*", p[1]):
            if tok in available:
                names.add(tok)
    return sorted(names)


def render(job):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm, Normalize
    n, a = job
    mdir, panels, maps, units, t0, title, ncol, outdir = (a[k] for k in ("mdir", "panels", "maps", "units", "t0",
                                                                         "title", "ncol", "outdir"))
    env = dict(CONST, **units)
    t = None
    for m in maps:
        t, dl, env[m] = read_map(os.path.join(mdir, f"{m}_{n:05d}.map"))
    nrow = int(np.ceil(len(panels) / ncol))
    fig, axs = plt.subplots(nrow, ncol, figsize=(3.3 * ncol, 3.3 * nrow + 0.5), squeeze=False)
    ext_pc = [-dl[0] / 2, dl[0] / 2, -dl[1] / 2, dl[1] / 2]
    ext_pc = [e * units["unit_l"] / PC for e in ext_pc]
    for ax, p in zip(axs.flat, panels):
        label, expr, cmap, scale, vmin, vmax = p
        img = np.asarray(eval(expr, {"__builtins__": {}}, env), dtype=float)
        if scale == "log":
            img = np.where(img > 0, img, np.nan)
            norm = LogNorm(vmin, vmax)
        else:
            norm = Normalize(vmin, vmax)
        cm = copy.copy(plt.get_cmap(cmap))   # Colormap.copy() needs matplotlib >= 3.4
        cm.set_bad("k")
        im = ax.imshow(img, origin="lower", extent=ext_pc, cmap=cm, norm=norm, interpolation="nearest")
        ax.set_xticks([])
        ax.set_yticks([])
        cb = fig.colorbar(im, ax=ax, orientation="horizontal", fraction=0.05, pad=0.02)
        cb.set_label(label, fontsize=10)
        cb.ax.tick_params(labelsize=8)
    for ax in axs.flat[len(panels):]:
        ax.axis("off")
    # 2 pc scale bar on the first panel
    ax = axs.flat[0]
    x0, y0 = ext_pc[0] + 0.06 * (ext_pc[1] - ext_pc[0]), ext_pc[2] + 0.06 * (ext_pc[3] - ext_pc[2])
    ax.plot([x0, x0 + 2.0], [y0, y0], color="w", lw=2)
    ax.text(x0 + 1.0, y0 + 0.02 * (ext_pc[3] - ext_pc[2]), "2 pc", color="w", ha="center", va="bottom", fontsize=9)
    tmyr = (t - t0) * units["unit_t"] / MYR
    fig.suptitle(f"{title}   t = {tmyr:6.2f} Myr", fontsize=13)
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    out = os.path.join(outdir, f"frame_{n:05d}.png")
    fig.savefig(out, dpi=110)
    plt.close(fig)
    return out


def ffmpeg_exe():
    exe = shutil.which("ffmpeg")
    if exe:
        return exe
    try:
        import imageio_ffmpeg
        return imageio_ffmpeg.get_ffmpeg_exe()
    except ImportError:
        return None


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("run", help="run directory (holds movie<cam>/ and output_*/)")
    ap.add_argument("--cam", type=int, default=1)
    ap.add_argument("--preset", choices=sorted(PRESETS))
    ap.add_argument("--panel", action="append", default=[], help="NAME=EXPR:CMAP:lin|log:VMIN:VMAX (repeatable)")
    ap.add_argument("--t0", type=float, default=0.0, help="time origin of the label (code units)")
    ap.add_argument("--title", default="")
    ap.add_argument("--ncol", type=int, default=4)
    ap.add_argument("--every", type=int, default=1, help="use every N-th frame")
    ap.add_argument("--fps", type=int, default=15)
    ap.add_argument("--nproc", type=int, default=os.cpu_count())
    ap.add_argument("--frames-dir", help="where the PNGs go (default <run>/mapgrid_cam<cam>)")
    ap.add_argument("--keep-frames", action="store_true")
    ap.add_argument("-o", "--out", help="mp4 file (default <run>/mapgrid_cam<cam>.mp4)")
    a = ap.parse_args()
    panels = (PRESETS[a.preset] if a.preset else []) + [parse_panel(p) for p in a.panel]
    if not panels:
        sys.exit("no panels: give --preset or --panel")
    mdir = os.path.join(a.run, f"movie{a.cam}")
    available = {os.path.basename(f).rsplit("_", 1)[0] for f in glob.glob(os.path.join(mdir, "*_*.map"))}
    maps = needed_maps(panels, available)
    missing = [p[0] for p in panels if not needed_maps([p], available)]
    if missing:
        sys.exit(f"panels with no map in {mdir}: {missing}; maps there: {sorted(available)}")
    frames = sorted(set.intersection(*(set(frame_numbers(mdir, m)) for m in maps)))[::a.every]
    if not frames:
        sys.exit(f"no complete frames in {mdir}")
    units = read_units(a.run)
    outdir = a.frames_dir or os.path.join(a.run, f"mapgrid_cam{a.cam}")
    os.makedirs(outdir, exist_ok=True)
    args = dict(mdir=mdir, panels=panels, maps=maps, units=units, t0=a.t0, title=a.title, ncol=a.ncol, outdir=outdir)
    with Pool(a.nproc) as pool:
        pngs = pool.map(render, [(n, args) for n in frames])
    print(f"{len(pngs)} frames in {outdir}")
    exe = ffmpeg_exe()
    out = a.out or os.path.join(a.run, f"mapgrid_cam{a.cam}.mp4")
    if exe is None:
        print("no ffmpeg (PATH or imageio-ffmpeg): frames kept, no movie")
        return
    lst = os.path.join(outdir, "frames.txt")
    with open(lst, "w") as f:
        for p in pngs:
            f.write(f"file '{os.path.abspath(p)}'\nduration {1.0 / a.fps:.6f}\n")
    cmd = [exe, "-y", "-loglevel", "error", "-f", "concat", "-safe", "0", "-i", lst,
           "-vf", "pad=ceil(iw/2)*2:ceil(ih/2)*2", "-c:v", "libx264", "-pix_fmt", "yuv420p", "-r", str(a.fps), out]
    subprocess.run(cmd, check=True)
    print("wrote", out)
    if not a.keep_frames:
        for p in pngs:
            os.remove(p)
        os.remove(lst)


if __name__ == "__main__":
    main()
