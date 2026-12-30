"""Ray-tracing speed on one output, and lines compared with yt if it is installed.

python benchmarks/rays.py OUTPUT [THREADS] [save.npz]
python benchmarks/rays.py --gpu OUTPUT [FIELD]      # CPU against GPU
python benchmarks/rays.py --yt OUTPUT save.npz      # in an environment with yt
"""

import sys
import time

import numpy as np

A = np.array([[0.11, 0.23, 0.31], [0.92, 0.55, 0.13], [0.5, 0.02, 0.48]])
B = np.array([[0.83, 0.71, 0.94], [0.07, 0.61, 0.88], [0.52, 0.97, 0.53]])


def ours(path, threads=None, save=None):
    import ozymandias as oz

    cells = oz.load(path).cells(threads=threads).load(["density"])
    width = cells.ds.meta.width
    start = time.perf_counter()
    cells.raytree  # noqa: B018
    print(f"{'ray tree':<34}{time.perf_counter() - start:7.2f} s  {len(cells)} cells")
    views = {
        "parallel, 1024 x 1024": oz.Parallel(los=[1, 2, 3], width=np.sqrt(3) * width[0], resolution=1024),
        "perspective, 1024 x 1024": oz.Perspective(
            width * [0.5, 0.5, 2.2], [0, 0, -1], fov=35, resolution=1024
        ),
        "HEALPix, nside 256": oz.Healpix(256),
    }
    for name, view in views.items():
        cells.trace(oz.Parallel(resolution=2), "density")
        start = time.perf_counter()
        cells.trace(view, "density")
        print(f"{name:<34}{time.perf_counter() - start:7.2f} s")
    view = views["parallel, 1024 x 1024"]
    cells.radiate(oz.Parallel(resolution=2), "density", "1 / dx")
    start = time.perf_counter()
    cells.radiate(view, "density", "1 / dx")
    print(f"{'emission and absorption, same view':<34}{time.perf_counter() - start:7.2f} s")
    if save:
        lines = cells.crossings(oz.Lines(A * width, B * width))
        kept = [(d.v, w.v, cells.raw("density")[r]) for r, d, w in (lines[i] for i in range(len(A)))]
        np.savez(save, *[np.array(k) for k in kept])


def on_gpu(path, field="density"):
    import ozymandias as oz

    cells = oz.load(path).cells()
    width = cells.ds.meta.width
    cells.raytree  # noqa: B018
    tilted = dict(los=[1, 2, 3], width=np.sqrt(3) * width[0])
    views = {f"parallel, {n} x {n}": oz.Parallel(**tilted, resolution=n) for n in (100, 200, 400, 1024, 2048)}
    views["perspective, 1024 x 1024"] = oz.Perspective(
        width * [0.5, 0.5, 2.2], [0, 0, -1], fov=35, resolution=1024
    )
    views["HEALPix, nside 256"] = oz.Healpix(256)
    calls = {k: lambda b, v=v: cells.trace(v, field, backend=b) for k, v in views.items()}
    view = views["parallel, 1024 x 1024"]
    calls["emission and absorption, 1024 x 1024"] = lambda b: cells.radiate(view, field, "1 / dx", backend=b)
    print(f"{len(cells)} cells, best of 5, ms{'CPU':>17}{'GPU':>9}")
    for name, call in calls.items():
        best = []
        for backend in ("cpu", "gpu"):
            times = []
            for _ in range(6):  # the first may compile
                start = time.perf_counter()
                call(backend)
                times.append(time.perf_counter() - start)
            best.append(1e3 * min(times[1:]))
        print(f"{name:<38}{best[0]:9.1f}{best[1]:9.1f}")


def yt(path, save):
    import yt

    yt.set_log_level(50)
    ds = yt.load(path)
    mine = np.load(save)
    for i, (a, b) in enumerate(zip(A, B, strict=True)):
        ray = ds.ray(a * ds.domain_width.to("code_length"), b * ds.domain_width.to("code_length"))
        order = np.argsort(ray["t"])
        length = np.array(ray["dts"][order])
        rho = np.array(ray["ramses", "Density"][order].to("code_density"))
        distance, path_length, density = mine[f"arr_{i}"]
        path_length, density = (v[path_length > 1e-12] for v in (path_length, density))
        same = len(rho) == len(density)
        print(f"line {i}: {len(density)} cells, yt {len(rho)}", end="")
        if same:
            share = path_length / path_length.sum()
            worst = np.abs(rho / density - 1).max(), np.abs(length - share).max()
            print(f", density {worst[0]:.1e}, share of length {worst[1]:.1e}")
        else:
            print()


if __name__ == "__main__":
    if sys.argv[1] == "--yt":
        yt(*sys.argv[2:4])
    elif sys.argv[1] == "--gpu":
        on_gpu(*sys.argv[2:4])
    else:
        ours(sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else None, *sys.argv[3:4])
