"""Time reading one output: python benchmarks/read.py OUTPUT [threads ...]

Each case runs in this process with a warm disk cache; the first read is
reported separately because it includes disk access and compilation.
"""

import sys
import time

import numpy as np

import ozymandias as oz


def timed(function, repeat=3):
    best = np.inf
    for _ in range(repeat):
        start = time.perf_counter()
        result = function()
        best = min(best, time.perf_counter() - start)
    return best, result


def main(path, threads):
    ds = oz.load(path)
    names = list(ds.reader.cell_fields)[:6]
    first, cells = timed(lambda: ds.cells().load(names), repeat=1)
    size = sum(cells.raw(n).nbytes for n in names) / 1e6
    print(f"{ds}\n{len(cells)} cells, {len(names)} fields, {size:.0f} MB; first read {first:.2f} s")
    region = ds.sphere(ds.center, 0.05 * ds.meta.width.min())
    print("threads   mesh   mesh+fields   sphere (CPUs read)")
    for n in threads:
        mesh, _ = timed(lambda n=n: ds.cells(threads=n))
        full, _ = timed(lambda n=n: ds.cells(threads=n).load(names))
        part, sub = timed(lambda n=n: ds.cells(region, threads=n).load(names))
        print(f"{n:>7} {mesh:>6.2f} {full:>13.2f} {part:>8.3f} ({len(sub.domains)}/{ds.meta.ndomain})")


if __name__ == "__main__":
    main(sys.argv[1], [int(a) for a in sys.argv[2:]] or [1, 4, 8, 16])
