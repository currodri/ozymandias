"""Read density, velocity and two B components with one code, twice, and time it.

    python benchmarks/compare_read.py {ozymandias,yt,pynbody,osyris} OUTPUT

The dataset is reopened each time. The second time excludes imports, compilation
and disk access. The sums let you check that all codes read the same cells.
"""

import sys
import time

NAMES = ["density", "velocity_x", "velocity_y", "velocity_z", "B_x_left", "B_y_left"]


def ozymandias(path):
    import ozymandias as oz

    cells = oz.load(path).cells().load(NAMES)
    return len(cells), cells.raw("density").sum(dtype=float)


def yt(path):
    import yt

    yt.set_log_level(50)
    ds = yt.load(path)
    data = ds.all_data()
    keys = ["Density", "x-velocity", "y-velocity", "z-velocity", "B_x_left", "B_y_left"]
    data.get_data([("ramses", k) for k in keys])
    rho = data["ramses", "Density"]
    return rho.size, float(rho.to("code_density").sum())


def pynbody(path):
    import pynbody

    sim = pynbody.load(path)
    gas = sim.gas
    rho = gas["rho"]
    gas["vel"]
    for name in ("B_x_left", "B_y_left"):
        gas[name]
    return len(rho), float(rho.sum(dtype=float))


def osyris(path):
    import osyris

    number, folder = int(path.rstrip("/")[-5:]), path.rstrip("/").rsplit("/", 1)[0]
    off = {"part": False, "rt": False, "grav": False, "sink": False}
    data = osyris.RamsesDataset(number, path=folder).load(select={**off, "hydro": NAMES})
    rho = data["hydro"]["density"] if "hydro" in data else data["mesh"]["density"]
    return rho.shape[0] if rho.shape else 0, float(rho.values.sum())


if __name__ == "__main__":
    name, path = sys.argv[1:]
    for attempt in ("first", "second"):
        start = time.perf_counter()
        count, total = globals()[name](path)
        print(f"{name:<11}{attempt:<7}{time.perf_counter() - start:8.2f} s  {count} cells  sum {total:.10e}")
