"""Column density maps of the full box, along z and tilted, with one code.

    python benchmarks/compare_maps.py {ozymandias,ozymandias_exact,yt,pynbody,osyris} OUTPUT [PIXELS]

Data are loaded before the clock starts. Each map is made twice, to separate
imports and compilation. Codes run with their default algorithm; "mass" is the
map's integral over the mass in the cells, "check" the mean of a central patch
in code units, which should agree between codes that conserve mass.
"""

import sys
import time

import numpy as np

TILT = [1.0, 2.0, 3.0]


def ozymandias_exact(path, n):
    return ozymandias(path, n, exact=True)


def ozymandias(path, n, exact=False):
    import ozymandias as oz

    cells = oz.load(path).cells().load(["density"])
    box = cells.ds.meta.width[0]
    mass = float(cells.sum("density * volume"))

    def make(los):
        width = box * (1.0 if los is None else np.sqrt(3))
        return cells.project("density", los=los or "z", width=width, resolution=n, exact=exact).data[
            "density"
        ], width

    return make, mass


def yt(path, n):
    import yt

    yt.set_log_level(50)
    ds = yt.load(path)
    data = ds.all_data()
    mass = float((data["ramses", "Density"].to("code_density") * data["index", "cell_volume"].to(
        "code_length**3")).sum())  # fmt: skip
    box = float(ds.domain_width[0].to("code_length"))

    def make(los):
        if los is None:
            frb = ds.proj(("gas", "density"), 2).to_frb((box, "code_length"), n)
            return np.array(frb["gas", "density"].to("code_density*code_length")), box
        # Its values scale with the width; they are correct when that is the box diagonal.
        width = np.sqrt(3) * box
        image = yt.off_axis_projection(ds, ds.domain_center, los, ds.quan(width, "code_length"), n,
                                       ("gas", "density"), north_vector=[0, 0, 1])  # fmt: skip
        return np.array(image.to("code_density*code_length")), width

    return make, mass


def pynbody(path, n):
    import pynbody

    sim = pynbody.load(path)
    gas = sim.gas
    gas["pos"], gas["rho"], gas["smooth"], gas["mass"]
    box = float(sim.properties["boxsize"].in_units(gas["pos"].units, **sim.conversion_context()))
    mass = float(gas["mass"].sum(dtype=float))
    gas["pos"] -= box / 2

    def make(los):
        width = box * (1.0 if los is None else np.sqrt(3))
        turn = np.eye(3)
        if los is not None:
            turn = pynbody.analysis.angmom.calc_faceon_matrix(np.array(los))
        with sim.rotate(turn):
            image = pynbody.plot.sph.image(gas, qty="rho", width=width, resolution=n, noplot=True, log=False,
                                           units=gas["rho"].units * gas["pos"].units)  # fmt: skip
        return np.asarray(image), width

    return make, mass


def osyris(path, n):
    import osyris

    number, folder = int(path.rstrip("/")[-5:]), path.rstrip("/").rsplit("/", 1)[0]
    off = {"part": False, "rt": False, "grav": False, "sink": False}
    data = osyris.RamsesDataset(number, path=folder).load(select={**off, "hydro": ["density"]})
    mesh = data["mesh"]
    box = float(mesh["dx"].values.max() * 2 ** mesh["level"].values.min())
    unit = mesh["dx"].unit
    mass = float((mesh["density"].values * mesh["dx"].values ** 3).sum())
    center = osyris.Vector(*[box / 2] * 3, unit=unit)

    def make(los):
        width = box * (1.0 if los is None else np.sqrt(3))
        size = width * osyris.units(str(unit))
        out = osyris.map(mesh.layer("density"), direction="z" if los is None else osyris.Vector(*los),
                         dx=size, dy=size, dz=size, origin=center, resolution=n, operation="sum",
                         plot=False)  # fmt: skip
        return np.ma.filled(out.layers[0]["data"], 0.0), width

    return make, mass


if __name__ == "__main__":
    name, path = sys.argv[1:3]
    n = int(sys.argv[3]) if len(sys.argv) > 3 else 1024
    images = {}
    make, mass = globals()[name](path, n)
    for view, los in (("z", None), ("tilted", TILT)):
        for attempt in ("first", "second"):
            start = time.perf_counter()
            try:
                image, width = make(los)
            except Exception as error:
                print(f"{name:<17}{view:<7} failed: {type(error).__name__}: {str(error)[:200]}", flush=True)
                break
            images[view] = image
            spent = time.perf_counter() - start
            total = np.nansum(image, dtype=float) * (width / n) ** 2 / mass
            patch = np.nanmean(image[3 * n // 8 : 5 * n // 8, 3 * n // 8 : 5 * n // 8]) * width**2 / mass
            print(
                f"{name:<17}{view:<7}{attempt:<7}{spent:8.2f} s  mass {total:.9f}  check {patch:.6f}",
                flush=True,
            )
    if len(sys.argv) > 4:
        np.savez(sys.argv[4], **images)
