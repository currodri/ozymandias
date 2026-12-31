"""The figures of docs/tutorials/dust.md: dust in a collapsing cloud and around a young massive star.

python examples/dust.py CLOUD_OUTPUT BUBBLE_OUTPUT FOLDER

The outputs are not public. The page shows parts of this file, found by the [name] marks.
"""

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import unyt

import ozymandias as oz
from ozymandias import Panel

oz.use_style()
cloud, bubble, folder = sys.argv[1:]
folder = Path(folder)


def save(fig, name):
    fig.savefig(folder / f"{name}.png", dpi=170)
    plt.close(fig)


# [define]
# Fractions of the gas mass. The namelist says: carbon of 0.01 and 0.1 micron, silicate of 0.005 and 0.1
BINS = ["DustBin_01", "DustBin_02", "DustBin_03", "DustBin_04"]
UNITS = {"hydro": {"units": dict.fromkeys([*BINS, "PAHBin_01", "PAHBin_02", "HYDROGEN", "H_02"], "")}}


def define(ds):
    ds.define("n_H", "HYDROGEN * density / m_p", "cm**-3")
    ds.define("dust", " + ".join(BINS))
    ds.define("small", "(DustBin_01 + DustBin_03) / dust")
    ds.define("PAH", "PAHBin_01 + PAHBin_02")


# [define end]


# [bubble]
ds = oz.load(bubble, config=UNITS)
define(ds)
s = ds.cells().slice(
    ["n_H", "H_02", "dust", "small", "PAH", "DustBin_04 / DustBin_02"], los="z", resolution=700
)
panels = [
    Panel("n_H", "hydrogen", "cm**-3"),
    Panel("H_02", "ionised fraction", colormap="cividis", limits=(1e-3, 1)),
    Panel("dust", "dust / gas", colormap="inferno"),
    Panel("small", "small grains / dust", colormap="viridis", scale="linear"),
    Panel("PAH", "PAHs / gas", colormap="bone"),
    Panel("DustBin_04 / DustBin_02", "large silicate / carbon", colormap="cividis", scale="linear"),
]
save(oz.picture([[s] * 6], panels, columns=3), "dust_bubble")
# [bubble end]

# [drift]
gas = ds.cells()
p = gas.profile("n_H", ["dust", "small", "PAH"], bins=40, log=True, weight="density * volume")
ionised = gas.where("H_02 > 0.5").profile(
    "n_H", ["dust", "PAH"], bins=25, log=True, weight="density * volume"
)
fig, (left, right) = plt.subplots(1, 2, figsize=(8, 3))
for ax, name in ((left, "dust"), (right, "PAH")):
    ax.plot(p.centers.to("cm**-3"), p[name], label="all gas")
    ax.plot(ionised.centers.to("cm**-3"), ionised[name], label="ionised")
    ax.set(xscale="log", yscale="log", xlabel=r"$n_\mathrm{H}$ [cm$^{-3}$]")
    oz.label_lines(ax)
left.set_ylabel("dust / gas")
right.set_ylabel("PAHs / gas")
save(fig, "dust_drift")
# [drift end]

# [cloud]
ds = oz.load(cloud, config=UNITS)
define(ds)
sinks, _ = ds.sinks()
star = np.array([sinks[a][np.argmax(sinks["msink"])] for a in "xyz"])
near = ds.cells(frame=ds.frame(star))
view = dict(los="y", width=(0.3, "pc"), resolution=700)
column = near.project("n_H", **view)
means = near.project(["DustBin_01", "small", "PAH"], weight="density", **view)
panels = [
    Panel("n_H", "hydrogen", "cm**-2"),
    Panel("DustBin_01", "small carbon grains / gas", colormap="inferno"),
    Panel("PAH", "PAHs / gas", colormap="bone", scale="linear"),
]
save(oz.picture([[column, means, means]], panels, columns=3), "dust_cloud")
# [cloud end]

# [nebula]
# Assumed, not in the output: 2.1e4 cm2 of extinction per gram of dust in V, growing towards the blue
for band, factor in {"red": 0.75, "green": 1.0, "blue": 1.32}.items():
    ds.define(f"kappa_{band}", f"{factor} * 2.1e4 * unit('cm**2/g') * dust * density", "1/cm")
    ds.define(band, "0 * density * unit('erg/g/s')", "erg/s/cm**3")  # the cloud itself is dark
stars = unyt.unyt_array([1.0, 0.93, 0.82], "erg/s/cm**2")  # light from behind
bands = ("red", "green", "blue")
dark = Panel(bands, "starlight through dust", "erg/s/cm**2", scale="linear", limits=((0, 1),) * 3)
for name, centre, width in (("wide", ds.center, 3.0), ("near", star, 0.6)):
    camera = oz.Parallel("y", width=(width, "pc"), resolution=800, samples=2)
    gas = ds.cells(frame=ds.frame(centre))
    image = gas.radiate(camera, bands, [f"kappa_{b}" for b in bands], background=list(stars))
    print(name, "A_V", 1.086 * np.percentile(image.optical_depth["green"], (5, 50, 95, 99.9)))
    save(oz.picture(image, dark, size=4), f"dust_nebula_{name}")
# [nebula end]
