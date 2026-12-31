"""The figures of docs/tutorials/dust.md: dust around a young massive star, and in a cloud that forms stars.

python examples/dust.py BUBBLE_OUTPUT CLOUD_OUTPUT FOLDER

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
bubble, cloud, folder = sys.argv[1:]
folder = Path(folder)


def save(fig, name):
    fig.savefig(folder / f"{name}.png", dpi=200)
    plt.close(fig)


# [define]
# Grain sizes in micron, from the namelist of the run
CARBON = [1.5602e-3, 4.21695e-3, 1.13977e-2, 3.0806e-2, 8.32634e-2, 0.225047, 0.608262]
SILICATE = [7.28428e-4, 1.90869e-3, 5.00131e-3, 1.31048e-2, 3.43384e-2, 8.99765e-2, 0.235764, 0.617769]
SIZES = {f"DustBin_{i:02d}": a for i, a in enumerate(CARBON + SILICATE, start=1)}


def open_run(path, bins, pahs):
    """Bins of dust and PAHs are fractions of the gas mass, which the output does not say."""
    fractions = [*bins, *pahs, "HYDROGEN", "H_02"]
    ds = oz.load(path, config={"hydro": {"units": dict.fromkeys(fractions, "")}})
    ds.define("n_H", "HYDROGEN * density / m_p", "cm**-3")
    ds.define("dust", " + ".join(bins))
    ds.define("PAH", " + ".join(pahs))
    return ds


ds = open_run(bubble, SIZES, [f"PAHBin_{i:02d}" for i in range(1, 5)])
terms = " + ".join(f"{np.log10(a):.5f} * {name}" for name, a in SIZES.items())
ds.define("grain_size", f"10**(({terms}) / dust) * unit('um')", "um")  # mean of log size, by mass
# [define end]

# [bubble]
star = ds.center
gas = ds.cells(frame=ds.frame(star))
panels = [
    Panel("n_H", "hydrogen", "cm**-3"),
    Panel("H_02", "ionised fraction", colormap="cividis", limits=(1e-3, 1)),
    Panel("dust", "dust / gas", colormap="inferno"),
    Panel("grain_size", "mean grain size", "um", colormap="viridis"),
    Panel("PAH", "PAHs / gas", colormap="bone"),
    Panel("level", "mesh level", colormap="cividis", scale="linear"),
]
fields = [p.field for p in panels]
for name, width in {"box": 25, "bubble": 9}.items():
    s = gas.slice(fields, los="z", width=(width, "pc"), resolution=1000)
    save(oz.picture([[s] * 6], panels, columns=3), f"dust_{name}")
# [bubble end]

# [sizes]
parts = {
    "neutral": gas.where("H_02 < 0.01"),
    "front": gas.where("H_02 > 0.1 and H_02 < 0.9"),
    "ionised": gas.where("H_02 > 0.9"),
}
fig, axes = plt.subplots(1, 2, figsize=(8, 3), sharey=True)
names = list(SIZES)
for ax, title, bins in ((axes[0], "carbon", names[:7]), (axes[1], "silicate", names[7:])):
    size = [SIZES[b] for b in bins]
    dex = np.log10(size[1] / size[0])
    for part, cells in parts.items():
        mass = cells["density"] * cells["volume"]
        ax.plot(
            size, [float((cells[b] * mass).sum() / mass.sum()) / dex for b in bins], "o-", ms=4, label=part
        )
    ax.set(xscale="log", yscale="log", ylim=(2e-6, 3e-4), xlabel=r"grain size [$\mu$m]", title=title)
axes[0].set_ylabel("mass per dex / gas")
axes[0].legend(loc="upper left")
save(fig, "dust_sizes")
# [sizes end]

# [glow]
# Recombination light in proportion to the density squared, dimmed by the dust in front of it
ds.define("glow", "(H_02 * n_H)**2 * unit('erg/s*cm**3')", "erg/s/cm**3")
ds.define("kappa", "0.8 * 2.1e4 * unit('cm**2/g') * dust * density", "1/cm")
column = gas.project("n_H", los="z", resolution=1200)
image = gas.radiate(oz.Parallel("z", resolution=1200, samples=2), "glow", "kappa")
light = Panel("glow / unit('erg/s*cm**3')", "glow", "pc/cm**6", "inferno")
save(oz.picture([[column, image]], [Panel("n_H", "hydrogen", "cm**-2"), light], size=4.5), "dust_glow")
# [glow end]

# [cloud]
# Two sizes here: carbon of 0.01 and 0.1 micron, silicate of 0.005 and 0.1
ds = open_run(cloud, [f"DustBin_0{i}" for i in range(1, 5)], ["PAHBin_01", "PAHBin_02"])
sinks, _ = ds.sinks()
places = np.stack([sinks[a] for a in "xyz"], axis=1)
apart = np.linalg.norm(places[:, None] - places[None], axis=2)
cluster = places[np.argmax((apart < 0.3).sum(axis=1))]  # the sink with most others within 0.3 pc

near = ds.cells(frame=ds.frame(cluster))
view = dict(los="z", width=(0.8, "pc"), resolution=1200)
column = near.project("n_H", **view)
means = near.project(["dust", "DustBin_01", "PAH"], weight="density", **view)
panels = [
    Panel("n_H", "hydrogen", "cm**-2"),
    Panel("dust", "dust / gas", colormap="inferno", scale="linear"),
    Panel("DustBin_01", "small carbon grains / gas", colormap="inferno"),
    Panel("PAH", "PAHs / gas", colormap="bone", scale="linear"),
]
save(oz.picture([[column, means, means, means]], panels, columns=2, size=4), "dust_cloud")
# [cloud end]

# [nebula]
# Assumed, not in the output: 2.1e4 cm2 of extinction per gram of dust in V, growing towards the blue
for band, factor in {"red": 0.75, "green": 1.0, "blue": 1.32}.items():
    ds.define(f"kappa_{band}", f"{factor} * 2.1e4 * unit('cm**2/g') * dust * density", "1/cm")
    ds.define(band, "0 * density * unit('erg/g/s')", "erg/s/cm**3")  # the cloud itself is dark
stars = unyt.unyt_array([1.0, 0.93, 0.82], "erg/s/cm**2")  # light from behind
bands = ("red", "green", "blue")
dark = Panel(bands, "starlight through dust", "erg/s/cm**2", scale="linear", limits=((0, 1),) * 3)
for name, centre, width in (("wide", ds.center, 12), ("near", cluster, 3)):
    camera = oz.Parallel("z", width=(width, "pc"), resolution=1200, samples=2)
    gas = ds.cells(frame=ds.frame(centre))
    image = gas.radiate(camera, bands, [f"kappa_{b}" for b in bands], background=list(stars))
    print(name, "A_V", 1.086 * np.percentile(image.optical_depth["green"], (5, 50, 95, 99.9)))
    save(oz.picture(image, dark, size=5), f"dust_nebula_{name}")
# [nebula end]
