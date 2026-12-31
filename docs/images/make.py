"""Draw the pictures of the first page.

python docs/images/make.py sample                                   (needs a GPU for the viewer)
python docs/images/make.py cloud OUTPUT
python docs/images/make.py views OUTPUT CATALOGUE NAME FOLDER       (once for each run of NUT, on a cluster)
python docs/images/make.py nut FOLDER

The sample is the galaxy of the tutorial with a finer mesh and gas wound along its arms. The cloud and NUT are
simulations whose outputs are not public.
"""

import sys
import tempfile
from dataclasses import replace
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap, LogNorm
from matplotlib.patches import Rectangle
from PIL import Image
from scipy.ndimage import map_coordinates

import ozymandias as oz
from ozymandias import samples
from ozymandias.samples.writer import write_ramses

HERE = Path(__file__).parent
NIGHT = "#14110f"
SAND = LinearSegmentedColormap.from_list(
    "sand", [NIGHT, "#3b2317", "#7d4320", "#c4722c", "#eab464", "#fbe9c6"]
)
matplotlib.colormaps.register(SAND)
DUSK = LinearSegmentedColormap.from_list("dusk", ["#a9d6ee", "#3f86ad", NIGHT, "#c4722c", "#fbe0b0"])


def lumps(n=192, seed=4):
    """A periodic random field with a power-law spectrum, zero mean and unit spread."""
    k = np.sqrt(sum(np.meshgrid(*[(np.fft.fftfreq(n) * n) ** 2] * 3, indexing="ij")))
    k[0, 0, 0] = 1
    noise = np.fft.fftn(np.random.default_rng(seed).normal(size=(n, n, n)))
    field = np.fft.ifftn(noise * k**-1.7 * (k > 5)).real
    return field / field.std()


def galaxy(folder):
    spec, noise = samples.KINDS["galaxy"](), lumps()
    plain = spec.values

    def wound(d, radius, turns, size):
        """The noise, wound up by a turn that grows with the logarithm of the radius."""
        angle = turns * np.log(np.maximum(radius, 0.4))
        c, s = np.cos(angle), np.sin(angle)
        x = np.stack([c * d[:, 0] + s * d[:, 1], c * d[:, 1] - s * d[:, 0], d[:, 2]]) / size * 192
        return map_coordinates(noise, x, order=1, mode="grid-wrap")

    def values(name, x):
        if name != "density":
            return plain(name, x)
        d = x - 20
        radius = np.hypot(d[:, 0], d[:, 1])
        phase = 2 * (np.arctan2(d[:, 1], d[:, 0]) - 2.6 * np.log(np.maximum(radius, 0.4)))
        texture = 0.55 * wound(d, radius, 4.0, 16) + 0.35 * wound(d, radius, 3.0, 6)
        arms = 0.25 + 1.6 * np.exp(2.2 * (np.cos(phase + 0.5 * texture) - 1))
        arms = 1 + (arms - 1) * np.clip(radius / 2 - 0.4, 0, 1)
        thick = 0.12 + 0.015 * radius
        disc = 9 * arms * np.exp(-radius / 3.2 + texture) / np.cosh(d[:, 2] / thick) ** 2
        return disc + 12 * np.exp(-np.sum(d**2, axis=1) / 0.5) + 1e-4

    def refine(level, x):
        near = np.abs(x[:, 2] - 20) < 0.5 + 20 / 2**level
        bulge = np.sum((x - 20) ** 2, axis=1) < (1.9 + 20 / 2**level) ** 2
        size = 40 / 2**level
        limit = {5: 0, 6: 0, 7: 0, 8: 0.06, 9: 0.35, 10: 1.6}[level]
        gas = near & (np.hypot(*(x[:, :2] - 20).T) < 13 + size) & (values("density", x) > limit)
        return gas | (bulge & (level < 10))

    return write_ramses(folder, replace(spec, values=values, refine=refine, levelmax=11, npart=0))[0]


def bare(name, image, **options):
    fig = plt.figure(figsize=(6, 3.6), facecolor=NIGHT)
    ax = fig.add_axes((0, 0, 1, 1))
    ax.imshow(image, origin="lower", aspect="auto", **options)
    ax.axis("off")
    fig.savefig(HERE / name, dpi=120, facecolor=NIGHT)
    plt.close(fig)


def mesh(name, ds, middle, width, field="density", limits=(0.02, 12), unit="kpc"):
    """The cells cut by a plane, each drawn as a square coloured by its density."""
    fig = plt.figure(figsize=(6, 3.6), facecolor=NIGHT)
    ax = fig.add_axes((0, 0, 1, 1))
    cells = ds.cells(ds.sphere(middle, (width, unit)))
    x, size, density = (np.asarray(cells[f].d) for f in ("position", "dx", field))
    width = float(ds.length((width, unit)))
    cut = (x[:, 2] - size / 2 <= middle[2]) & (middle[2] < x[:, 2] + size / 2)
    colors = SAND(LogNorm(*limits)(density[cut]))
    for (a, b, _), s, color in zip(x[cut], size[cut], colors, strict=True):
        ax.add_patch(Rectangle((a - s / 2, b - s / 2), s, s, facecolor=color, edgecolor=NIGHT, lw=0.5))
    ax.set(xlim=middle[0] + np.array([-0.5, 0.5]) * width, ylim=middle[1] + np.array([-0.3, 0.3]) * width)
    ax.axis("off")
    fig.savefig(HERE / name, dpi=120, facecolor=NIGHT)
    plt.close(fig)


def sample():
    from ozymandias.viewer import Look, Scene, View

    with tempfile.TemporaryDirectory() as folder:
        ds = oz.load(galaxy(Path(folder)))
        look = Look(
            "velocity_y", weight="density", colormap="RdBu_r", log=False, units="km/s", limits=(-210, 210),
            strength=0, box=False, surface={"value": 1.2}, background=(20 / 255, 17 / 255, 15 / 255),
        )  # fmt: skip
        view = View(tuple(ds.center), 25, (-0.3, 0.75, -0.6), (0, 0, 1))
        Scene(ds, look).save(HERE / "card_viewer.png", view, (720, 432))


def cloud(output):
    ds = oz.load(output)
    ds.define("n_H", "0.76 * density / m_p", "cm**-3")
    cells = ds.cells()
    peak = np.array([cells[a][np.argmax(cells["density"])].d for a in "xyz"])
    gas = ds.cells(frame=ds.frame(peak))
    view = dict(width=(0.9, "pc"), resolution=600)
    maps = [gas.project("n_H", los=los, **view) for los in ("x", "y")]
    fig = oz.picture([maps], ["hydrogen [cm**-2]=n_H:magma:log:4e21:3e23"] * 2, size=4)
    fig.savefig(HERE / "cloud.png")
    Image.open(HERE / "cloud.png").convert("RGB").save(HERE / "cloud.jpg", quality=90, subsampling=0)
    (HERE / "cloud.png").unlink()
    mesh("card_mesh.png", ds, peak, 0.42, "n_H", (3e2, 1e6), "pc")
    view = dict(width=((0.8, 0.48), "pc"), resolution=(720, 432), los="y")
    steep = ds.cells(ds.sphere(peak, (0.55, "pc"))).project(
        "dot(grad(density), rhat) / density", weight="density", depth=(0.05, "pc"), **view
    )
    steep = next(iter(steep.data.values()))
    top = np.nanpercentile(np.abs(steep), 95)
    bare("card_gradients.png", np.nan_to_num(steep), vmin=-top, vmax=top, cmap=DUSK)
    away = np.array([0.45, -0.35, 0.12])
    camera = oz.Perspective(peak + away, -away, (0, 0, 1), 75, (720, 432), samples=2)
    sky = cells.trace(camera, "n_H")["n_H"].to("cm**-2").d
    bare("card_rays.png", sky, norm=LogNorm(*np.percentile(sky, (15, 99.8))), cmap=SAND)


def views(output, catalogue, name, folder):
    """Hydrogen of the main galaxy, turned about a line in its disc."""
    ds = oz.load(output)
    ds.define("n_H", "0.76 * density / m_p", "cm**-3")
    galaxies = oz.open_catalog(catalogue).galaxies
    centre = galaxies["position"][np.argmax(galaxies["mass.stellar"])].to("code_length").d
    core, dense = ds.sphere(centre, (2.5, "kpc")), "n_H > 1 * unit('cm**-3')"
    gas = ds.cells(core).where(dense)
    motion = [gas.mean(f"velocity_{k}", weight="density * volume").to_value("km/s") for k in "xyz"], "km/s"
    gas = ds.cells(core, frame=ds.frame(centre, bulk_velocity=motion)).where(dense)
    spin = "density * volume * cross(offset, velocity - bulk_velocity)"
    axis = np.array([gas.sum(f"({spin})[{i}]").d for i in range(3)])
    axis /= np.linalg.norm(axis)
    side = np.cross(axis, [1, 0, 0])
    side /= np.linalg.norm(side)
    gas = ds.cells(ds.sphere(centre, (24, "kpc")), frame=ds.frame(centre, axis=axis))
    width = (30, 13.75) if name == "late" else (17.45, 8)
    for degrees in (0, 35, 60):
        los = np.cos(np.radians(degrees)) * axis + np.sin(np.radians(degrees)) * side
        view = dict(los=los, up=axis if degrees else None, width=(width, "kpc"), resolution=(2400, 1100))
        m = gas.project("n_H", **view)["n_H"].to_value("cm**-2")
        low, high = np.percentile(m[m > 0], (12, 99.9))
        plt.imsave(
            Path(folder) / f"{name}_tilt{degrees}.png", SAND(LogNorm(low, high)(np.maximum(m, low)))[::-1]
        )


def nut(folder):
    late = [Image.open(Path(folder) / f"late_tilt{d}.png").convert("RGB") for d in (0, 35, 60)]
    hero = Image.new("RGB", (2400, 1100), NIGHT)
    hero.paste(late[1], (420, 0))  # beside the title
    hero.save(HERE / "hero.jpg", quality=86, optimize=True)
    card = Image.new("RGB", (720, 432), NIGHT)
    for i, image in enumerate(late):
        card.paste(image.crop((905, 60, 1450, 1060)).resize((235, 432)), (242 * i, 0))
    card.save(HERE / "card_movies.png")
    early = Image.open(Path(folder) / "early_tilt0.png").convert("RGB")
    early.crop((400, 50, 2000, 1010)).resize((720, 432)).save(HERE / "card_maps.png")


if __name__ == "__main__":
    what, *arguments = sys.argv[1:]
    {"sample": sample, "cloud": cloud, "views": views, "nut": nut}[what](*arguments)
