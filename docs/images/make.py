"""Draw the pictures of the first page: python docs/images/make.py  (needs a GPU for the viewer)

The galaxy is the sample one with a finer mesh and gas wound along its arms, so that it can be shown large.
"""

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
from ozymandias.viewer import Look, Scene, View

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


def mesh(name, ds, middle, width):
    """The cells cut by the plane of the disc, each drawn as a square coloured by its density."""
    fig = plt.figure(figsize=(6, 3.6), facecolor=NIGHT)
    ax = fig.add_axes((0, 0, 1, 1))
    cells = ds.cells(ds.sphere(middle, (width, "kpc")))
    x, size, density = (np.asarray(cells[f].d) for f in ("position", "dx", "density"))
    cut = (x[:, 2] - size / 2 <= middle[2]) & (middle[2] < x[:, 2] + size / 2)
    colors = SAND(LogNorm(0.02, 12)(density[cut]))
    for (a, b, _), s, color in zip(x[cut], size[cut], colors, strict=True):
        ax.add_patch(Rectangle((a - s / 2, b - s / 2), s, s, facecolor=color, edgecolor=NIGHT, lw=0.5))
    ax.set(xlim=middle[0] + np.array([-0.5, 0.5]) * width, ylim=middle[1] + np.array([-0.3, 0.3]) * width)
    ax.axis("off")
    fig.savefig(HERE / name, dpi=120, facecolor=NIGHT)
    plt.close(fig)


def main():
    with tempfile.TemporaryDirectory() as folder:
        ds = oz.load(galaxy(Path(folder)))
        print(ds, len(ds.cells()))
        center = tuple(ds.center)
        look = Look("density", colormap="sand", limits=(0.04, 22), strength=260, box=False,
                    curve=((0, 0), (0.25, 0.01), (0.6, 0.22), (1, 1)),
                    background=(20 / 255, 17 / 255, 15 / 255))  # fmt: skip
        scene = Scene(ds, look)
        scene.save(Path(folder) / "hero.png", View(center, 24, (-0.35, 0.75, -0.55), (0, 0, 1)), (2400, 1100))
        Image.open(Path(folder) / "hero.png").convert("RGB").save(
            HERE / "hero.jpg", quality=84, optimize=True
        )
        scene.look = Look("velocity_y", weight="density", colormap="RdBu_r", log=False, units="km/s",
                          limits=(-210, 210), strength=0, box=False, surface={"value": 1.2},
                          background=look.background)  # fmt: skip
        scene.save(HERE / "card_viewer.png", View(center, 25, (-0.3, 0.75, -0.6), (0, 0, 1)), (720, 432))
        gas = ds.cells(ds.sphere(ds.center, (14, "kpc")))
        ds.define("n_H", "0.76 * density / m_p", "cm**-3")
        view = dict(width=((20, 12), "kpc"), resolution=(720, 432))
        m = gas.project("n_H", los=[0.3, -0.6, 1], **view)["n_H"].to("cm**-2").d
        bare("card_maps.png", m, norm=LogNorm(4e19, 1.5e22), cmap=SAND)
        frames = []
        for angle in (0.2, 0.75, 1.3):
            los, width = [0, -np.sin(angle), np.cos(angle)], ((235 / 30, 432 / 30), "kpc")
            frame = gas.project("n_H", los=los, width=width, resolution=(235, 432))
            frames += [frame["n_H"].to("cm**-2").d, np.full((432, 7), np.nan)]
        bare("card_movies.png", np.hstack(frames[:-1]), norm=LogNorm(4e19, 1.5e22), cmap=SAND)
        mesh("card_mesh.png", ds, ds.center + np.array([-4.6, -2.2, 0]), 2.6)
        swirl = gas.where("abs(dot(offset, axis)) < 0.05 * unit('kpc')")
        g = swirl.project("dot(grad(density), rhat) / density", weight="density", los="z", **view)
        g = next(iter(g.data.values()))
        top = np.nanpercentile(np.abs(g), 98)
        bare("card_gradients.png", g, vmin=-top, vmax=top, cmap=DUSK)
        camera = oz.Perspective(
            ds.center + np.array([9.0, 0.2, 1.6]), (-1, 0, -0.2), (0, 0, 1), 95, (720, 432), samples=2
        )
        sky = ds.cells().trace(camera, "n_H")["n_H"].to("cm**-2").d
        bare("card_rays.png", sky, norm=LogNorm(1e20, 6e22), cmap=SAND)


if __name__ == "__main__":
    main()
