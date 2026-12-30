"""One figure with the different ways to turn a 3D output into an image.

    python examples/projection_modes.py OUTPUT FIGURE.png [WIDTH_PC]

Centred on the densest cell. Needs matplotlib. The fields come from recipes/gas.toml,
whose assumptions (ionised, metal-free gas) set the temperature scale.
"""

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap, LogNorm, Normalize
from scipy.spatial import cKDTree

import ozymandias as oz
from ozymandias.rays.healpix import directions

SURFACE, INK, QUIET = "#191919", "#efefef", "#9c9c9c"
BLUE = LinearSegmentedColormap.from_list(
    "b", [SURFACE, "#0e3d7e", "#1b64be", "#338ced", "#84b9f3", "#eef6ff"]
)
ORANGE = LinearSegmentedColormap.from_list(
    "o", [SURFACE, "#6e2f0c", "#b3501a", "#e8763a", "#f4ae86", "#fff3ec"]
)
SPLIT = LinearSegmentedColormap.from_list("s", ["#f3a3a3", "#b52a2b", "#383838", "#1b64be", "#84b9f3"])
COLUMN, SKY = r"g cm$^{-2}$", 300


def mollweide(values, nside):
    """HEALPix values on an all-sky image; NaN outside the ellipse."""
    x, y = np.meshgrid(np.linspace(-2, 2, 2 * SKY), np.linspace(-1, 1, SKY))
    inside = x**2 / 4 + y**2 < 1
    angle = np.arcsin(np.where(inside, y, 0))
    lat = np.arcsin((2 * angle + np.sin(2 * angle)) / np.pi)
    lon = -np.pi * np.where(inside, x, 0) / (2 * np.cos(angle))
    d = np.stack([np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)], -1)
    _, pixel = cKDTree(directions(nside, np.arange(len(values)))).query(d)
    return np.where(inside, values[pixel], np.nan)


def main(path, figure, width_pc=0.8):
    ds = oz.load(path, fields=Path(__file__).parents[1] / "recipes" / "gas.toml")
    everything = ds.cells()
    center = everything.raw("position")[np.argmax(everything.raw("density"))]
    size = float(ds.length((float(width_pc), "pc")))
    region = ds.sphere(center, size)
    near = ds.cells(region)
    mass = near.raw("density") * near.raw("volume")
    inner = near.eval("radius").v < 0.25 * size
    bulk = np.average(near.eval("velocity").v[inner], axis=0, weights=mass[inner])
    gas = ds.cells(region, frame=ds.frame(center, bulk_velocity=bulk))
    tilt, n = [1, 2, 3], 500
    view = dict(width=size, resolution=n)

    def column(**kw):
        return gas.project("density", **(view | kw))["density"].to_value("g/cm**2")

    flat = column()
    tilted = column(los=tilt)
    slab = column(depth=0.1 * size)
    blurred = column(smooth=1.0)
    ds.define("towards_us", "velocity[2] - bulk_velocity[2]", units="km/s", replace=True)
    mean = gas.project(["temperature", "towards_us"], weight="density", **view)
    cut = gas.slice("density", **view)["density"].to_value("g/cm**3")
    peak = gas.trace(oz.Parallel("z", **view), "density", operation="max")["density"].to_value("g/cm**3")
    eye = center + np.array([0.0, -0.55, 0.3]) * size
    camera = oz.Perspective(eye, center - eye, up=[0, 0, 1], fov=70, resolution=n, samples=2)
    close = gas.trace(camera, "density")["density"].to_value("g/cm**2")
    nside = 128
    sky = gas.trace(oz.Healpix(nside, position=center + 0.12 * size, samples=2), "density")
    sky = mollweide(sky["density"].to_value("g/cm**2"), nside)
    # A toy: emission follows density, and gas with 0.2 g/cm**2 in front is opaque.
    ds.define("glow", "density * unit('erg/s/g')", replace=True)
    ds.define("dimming", "density * 5 * unit('cm**2/g')", replace=True)
    light = gas.radiate(oz.Parallel("z", **view, samples=2), "glow", "dimming")["glow"].to_value(
        "erg/s/cm**2"
    )

    shared = LogNorm(*np.percentile(np.concatenate([flat, tilted]), [1, 99.9]))
    dense = LogNorm(*np.percentile(cut[np.isfinite(cut)], [1, 99.95]))
    speed = np.nanpercentile(np.abs(mean.data["towards_us"]), 99)
    heat = mean["temperature"].to_value("K")
    own = lambda a: LogNorm(*np.nanpercentile(a[a > 0], [1, 99.9]))  # noqa: E731
    panels = [
        ("Along the grid", 'project("density")', flat, BLUE, shared, COLUMN),
        ("Tilted", "project(..., los=[1, 2, 3])", tilted, BLUE, shared, COLUMN),
        ("Thin slab", "project(..., depth=width / 10)", slab, BLUE, shared, COLUMN),
        ("Smoothed", "project(..., smooth=1)", blurred, BLUE, shared, COLUMN),
        ("Slice", 'slice("density")', cut, BLUE, dense, r"g cm$^{-3}$"),
        ("Largest value", 'trace(..., operation="max")', peak, BLUE, dense, r"g cm$^{-3}$"),
        ("Weighted mean", 'project("temperature", weight="density")', heat, ORANGE,
         Normalize(*np.nanpercentile(heat, [1, 99])), "K"),
        ("Velocity towards us", 'project("towards_us", weight="density")', mean.data["towards_us"], SPLIT,
         Normalize(-speed, speed), r"km s$^{-1}$"),
        ("Perspective", "trace(Perspective(...))", close, BLUE, own(close), COLUMN),
        ("Glow with absorption", 'radiate(..., "glow", "dimming")', light, ORANGE,
         Normalize(0, np.percentile(light, 99.9)), r"erg s$^{-1}$ cm$^{-2}$"),
        ("Whole sky from inside", "trace(Healpix(128, position))", sky, BLUE, own(sky), COLUMN),
    ]  # fmt: skip

    plt.rcParams.update({"font.family": "sans-serif", "text.color": INK, "font.size": 10})
    fig = plt.figure(figsize=(15, 12.6), facecolor=SURFACE)
    grid = fig.add_gridspec(3, 4, left=0.02, right=0.98, top=0.945, bottom=0.05, hspace=0.36, wspace=0.08)
    for k, (title, call, image, colours, norm, unit) in enumerate(panels):
        ax = fig.add_subplot(grid[k // 4, k % 4] if k < 10 else grid[2, 2:])
        colours = colours.copy()
        colours.set_bad(SURFACE)
        image = np.where(image > 0, image, norm.vmin) if isinstance(norm, LogNorm) and k < 10 else image
        shown = ax.imshow(image, origin="lower", cmap=colours, norm=norm, interpolation="nearest")
        ax.set_axis_off()
        ax.set_title(title, loc="left", fontsize=12, color=INK, pad=20, weight="bold")
        ax.text(0, 1.02, call, transform=ax.transAxes, color=QUIET, family="monospace", fontsize=8.5)
        bar = fig.colorbar(
            shown, ax=ax, orientation="horizontal", fraction=0.04, pad=0.03, aspect=40, extend="both"
        )
        bar.outline.set_visible(False)
        bar.ax.tick_params(colors=QUIET, labelsize=8, length=2, which="both")
        bar.set_label(unit, color=QUIET, fontsize=9, labelpad=1)
        if k < 8 or k == 9:  # parallel views have one scale
            length = n * 0.25
            ax.plot([20, 20 + length], [22, 22], color=INK, lw=2)
            ax.text(20, 32, f"{0.25 * float(width_pc):g} pc", color=INK, fontsize=9)
    fig.savefig(figure, dpi=110, facecolor=SURFACE)


if __name__ == "__main__":
    main(*sys.argv[1:])
