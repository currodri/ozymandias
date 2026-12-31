---
file_format: mystnb
kernelspec:
  name: python3
---
# Gallery

Each picture is drawn by the code above it, from the sample galaxy of the [tutorial](tutorials/galaxy.md).

```{code-cell} python
:tags: [remove-cell]
import os
os.chdir(os.environ.get("OZY_SAMPLES", "."))
import matplotlib.pyplot as plt
plt.rcParams.update({"figure.dpi": 110, "axes.spines.top": False, "axes.spines.right": False})
```

```{code-cell} python
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LogNorm

import ozymandias as oz
from ozymandias import samples

ds = oz.load(samples.write("galaxy"))
ds.define("n_H", "0.76 * density / m_p", "cm**-3")
ds.define("mass", "density * volume", "Msun")
ds.define("temperature", "0.6 * m_p * pressure / (density * k_B)", "K")
gas = ds.cells(ds.sphere(ds.center, (15, "kpc")))

def picture(values, extent=None, label="", **options):
    fig, ax = plt.subplots(figsize=(6.5, 4))
    im = ax.imshow(values, origin="lower", extent=extent, **options)
    plt.colorbar(im, label=label)
    if extent is None:
        ax.set(xticks=[], yticks=[])
    else:
        ax.set(xlabel="kpc")
```

## The mesh

```{code-cell} python
s = gas.slice(["level", "n_H"], los="y", up=[0, 0, 1], width=((24, 12), "kpc"), resolution=(800, 400))
picture(s["level"], s.extent_in("kpc"), "level", cmap=plt.get_cmap("viridis", 4), vmin=4.5, vmax=8.5)
```

## Streamlines over a map

```{code-cell} python
m = gas.project(["n_H", "velocity_x", "velocity_y"], weight="density", los="z", width=(22, "kpc"), resolution=300)
picture(m["n_H"].d, m.extent_in("kpc"), "mean density [cm$^{-3}$]", cmap="magma", norm=LogNorm(0.01, 10))
left, right, bottom, top = m.extent_in("kpc")
x, y = np.linspace(left, right, 300), np.linspace(bottom, top, 300)
plt.streamplot(x, y, m["velocity_x"].d, m["velocity_y"].d, color="w", linewidth=0.5, density=0.8, arrowsize=0.6);
```

## A camera inside the disc

```{code-cell} python
place = ds.center + np.array([9.0, 0, 0.6])
camera = oz.Perspective(place, towards=(-1, 0, -0.08), up=(0, 0, 1), fov=90, resolution=(650, 400), samples=2)
inside = ds.cells().trace(camera, "n_H")
picture(inside["n_H"].to_value("cm**-2"), label="column [cm$^{-2}$]", cmap="magma", norm=LogNorm(3e19, 1e23))
```

## Glowing gas behind dust

Emission and absorption are fields like any other. Here cells shine with the square of the density, and dust follows
the metals:

```{code-cell} python
ds.define("shine", "n_H**2", "cm**-6")
ds.define("dust", "n_H * metallicity / 0.02 * 1e-21 * unit('cm**2')", "1/cm")
camera = oz.Parallel(los=[1, 0, 0.12], up=[0, 0, 1], width=((24, 12), "kpc"), resolution=(800, 400), samples=2)
light = gas.radiate(camera, "shine", "dust")
picture(light["shine"].to_value("pc/cm**6"), light.extent_in("kpc"), "pc cm$^{-6}$", cmap="inferno", norm=LogNorm(1, 5e3))
```

## Spread in a profile

The arms make the density vary around each circle:

```{code-cell} python
ds.define("R", "norm(cross(axis, offset))", "kpc")
plane = gas.where("abs(dot(offset, axis)) < 0.2 * unit('kpc')")
p = plane.profile("R", "n_H", bins=24, limits=(0, 12, "kpc"), weight="volume", quantiles=[0.16, 0.5, 0.84])
r = p.centers.to("kpc")
low, middle, high = p.quantiles["n_H"].T
fig, ax = plt.subplots(figsize=(6, 3.6))
ax.fill_between(r, low, high, alpha=0.25, lw=0, label="16-84%")
ax.plot(r, middle, label="median")
ax.plot(r, p["n_H"], "--", label="mean")
ax.set(yscale="log", xlabel="radius [kpc]", ylabel="n_H [cm$^{-3}$]")
ax.legend(frameon=False);
```

## The 3D viewer

Pictures by [`ozy view`](viewer.md): light, and a surface of constant density coloured by velocity.

![Light from the disc](images/viewer_galaxy.png)
![A surface of constant density](images/viewer_surface.png)
