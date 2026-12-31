---
file_format: mystnb
kernelspec:
  name: python3
---
# Gallery

The first pictures are of real simulations. The rest are drawn by the code above them, from the sample galaxy of
the [tutorial](tutorials/galaxy.md).

## A galaxy with cosmic rays and radiation

NUT is a cosmological zoom of one galaxy with magnetic fields, cosmic rays and radiation. The code of these pictures is in
[its own page](tutorials/nut.md).

Stars, hydrogen and temperature, face-on and edge-on:

![Stars, hydrogen and temperature of NUT](images/nut_gas.jpg)

Cosmic-ray pressure, magnetic field, and ionising light with the shadows of the disc:

![Cosmic-ray pressure, magnetic field and ionising photons of NUT](images/nut_fields.jpg)

A hot outflow at z = 1.5, in a run without radiation:

![Hydrogen, temperature, velocity and cosmic-ray pressure of an outflow](images/nut_outflow.jpg)

Pressures, and the share of gravity that each one balances:

![Pressures with radius, and the share of gravity that each one balances](images/nut_support.png)

## A flight into a cloud that forms stars

A cloud 7 pc across in 47 million cells, seen from outside, then from among its stars (the dots), and out on the other side.
The camera slows down as it comes closer:

```{raw} html
<video class="oz-film" autoplay muted loop playsinline controls poster="_static/cloud_flight.jpg"
       aria-label="A camera flies into a cloud, around a group of young stars and out again">
  <source src="_static/cloud_flight.mp4" type="video/mp4">
</video>
```

```python
from ozymandias.movies import Panel, fly_through

hydrogen = Panel("n_H", label="hydrogen")
fly_through(ds.cells(), path, hydrogen, "cloud_flight.mp4", look_at=core, pace="zoom", seconds=14, sinks=True)
```

`examples/fly_through.py` has the whole script, and [this page](movies.md#flights) all the options.

## Dust

The cloud in front of starlight, reddened and hidden by its dust. [This page](tutorials/dust.md) has the code of the
pictures in this section.

::::{grid} 1 1 2 2
:gutter: 2

:::{grid-item}
![The whole cloud in front of a bright background](images/dust_nebula_wide.jpg)
:::
:::{grid-item}
![Three parsecs around the cluster in front of a bright background](images/dust_nebula_near.jpg)
:::
::::

Filaments where its stars form:

![Hydrogen, dust, small carbon grains and PAHs in the filaments of a cloud](images/dust_cloud.jpg)

A massive star in turbulent gas, 0.28 Myr after it was lit. Dust gathers in the wall of its bubble:

![Hydrogen, ionised fraction, dust to gas ratio, mean grain size, PAHs and mesh level around the star](images/dust_bubble.jpg)

The gas in the whole box, and the glow of the bubble behind the dust:

![Hydrogen and the glow of the ionised gas behind dust](images/dust_glow.jpg)

```{code-cell} python
:tags: [remove-cell]
import os
os.chdir(os.environ.get("OZY_SAMPLES", "."))
```

```{code-cell} python
import matplotlib.pyplot as plt
import numpy as np

import ozymandias as oz
from ozymandias import samples

oz.use_style()

ds = oz.load(samples.write("galaxy"))
ds.define("n_H", "0.76 * density / m_p", "cm**-3")
ds.define("mass", "density * volume", "Msun")
ds.define("temperature", "0.6 * m_p * pressure / (density * k_B)", "K")
gas = ds.cells(ds.sphere(ds.center, (15, "kpc")))
```

## The mesh

```{code-cell} python
s = gas.slice(["level", "n_H"], los="y", up=[0, 0, 1], width=((24, 12), "kpc"), resolution=(800, 400))
oz.picture([[s]], [oz.Panel("level", colormap="viridis", scale="linear"), oz.Panel("n_H", "hydrogen", "cm**-3")], size=4.5);
```

## Streamlines over a map

```{code-cell} python
m = gas.project(["n_H", "velocity_x", "velocity_y"], weight="density", los="z", width=(22, "kpc"), resolution=300)
arrows = ("velocity_x", "velocity_y")
oz.picture(m, oz.Panel("n_H", "mean density", "cm**-3", limits=(0.01, 10), streamlines=arrows), size=5);
```

## A camera inside the disc

```{code-cell} python
place = ds.center + np.array([9.0, 0, 0.6])
camera = oz.Perspective(place, towards=(-1, 0, -0.08), up=(0, 0, 1), fov=90, resolution=(650, 400), samples=2)
inside = ds.cells().trace(camera, "n_H")
oz.picture(inside, "hydrogen [cm**-2]=n_H:magma:log:3e19:1e23", size=7);
```

## Glowing gas behind dust

Emission and absorption are fields like any other. Here cells shine with the square of the density, and dust follows
the metals:

```{code-cell} python
ds.define("shine", "n_H**2", "cm**-6")
ds.define("dust", "n_H * metallicity / 0.02 * 1e-21 * unit('cm**2')", "1/cm")
camera = oz.Parallel(los=[1, 0, 0.12], up=[0, 0, 1], width=((24, 12), "kpc"), resolution=(800, 400), samples=2)
light = gas.radiate(camera, "shine", "dust")
oz.picture(light, "light [pc/cm**6]=shine:inferno:log:1:5e3", size=7);
```

## Spread in a profile

The arms make the density vary around each circle:

```{code-cell} python
ds.define("R", "norm(cross(axis, offset))", "kpc")
plane = gas.where("abs(dot(offset, axis)) < 0.2 * unit('kpc')")
p = plane.profile("R", "n_H", bins=24, limits=(0, 12, "kpc"), weight="volume", quantiles=[0.16, 0.5, 0.84])
r = p.centers.to("kpc")
low, middle, high = p.quantiles["n_H"].T
fig, ax = plt.subplots()
ax.fill_between(r, low, high, alpha=0.2, lw=0, label="16-84%")
ax.plot(r, middle, label="median")
ax.plot(r, p["n_H"], label="mean")
ax.set(yscale="log", xlabel="radius [kpc]", ylabel=r"$n_\mathrm{H}$ [cm$^{-3}$]")
oz.label_lines(ax);
```

## The 3D viewer

Pictures by [`ozy view`](viewer.md): light, and a surface of constant density coloured by velocity.

![Light from the disc](images/viewer_galaxy.png)
![A surface of constant density](images/viewer_surface.png)
