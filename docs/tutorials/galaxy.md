---
file_format: mystnb
kernelspec:
  name: python3
---
# A galaxy in 3D

This page runs from top to bottom on a small galaxy that Ozymandias writes for you: a disc of gas and stars with
two spiral arms, turning in balance with a known gravity.

```{code-cell} python
:tags: [remove-cell]
import os
os.chdir(os.environ.get("OZY_SAMPLES", "."))
```

```{code-cell} python
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LogNorm

import ozymandias as oz
from ozymandias import samples

oz.use_style()

ds = oz.load(samples.write("galaxy"))      # the same as `ozy sample galaxy` in a terminal
ds
```

What does it contain? `ozy info galaxy/output_00001` shows all of it; from Python:

```{code-cell} python
print("cells:", *ds.reader.cell_fields)
print("box:", ds.quantity(ds.meta.width, "code_length").to("kpc"), " time:", ds.time.to("Gyr"))
```

## Cells and units

Choose a region and ask for fields. Data is read at that moment, and only from the files that hold the region.

```{code-cell} python
ball = ds.sphere(ds.center, (15, "kpc"))
gas = ds.cells(ball)
gas["density"].to("g/cm**3"), gas["dx"].to("pc").min()
```

## Define what you need

Nothing derived is built in. An expression becomes a field, and its units are checked before any data is read:

```{code-cell} python
ds.define("mass", "density * volume", "Msun")
ds.define("n_H", "0.76 * density / m_p", "cm**-3")
ds.define("temperature", "0.6 * m_p * pressure / (density * k_B)", "K")    # fully ionised gas: your choice

try:
    ds.define("wrong", "density + pressure")
except Exception as error:
    print(error)

gas["mass"].sum(), gas["temperature"].max()
```

Keep definitions that you use often in a [field file](../fields.md) next to your analysis.

## Maps

```{code-cell} python
view = dict(width=(24, "kpc"), resolution=400)
maps = [gas.project("n_H", los=los, **view) for los in ("faceon", "edgeon", [1, 2, 1.5])]
oz.picture([maps], ["hydrogen [cm**-2]=n_H:magma:log:1e18:3e22"] * 3);
```

[`picture`](../maps_and_profiles.md#pictures) draws maps edge to edge, with the time (the redshift, if the simulation expands),
the scale and the colours written on them.

Without a `weight` a map is the integral along the line of sight. With one, it is the weighted mean:

```{code-cell} python
fields = ["temperature", "velocity_x"]
rows = [gas.project(fields, weight="density", los=los, width=(width, "kpc"), resolution=400)
        for los, width in (("faceon", (24, 24)), ("edgeon", (24, 12)))]
oz.picture(rows, ["temperature [K]=temperature:viridis:log:1e3:1e5", "velocity along x [km/s]=velocity_x:RdBu_r:lin:-200:200"]);
```

## A rotation curve

Fields may use the frame of the selection: `offset`, `radius`, `axis`, `bulk_velocity`. The sample was built with
circular speed $200\,r/\sqrt{r^2+1.5^2}$ km/s, so we can check the answer.

```{code-cell} python
ds.define("R", "norm(cross(axis, offset))", "kpc")
ds.define("v_phi", "dot(cross(axis, offset), velocity) / R", "km/s")

disc = gas.where("abs(dot(offset, axis)) < 0.5 * unit('kpc')")
stars = ds.particles("star", ball)
fig, ax = plt.subplots()
for table, label in ((disc, "gas"), (stars, "stars")):
    p = table.profile("R", "v_phi", bins=30, limits=(0, 12, "kpc"), weight="mass")
    r = p.centers.to("kpc")
    ax.plot(r, p["v_phi"].to("km/s"), label=label)
ax.plot(r, 200 * r.d / np.sqrt(r.d**2 + 1.5**2), "k:", label="exact")
ax.set(xlabel="radius [kpc]", ylabel="rotation [km s$^{-1}$]")
oz.label_lines(ax);
```

## Histograms

```{code-cell} python
h = gas.histogram(["n_H", "temperature"], bins=80, weight="mass", log=True)
fig, ax = plt.subplots()
x, y = (e.d for e in h.edges)
im = ax.pcolormesh(x, y, h.values.to_value("Msun").T, norm=LogNorm(), cmap="magma_r")
ax.set(xscale="log", yscale="log", xlabel=r"$n_\mathrm{H}$ [cm$^{-3}$]", ylabel="temperature [K]")
oz.colorbar(im, "mass [M⊙]");
```

## Gradients

`grad`, `div` and `curl` work in any expression, across changes of resolution and file boundaries. Here gravity must
equal minus the gradient of the potential:

```{code-cell} python
left = gas.eval("norm(gravity + grad(potential)) / norm(gravity)").d
print(f"median difference {np.median(left):.1e}")

ds.define("support", "dot(grad(pressure), offset) / dot(density * gravity, offset)")
p = gas.profile("R", "support", bins=4, limits=(1, 12, "kpc"), weight="mass")
for r, share in zip(p.centers, p["support"].d):
    print(f"at {r:.1f} pressure balances {share:.1%} of gravity")
```

## The sky from inside

Rays can start anywhere. This is the column density in every direction from a place 8 kpc from the centre:

```{code-cell} python
from ozymandias.rays.healpix import directions

here = ds.center + np.array([8.0, 0.2, 0.1])
nside = 64
sky = ds.cells().trace(oz.Healpix(nside, position=here), "n_H")["n_H"].to("cm**-2").d
x, y, z = directions(nside, np.arange(len(sky))).T
fig, ax = plt.subplots(figsize=(5.6, 3.2), subplot_kw={"projection": "mollweide"})
dots = ax.scatter(np.arctan2(-y, -x), np.arcsin(z), c=sky, s=5, lw=0, norm=LogNorm(), cmap="magma", rasterized=True)
ax.set(xticks=[], yticks=[])
oz.colorbar(dots, "hydrogen [cm⁻²]");
```

## Stars

RAMSES keeps all particles in one file. `ds.particles("star")` selects by family.

```{code-cell} python
age = (ds.time - stars["birth_time"]).to("Gyr")
made, edges = np.histogram(age, 20, (0, 8), weights=stars["mass"].to("Msun"))
plt.figure()
plt.stairs(made / (np.diff(edges) * 1e9), edges, lw=2)
plt.xlabel("age [Gyr]"); plt.ylabel(r"star formation [M$_\odot$ yr$^{-1}$]");
```

## Keep the result

A store computes once, remembers how, and recomputes only when something that matters has changed:

```{code-cell} python
store = oz.Store("results.h5")
face = store.run("face-on", gas, "project", "n_H", los="faceon", **view)
print(store.about("face-on")["method"], store.about("face-on")["fields"])
```

To fly through the disc, use `ozy view galaxy/output_00001` with the [viewer](../viewer.md):

![The disc in the 3D viewer](../images/viewer_galaxy.png)
