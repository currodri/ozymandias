---
file_format: mystnb
kernelspec:
  name: python3
---
# A vortex in 2D

The vortex of Gresho spins like a solid body inside `r = 0.2` and ever slower outside, until it stops at `r = 0.4`.
Its curl is known, which makes it a good place to see how derivatives behave on a refined mesh.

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

ds = oz.load(samples.write("vortex"))
ds.define("speed", "norm(velocity)")
ds.define("spin", "curl(velocity)[2]")
cells = ds.cells()
cells
```

Everything works as in 3D. In 2D a map is the picture itself, so `project` gives the mean in each pixel:

```{code-cell} python
m = cells.project(["level", "speed", "spin"], resolution=512)
oz.picture([[m]], ["level:Blues:lin:5:9", "speed:viridis:lin", "spin:RdBu_r:lin:-12:12"], clock="none");
```

## Is the curl right?

```{code-cell} python
r = np.sort(cells["radius"].d)
exact = np.select([r < 0.2, r < 0.4], [np.full_like(r, 10), 2 / r - 10], 0)
fig, ax = plt.subplots()
ax.plot(cells["radius"], cells["spin"], ".", ms=2, label="cells")
ax.plot(r, exact, "k", lw=1, label="exact")
ax.set(xlabel="radius", ylabel="curl of the velocity", xlim=(0, 0.6))
oz.label_lines(ax);
```

The curl jumps at both edges, and cells next to a jump see both sides of it. Elsewhere it is right to:

```{code-cell} python
ds.define("r", "radius / unit('code_length')")      # a plain number, to compare with others
smooth = cells.where("r < 0.19 or r > 0.42")
print(f"{np.abs(smooth['spin'].d - np.where(smooth['radius'].d < 0.2, 10, 0)).max():.0e}")
```

## Balance

The pressure holds the vortex together: its gradient equals the centripetal force.

```{code-cell} python
forces = ["dot(grad(pressure), rhat)", "density * speed**2 / radius"]
p = cells.profile("radius", forces, bins=40, limits=(0, 0.5))
r = p.centers
fig, ax = plt.subplots()
for name, style in zip(forces, ("-", "k:")):
    ax.plot(r, p[name], style, label=name)
ax.set(xlabel="radius")
ax.legend();
```

`volume` is an area in 2D, so `density * volume` is a mass per unit of length.
