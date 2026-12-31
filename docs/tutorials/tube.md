---
file_format: mystnb
kernelspec:
  name: python3
---
# A shock tube in 1D

Gas at high pressure on the left meets gas at low pressure on the right. The exact solution of this classical test, by
Sod, is the content of the sample.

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

import ozymandias as oz
from ozymandias import samples

ds = oz.load(samples.write("tube"))
ds.define("sound", "sqrt(1.4 * pressure / density)")
ds.define("mach", "velocity_x / sound")
ds.define("entropy", "pressure / density**1.4")
tube = ds.cells()
print(len(tube), "cells between levels", int(tube["level"].min()), "and", int(tube["level"].max()))
```

Cells come in the order of the files. Sort them by position to draw lines:

```{code-cell} python
order = np.argsort(tube["x"])
fig, axes = plt.subplots(2, 3, figsize=(11, 5), sharex=True, layout="constrained")
for ax, name in zip(axes.flat, ("density", "pressure", "velocity_x", "mach", "entropy", "level")):
    ax.plot(tube["x"][order], tube[name][order], ".-", ms=4, lw=0.8)
    ax.set_title(name)
```

From left to right: untouched gas, the expansion, the contact (density jumps, pressure does not) and the shock.

## Find the shock

The gas is squeezed where its velocity falls most steeply:

```{code-cell} python
squeeze = tube.eval("grad(velocity_x)[0]")
shock = tube["x"][np.argmin(squeeze)]
print("the shock is at", shock, "and moved at", (shock - ds.quantity(0.5, "code_length")) / ds.time)
```

The exact speed is 1.752.

## Totals

`volume` is a length in 1D. The integral of the density is what the tube had at the start, `(1 + 0.125) / 2`:

```{code-cell} python
tube.sum("density * volume")
```

Regions work as in 3D, with one coordinate:

```{code-cell} python
behind = ds.cells(ds.box([0.75], [0.15]))
behind.mean("mach", weight="density"), behind.mean("pressure")
```
