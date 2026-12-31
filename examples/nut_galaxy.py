"""The figures of docs/tutorials/nut.md: a zoom galaxy with magnetic fields, cosmic rays and radiation.

python examples/nut_galaxy.py RTCRMHD_OUTPUT CATALOGUE CRMHD_OUTPUT CATALOGUE FOLDER

The outputs are not public. The page shows parts of this file, found by the [name] marks.
"""

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LogNorm

import ozymandias as oz

oz.use_style()
output, catalogue, output_2, catalogue_2, folder = sys.argv[1:]
folder = Path(folder)


def save(fig, name):
    fig.savefig(folder / f"{name}.png", dpi=170)
    plt.close(fig)


# [open]
ds = oz.load(output)
galaxies = oz.open_catalog(catalogue).galaxies
main = np.argmax(galaxies["mass.stellar"])
centre = galaxies["position"][main].to("code_length").d
# [open end]


# [define]
def define(ds, mu):
    ds.define("mass", "density * volume", "Msun")
    ds.define("n_H", "0.76 * density / m_p", "cm**-3")
    ds.define("mu", mu)
    ds.define("temperature", "thermal_pressure / density * mu * m_p / k_B", "K")
    ds.define("P_thermal", "thermal_pressure", "erg/cm**3")
    ds.define("P_cr", "non_thermal_pressure_1", "erg/cm**3")
    ds.define("B", "0.5 * (B_left + B_right)", "uG")  # from the faces to the centre of each cell
    ds.define("P_magnetic", "dot(B, B) / (8 * pi)", "erg/cm**3")
    ds.define("B_strength", "norm(B)", "uG")


# passive scalars 2 to 4 of this run are the ionised fractions of H, He and He+
define(ds, "1 / (0.76 * (1 + passive_scalar_2) + 0.06 * (1 + passive_scalar_3 + 2 * passive_scalar_4))")
ds.define("ionising", "photon_flux_01 + photon_flux_02", "cm**-2/s")  # 13.6 to 54.4 eV
# [define end]


# [frame]
def around(ds, centre, radius):
    """The gas within a radius, in the frame of the dense gas of the disc."""
    ball, dense = ds.sphere(centre, (2.5, "kpc")), "n_H > 1 * unit('cm**-3')"
    core = ds.cells(ball).where(dense)
    motion = [core.mean(f"velocity_{k}", weight="mass").to_value("km/s") for k in "xyz"], "km/s"
    core = ds.cells(ball, frame=ds.frame(centre, bulk_velocity=motion)).where(dense)
    axis = [core.sum(f"mass * cross(offset, velocity - bulk_velocity)[{i}]").d for i in range(3)]
    frame = ds.frame(centre, axis=axis, bulk_velocity=motion)
    return ds.cells(ds.sphere(centre, radius), frame=frame), frame


gas, frame = around(ds, centre, (14, "kpc"))
# [frame end]


# [maps]
particles = ds.particles(region=ds.sphere(centre, (14, "kpc")), frame=frame)
stars = particles.where("birth_time != 0")  # this version of RAMSES has no particle types; dark matter has 0
rows = []
for los, width in (("faceon", (9, 9)), ("edgeon", (9, 4.5))):
    view = dict(los=los, width=(width, "kpc"), resolution=600)
    means = gas.project("temperature", weight="density", **view)
    rows.append([stars.project("mass", **view), gas.project("n_H", **view), means])
fig = oz.picture(
    rows,
    [
        oz.Panel("mass", "stars", "Msun/pc**2", "bone"),
        oz.Panel("n_H", "hydrogen", "cm**-2", "magma"),
        oz.Panel("temperature", "temperature, by mass", "K", "inferno"),
    ],
)
# [maps end]
save(fig, "nut_gas")

# [fields]
rows = [
    gas.project(["P_cr", "B_strength", "ionising"], weight="1", los=los, width=(width, "kpc"), resolution=600)
    for los, width in (("faceon", (9, 9)), ("edgeon", (9, 4.5)))
]
fig = oz.picture(
    rows,
    [
        oz.Panel("P_cr", "cosmic-ray pressure", "erg/cm**3", "magma"),
        oz.Panel("B_strength", "magnetic field", "uG", "viridis"),
        oz.Panel("ionising", "ionising photons", "cm**-2/s", "inferno"),
    ],
)
# [fields end]
save(fig, "nut_fields")

# [phase]
ds.define("ratio", "log10(P_cr / P_thermal)")
ds.define("mass_ratio", "mass * ratio", "Msun")
axes_of = dict(bins=150, limits=[(1e-5, 1e4, "cm**-3"), (10, 1e8, "K")], log=True)
mass = gas.histogram(["n_H", "temperature"], weight="mass", **axes_of)
mean = gas.histogram(["n_H", "temperature"], weight="mass_ratio", **axes_of).values.d
with np.errstate(invalid="ignore"):
    mean = mean / mass.values.d
x, y = (e.d for e in mass.edges)
fig, axes = plt.subplots(1, 2, figsize=(8.6, 3.4), sharey=True)
im = axes[0].pcolormesh(x, y, mass.values.to_value("Msun").T, norm=LogNorm(), cmap="magma_r")
oz.colorbar(im, "mass [M⊙]")
im = axes[1].pcolormesh(x, y, mean.T, vmin=-3, vmax=3, cmap="RdBu_r")
oz.colorbar(im, "log cosmic-ray / thermal pressure")
for ax in axes:
    ax.set(xscale="log", yscale="log", xlabel=r"$n_\mathrm{H}$ [cm$^{-3}$]", ylim=(10, 1e8))
axes[0].set_ylabel("temperature [K]")
# [phase end]
save(fig, "nut_phase")

# [support]
pressures = {"P_cr": "cosmic rays", "P_thermal": "thermal", "P_magnetic": "magnetic"}
for name in pressures:
    ds.define(f"push_{name}", f"-dot(grad({name}), rhat)", "dyn/cm**3")
ds.define("pull", "-density * dot(gravity, rhat)", "dyn/cm**3")
shells = dict(bins=18, limits=(0.5, 13, "kpc"), log=True)  # means by volume
p = gas.profile("radius", [*pressures, *(f"push_{n}" for n in pressures), "pull"], **shells)
r = p.centers.to("kpc")
fig, axes = plt.subplots(1, 2, figsize=(8.6, 3))
for name, label in pressures.items():
    axes[0].plot(r, p[name].to("erg/cm**3"), label=label)
    axes[1].plot(r, (p[f"push_{name}"] / p["pull"]).to_value(""), label=label)
thin = gas.where("n_H < 1 * unit('cm**-3')").profile("radius", ["push_P_cr", "pull"], **shells)
ratio = (thin["push_P_cr"] / thin["pull"]).to_value("")
axes[1].plot(r, ratio, "C0--", label="thin gas only")
axes[0].set(xscale="log", yscale="log", xlabel="radius [kpc]", ylabel="pressure [erg cm$^{-3}$]")
axes[1].axhline(0, color="0.7", lw=0.8, zorder=0)
axes[1].set(xscale="log", xlabel="radius [kpc]", ylabel="outward push / gravity")
for ax in axes:
    oz.label_lines(ax)
# [support end]
save(fig, "nut_support")
print("support", {n: np.round((p[f"push_{n}"] / p["pull"]).to_value(""), 3).tolist() for n in pressures})
del gas, stars, particles

# [second]
ds2 = oz.load(output_2)
define(ds2, "0.6")  # this run does not follow the ionisation: take ionised gas
ds2.define("v_axis", "dot(velocity - bulk_velocity, axis)", "km/s")
galaxies = oz.open_catalog(catalogue_2).galaxies
centre = galaxies["position"][np.argmax(galaxies["mass.stellar"])].to("code_length").d
gas, frame = around(ds2, centre, (20, "kpc"))

view = dict(los="edgeon", width=(24, "kpc"), resolution=600)
slab = dict(depth=(2, "kpc"), **view)
means = gas.project(["temperature", "v_axis"], weight="density", **slab)
fig = oz.picture(
    [[gas.project("n_H", **view), means, gas.project("P_cr", weight="1", **slab)]],
    [
        oz.Panel("n_H", "hydrogen", "cm**-2", "magma"),
        oz.Panel("temperature", "temperature, by mass", "K", "inferno"),
        oz.Panel("v_axis", "velocity along the axis", "km/s", "RdBu_r", "linear", (-1000, 1000)),
        oz.Panel("P_cr", "cosmic-ray pressure", "erg/cm**3", "magma"),
    ],
    columns=2,
)
# [second end]
save(fig, "nut_outflow")

# [rate]
for name, part in (("all gas", gas), ("above 1e6 K", gas.where("temperature > 1e6 * unit('K')"))):
    layer = dict(radius=(10, "kpc"), thickness=(1, "kpc"), direction="out")
    rate = part.flux("density", velocity="velocity - bulk_velocity", **layer)
    print(name, rate.to("Msun/yr"))
# [rate end]
for d, n in ((ds, "first"), (ds2, "second")):
    print(n, d, "z = %.3f" % (1 / float(d.meta.params.get("aexp", np.nan)) - 1))
print("done")
