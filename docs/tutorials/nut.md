# A galaxy with cosmic rays and radiation

A real case: NUT, a cosmological zoom of one galaxy, run with magnetic fields, cosmic rays and, in the first of the two
runs below, radiation. The outputs are too large to run during the build of these pages, so the figures were made once,
on a cluster, by [`examples/nut_galaxy.py`](https://github.com/currodri/ozymandias/blob/master/examples/nut_galaxy.py).
The code on this page is taken from that file. It used 8 cores and about four minutes for everything here.

## Find the galaxy

The runs have catalogues written by the Fortran version of Ozymandias, which open directly:

```{literalinclude} ../../examples/nut_galaxy.py
:language: python
:start-after: "# [open]"
:end-before: "# [open end]"
```

## Say what the fields mean

The files hold raw fields: a thermal and a non-thermal pressure, magnetic fields on the cell faces, passive scalars. What
they mean in this run is written here, once:

```{literalinclude} ../../examples/nut_galaxy.py
:language: python
:start-after: "# [define]"
:end-before: "# [define end]"
```

## Stand on the galaxy

The disc moves through the box and is tilted. A frame takes its motion and its spin from the dense gas in the middle, so that
`"faceon"`, `"edgeon"`, `radius` and `bulk_velocity` refer to the galaxy:

```{literalinclude} ../../examples/nut_galaxy.py
:language: python
:start-after: "# [frame]"
:end-before: "# [frame end]"
```

## Stars and gas

```{literalinclude} ../../examples/nut_galaxy.py
:language: python
:start-after: "# [maps]"
:end-before: "# [maps end]"
```

![Stars, hydrogen and temperature of NUT, face-on and edge-on](../images/nut_gas.jpg)

## Cosmic rays, magnetic field and ionising light

These are means by volume (`weight="1"`). The dense gas of the disc casts shadows in the light of the young stars.

```{literalinclude} ../../examples/nut_galaxy.py
:language: python
:start-after: "# [fields]"
:end-before: "# [fields end]"
```

![Cosmic-ray pressure, magnetic field and ionising photons of NUT, face-on and edge-on](../images/nut_fields.jpg)

## Which pressure wins

A histogram can be coloured by any mean: divide a histogram weighted by `mass * quantity` by the one weighted by `mass`.
Cosmic rays dominate (red) except in the hottest and in the densest gas.

```{literalinclude} ../../examples/nut_galaxy.py
:language: python
:start-after: "# [phase]"
:end-before: "# [phase end]"
```

![Mass, and ratio of cosmic-ray to thermal pressure, by density and temperature](../images/nut_phase.png)

## Can it hold the gas?

A gradient of pressure pushes gas outwards against gravity. `grad` works across the levels of the mesh, and `gravity`
comes from the files:

```{literalinclude} ../../examples/nut_galaxy.py
:language: python
:start-after: "# [support]"
:end-before: "# [support end]"
```

![Pressures with radius, and the share of gravity that each one balances](../images/nut_support.png)

Beyond about 5 kpc cosmic rays balance around half of gravity, and thermal pressure one or two percent. The dip near 8 kpc is
the dense gas of a companion galaxy, which adds weight but little pressure: it goes away without gas above 1 cm⁻³ (dashed).

## An outflow

The same functions on another run of NUT, without radiation and later in time (z = 1.5). Slabs 2 kpc thick (`depth`) keep the
gas in front and behind from hiding the outflow:

```{literalinclude} ../../examples/nut_galaxy.py
:language: python
:start-after: "# [second]"
:end-before: "# [second end]"
```

![Hydrogen, temperature, velocity and cosmic-ray pressure of an outflow, seen edge-on](../images/nut_outflow.jpg)

The axis is that of the gas within 2.5 kpc, so the outer disc looks tilted. How much gas leaves, through a sphere of 10 kpc:

```{literalinclude} ../../examples/nut_galaxy.py
:language: python
:start-after: "# [rate]"
:end-before: "# [rate end]"
```

```text
all gas 7.7 Msun/yr
above 1e6 K 2.1 Msun/yr
```

This counts all gas that moves outwards there, the edge of the disc included.

## How it was checked

A second reader that shares no code with Ozymandias gave the same numbers, bit by bit, for all fields in 32 files of each
run. The gravity in the files agrees with the mass of gas, stars and dark matter inside each radius to 0.3%, and the gas mass and
the thermal, magnetic and cosmic-ray energies of the galaxies agree with the catalogues of the Fortran version to 0.01%.
