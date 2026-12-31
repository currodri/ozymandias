# Dust in a cloud and around a star

Two simulations that follow dust as grains of two sizes and two materials, and PAHs, all as fractions of the gas mass: the
collapsing cloud of the [gallery](../gallery.md), and a turbulent box with a source of ionising light in the middle. The outputs
are too large to run during the build of these pages, so the figures were made once by
[`examples/dust.py`](https://github.com/currodri/ozymandias/blob/master/examples/dust.py), in about 20 seconds. The code on
this page is taken from that file.

## Say what the bins are

The file only says `DustBin_01`. Materials and sizes come from the namelist of the run, so they are written here, once, with
the units that the output does not give:

```{literalinclude} ../../examples/dust.py
:language: python
:start-after: "# [define]"
:end-before: "# [define end]"
```

## Grains around an ionised bubble

A slice through the source, 25 pc wide. Dust drifts through the gas here: it gathers in the shell of the bubble, where most
of it is in large grains, and leaves the middle. PAHs are destroyed where the gas is ionised.

```{literalinclude} ../../examples/dust.py
:language: python
:start-after: "# [bubble]"
:end-before: "# [bubble end]"
```

![Hydrogen, ionised fraction, dust to gas ratio, share of small grains, PAHs, and large silicate over carbon](../images/dust_bubble.jpg)

Profiles need no space: any field can take the place of the radius. At the same density, ionised gas has more dust and
fewer PAHs:

```{literalinclude} ../../examples/dust.py
:language: python
:start-after: "# [drift]"
:end-before: "# [drift end]"
```

![Dust and PAHs per gas mass with density, in all gas and in ionised gas](../images/dust_drift.png)

## Grains near young stars

The 0.3 pc around the most massive star of the collapsing cloud. Next to the stars, small carbon grains reach
several times their usual share, and PAHs are fewer:

```{literalinclude} ../../examples/dust.py
:language: python
:start-after: "# [cloud]"
:end-before: "# [cloud end]"
```

![Hydrogen, small carbon grains and PAHs around the most massive star](../images/dust_cloud.jpg)

## The cloud as a dark nebula

`radiate` with a background and no emission shows what dust does to the light of stars behind it. Blue light is lost first,
so the thin parts turn brown and the filaments black. The extinction per gram is an assumption, written in the code:

```{literalinclude} ../../examples/dust.py
:language: python
:start-after: "# [nebula]"
:end-before: "# [nebula end]"
```

::::{grid} 1 1 2 2
:gutter: 2

:::{grid-item}
![The whole cloud in front of a bright background](../images/dust_nebula_wide.jpg)
:::
:::{grid-item}
![The filaments around the densest gas in front of a bright background](../images/dust_nebula_near.jpg)
:::
::::
