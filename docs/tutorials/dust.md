# Dust around a star and in a cloud

Two large simulations that follow dust and PAHs as fractions of the gas mass. In the first, a massive star lights up in
turbulent gas: 7.8 million cells, with grains of 15 sizes and materials. The second is a cloud that forms a cluster of stars:
47 million cells, with grains of two sizes and two materials. The outputs are too large to run during the build of these
pages, so the figures were made once. The code on this page is taken from
[`examples/dust.py`](https://github.com/currodri/ozymandias/blob/master/examples/dust.py).

## Say what the bins are

The file only says `DustBin_01`. Materials and sizes come from the namelist of the run, so they are written here, once, with
the units that the output does not give:

```{literalinclude} ../../examples/dust.py
:language: python
:start-after: "# [define]"
:end-before: "# [define end]"
```

## Grains around a massive star

The box is 25 pc wide and was stirred for 9 Myr before the star was lit in the middle. These are slices through the star
0.28 Myr later, of the whole box and of the 9 pc around it:

```{literalinclude} ../../examples/dust.py
:language: python
:start-after: "# [bubble]"
:end-before: "# [bubble end]"
```

![The whole box: hydrogen, ionised fraction, dust to gas ratio, mean grain size, PAHs and mesh level](../images/dust_box.jpg)

![The same around the star](../images/dust_bubble.jpg)

Dust gathers in the thin wall of the bubble and in the fingers of dense gas that point into it. Light has destroyed most PAHs
near the star. The mesh follows the wall, with cells of 0.02 pc.

## Which grains gather in the wall

The mass in each size, for gas of each kind. The largest grains that the gas holds in any number are four to five times more
common at the front than in neutral gas, and the smallest are not:

```{literalinclude} ../../examples/dust.py
:language: python
:start-after: "# [sizes]"
:end-before: "# [sizes end]"
```

![Mass of carbon and silicate grains by size in neutral gas, at the front, and in ionised gas](../images/dust_sizes.png)

## The glow of the bubble

Ionised gas shines with the square of its density, and the dust in front of it takes a part of the light:

```{literalinclude} ../../examples/dust.py
:language: python
:start-after: "# [glow]"
:end-before: "# [glow end]"
```

![Hydrogen and the glow of the ionised gas behind dust](../images/dust_glow.jpg)

## Grains in the filaments of a cloud

The cloud has made 103 stars (sink particles) in 7.1 Myr. This is the 0.8 pc around the place where they are most crowded. In the densest
filaments small carbon grains reach several times their usual share, and PAHs are a few per cent fewer:

```{literalinclude} ../../examples/dust.py
:language: python
:start-after: "# [cloud]"
:end-before: "# [cloud end]"
```

![Hydrogen, dust, small carbon grains and PAHs in the filaments of a cloud](../images/dust_cloud.jpg)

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
![Three parsecs around the cluster in front of a bright background](../images/dust_nebula_near.jpg)
:::
::::
