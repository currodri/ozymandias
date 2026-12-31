# Recipes

Field files to copy into your project and edit. The package never loads them by itself, and their formulas carry
assumptions that are yours to check.

## Gas

```{literalinclude} ../recipes/gas.toml
:language: toml
```

## Forces

```{literalinclude} ../recipes/forces.toml
:language: toml
```

## Magnetic fields and cosmic rays

```{literalinclude} ../recipes/magnetic_and_cosmic_rays.toml
:language: toml
```

## Cooling from the table of RAMSES

`recipes/convert_cooling.py` turns the `cooling_*.out` file of an output into the table used here.

```{literalinclude} ../recipes/cooling.toml
:language: toml
```
