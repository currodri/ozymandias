# Recipes

Example field files to copy into your own project and edit. The package never
loads them by itself, and their formulas carry assumptions that are yours to
check: read them before use.

```python
ds = oz.load("output_00017", fields="recipes/gas.toml")
ds.cells()["temperature"]
```

Fields whose ingredients are missing from an output are skipped until used.
Field names follow recent RAMSES descriptors; use `[hydro.alias]` in your config
file, or edit the recipe, if yours differ.
