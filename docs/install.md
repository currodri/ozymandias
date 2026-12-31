# Installing

Python 3.11 or later on Linux or macOS. Nothing is compiled when installing.

Version 3 is not on PyPI yet. Until then, install it from GitHub, in an environment without the Fortran version:

```bash
python -m venv ozy && source ozy/bin/activate
pip install "ozymandias-ramses @ git+https://github.com/currodri/ozymandias"
```

:::{warning}
`pip install ozymandias` installs an unrelated project that has the same name. This package is called
`ozymandias-ramses`, and is imported as `ozymandias`.
:::

Some parts need more packages. Name them in brackets, for example `"ozymandias-ramses[movies,viewer] @ git+..."`:

| Extra | For |
|---|---|
| `gravity` | forces and potentials of the masses you name |
| `plots` | [pictures and the plot style](maps_and_profiles.md#pictures) |
| `movies` | [movies](movies.md) and `ozy movie` |
| `viewer` | the [3D viewer](viewer.md) and `ozy view` |
| `metal`, `cuda` | [ray-tracing on a GPU](gpu.md), from Apple or NVIDIA |

Check it with a sample output:

```bash
ozy sample galaxy
ozy info galaxy/output_00001
```

The first use of each kind of calculation is slower, because it is compiled for your computer and then kept in
`~/.cache/ozymandias`. Set `OZY_CACHE_DIR` to put that elsewhere, for instance if your home folder is small or slow.
All cores are used by default; `NUMBA_NUM_THREADS=8` limits them, which is polite on a shared server.

## For developers

```bash
git clone https://github.com/currodri/ozymandias && cd ozymandias
pip install -e ".[test,docs,dev]"
pytest -n auto
sphinx-build -W docs docs/_build/html
```
