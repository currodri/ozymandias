# Extending Ozymandias

Most needs are met by a [field file](fields.md), which you can share without any packaging. To add a format, a catalogue or
a GPU, write the code in a package of your own and announce it in its `pyproject.toml`. Nothing here has to change.

```toml
[project.entry-points."ozymandias.formats"]
mycode = "mypackage.reader:MyReader"
[project.entry-points."ozymandias.catalogs"]
mygroups = "mypackage.groups"
[project.entry-points."ozymandias.backends"]
mygpu = "mypackage.gpu"
```

## A snapshot format

Subclass `ozymandias.io.base.Reader`. Everything above this layer is free of formats, so maps, gradients and rays work at once.

| Provide | What it does |
|---|---|
| `accepts(path)` | whether the path is in this format |
| `meta` | a `Metadata`: dimensions, levels, box, units, time |
| `cell_fields`, `particle_fields` | the names, columns and units of what is stored |
| `domains(region, lmax)` | pieces that may hold part of a region; more than needed is fine |
| `read_mesh(domain, region, lmax, overlap)` | a `MeshPiece`: level and integer position of the selected leaf cells |
| `read_cells(domain, piece, names)` | values of those cells, in the same order |
| `read_particles(species, domain, names)`, `read_sinks()` | the same for particles; optional |

These methods are called from several threads. `io/miniramses/reader.py` is a complete example of 230 lines, and
`samples/writer.py` shows how to write small files with known content to test yours. For use without a package, decorate the
class with `ozymandias.io.base.register`.

## A catalogue

A module or object with two functions:

- `recognise(path)` tells whether the file is in this format, quickly and without raising an error.
- `read(path, **options)` returns an `ozymandias.catalog.Catalog` of tables. `catalog/velociraptor.py` is an example.

## A GPU

A module with four functions, used by `trace` and `radiate`:

- `check()` raises an error if the hardware or a library is missing.
- `upload(info, roots, child)` and `values(array)` send the tree and the cell values.
- `run(tree, table, back, rays, mode, power, samples, nq)` returns the image rows for one batch of rays, in float32.

`gpu/march.py` holds the algorithm in plain Python and `gpu/metal.py` a complete backend. Run `tests/test_gpu.py` against the
CPU before you trust it. With `backend="mygpu"` it is used by name, and with `"gpu"` or `"auto"` after those of the package.
