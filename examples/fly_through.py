"""A flight to the densest point of an output, around it, and out on the other side.

    python examples/fly_through.py OUTPUT FILM.mp4 [SIZE_PC]

SIZE_PC scales the path: 1 suits a cloud a few parsecs wide.
"""

import sys

import numpy as np

import ozymandias as oz
from ozymandias.movies import Panel, fly_through

# From the densest point, in units of SIZE_PC
PATH = [(-1.5, -1.9, 0.9), (-0.2, -0.7, 0.35), (0.16, -0.12, 0.07), (0.12, 0.2, 0.03),
        (-0.5, 0.75, -0.2), (-1.9, 0.9, -0.5)]  # fmt: skip


def main(output, film, size=1.0):
    ds = oz.load(output)
    ds.define("n_H", "0.76 * density / m_p", "cm**-3")
    cells = ds.cells()
    densest = np.argmax(cells["density"])
    core = np.array([cells[a].to_value("code_length")[densest] for a in "xyz"])
    unit = float(ds.length((float(size), "pc")))
    fly_through(
        cells,
        [core + unit * np.array(p) for p in PATH],
        Panel("n_H", label="hydrogen"),
        film,
        look_at=core,
        pace="zoom",
        seconds=14,
        fps=30,
        samples=3,
        quality=25,
    )


if __name__ == "__main__":
    main(*sys.argv[1:])
