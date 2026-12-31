"""A flight to the place where the stars of a cloud are most crowded, around it, and out on the other side.

    python examples/fly_through.py OUTPUT FILM.mp4 [SIZE]

SIZE scales the path: 1 suits a cloud about 7 pc wide. Without sinks, the flight goes to the densest point.
"""

import sys

import numpy as np

import ozymandias as oz
from ozymandias.movies import Panel, fly_through

# From the target, in pc
PATH = [
    (-6.5, -8.5, 4),
    (-1.6, -3.2, 1.4),
    (0.45, -0.6, 0.3),
    (0.45, 0.6, 0.1),
    (-1.6, 2.6, -0.8),
    (-7, 5, -2.5),
]


def target(ds, cells, reach):
    """The sink with most others within `reach`, or the densest cell."""
    sinks, _ = ds.sinks()
    if len(sinks.get("x", ())) == 0:
        densest = np.argmax(cells["density"])
        return np.array([cells[a].to_value("code_length")[densest] for a in "xyz"])
    places = np.stack([sinks[a] for a in "xyz"], axis=1)
    apart = np.linalg.norm(places[:, None] - places[None], axis=2)
    return places[np.argmax((apart < reach).sum(axis=1))]


def main(output, film, size=1.0):
    ds = oz.load(output)
    ds.define("n_H", "0.76 * density / m_p", "cm**-3")
    cells = ds.cells()
    unit = float(ds.length((float(size), "pc")))
    core = target(ds, cells, 0.3 * unit)
    fly_through(
        cells,
        [core + unit * np.array(p) for p in PATH],
        Panel("n_H", label="hydrogen"),
        film,
        look_at=core,
        pace="zoom",
        seconds=14,
        fps=24,
        samples=2,
        quality=22,
        sinks=True,
    )


if __name__ == "__main__":
    main(*sys.argv[1:])
