"""Draws a share of the frames; run as its own process by ``render``."""

import pickle
import sys
from pathlib import Path

from .figure import draw


def arguments(job, moment, limits):
    """What ``draw`` needs for one frame, apart from the colours of the texts."""
    sources = job["sources"]
    rows = [(n, None if k is None else sources[n][k]) for n, k in zip(sources, moment, strict=True)]
    return rows, job["panels"], limits, job["style"], job["columns"], job["aspect"]


def work(job, tasks, tick):
    for moment, limits, file in tasks:
        fig = draw(*arguments(job, moment, limits), job["inks"])
        temporary = file.with_suffix(".part")
        fig.savefig(temporary, format="png", dpi=job["style"].dpi, facecolor=fig.get_facecolor())
        temporary.replace(file)
        tick()


def main():
    job, tasks = pickle.loads(Path(sys.argv[1]).read_bytes())
    work(job, tasks, lambda: print("done", flush=True))


if __name__ == "__main__":
    main()
