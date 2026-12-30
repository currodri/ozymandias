"""Draws a share of the frames; run as its own process by ``render``."""

import pickle
import sys
from pathlib import Path

from .figure import draw


def work(job, tasks, tick):
    sources = job["sources"]
    for moment, limits, file in tasks:
        rows = [(n, None if k is None else sources[n][k]) for n, k in zip(sources, moment, strict=True)]
        fig = draw(rows, job["panels"], limits, job["style"], job["columns"], job["aspect"])
        temporary = file.with_suffix(".part")
        fig.savefig(temporary, format="png", dpi=job["style"].dpi, facecolor=fig.get_facecolor())
        temporary.replace(file)
        tick()


def main():
    job, tasks = pickle.loads(Path(sys.argv[1]).read_bytes())
    work(job, tasks, lambda: print("done", flush=True))


if __name__ == "__main__":
    main()
