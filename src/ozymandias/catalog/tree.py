"""Merger trees: which halos of the previous output went into each halo."""

import numpy as np


class MergerTree:
    """Links between the rows of a table that holds the halos of many outputs.

    ``step`` counts outputs from 1. ``progenitors[start[i]:start[i + 1]]`` are the rows that
    halo ``i`` came from, the main one first; ``share`` is the part of its mass that each
    gave, if known. ``descendant`` is one row later in time, or -1.
    """

    def __init__(self, step, number, descendant, start, progenitors, share=None, outputs=None):
        self.step, self.number = np.asarray(step), np.asarray(number)
        self.descendant = np.asarray(descendant)
        self._start, self._progenitors, self._share = start, progenitors, share
        self.outputs = None if outputs is None else np.asarray(outputs)

    def __repr__(self):
        return f"<merger tree of {len(self.step)} halos in {self.step.max(initial=0)} outputs>"

    def row(self, number, step=None, output=None):
        """Row of a halo from its number in the halo catalogue of one step or output."""
        if (step is None) == (output is None):
            raise ValueError("give either a step or an output")
        if output is not None:
            if self.outputs is None:
                raise ValueError("the outputs of these steps are unknown; open the tree with outputs=[...]")
            found = np.flatnonzero(self.outputs == output)
            if len(found) != 1:
                raise ValueError(f"output {output} is not in this tree")
            step = found[0] + 1
        found = np.flatnonzero((self.step == step) & (self.number == number))
        if len(found) != 1:
            raise ValueError(f"no halo {number} at step {step}")
        return int(found[0])

    def progenitors(self, row):
        """Rows of the direct progenitors, the main one first."""
        return self._progenitors[self._start[row] : self._start[row + 1]]

    def shares(self, row):
        """Part of the mass of the halo that came from each direct progenitor."""
        if self._share is None:
            raise ValueError("this file does not store the mass given by each progenitor")
        return self._share[self._start[row] : self._start[row + 1]]

    def main_branch(self, row):
        """The halo and its main progenitors, back in time."""
        rows = [int(row)]
        while len(found := self.progenitors(rows[-1])):
            rows.append(int(found[0]))
        return np.array(rows)

    def descendants(self, row):
        """The halo and what it became, forward in time."""
        rows = [int(row)]
        while (after := self.descendant[rows[-1]]) >= 0:
            rows.append(int(after))
        return np.array(rows)

    def history(self, row):
        """The halo and all its progenitors, the latest output first."""
        found, last = [np.array([int(row)])], np.array([int(row)])
        while len(last):
            parts = [self.progenitors(i) for i in last]
            last = np.unique(np.concatenate(parts))
            found.append(last)
        return np.concatenate(found)


def group(owner, n):
    """Start of the links of each of ``n`` halos, for links sorted by owner."""
    return np.concatenate([[0], np.cumsum(np.bincount(owner, minlength=n))])
