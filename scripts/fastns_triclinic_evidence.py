"""Reproduce the FastNS triclinic neighbour check behind the MDAnalysis>=2.11 floor.

Compares ``MDAnalysis.lib.nsgrid.FastNS`` pairs with an exhaustive lattice
minimum-image enumeration in skewed cells and prints missed pairs per cell
shape. Run it under each installed MDAnalysis version::

    python scripts/fastns_triclinic_evidence.py

Per-version measurements are preserved at revision c62516a1581c1a98072248044d09f986891f1ec4.
"""

import itertools
import json

import MDAnalysis
from MDAnalysis.lib.mdamath import triclinic_vectors
from MDAnalysis.lib.nsgrid import FastNS
import numpy as np

CELLS = ((90, 90, 90), (70, 80, 110), (60, 60, 90), (60, 70, 60), (110, 100, 70))


def exhaustive(box, positions, cutoff):
    shifts = np.array(list(itertools.product(range(-2, 3), repeat=3))) @ box
    inverse = np.linalg.inv(box)
    pairs = set()
    for i in range(len(positions)):
        delta = positions[i + 1:] - positions[i]
        delta -= np.rint(delta @ inverse) @ box
        d2 = np.einsum("sjk,sjk->sj", delta[None] + shifts[:, None], delta[None] + shifts[:, None]).min(axis=0)
        pairs.update((i, i + 1 + int(j)) for j in np.flatnonzero(d2 <= cutoff ** 2))
    return pairs


def main(trials=40, atoms=120, cutoff=5.0):
    report = {"mdanalysis": MDAnalysis.__version__, "trials": trials, "atoms": atoms, "cutoff_A": cutoff, "cells": {}}
    for angles in CELLS:
        rng = np.random.default_rng(sum(angles))
        missed = extra = 0
        for _ in range(trials):
            dimensions = np.r_[rng.uniform(24, 34, 3), angles]
            box = triclinic_vectors(dimensions).astype(float)
            positions = rng.uniform(-1, 2, (atoms, 3)) @ box
            found = FastNS(cutoff, positions.astype(np.float32), dimensions.astype(np.float32),
                           pbc=True).self_search().get_pairs()
            found = {tuple(sorted(map(int, pair))) for pair in found}
            expected = exhaustive(box, positions, cutoff - 1e-3)
            missed += len(expected - found)
            extra += len(found - exhaustive(box, positions, cutoff + 1e-3))
        report["cells"]["/".join(map(str, angles))] = {"missed_pairs": missed, "pairs_beyond_cutoff": extra}
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
