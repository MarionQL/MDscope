"""A small synthetic two-system bilayer study written as real files for CLI workflows.

The lattice bilayer of ``tests/analyses/test_membrane_geometry.py`` (DPPC and
POPC with bonded C–H tail sites, three ALA residues on chain A) is written as
a PDB topology with CONECT bonds and one XTC trajectory per replica. The
``enriched`` system is 4 Å thicker; replicas differ by small deterministic
height noise. Nothing here is a production selection.
"""
from pathlib import Path

import MDAnalysis as mda
import numpy as np

from tests.analyses.test_membrane_geometry import BOX, CENTER, HALF, NX, SPACING, TARGETS, UNIVERSE, coordinates

FRAMES = 24
CONFIG = """
project: {{name: synthetic-bilayer, output: results}}
systems:
  plain:
    topology: plain.pdb
    composition: {{DPPC: 36, POPC: 36, peptide: 1}}
    chemistry: synthetic-lattice-v1
    condition: plain
    label: Plain
    role: without_glycolipids
    replicas:
      r1: {{trajectory: plain_r1.xtc}}
      r2: {{trajectory: plain_r2.xtc}}
  enriched:
    topology: enriched.pdb
    composition: {{DPPC: 36, POPC: 36, peptide: 1}}
    chemistry: synthetic-lattice-v1
    condition: enriched
    label: Enriched
    role: with_glycolipids
    replicas:
      r1: {{trajectory: enriched_r1.xtc}}
      r2: {{trajectory: enriched_r2.xtc}}
execution: {{chunk_frames: 8}}
populations:
  DPPC: resname DPPC and name P
  POPC: resname POPC and name P
analyses:
  membrane:
    headgroup_selection: name P
    runs:
      thick: {{estimator: thickness, anchors: name P}}
      order: {{estimator: lipid_order, carbons: name C1 C2 C3, leaflets: dynamic}}
  distributions:
    runs:
      heads: {{estimator: density_1d, population: name P, edges_A: [[-40, -20, 0, 20, 40]]}}
  geometry:
    runs:
      span: {{estimator: endpoint_distance, sites: [chainID A and resid 1 and name CA, chainID A and resid 2 and name CA]}}
statistics: {{draws: 200, min_effective: 4, min_blocks: 2, contrast: [enriched, plain]}}
saved_publication:
  study_label: Synthetic lattice bilayer
  formats: [svg]
  style: {style}
  figures:
    - {{measurement: {{estimator_id: lipid_order, run_id: order}}, composition: {composition}}}
    - {{measurement: {{estimator_id: density_1d, run_id: heads}}, family: profile}}
"""


def write_study(root, *, style="{}", composition="category_estimates"):
    """Write topologies, trajectories and ``study.yaml``; returns the configuration path."""
    root = Path(root)
    root.mkdir(parents=True, exist_ok=True)
    for system, extra in (("plain", 0.), ("enriched", 2.)):
        universe = UNIVERSE.copy()
        frames = []
        for replica in (1, 2):
            rng = np.random.default_rng(100 * replica + int(extra))
            xyz = []
            for _ in range(FRAMES):
                xy = np.array([((i + .5) * SPACING, (j + .5) * SPACING) for i in range(NX) for j in range(NX)])
                lower = np.c_[xy, CENTER - HALF - extra + rng.normal(0, .4, len(xy))]
                upper = np.c_[xy, CENTER + HALF + extra + rng.normal(0, .4, len(xy))]
                anchors = np.r_[lower, upper]
                leaflet = np.r_[np.zeros(len(xy), bool), np.ones(len(xy), bool)]
                xyz.append(coordinates(anchors, leaflet, TARGETS))
            frames.append(np.asarray(xyz, dtype=np.float32))
        universe.atoms.positions = frames[0][0]
        universe.dimensions = BOX
        universe.atoms.write(root / f"{system}.pdb", bonds="all")
        topology = mda.Universe(root / f"{system}.pdb")
        for replica, xyz in enumerate(frames, 1):
            with mda.Writer(str(root / f"{system}_r{replica}.xtc"), topology.atoms.n_atoms) as writer:
                for index, positions in enumerate(xyz):
                    topology.atoms.positions = positions
                    topology.dimensions = BOX
                    topology.trajectory.ts.time = 10. * index
                    writer.write(topology.atoms)
    path = root / "study.yaml"
    path.write_text(CONFIG.format(style=style, composition=composition))
    return path
