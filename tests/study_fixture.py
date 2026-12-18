"""A small synthetic two-system bilayer study written as real files for CLI workflows.

The lattice bilayer of ``tests/analyses/test_membrane_geometry.py`` (DPPC and
POPC with bonded C–H tail sites, three ALA residues on chain A) is written as
a PDB topology with CONECT bonds and one XTC trajectory per replica. The
``enriched`` system is 4 Å thicker; replicas differ by small deterministic
height noise, and the peptide jitters so fitted RMSF, residue SASA and
matched burial vary between frames. Nothing here is a production selection.
"""
from pathlib import Path
import shutil

import MDAnalysis as mda
import numpy as np

from tests.analyses.test_membrane_geometry import BOX, CENTER, HALF, NX, SPACING, TARGETS, UNIVERSE, coordinates

FRAMES = 24
CONFIG = """
output: results
systems:
  plain:
    topology: plain.pdb
    composition: {{DPPC: 36, POPC: 36}}
    label: Plain
    color: "#AA4B26"
    replicas:
      r1: {{trajectory: plain_r1.xtc, label: Replicate 1}}
      r2: {{trajectory: plain_r2.xtc}}
  enriched:
    topology: enriched.pdb
    label: Enriched
    replicas:
      r1: {{trajectory: enriched_r1.xtc}}
      r2: {{trajectory: enriched_r2.xtc}}
execution: {{chunk_frames: 8}}
populations:
  DPPC: resname DPPC and name P
  POPC: resname POPC and name P
selections:
  heads: name P
  peptide_ca: "@peptide"
  peptide: chainID A and name CA
analyses:
  membrane:
    defaults: {{anchors: "@heads"}}
    area_per_lipid:
      default: {{}}
    thickness:
      thick: {{}}
    lipid_order:
      order: {{carbons: name C1 C2 C3, leaflets: dynamic}}
  distributions:
    density_1d:
      heads: {{population: "@heads", edges_A: [[-40, -20, 0, 20, 40]]}}
  geometry:
    endpoint_distance:
      span: {{sites: [chainID A and resid 1 and name CA, chainID A and resid 2 and name CA]}}
  structure:
    defaults: {{n_points: 100, target_selection: resname ALA}}
    sasa:
      isolated: {{}}
      environment: {{occluder_selection: resname ALA or name P}}
    sasa_burial:
      environment: {{isolated: structure.sasa.isolated, environment: structure.sasa.environment}}
    rmsf:
      backbone: {{selection: "@peptide_ca", fit: peptide}}
fits:
  peptide: {{selection: "@peptide_ca", reference: reference.pdb}}
statistics: {{draws: 200, min_effective: 4, min_blocks: 2, contrasts: {{plain_minus_enriched: [enriched, plain]}}}}
publication:
  study_label: Synthetic lattice bilayer
  formats: [svg]
  style: {style}
  figures:
    membrane.lipid_order.order: {{composition: {composition}}}
    distributions.density_1d.heads: {{family: profile}}
"""


def write_study(root, *, style="{}", composition="category_estimates", peptide_targets=TARGETS,
                times=lambda system, replica, index: 10. * index, boxes=lambda system, replica, index: BOX):
    """Write topologies, trajectories and ``study.yaml``; returns the configuration path.

    ``times(system, replica, index)`` is each stored frame's timestamp in ps
    and ``boxes(system, replica, index)`` its cell dimensions (Å and degrees).
    """
    root = Path(root)
    peptide_targets = np.asarray(peptide_targets, dtype=float)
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
                positions = coordinates(anchors, leaflet, peptide_targets)
                # The three ALA residues jitter so fitted RMSF and SASA vary between frames.
                positions[-6:] += rng.normal(0, .3, (6, 3))
                xyz.append(positions)
            frames.append(np.asarray(xyz, dtype=np.float32))
        universe.atoms.positions = frames[0][0]
        universe.dimensions = BOX
        universe.atoms.write(root / f"{system}.pdb", bonds="all")
        topology = mda.Universe(root / f"{system}.pdb")
        for replica, xyz in enumerate(frames, 1):
            with mda.Writer(str(root / f"{system}_r{replica}.xtc"), topology.atoms.n_atoms) as writer:
                for index, positions in enumerate(xyz):
                    topology.atoms.positions = positions
                    topology.dimensions = boxes(system, replica, index)
                    topology.trajectory.ts.time = times(system, replica, index)
                    writer.write(topology.atoms)
    # One shared fit reference in topology atom order, so RMSF compares systems on one frame.
    shutil.copyfile(root / "plain.pdb", root / "reference.pdb")
    path = root / "study.yaml"
    path.write_text(CONFIG.format(style=style, composition=composition))
    return path
