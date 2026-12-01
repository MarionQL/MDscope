"""Source-frame molecular_distributions estimators; state and persistence belong to the fused owner."""
from __future__ import annotations

import numpy as np
from MDAnalysis.lib.distances import minimize_vectors
from .geometry import (_vector)

def measure(self, frame, row):
    """Accumulate leaflet/species anchor histograms in the TM-relative xy frame.

    Counts and full-leaflet number-density references use one anchor per
    molecule and the orthorhombic box area in Å². No excluded-area correction
    is applied. Coincident lateral TM centers cannot define a map direction.
    Mutates map accumulators rather than writing a per-frame scalar.
    """
    box = frame.get("box")
    tm_centers = frame.get("tm_centers")
    midpoint = frame.get("midpoint")
    anchors = frame.get("anchors")
    leaf = frame.get("leaf")
    first, second = self.chain_names if len(self.chain_names) == 2 else (None, None)
    axis_vec = (_vector(tm_centers[first], tm_centers[second], box)[:2] if len(tm_centers) == 2
                else np.asarray(self.spec.get("map_reference_direction", [1., 0.]), float))
    axis_norm = np.linalg.norm(axis_vec)
    if axis_norm < 1e-6:
        raise ValueError("TM centers coincide laterally; cannot orient lipid map")
    xaxis = axis_vec / axis_norm
    yaxis = np.array([-xaxis[1], xaxis[0]])
    dxy = minimize_vectors(anchors - midpoint, box)[:, :2]
    rotated = np.column_stack((dxy @ xaxis, dxy @ yaxis))
    area_A2 = box[0] * box[1]
    for j, (species, leaflet) in enumerate(self.map_names):
        mask = (self.species == species) & (leaf if leaflet == "upper" else ~leaf)
        h, _, _ = np.histogram2d(
            rotated[mask, 0], rotated[mask, 1],
            bins=(self.edges, self.edges),
        )
        self.map_counts[j] += h.astype(np.int64)
        self.map_baselines[j] += int(mask.sum()) / area_A2
    self.map_frames += 1
