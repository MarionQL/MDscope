"""RMSD on already-fitted coordinates and an explicit matched reference."""

import numpy as np

from ...contracts.outputs import EvidenceBatch, ObservationState
from ...core.alignment import has_fit_rank


class RMSD:
    coordinate_role = "fitted"

    def __init__(self, request, binding, bound, fit):
        self.keys = (request.key,)
        self.binding = binding
        self.atoms = bound.selections[0].atom_indices
        if not has_fit_rank(fit.positions):
            raise ValueError("RMSD requires a non-collinear fit reference")
        self.reference = fit.coordinates_for(self.atoms)
        self.fit_atoms = fit.atom_indices
        self.rows = []
        # One retained float per frame and its flushed copy (sized with every observer's rows, #411).
        self.frame_bytes = 64

    def update(self, frame):
        """Measure the declared sites using the shared fit."""
        value = np.nan
        if frame.valid:
            fit_points = frame.positions[self.fit_atoms]
            if has_fit_rank(fit_points):
                delta = frame.positions[self.atoms] - self.reference
                value = np.sqrt(np.sum(delta ** 2) / len(delta))
        self.rows.append(value)

    def flush(self, grid):
        values = np.asarray(self.rows)[:, None]
        self.rows.clear()
        observed = np.isfinite(values)
        state = np.where(observed, ObservationState.OBSERVED, ObservationState.MISSING_OBSERVATION)
        return (EvidenceBatch(self.binding, grid, "aligned_rmsd", "Å", ((self.binding.key.run_id,),),
                              values, state.astype(np.uint8), observed),)
