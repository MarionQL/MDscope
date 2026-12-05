"""RMSD on already-fitted coordinates and an explicit matched reference."""

import numpy as np

from ...contracts.outputs import EvidenceBatch, ObservationState


class RMSD:
    coordinate_role = "fitted"

    def __init__(self, request, binding, bound, fit):
        self.keys = (request.key,)
        self.binding = binding
        self.atoms = bound.selections[0].atom_indices
        if np.linalg.matrix_rank(fit.positions - fit.positions.mean(axis=0)) < 2:
            raise ValueError("RMSD requires a non-collinear fit reference")
        if fit.measurement_positions is None:
            if np.setdiff1d(self.atoms, fit.atom_indices).size:
                raise ValueError("RMSD needs explicit reference coordinates for measurement sites outside the fit")
            self.reference = fit.positions[np.searchsorted(fit.atom_indices, self.atoms)]
        else:
            self.reference = fit.measurement_positions[self.atoms]
        self.fit_atoms = fit.atom_indices
        self.rows = []

    def update(self, frame):
        """Measure the declared sites using the shared fit."""
        value = np.nan
        if frame.valid:
            fit_points = frame.positions[self.fit_atoms]
            if np.linalg.matrix_rank(fit_points - fit_points.mean(axis=0)) >= 2:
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
