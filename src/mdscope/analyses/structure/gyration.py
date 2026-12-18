"""Weighted gyration tensor and its invariant scalar reductions."""

import json

import numpy as np

from ...contracts.outputs import EvidenceBatch, ObservationState
from ...core.periodic import PeriodicCell, SelectionImage


def weighted_tensor(positions, weights):
    """Central second moment in Å² with normalized positive weights."""
    centered = positions - np.average(positions, axis=0, weights=weights)
    return (centered.T * weights) @ centered / weights.sum()


class Gyration:
    coordinate_role = "source"

    def __init__(self, request, binding, bound, table):
        self.keys = (request.key,)
        self.binding = binding
        self.atoms = bound.selections[0].atom_indices
        options = {key: json.loads(value) for key, value in request.criterion_values}
        self.weights = table.atom_mass[self.atoms] if options["weights"] == "mass" else np.ones(len(self.atoms))
        if np.any(self.weights <= 0) or not np.isfinite(self.weights).all():
            raise ValueError("A mass-weighted tensor requires positive topology masses")
        self.periodic = options["periodic"]
        self.image = SelectionImage(table.bonds, self.atoms, len(table.atom_index)) if self.periodic else None
        self.anisotropy = request.key.estimator_id == "shape_anisotropy"
        self.rows = []
        # One retained float per frame and its flushed copy (sized with every observer's rows, #411).
        self.frame_bytes = 64

    def update(self, frame):
        """Reduce reconstructed periodic or explicitly nonperiodic coordinates."""
        value = np.nan
        if frame.valid and (not self.periodic or frame.box is not None):
            points = frame.positions[self.atoms].astype(float)
            try:
                if self.periodic:
                    points = self.image.place(PeriodicCell(frame.box), frame.positions)
            except (ValueError, np.linalg.LinAlgError):
                points = None
            if points is None:
                self.rows.append(value)
                return
            tensor = weighted_tensor(points, self.weights)
            trace = np.trace(tensor)
            if not self.anisotropy:
                value = np.sqrt(trace)
            elif trace > 0:
                value = np.clip(1.5 * np.sum(tensor ** 2) / trace ** 2 - .5, 0., 1.)
        self.rows.append(value)

    def flush(self, grid):
        values = np.asarray(self.rows)[:, None]
        self.rows.clear()
        observed = np.isfinite(values)
        state = np.where(observed, ObservationState.OBSERVED, ObservationState.MISSING_OBSERVATION)
        return (EvidenceBatch(self.binding, grid, "weighted_tensor_reduction", "dimensionless" if self.anisotropy else "Å",
                              ((self.binding.key.run_id,),), values, state.astype(np.uint8), observed),)
