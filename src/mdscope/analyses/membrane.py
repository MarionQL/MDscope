"""Whole-leaflet projected area and bonded eligible lipid populations."""

import json

import numpy as np

from ..contracts.outputs import EvidenceBatch, ObservationState


def projected_area(box, axis):
    """Area in Å² of the periodic face spanned by the two lateral vectors."""
    first, second = np.delete(box, axis, axis=0)
    return float(np.linalg.norm(np.cross(first, second)))


def leaflet_apl(area_A2, eligible_counts):
    """Return framewise Å²/lipid and explicit support for the two leaflets."""
    positive = eligible_counts > 0
    values = np.divide(area_A2, eligible_counts, where=positive,
                       out=np.full(eligible_counts.shape, np.nan))
    state = np.where(positive, ObservationState.OBSERVED, ObservationState.INVALID_DENOMINATOR)
    return values, state.astype(np.uint8)


def _periodic_upper(fractions):
    """Classify circular height clusters and orient them across the shorter gap."""
    angle = 2 * np.pi * (fractions % 1)
    unit = np.column_stack((np.cos(angle), np.sin(angle)))
    centers = np.stack((unit[0], unit[np.argmin(unit @ unit[0])]))
    # Adapted from the circular partition in historical core/lipid_geometry.py.
    for _ in range(30):
        side = np.argmax(unit @ centers.T, axis=1)
        if np.any(np.bincount(side, minlength=2) < 2):
            return None
        fresh = np.stack([unit[side == label].mean(axis=0) for label in (0, 1)])
        norms = np.linalg.norm(fresh, axis=1)
        if np.any(norms < 1e-8):
            return None
        fresh /= norms[:, None]
        if np.allclose(fresh, centers, rtol=0, atol=1e-7):
            angles = np.arctan2(fresh[:, 1], fresh[:, 0])
            delta = (angles[1] - angles[0] + np.pi) % (2 * np.pi) - np.pi
            if np.isclose(abs(delta), np.pi) or np.isclose(delta, 0):
                return None
            return side == (1 if delta > 0 else 0)
        centers = fresh
    return None


class WholeLeafletAPL:
    """Save projected cell area and eligible bonded lipid counts each frame.

    The bound marker population resolves both leaflets. Eligible markers are
    the configured headgroup subset of that population. Membership is
    evaluated each frame along the fractional coordinate normal to the face.
    """

    coordinate_role = "source"

    def __init__(self, request, binding, bound, anchors):
        self.keys = (request.key,)
        self.binding = binding
        self.axis = ("x", "y", "z").index(json.loads(dict(request.criterion_values)["axis"]))
        self.anchors = anchors
        selected = bound.selections[0].atom_indices
        if not binding.bonded_population_bound or np.setdiff1d(selected, anchors).size:
            raise ValueError("APL headgroups must be bound one-per-lipid anchors")
        self.eligible = np.isin(anchors, selected)
        self.rows = []

    def update(self, frame):
        """Collect one row on the shared periodic source frame."""
        cell = frame.box
        row = None
        if frame.valid and cell is not None and self.anchors.size >= 4 and np.isfinite(cell).all():
            if np.linalg.det(cell) > 0:
                normal = np.linalg.inv(cell)[:, self.axis]
                upper = _periodic_upper(frame.positions[self.anchors] @ normal)
                if upper is not None:
                    count = int(np.count_nonzero(upper & self.eligible))
                    row = (projected_area(cell, self.axis), int(self.eligible.sum()) - count, count)
        self.rows.append(row)

    def flush(self, grid):
        """Transfer raw role evidence and reset this chunk's accumulator."""
        area = np.zeros((len(self.rows), 2))
        counts = np.zeros_like(area, dtype=np.int64)
        state = np.full(area.shape, ObservationState.MISSING_OBSERVATION, dtype=np.uint8)
        for index, row in enumerate(self.rows):
            if row is not None:
                area[index] = row[0]
                counts[index] = row[1:]
                _, state[index] = leaflet_apl(row[0], counts[index])
        self.rows.clear()
        groups = (("lower",), ("upper",))
        eligible = state == ObservationState.OBSERVED
        return (EvidenceBatch(self.binding, grid, "projected_area", "Å²", groups, area, state, eligible),
                EvidenceBatch(self.binding, grid, "eligible_lipid_count", "lipids", groups, counts, state, eligible))
