"""Whole-leaflet projected area and bonded eligible lipid populations."""

import json

import numpy as np

from ..contracts.outputs import EvidenceBatch, ObservationState
from ..core.membrane import leaflet_apl


def projected_area(box, axis):
    """Area in Å² of the periodic face spanned by the two lateral vectors."""
    first, second = np.delete(box, axis, axis=0)
    return float(np.linalg.norm(np.cross(first, second)))


def _periodic_upper(fractions):
    """Resolve two separated periodic bands, cutting first at the solvent gap."""
    wrapped = fractions % 1
    order = np.argsort(wrapped)
    z = wrapped[order]
    gaps = np.diff(z, append=z[0] + 1)
    rank = np.argsort(gaps)
    solvent, between = rank[-1], rank[-2]
    if np.isclose(gaps[solvent], gaps[between]) or np.isclose(gaps[between], gaps[rank[-3]]):
        return None
    # Increasing normal from the solvent gap is lower -> upper. Each
    # cluster must contain two markers and the band centers must be less than half a cell apart.
    lower_count = (between - solvent) % len(z)
    if not 2 <= lower_count <= len(z) - 2:
        return None
    ordered = np.roll(order, -(solvent + 1))
    unwrapped = (wrapped[ordered] - wrapped[ordered[0]]) % 1
    if unwrapped[lower_count:].mean() - unwrapped[:lower_count].mean() >= .5:
        return None
    upper = np.zeros(len(z), dtype=bool)
    upper[ordered[lower_count:]] = True
    return upper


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
