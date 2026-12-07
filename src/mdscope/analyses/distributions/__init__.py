"""Bounded evidence accumulation shared by Cartesian and radial observers."""

import json
from math import prod

import numpy as np

from ...contracts.measurements import profile_axes, profile_criteria_bytes
from ...contracts.outputs import EvidenceBatch, ObservationState


class ProfileBuffer:
    """Keep one run's frame roles and support until the canonical flush."""

    coordinate_role = "source"

    def __init__(self, request, binding):
        self.keys = (request.key,)
        self.binding = binding
        self.budget = json.loads(dict(request.resources)["budget_bytes"])
        criteria = dict(request.criterion_values)
        self.grid_bytes = profile_criteria_bytes(request.criterion_values)
        self.require_space(0, "grid setup")
        self.options = {key: json.loads(value) for key, value in criteria.items()}
        edges = self.options.pop("edges_A")
        self.axes = profile_axes(edges)
        self.edges = tuple(np.asarray(axis) for axis in edges)
        self.cells = prod(map(len, self.axes))
        self.rows = []

    def require_space(self, charge, phase):
        available = self.budget * 3 // 4
        needed = self.grid_bytes + charge + 8192
        if needed > available:
            raise ValueError(f"{self.keys[0].run_id}: {phase} needs {needed} bytes of a {available} byte "
                             "scratch share. Raise budget_bytes or narrow the grid or selections")

    def prepare(self, groups, roles, stripe_bytes):
        self.groups, self.roles = groups, roles
        cells = self.cells * len(groups)
        # Retained values and states, stacked roles and support masks, and frame/list headers.
        per_frame = 24 * (len(roles) + 1) * cells + 1024
        self.limit = min(max(0, self.budget // 4 - 8192) // per_frame,
                         stripe_bytes // (10 * self.cells * len(roles)))
        if self.limit < 1:
            raise ValueError(f"{self.keys[0].run_id}: one profile frame exceeds the retained or evidence stripe "
                             "budget. Raise budget_bytes or use fewer bins")
        self.shape = (len(groups), *map(len, self.axes))

    def reserve_row(self):
        if len(self.rows) >= self.limit:
            raise ValueError(f"{self.keys[0].run_id}: profile retention would exceed budget. "
                             f"Lower chunk_frames to at most {self.limit} or use fewer bins")
        return np.zeros((len(self.roles) + 1, *self.shape))

    def flush(self, grid):
        """Return dense time-first role stripes over the exact ordered physical bins."""
        stacked = np.stack(self.rows)
        self.rows.clear()
        state = stacked[:, -1].astype(np.uint8)
        eligible = state == ObservationState.OBSERVED
        return tuple(EvidenceBatch(self.binding, grid, role, unit, self.groups,
                                   stacked[:, index].astype(dtype, copy=False), state, eligible,
                                   intrinsic_axes=self.axes)
                     for index, (role, unit, dtype) in enumerate(self.roles))


def orthorhombic_lengths(box):
    """Positive axis-aligned Cartesian periods, allowing roundoff in right angles."""
    if box is None or not np.isfinite(box).all():
        return None
    lengths = np.diag(box)
    if np.any(lengths <= 0) or np.any(np.abs(box - np.diag(lengths)) > lengths.max() * 1e-7):
        return None
    return lengths
