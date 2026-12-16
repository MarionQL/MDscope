"""Bounded evidence accumulation shared by Cartesian and radial observers."""

import json
from math import prod

import numpy as np

from ...contracts.measurements import profile_axes, profile_criteria_bytes
from ...contracts.outputs import EvidenceBatch, ObservationState


_NARROW = "Run with more memory, or narrow the grid or selections."


class ProfileBuffer:
    """Keep one run's frame roles and support until the stream flushes them.

    The run's grid is held for the whole stream (``allowance.reserve``); each
    construction phase and each frame's histogram work is one transient
    batch (``allowance.require_batch``). Retained rows are sized by
    ``frame_bytes`` together with every other sized observer, and flushed
    whenever they would outgrow the allowance. ``stripe_frames`` is the
    evidence format's limit on frames per stored stripe, independent of
    memory.
    """

    coordinate_role = "source"

    def __init__(self, request, binding, allowance):
        self.keys = (request.key,)
        self.binding = binding
        self.allowance = allowance
        criteria = dict(request.criterion_values)
        allowance.reserve(f"{self.keys[0].run_id}: the profile grid", profile_criteria_bytes(request.criterion_values),
                          _NARROW)
        self.options = {key: json.loads(value) for key, value in criteria.items()}
        edges = self.options.pop("edges_A")
        self.axes = profile_axes(edges)
        self.edges = tuple(np.asarray(axis) for axis in edges)
        self.cells = prod(map(len, self.axes))
        self.rows = []

    def require_space(self, charge, phase):
        self.allowance.require_batch(f"{self.keys[0].run_id}: {phase}", charge + 8192, _NARROW)

    def prepare(self, groups, roles, stripe_bytes):
        self.groups, self.roles = groups, roles
        # Retained values and states, stacked roles and support masks, and frame/list headers.
        self.frame_bytes = 24 * (len(roles) + 1) * self.cells * len(groups) + 1024
        self.stripe_frames = stripe_bytes // (10 * self.cells * len(roles))
        if self.stripe_frames < 1:
            raise ValueError(f"{self.keys[0].run_id}: one profile frame exceeds the {stripe_bytes}-byte evidence "
                             "stripe. Use fewer bins")
        self.shape = (len(groups), *map(len, self.axes))

    def reserve_row(self):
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
