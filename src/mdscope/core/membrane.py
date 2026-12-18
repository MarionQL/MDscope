"""Numerical reduction shared by APL evidence and inference."""

import numpy as np

from ..contracts.outputs import ObservationState


def leaflet_apl(area_A2, eligible_counts):
    """Return framewise Å²/lipid and explicit support for broadcastable frame and leaflet arrays."""
    positive = eligible_counts > 0
    values = np.divide(area_A2, eligible_counts, where=positive,
                       out=np.full(np.broadcast_shapes(np.shape(area_A2), eligible_counts.shape), np.nan))
    state = np.where(positive, ObservationState.OBSERVED, ObservationState.INVALID_DENOMINATOR)
    return values, state.astype(np.uint8)


