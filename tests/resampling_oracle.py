"""One bootstrap draw at a time: the reference the batched draws of ``statistics.scalar`` must equal exactly."""

import numpy as np

from mdscope.statistics.common import moving_blocks


def moving_block_mean(prefix, block, rng):
    """Mean of a complete supported series resampled in moving blocks."""
    n = len(prefix) - 1
    starts, stops = moving_blocks(n, block, rng)
    return float(np.sum(prefix[stops] - prefix[starts]) / n)


def hierarchical_mean(size, rng, sample_replica, *, reducer=np.mean):
    """Resample replica occurrences; ``sample_replica(occurrence, index)`` draws each one temporally."""
    chosen = rng.integers(size, size=size)
    return float(reducer([sample_replica(occurrence, int(index)) for occurrence, index in enumerate(chosen)]))
