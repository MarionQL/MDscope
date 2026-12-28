"""Scheduled Monte Carlo checks of conditional bootstrap quantiles."""

from functools import lru_cache

import numpy as np

from ..contracts.statistics import ADAPTIVE_DRAW_CAP, BootstrapPrecision
from .common import interval

MIN_DRAWS = 2_000
LOOK_STEP = 1_000
STABLE_LOOKS = 2
BATCH = 512  # ordinals per batch: bounds its scratch without changing any draw
RELATIVE_TOLERANCE = 0.10
ALGORITHM = "scheduled_binomial_endpoint_bands_v1"
_LOOKS = tuple(range(MIN_DRAWS, ADAPTIVE_DRAW_CAP, LOOK_STEP)) + (ADAPTIVE_DRAW_CAP,)
_QUANTILES = (0.025, 0.975)
# Two tails for each of the two endpoints at every possible look.
_TAIL = 0.05 / (2 * len(_QUANTILES) * len(_LOOKS))


def draw_batch(draw, start, stop):
    """Draws ``start`` to ``stop``; ``draw(ordinals)`` computes at most ``BATCH`` of them at a time."""
    return np.concatenate([draw(np.arange(first, min(first + BATCH, stop))) for first in range(start, stop, BATCH)])


def cached_batches(sample, capacity, *, shape=(), dtype=float):
    """Reuse a deterministic prefix when multiple intervals consume the same draws."""
    values = np.empty((capacity, *shape), dtype=dtype)
    filled = 0

    def batch(start, stop):
        nonlocal filled
        if stop > filled:
            values[filled:stop] = sample(filled, stop)
            filled = stop
        return values[start:stop]

    return batch


@lru_cache(maxsize=len(_LOOKS))
def _endpoint_ranks(n):
    from scipy.stats import binom

    # Invert binomial tails into zero-based ranks. The bounds are conservative for ties.
    return (binom.ppf(_TAIL, n, _QUANTILES).astype(int) - 1,
            binom.isf(_TAIL, n, _QUANTILES).astype(int))


def _errors(draws, bounds):
    low, high = _endpoint_ranks(len(draws))
    if min(low) < 0 or max(high) >= len(draws):
        return None
    ranked = np.partition(draws, np.r_[low, high])
    return tuple(map(float, np.maximum(bounds - ranked[low], ranked[high] - bounds)))


def adaptive_interval(sample, offsets):
    """Return percentile bounds and a receipt for one result's two endpoints."""
    draws = np.empty(ADAPTIVE_DRAW_CAP)
    previous, stable, tolerance = 0, 0, None
    for count in _LOOKS:
        draws[previous:count] = sample(previous, count)
        eligible = offsets(draws[:count])
        if eligible is None:
            return None, BootstrapPrecision(ALGORITHM, "unsupported", count, ADAPTIVE_DRAW_CAP, tolerance)
        bounds = interval(eligible)
        if not np.isfinite(bounds).all():
            return None, BootstrapPrecision(ALGORITHM, "unsupported", count, ADAPTIVE_DRAW_CAP, tolerance)
        if tolerance is None:
            tolerance = RELATIVE_TOLERANCE * bounds[1] - RELATIVE_TOLERANCE * bounds[0]
        errors = _errors(eligible, bounds)
        stable = stable + 1 if errors is not None and max(errors) <= tolerance else 0
        if stable == STABLE_LOOKS:
            return bounds, BootstrapPrecision(ALGORITHM, "converged", count, ADAPTIVE_DRAW_CAP, tolerance, errors)
        previous = count
    return bounds, BootstrapPrecision(ALGORITHM, "cap_reached", count, ADAPTIVE_DRAW_CAP, tolerance, errors)
