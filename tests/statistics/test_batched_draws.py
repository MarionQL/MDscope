"""Batched bootstrap draws equal the same ordinals drawn one at a time, bit for bit."""
import tracemalloc

import numpy as np
import pytest

from mdscope.statistics import scalar
from mdscope.statistics.bootstrap import BATCH, draw_batch
from mdscope.statistics.circular import circular_mean, wrap_degrees
from mdscope.statistics.common import draw_rng, moving_blocks, ratio_of_sums

from tests.resampling_oracle import hierarchical_mean, moving_block_mean

KEY = 0x1234567890ABCDEF1234567890ABCDEF


def _correlation(rows):
    return np.corrcoef(rows.T)[0, 1]


def _series(kind, n, seed=0):
    """``(prefix, circular, nonlinear)`` as ``infer_scalar`` prepares them."""
    rng = np.random.default_rng(seed)
    if kind == "mean":
        return np.r_[0., np.cumsum(rng.normal(3, 1, n))], False, None
    if kind == "circular":
        return np.r_[0., np.cumsum(np.exp(1j * np.deg2rad(rng.normal(175, 20, n))))], True, None
    rows = np.column_stack([rng.normal(3, 1, n), rng.integers(0, 2, n).astype(float)])
    if kind == "sparse ratio":  # most resamples have no denominator
        rows[1:, 1] = 0
    return rows, False, _correlation if kind == "correlation" else ratio_of_sums


def _one(prefix, block, rng, circular, nonlinear):
    if nonlinear is not None:
        return float(nonlinear(np.concatenate([prefix[i:j] for i, j in zip(*moving_blocks(len(prefix), block, rng))])))
    if not circular:
        return moving_block_mean(prefix, block, rng)
    starts, stops = moving_blocks(len(prefix) - 1, block, rng)
    z = np.sum(prefix[stops] - prefix[starts]) / (len(prefix) - 1)
    return float(wrap_degrees(np.angle(z, deg=True))) if abs(z) > 1e-12 else np.nan


KINDS = ("mean", "circular", "ratio", "sparse ratio", "correlation")


@pytest.mark.parametrize("kind", KINDS)
@pytest.mark.parametrize("n, block", [(59, 2), (60, 5), (61, 7), (900, 13), (900, 1)])
@pytest.mark.parametrize("gather", [1, 1000, scalar._GATHER])
def test_replica_draws_equal_single_draws(monkeypatch, kind, n, block, gather):
    monkeypatch.setattr(scalar, "_GATHER", gather)
    prefix, circular, nonlinear = _series(kind, n)
    ordinals = np.r_[np.arange(40), 5000, 2 ** 40]
    expected = [_one(prefix, block, draw_rng(KEY, int(o)), circular, nonlinear) for o in ordinals]
    np.testing.assert_array_equal(scalar._draw_means(prefix, block, KEY, ordinals, circular, nonlinear), expected)
    assert np.isnan(expected).any() == (kind == "sparse ratio")


@pytest.mark.parametrize("kind", KINDS)
def test_system_draws_equal_single_draws(kind):
    sizes = ((59, 2), (60, 5), (83, 7))  # replicas differ in length and block
    replicas = [_series(kind, n, seed) for seed, (n, _) in enumerate(sizes)]
    _, circular, nonlinear = replicas[0]
    resampled = [(prefix, block) for (prefix, _, _), (_, block) in zip(replicas, sizes)]
    temporal = {(occurrence, index): KEY + 1 + 3 * occurrence + index for occurrence in range(3) for index in range(3)}

    def single(ordinal):
        return hierarchical_mean(3, draw_rng(KEY, ordinal), lambda occurrence, index: _one(
            *resampled[index], draw_rng(temporal[occurrence, index], ordinal), circular, nonlinear),
            reducer=circular_mean if circular else np.mean)

    ordinals = np.arange(30, 130)
    np.testing.assert_array_equal(
        scalar._system_draws(resampled, KEY, temporal, ordinals, circular, nonlinear),
        [single(int(ordinal)) for ordinal in ordinals])


def test_draws_are_requested_in_bounded_batches():
    sizes = []

    def draw(ordinals):
        sizes.append(len(ordinals))
        return ordinals.astype(float)

    np.testing.assert_array_equal(draw_batch(draw, 7, 7 + 2 * BATCH + 1), np.arange(7, 8 + 2 * BATCH))
    assert sizes == [BATCH, BATCH, 1]


@pytest.mark.parametrize("kind", ["mean", "ratio"])
def test_batch_scratch_does_not_grow_with_the_draws(kind):
    prefix, circular, nonlinear = _series(kind, 2000)
    tracemalloc.start()
    try:
        scalar._draw_means(prefix, 2, KEY, np.arange(BATCH), circular, nonlinear)
        peak = tracemalloc.get_traced_memory()[1]
    finally:
        tracemalloc.stop()
    assert peak < 1 << 20
