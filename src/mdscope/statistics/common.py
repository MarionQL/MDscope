"""Deterministic moving-block draws for the saved scalar slice."""

import hashlib
import json

import numpy as np


def selected_rng(seed, *identity):
    """Use the validated identity-keyed seed recipe from the historical engine."""
    payload = json.dumps([seed, *identity], separators=(",", ":"), ensure_ascii=True)
    entropy = int.from_bytes(hashlib.blake2b(payload.encode(), digest_size=8).digest(), "little")
    return np.random.default_rng(entropy)


def temporal_support(times, values, policy):
    """Initial positive-lag autocorrelation sequence of the framewise estimate."""
    if len(values) < 2 or not np.isfinite(values).all():
        return 0, None
    steps = np.diff(times)
    if not np.allclose(steps, steps[0], rtol=1e-5, atol=1e-8):
        return 0, None
    if np.ptp(values) == 0:
        return policy.block_frames or 2, float(len(values))
    centered = values - values.mean()
    power = np.abs(np.fft.rfft(centered, n=2 * len(centered))) ** 2
    correlation = np.fft.irfft(power)[:len(centered)]
    if correlation[0] == 0:
        g = 1.
    else:
        lags = correlation[1:] / correlation[0]
        stop = np.flatnonzero(lags <= 0)
        g = 1. + 2. * lags[:stop[0] if stop.size else len(lags)].sum()
    block = policy.block_frames or int(np.ceil(2 * g))
    return block, float(len(values) / g)


def moving_blocks(n, block, rng):
    """Return contiguous block boundaries for exactly n sampled positions."""
    full, tail = divmod(n, block)
    starts = rng.integers(0, n - block + 1, size=full)
    stops = starts + block
    if tail:
        start = rng.integers(0, n - tail + 1)
        starts = np.r_[starts, start]
        stops = np.r_[stops, start + tail]
    return starts, stops


def moving_block_mean(prefix, block, rng):
    """Mean of a complete supported series resampled in moving blocks."""
    n = len(prefix) - 1
    starts, stops = moving_blocks(n, block, rng)
    return float(np.sum(prefix[stops] - prefix[starts]) / n)


def hierarchical_mean(size, rng, sample_replica, *, reducer=np.mean):
    """Resample replica occurrences, giving each its own temporal draw."""
    chosen = rng.integers(size, size=size)
    return float(reducer([sample_replica(index) for index in chosen]))


def interval(draws):
    return tuple(float(x) for x in np.quantile(draws, [0.025, 0.975], method="linear"))
