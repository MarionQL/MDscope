"""Independent frame-first and equal-replica references from bc10d53."""

from dataclasses import replace

import numpy as np
import pytest

from mdscope.config.runs import measurement_requests
from mdscope.contracts.outputs import EvidenceBatch, EvidenceBinding, FrameGrid, ObservationState
from mdscope.contracts.statistics import InferencePolicy
from mdscope.core.evidence_io import write_evidence
from mdscope.statistics.dispatch import ReplicaEvidence, infer_measurement

REQUEST, = measurement_requests({"analyses": {"membrane": {"enabled": True, "headgroup_selection": "name P"}}})
SYSTEMS = (("project-a", "A"), ("project-b", "B"))
# time ps, area Å², upper count
ROWS = (
    ((0, 9000, 100), (1, 4000, 100), (2, 6000, 150), (3, 8000, 100), (4, 4000, 50), (5, 9000, 100)),
    ((0.5, 6000, 100), (2.5, 6000, 0), (4.5, 6000, 50)),
    ((0.5, 8000, 100), (1.5, 5000, 50), (2.5, 6000, 60), (3.5, 6000, 50), (4.5, 8000, 80)),
)


def saved_replica(tmp_path, system, number, rows):
    replica = (*system, str(number))
    root = tmp_path / f"{system[1]}-{number}"
    identity = f"{number:064x}"
    binding = EvidenceBinding(REQUEST.key, identity, identity, identity, True, ("leaflet",))
    data = np.asarray(rows, dtype=float)
    n = len(rows)
    grid = FrameGrid(replica, np.arange(n), np.arange(n), data[:, 0], np.ones(n, bool),
                     identity, "source", "trajectory")
    counts = np.column_stack((180 - data[:, 2], data[:, 2])).astype(np.int64)
    states = np.where(counts > 0, ObservationState.OBSERVED, ObservationState.INVALID_DENOMINATOR).astype(np.uint8)
    area = np.column_stack((data[:, 1], data[:, 1]))
    groups = (("lower",), ("upper",))
    write_evidence(root, (EvidenceBatch(binding, grid, role, unit, groups, values, states, states == 0)
                          for role, unit, values in (("projected_area", "Å²", area),
                                                     ("eligible_lipid_count", "lipids", counts))),
                   REQUEST, encoding="npy")
    return replica, ReplicaEvidence(root, binding, (("lipid", 180),), (("lipid", 180),), "fixture", system[1])


def test_physical_window_and_frame_first_scalar(tmp_path):
    saved = dict(saved_replica(tmp_path, system, number, rows) for system, number, rows in
                 zip((SYSTEMS[0], SYSTEMS[0], SYSTEMS[1]), (1, 2, 1), ROWS))
    upper = [r for r in infer_measurement(REQUEST, saved, contrast=SYSTEMS) if r.group == ("upper",)]
    assert [r.value for r in upper] == [60, 90, 100, 75, 100, 25]
    assert [r.eligible_count for r in upper[:3]] == [4, 2, 5]
    assert [r.sample_windows_ps for r in upper[:3]] == [((1, 4),), ((.5, 4.5),), ((.5, 4.5),)]
    assert all(r.confidence_interval is None for r in upper)
    key = (*SYSTEMS[0], "2")
    saved[key] = replace(saved[key], composition=(("lipid", 181),))
    with pytest.raises(ValueError, match="Incompatible scientific replica definitions"):
        list(infer_measurement(REQUEST, saved, contrast=SYSTEMS))


def test_hierarchical_bootstrap_is_deterministic_and_reverses_direct_interval(tmp_path):
    saved = dict(saved_replica(tmp_path, system, j, [
        (i + .5 * side, (70 + 10 * side + 3 * j + (i % 2) * (side + 2)) * 100, 100)
        for i in range(48)
    ]) for side, system in enumerate(SYSTEMS) for j in (1, 2))
    policy = InferencePolicy(seed=42, block_frames=2)
    forward = list(infer_measurement(REQUEST, saved, policy, contrast=SYSTEMS))
    reverse = list(infer_measurement(REQUEST, dict(reversed(tuple(saved.items()))), policy,
                                     contrast=SYSTEMS[::-1]))
    deltas = [row for row in forward if row.record_kind == "contrast"]
    flipped = [row for row in reverse if row.record_kind == "contrast"]
    for direct, inverse in zip(deltas, flipped):
        lo, hi = direct.confidence_interval
        assert inverse.value == -direct.value
        assert inverse.confidence_interval == (-hi, -lo)
        assert direct.bootstrap_draws == inverse.bootstrap_draws == 2000
        # A keeps times 1..47 and B keeps 0.5..46.5.
        expected = 10 + (3 * 23 - 2 * 24) / 47
        assert direct.value == pytest.approx(expected if direct.group == ("upper",) else expected * 1.25)
        assert direct.interval_method == "direct_hierarchical_moving_block"


def test_prescribed_moving_block_starts_preserve_tail_and_quantiles():
    from mdscope.statistics.common import interval, moving_block_mean

    class FixedStarts:
        def __init__(self, starts):
            self.starts = starts

        def integers(self, low, high, *, size):
            assert (low, high, size) == (0, 4, 3)
            return np.array(self.starts)

    # Adapt the explicit B draws from bc10d53. A is fixed at 75 for this
    # block arithmetic check; system resampling is exercised separately.
    prefix = np.r_[0, np.cumsum([80, 100, 100, 120, 100])]
    starts = ((0, 0, 0), (2, 2, 3), (1, 1, 3), (3, 3, 3))
    direct = [moving_block_mean(prefix, 2, FixedStarts(draw)) - 75 for draw in starts]
    assert direct == [13, 37, 29, 37]
    assert interval(direct) == pytest.approx((14.2, 37))
