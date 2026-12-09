"""Independent denominators and joint moving-block draws for saved state evidence."""

import numpy as np
import pytest

from mdscope.config.runs import measurement_requests
from mdscope.contracts.outputs import EvidenceBatch, EvidenceBinding, FrameGrid, ObservationState
from mdscope.contracts.statistics import InferencePolicy, ReplicaSource, SystemDefinition
from mdscope.core.evidence_io import write_evidence
from mdscope.statistics.dispatch import infer_configured

SYSTEMS = (("fixture", "A"), ("fixture", "B"))
POLICY = InferencePolicy(draws=64, block_frames=2, min_effective=2, min_blocks=2)


def saved_states(root, request, role, unit, replica, groups, values, observed):
    values = np.asarray(values)
    observed = np.broadcast_to(observed, values.shape)
    binding = EvidenceBinding(request.key, "a" * 64, "b" * 64, "c" * 64, False, request.grouping)
    count = len(values)
    grid = FrameGrid(replica, np.arange(count), np.arange(count), np.arange(count, dtype=float),
                     np.ones(count, bool), "d" * 64, "source", "trajectory")
    state = np.where(observed, ObservationState.OBSERVED, ObservationState.MISSING_OBSERVATION).astype("uint8")
    root = root / "-".join(replica)
    write_evidence(root, (EvidenceBatch(binding, grid, role, unit, groups, values, state, observed),),
                   request, encoding="npy")
    return ReplicaSource(root, binding, SystemDefinition((("target", 1),), "fixture", replica[1]))


def test_conformational_occupancy_joint_draws_and_valid_zero(tmp_path):
    request, = measurement_requests({"analyses": {"geometry": {"runs": {"angle": {
        "estimator": "conformational_categories", "sites": [f"index {i}" for i in range(4)],
        "bins": [["negative", -180, 0], ["positive", 0, 90], ["never", 90, 180]],
    }}}}})
    groups = tuple(("angle", category) for category in ("negative", "positive", "never"))
    sources = {}
    for system, locations in zip(SYSTEMS, ((2, 3), (5, 6))):
        for index, location in enumerate(locations):
            replica = (*system, str(index))
            negative = np.tile(np.arange(8) < location, 4)
            values = np.column_stack((negative, ~negative, np.zeros_like(negative))).astype(float)
            sources[replica] = saved_states(tmp_path, request, "eligible_state", "indicator", replica, groups,
                                           values, True)
    by_key = {request.key: sources}
    rows = list(infer_configured(request, by_key, POLICY, contrast=SYSTEMS))
    contrasts = {row.group[-1]: row for row in rows if row.record_kind == "contrast"}
    assert contrasts["negative"].value == pytest.approx(3 / 8)
    assert contrasts["positive"].value == pytest.approx(-3 / 8)
    assert contrasts["never"].value == 0
    assert contrasts["never"].observation_status == ObservationState.OBSERVED
    low, high = contrasts["negative"].confidence_interval
    assert contrasts["positive"].confidence_interval == pytest.approx((-high, -low))
    reversed_ = list(infer_configured(request, by_key, POLICY, contrast=SYSTEMS[::-1]))
    for row in (r for r in reversed_ if r.record_kind == "contrast"):
        previous = contrasts[row.group[-1]]
        assert row.value == -previous.value
        assert row.confidence_interval == tuple(-bound for bound in previous.confidence_interval[::-1])


    # A missing observation leaves the valid-frame denominator. Scientific zero
    # is still observed in the unvisited bin. Incomplete cadence precludes CIs.
    replica = (*SYSTEMS[0], "partial")
    finite = np.ones((8, 1), bool)
    finite[:2] = False
    negative = np.arange(8) < 4
    values = np.column_stack((negative, ~negative, np.zeros_like(negative))).astype(float)
    source = saved_states(tmp_path, request, "eligible_state", "indicator", replica, groups, values, finite)
    rows = list(infer_configured(request, {request.key: {replica: source}}, POLICY))
    negative, = (row for row in rows if row.group[-1] == "negative" and row.record_kind == "replica")
    assert negative.value == pytest.approx(2 / 6)
    assert negative.eligible_count == 6 and negative.confidence_interval is None

    values[0, :] = 0
    replica = (*SYSTEMS[0], "invalid")
    source = saved_states(tmp_path, request, "eligible_state", "indicator", replica, groups, values, True)
    with pytest.raises(ValueError, match="exactly one configured state bin"):
        list(infer_configured(request, {request.key: {replica: source}}, POLICY))
