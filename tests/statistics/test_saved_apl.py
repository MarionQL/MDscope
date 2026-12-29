"""Independent frame-first and equal-replica references from bc10d53."""

from dataclasses import replace

import numpy as np
import pytest

from mdscope.config.runs import measurement_requests
from mdscope.contracts.outputs import EvidenceBatch, EvidenceBinding, FrameGrid, ObservationState
from mdscope.contracts.statistics import InferencePolicy, ReplicaSource, SystemDefinition
from mdscope.core.evidence_io import write_evidence
from tests.system_definitions import census_definition
from mdscope.statistics.dispatch import infer_measurement

REQUEST, = measurement_requests({"analyses": {"membrane": {"area_per_lipid": {"default": {"anchors": "name P"}}}}})
SYSTEMS = ("A", "B")
# time ps, area Å², upper count
ROWS = (
    ((0, 9000, 100), (1, 4000, 100), (2, 6000, 150), (3, 8000, 100), (4, 4000, 50), (5, 9000, 100)),
    ((0.5, 6000, 100), (2.5, 6000, 0), (4.5, 6000, 50)),
    ((0.5, 8000, 100), (1.5, 5000, 50), (2.5, 6000, 60), (3.5, 6000, 50), (4.5, 8000, 80)),
)


def saved_replica(tmp_path, system, number, rows, selected=180):
    replica = (system, str(number))
    root = tmp_path / f"{system}-{number}"
    identity = f"{number:064x}"
    binding = EvidenceBinding(REQUEST.key, identity, identity, identity, True, ("leaflet",), (("lipid", 180),),
                              (("lipid", selected),))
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
    return replica, ReplicaSource(root, binding, census_definition((("lipid", 180),)))


def test_physical_window_and_frame_first_scalar(tmp_path):
    saved = dict(saved_replica(tmp_path, system, number, rows) for system, number, rows in
                 zip((SYSTEMS[0], SYSTEMS[0], SYSTEMS[1]), (1, 2, 1), ROWS))
    upper = [r for r in infer_measurement(REQUEST, saved, contrasts=(SYSTEMS,)) if r.group == ("upper",)]
    assert [r.value for r in upper] == [60, 90, 100, 75, 100, 25]
    assert [r.eligible_count for r in upper[:3]] == [4, 2, 5]
    assert [r.sample_windows_ps for r in upper[:3]] == [((1, 4),), ((.5, 4.5),), ((.5, 4.5),)]
    assert all(r.confidence_interval is None for r in upper)
    key = (SYSTEMS[0], "2")
    # Equal counts but another molecular signature: a different molecule type, refused.
    other = tuple((name, n, "f" * 64) for name, n, _ in saved[key].system.census)
    saved[key] = replace(saved[key], system=replace(saved[key].system, census=other))
    with pytest.raises(ValueError, match="Incompatible scientific replica definitions"):
        list(infer_measurement(REQUEST, saved, contrasts=(SYSTEMS,)))


def test_hierarchical_bootstrap_is_deterministic_and_reverses_direct_interval(tmp_path):
    saved = dict(saved_replica(tmp_path, system, j, [
        (i + .5 * side, (70 + 10 * side + 3 * j + (i % 2) * (side + 2)) * 100, 100)
        for i in range(48)
    ]) for side, system in enumerate(SYSTEMS) for j in (1, 2))
    policy = InferencePolicy(seed=42, block_frames=2)
    forward = list(infer_measurement(REQUEST, saved, policy, contrasts=(SYSTEMS,)))
    reverse = list(infer_measurement(REQUEST, dict(reversed(tuple(saved.items()))), policy,
                                     contrasts=(SYSTEMS[::-1],)))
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


def test_fixed_hierarchical_reference_draws_and_intervals():
    from mdscope.statistics.common import interval, moving_blocks

    from tests.resampling_oracle import hierarchical_mean

    # Complete bc10d53 fixture, including repeated occurrences and valid
    # shortened tails. A2's missing frame stays in the prescribed grid.
    a = (np.array([40., 40., 80., 80.]), np.array([60., np.nan, 120.]))
    b = np.array([80., 100., 100., 120., 100.])
    draws = (
        (((0, (0, 0)), (0, (0, 0))), (0, 0, 0)),
        (((0, (2, 2)), (1, (1, 2))), (2, 2, 3)),
        (((1, (0, 0)), (1, (1, 2))), (1, 1, 4)),
        (((0, (0, 2)), (1, (0, 2))), (3, 3, 4)),
    )

    class Prescribed:
        def __init__(self, numbers):
            self.numbers = iter(numbers)

        def integers(self, low, high=None, size=None):
            high, low = (low, 0) if high is None else (high, low)
            draw = next(self.numbers)
            assert np.all((low <= np.asarray(draw)) & (np.asarray(draw) < high))
            assert size is None or len(draw) == size
            return draw if size is None else np.asarray(draw)

    def sampled(values, rng):
        starts, stops = moving_blocks(len(values), 2, rng)
        return np.nanmean(np.concatenate([values[i:j] for i, j in zip(starts, stops)]))

    direct = []
    for occurrences, b_starts in draws:
        script = [tuple(index for index, _ in occurrences)]
        for index, starts in occurrences:
            script.append(starts[:len(a[index]) // 2])
            if len(a[index]) % 2:
                script.append(starts[-1])
        rng = Prescribed(script)
        a_draw = hierarchical_mean(2, rng, lambda _, index: sampled(a[index], rng))
        direct.append(sampled(b, Prescribed([b_starts[:2], b_starts[2]])) - a_draw)
    assert direct == [48, 12, 10, 33]
    assert interval(direct) == pytest.approx((10.15, 46.875))
    assert interval(-np.array(direct)) == pytest.approx((-46.875, -10.15))


def test_scalar_engine_reuses_summary_without_apl_evidence():
    from mdscope.contracts.measurements import MeasurementKey
    from mdscope.contracts.outputs import PhysicalWindow
    from mdscope.statistics.scalar import infer_scalar

    times = np.array([0., 1., 3.])
    state = np.zeros(3, dtype=np.uint8)
    rows = [((SYSTEMS[0], "1"), times, np.array([2., 3., 4.]), state, "grid-1", "fixture-1"),
            ((SYSTEMS[0], "2"), times, np.array([1., 2., 3.]), state, "grid-2", "fixture-2")]
    records = list(infer_scalar(MeasurementKey("synthetic", "default", "fixture"), ("group",),
                                 "Å", PhysicalWindow(0, 3), rows, InferencePolicy(), "fixture"))
    assert [row.value for row in records] == [3., 2., 2.5]
    assert all(row.uncertainty_status == "unsupported" for row in records)


def test_declared_systems_must_match_bound_populations(tmp_path):
    saved = dict(saved_replica(tmp_path, SYSTEMS[0], number, ROWS[0]) for number in (1, 2))
    declared = {key: replace(value, system=census_definition((("lipid", 181),)))
                for key, value in saved.items()}
    with pytest.raises(ValueError, match="attested topology census differs from the bound molecular population"):
        list(infer_measurement(REQUEST, declared))
    # Equal declarations cannot hide replicas that bound different selected populations.
    key, value = saved_replica(tmp_path / "other", SYSTEMS[0], 2, ROWS[0], selected=179)
    with pytest.raises(ValueError, match="Bound molecular populations differ between replicas"):
        list(infer_measurement(REQUEST, {**saved, key: value}))
    # A census entry is a nonnegative count with a signature exactly when molecules are present.
    for census in ((("lipid", -1, None),), (("lipid", 0, "f" * 64),), (("lipid", 2, None),),
                   (("lipid", 2, "f" * 64), ("lipid", 3, "e" * 64))):
        with pytest.raises(ValueError, match="molecular census of unique species"):
            SystemDefinition(census, ("names",))
    assert census_definition({"lipid": 0}).counts() == {"lipid": 0}
