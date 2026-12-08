"""Independent oracles of the derived reducer kernels (#355 episodes, survival and RMST; #368 matched states)."""

import numpy as np
import pandas as pd
import pytest

from mdscope.analyses.derived import (
    EpisodeTable, GapPolicy, canonical_durations, extract_episodes, paired_correlation, regular_cadence,
    restricted_mean, state_conditioned_mean, survival_curve,
)
from mdscope.config.runs import measurement_requests
from mdscope.contracts.outputs import EvidenceBatch, EvidenceBinding, FrameGrid, ObservationState

OBSERVED, MISSING = ObservationState.OBSERVED, ObservationState.MISSING_OBSERVATION
PARENT, = measurement_requests({"analyses": {"contacts": {"runs": {"pairs": {
    "estimator": "contact_occupancy", "left": "name CA", "right": "name CA", "cutoff_A": 4.}}}}})
BINDING = EvidenceBinding(PARENT.key, "t" * 64, "g" * 64, "b" * 64, False, PARENT.grouping)


def _events(codes, step=2., valid=None, times=None):
    """One identity's dense presence column: 1 detected, 0 confirmed absence, -1 unknown coverage."""
    codes = np.asarray(codes)
    n = len(codes)
    times = np.arange(n) * step if times is None else np.asarray(times, float)
    grid = FrameGrid(("p", "X", "1"), np.arange(n), np.arange(n), times,
                     np.ones(n, bool) if valid is None else np.asarray(valid), "s" * 64, "source", "trajectory")
    state = np.where(codes < 0, MISSING, OBSERVED).astype(np.uint8)[:, None]
    values = np.ma.masked_array(np.maximum(codes, 0)[:, None], mask=codes[:, None] < 0)
    return EvidenceBatch(BINDING, grid, "pair_presence", "indicator", (("A", "B"),), values, state,
                         (codes >= 0)[:, None]), grid


def _table(codes, gap, step=2., times=None):
    events, grid = _events(codes, step, times=times)
    return extract_episodes(events, grid, gap_policy=GapPolicy(gap))


def _episodes(table):
    return [(int(a), int(b), float(d), bool(o), bool(c)) for a, b, d, o, c in zip(
        table.first, table.last, table.duration_ps, table.onset_observed, table.censored)]


# t = 0, 2, …, 22 ps.  Index:   0  1  2  3  4  5  6   7  8  9 10 11
HAND = [1, 1, 0, 1, 0, 0, 1, -1, 1, 1, 0, 1]


def test_hand_tallied_episodes_without_gap_tolerance():
    table = _table(HAND, 0)
    # (first, last, observed-span ps, onset observed, censored)
    assert _episodes(table) == [
        (0, 1, 2., False, False),  # Starts the window: onset unobserved (left-censored), never at risk.
        (3, 3, 0., True, False),   # One-frame episode ended by a confirmed absence: a failure at 0 ps.
        (6, 6, 0., True, True),    # Unknown coverage follows: censored, not ended and never bridged.
        (8, 9, 2., False, False),  # Preceded by unknown coverage: onset unobserved.
        (11, 11, 0., True, True),  # Ends with the window: censored.
    ]
    durations, censored = table.at_risk
    assert durations.tolist() == [0, 0, 0] and censored.tolist() == [False, True, True]
    assert isinstance(table, EpisodeTable) and table.group == ("A", "B") and table.evidence_receipt == "b" * 64


def test_gap_tolerance_bridges_confirmed_absence_but_never_unknown_coverage():
    assert _episodes(_table(HAND, 4)) == [
        (0, 3, 6., False, False),  # 1 → 3 is 4 ps apart: one episode across the absence at 2.
        (6, 6, 0., True, True),    # 6 → 8 crosses unknown coverage: never joined.
        (8, 11, 6., False, True),  # 9 → 11 joined; the window ends inside the episode.
    ]
    # The tolerance is the time between detections, inclusive; 3 → 6 (6 ps) is not joined at 4 ps.
    assert [e[:2] for e in _episodes(_table(HAND, 6))] == [(0, 6), (8, 11)]


def test_unknown_coverage_after_an_outlasting_absence_still_completes_the_episode():
    codes = [0, 1, 0, 0, 0, -1]
    # The absence runs from 2 ps (last detection) to 8 ps (last confirmed absence): 6 ps.
    assert _episodes(_table(codes, 2))[0] == (1, 1, 0., True, False)
    assert _episodes(_table(codes, 6))[0] == (1, 1, 0., True, True)
    # Detections never sampled have no episode; all-absent or all-unknown columns are empty.
    assert _table([0, 0, 0], 0).first.size == 0 and _table([-1, -1], 0).first.size == 0


def test_episode_inputs_are_validated():
    events, grid = _events([1, 0, 2])
    with pytest.raises(ValueError, match="binary presence"):
        extract_episodes(events, grid, gap_policy=GapPolicy())
    events, grid = _events([1, 0, 1])
    other = FrameGrid(grid.replica, grid.ordinals, grid.source_indices, grid.time_ps + 1, grid.valid,
                      grid.source_id, grid.coordinate_role, grid.box_provenance)
    with pytest.raises(ValueError, match="differ"):
        extract_episodes(events, other, gap_policy=GapPolicy())
    with pytest.raises(ValueError, match="increase strictly"):
        extract_episodes(*_events([1, 0, 1], step=0.), gap_policy=GapPolicy())
    for gap in (-1., float("nan"), float("inf"), "2"):
        with pytest.raises(ValueError, match="gap tolerance"):
            GapPolicy(gap)
    with pytest.raises(ValueError, match="observed-span"):
        GapPolicy(0., "interval_imputed")
    # An invalid grid frame is unknown coverage even with an observed state.
    events, grid = _events([0, 1, 0, 0], valid=[True, True, False, True])
    assert _episodes(extract_episodes(events, grid, gap_policy=GapPolicy()))[0] == (1, 1, 0., True, True)


def _curve_from(durations, censored, grid):
    n = len(durations)
    table = EpisodeTable(("A", "B"), np.arange(n), np.arange(n), np.zeros(n), np.asarray(durations, float),
                         np.ones(n, bool), np.asarray(censored, bool), GapPolicy(), "r")
    return survival_curve(table, np.asarray(grid, float))


def _kaplan_meier(durations, censored, t):
    """Product-limit estimator written from its definition, one time at a time."""
    survival = 1.
    for u in sorted(set(durations)):
        if u > t:
            break
        risk = sum(d >= u for d in durations)
        deaths = sum(d == u and not c for d, c in zip(durations, censored))
        survival *= 1 - deaths / risk
    return survival


def test_kaplan_meier_ties_apply_failures_against_the_pre_time_risk_set():
    durations, censored = [2, 2, 2, 4, 5], [False, True, False, False, True]
    curve = _curve_from(durations, censored, [0, 1, 2, 3, 4, 5, 6])
    assert curve.knots.tolist() == [2, 4, 5]
    assert curve.at_risk.tolist() == [5, 2, 1] and curve.events.tolist() == [2, 1, 0]
    assert curve.censored.tolist() == [1, 0, 1]
    np.testing.assert_allclose(curve.survival, [.6, .3, .3])
    # Nothing beyond the largest observed duration (5 ps) without a zero survival.
    np.testing.assert_allclose(curve.values[:6], [1, 1, .6, .6, .3, .3])
    assert np.isnan(curve.values[6]) and curve.supported_through_ps == 5 and not curve.reaches_zero
    assert curve.risk_at.tolist() == [5, 5, 5, 2, 2, 1, 0]
    assert curve.events_through.tolist() == [0, 0, 2, 2, 3, 3, 3]
    assert curve.censored_through.tolist() == [0, 0, 1, 1, 1, 2, 2]
    for t in range(6):
        assert curve.values[t] == pytest.approx(_kaplan_meier(durations, censored, t))
    assert restricted_mean(curve, 5.) == pytest.approx(1 * 2 + .6 * 2 + .3 * 1)
    assert restricted_mean(curve, 5.5) is None


def test_blueprint_example_and_exact_step_integral():
    # Two at risk; one event at 2 ps and one censor at 4 ps.
    curve = _curve_from([2, 4], [False, True], [0, 1, 2, 3, 4])
    np.testing.assert_allclose(curve.values, [1, 1, .5, .5, .5])
    assert restricted_mean(curve, 4.) == pytest.approx(3.)
    assert restricted_mean(curve, 3.) == pytest.approx(2 + .5)
    assert restricted_mean(curve, 4.5) is None  # Beyond support: no extrapolation.
    # A curve that reaches zero is supported at every horizon; zero-span failures act at 0.
    zero = _curve_from([0, 0, 3], [False, False, False], [0, 2, 10])
    np.testing.assert_allclose(zero.values, [1 / 3, 1 / 3, 0])
    assert zero.reaches_zero and restricted_mean(zero, 10.) == pytest.approx(3 / 3)
    # Random curves against a fine Riemann sum of the definition.
    rng = np.random.default_rng(4)
    for _ in range(20):
        durations = rng.integers(0, 8, size=12).astype(float) * .5
        censored = rng.random(12) < .3
        horizon = float(durations.max())
        curve = _curve_from(durations, censored, [0.])
        t = np.arange(400000) * horizon / 400000
        riemann = np.mean([_kaplan_meier(durations, censored, x) for x in t[::1000]]) * horizon
        assert restricted_mean(curve, horizon) == pytest.approx(riemann, abs=horizon / 400 + 1e-9)
    with pytest.raises(ValueError, match="horizon"):
        restricted_mean(curve, 0.)
    with pytest.raises(ValueError, match="increasing grid"):
        _curve_from([1.], [False], [2., 1.])
    empty = _curve_from([], [], [0., 1.])
    assert not empty.supports(1.) and np.isnan(empty.values).all() and restricted_mean(empty, 1.) is None


def test_historical_product_limit_oracles_with_unobserved_onsets():
    # Adapted from tests/observables/test_solvation_postprocess.py at 3d98d42: a left-censored
    # (unknown-origin) episode never enters the risk set, whatever its duration.
    table = EpisodeTable(("A", "B"), np.arange(4), np.arange(4), np.zeros(4), np.array([1., 2, 3, 99]),
                         np.array([True, True, True, False]), np.array([False, True, False, False]), GapPolicy(), "r")
    curve = survival_curve(table, np.array([0.]))
    np.testing.assert_allclose(curve.survival, [2 / 3, 2 / 3, 0])
    assert curve.at_risk.tolist() == [3, 2, 1] and curve.censored.tolist() == [0, 1, 0]
    durations = np.array([1., 1, 2, 2, 3, 99])
    table = EpisodeTable(("A", "B"), np.arange(6), np.arange(6), np.zeros(6), durations,
                         np.array([True] * 5 + [False]), np.array([False, True, False, False, True, False]),
                         GapPolicy(), "r")
    curve = survival_curve(table, np.array([0.]))
    assert curve.at_risk.tolist() == [5, 3, 1] and curve.events.tolist() == [1, 2, 0]
    assert curve.censored.tolist() == [1, 0, 1]
    np.testing.assert_allclose(curve.survival, [.8, .8 / 3, .8 / 3])


def test_historical_intermittent_residence_in_physical_time():
    # Adapted from tests/mechanisms/test_motif_residence.py at 3d98d42. The frame-count gap is a
    # physical-time gap here and durations are observed spans, not interval-imputed.
    codes, times = [1, 1, 0, 1, 1, 1], [0., 10., 20., 30., 40., 50.]
    assert [e[2] for e in _episodes(_table(codes, 0, times=times))] == [10., 20.]
    assert _episodes(_table(codes, 20, times=times)) == [(0, 5, 50., False, True)]
    assert len(_episodes(_table(codes, 19.9, times=times))) == 2
    # Non-uniform sampling: 0 → 10 ps is bridged at a 10 ps tolerance. The closing 5 ps absence is
    # shorter than the tolerance, so the episode is censored rather than ended (the historical frame
    # reducer called it ended, with an imputed 30 ps duration).
    codes, times = [1, 0, 1, 1, 0], [0., 4., 10., 25., 30.]
    assert _episodes(_table(codes, 10, times=times)) == [(0, 3, 25., False, True)]
    assert _episodes(_table(codes, 0, times=times)) == [(0, 0, 0., False, False), (2, 3, 15., True, False)]


def test_historical_stride_and_irregular_interval_oracles():
    # Adapted from tests/integration/test_scientific_reference_oracles.py at 3d98d42: detection
    # depends on the sampling stride; a tolerance bridges only what was observed as absent.
    assert [e[:3] for e in _episodes(_table([1, 0, 1, 0, 1], 0, step=1.))] == [(0, 0, 0.), (2, 2, 0.), (4, 4, 0.)]
    assert _episodes(_table([1, 1, 1], 0, step=2.)) == [(0, 2, 4., False, True)]
    assert _episodes(_table([1, 0, 1, 0, 1], 2, step=1.)) == [(0, 4, 4., False, True)]
    # Irregular spacing 3, 4, 5 ps: spans are exact (no median-interval extrapolation).
    assert _episodes(_table([1, 1, 0, 1], 0, times=[0., 3., 7., 12.])) == [
        (0, 1, 3., False, False), (3, 3, 0., True, True)]


def test_state_conditioned_mean_keeps_occupancy_and_absent_state_separate():
    assert state_conditioned_mean(np.array([0, 1, 1]), np.array([1., 2., 4.]), np.ones(3, bool), 1) == (3., 2 / 3)
    # An unvisited state has occupancy zero and no conditional mean (not zero).
    assert state_conditioned_mean(np.array([0, 0]), np.array([1., 2.]), np.ones(2, bool), 1) == (None, 0.)
    # Occupancy uses every valid label; the mean needs a jointly valid outcome.
    valid = np.array([[True, True], [True, False], [True, True], [False, True]])
    assert state_conditioned_mean(np.array([1, 1, 0, 1]), np.array([5., np.nan, 1., 9.]), valid, 1) == (5., 2 / 3)
    assert state_conditioned_mean(np.array([1]), np.array([1.]), np.zeros(1, bool), 1) == (None, None)
    with pytest.raises(ValueError, match="finite"):
        state_conditioned_mean(np.array([1]), np.array([np.nan]), np.ones(1, bool), 1)
    with pytest.raises(ValueError, match="aligned"):
        state_conditioned_mean(np.array([1.5]), np.array([1.]), np.ones(1, bool), 1)


def test_pearson_and_average_rank_spearman_coefficients():
    rng = np.random.default_rng(9)
    x = rng.integers(0, 4, 40).astype(float)  # Many ties.
    y = x + rng.normal(size=40)
    valid = rng.random(40) < .8
    frame = pd.DataFrame({"x": x[valid], "y": y[valid]})
    assert paired_correlation(x, y, valid, method="pearson") == pytest.approx(frame.x.corr(frame.y))
    assert paired_correlation(x, y, valid, method="spearman") == pytest.approx(
        frame.x.rank().corr(frame.y.rank()))
    assert paired_correlation(x, y, valid, method="spearman") == pytest.approx(
        frame.x.corr(frame.y, method="spearman"))
    # Adapted from tests/statistics/test_residue_correlations.py at 3d98d42: one unmatched sample
    # leaves 19 exact pairs of a perfect linear relation; a constant partner has no coefficient.
    water = np.arange(20.)
    matched = np.arange(20) != 3
    for method in ("pearson", "spearman"):
        assert paired_correlation(water, np.where(matched, 2 * water, np.nan), matched, method=method) == 1
        assert paired_correlation(water, np.zeros(20), matched, method=method) is None
    ones = np.ones(5, bool)
    assert paired_correlation(np.arange(5.), -np.arange(5.) ** 3, ones, method="spearman") == -1
    assert paired_correlation(np.arange(5.), np.ones(5), ones, method="pearson") is None  # Constant.
    assert paired_correlation(np.arange(2.), np.arange(2.), np.array([True, False]), method="pearson") is None
    with pytest.raises(ValueError, match="pearson or spearman"):
        paired_correlation(x, y, valid, method="kendall")
    with pytest.raises(ValueError, match="finite"):
        paired_correlation(np.array([1., np.nan]), np.array([1., 2.]), np.ones(2, bool), method="pearson")


def test_restricting_a_curve_to_its_horizon_keeps_every_evaluation_through_the_horizon():
    rng = np.random.default_rng(6)
    for trial in range(40):
        codes = np.where(rng.random(120) < .1, -1, (rng.random(120) < .7).astype(int))
        curve = survival_curve(_table(codes, gap=0., step=.37), np.zeros(1))
        for horizon in (.37, 1.1, 3.7, float(curve.knots[-1]), float(curve.knots[-1]) + 1):
            kept = curve.restricted(horizon)
            assert len(kept.knots) <= int(np.sum(curve.knots <= horizon)) + 1
            assert kept.supports(horizon) == curve.supports(horizon)
            assert restricted_mean(kept, horizon) == restricted_mean(curve, horizon)
            grid = np.unique(np.r_[0., curve.knots[curve.knots <= horizon], horizon])
            before, after = curve.evaluate(grid), kept.evaluate(grid)
            for name in ("values", "risk_at", "events_through", "censored_through"):
                np.testing.assert_array_equal(getattr(after, name), getattr(before, name), err_msg=name)


# t = 0.37·i ps: observed differences of equal interval counts differ in their last bits.
GRID = np.arange(6000) * .37


def _regular(codes, gap, times, canonical=True):
    events, grid = _events(codes, times=times)
    return extract_episodes(events, grid, gap_policy=GapPolicy(gap),
                            cadence_ps=regular_cadence(times) if canonical else None)


def _two_interval_spans(n):
    return {float(GRID[i + 2] - GRID[i]) for i in range(n - 2)}


def test_regular_grid_durations_are_canonical_interval_counts():
    # The reviewer's reproduction: nominal two-frame spans of 0.74 ps take several observed values.
    assert _two_interval_spans(6000) >= {0.7399999999999999, 0.74, 0.7400000000000002}
    assert regular_cadence(GRID) == .37 and regular_cadence(GRID[:1]) is None
    np.testing.assert_array_equal(canonical_durations([0, 1, 2, 3, 4], .37), [0., .37, .74, 1.11, 1.48])
    # Two-interval residences separated by one absence at every origin of the grid.
    codes = np.tile([0, 1, 1, 1], 1500)
    exact = _regular(codes, 0., GRID)
    assert set(exact.duration_ps[exact.onset_observed]) == {.74} and exact.cadence_ps == .37
    assert len(set(_regular(codes, 0., GRID, canonical=False).duration_ps)) > 3
    curve = survival_curve(exact, np.zeros(1))
    assert curve.knots.tolist() == [.74] and curve.at_risk.tolist() == [len(exact.first)] == [1500]
    # Observed onset times stay the provenance.
    np.testing.assert_array_equal(exact.onset_ps, GRID[exact.first])


def test_tied_canonical_failure_and_censor_share_one_pre_time_risk_set():
    # A completed and an end-censored residence of two intervals each. Where the observed censor
    # span is a bit shorter than the failure span, the censor would leave the risk set first and
    # survival would drop to 0; the tie keeps both at risk, so survival is 1 − 1/2.
    spans = GRID[2:] - GRID[:-2]
    failure = next(i for i in range(1, 5990) if spans[i] > .74)
    censor = next(j for j in range(5990, failure + 5, -1) if spans[j] < spans[failure])
    codes = np.zeros(censor + 3, int)
    codes[failure:failure + 3] = codes[censor:censor + 3] = 1
    times = GRID[:censor + 3]
    exact, raw = (survival_curve(_regular(codes, 0., times, canonical), np.zeros(1)) for canonical in (True, False))
    assert raw.knots.tolist() == [spans[censor], spans[failure]] and raw.survival[-1] == 0.
    assert (exact.knots.tolist(), exact.at_risk.tolist(), exact.events.tolist(), exact.censored.tolist()) == (
        [.74], [2], [1], [1])
    assert exact.survival.tolist() == [_kaplan_meier([2, 2], [False, True], 2)] == [.5]
    assert restricted_mean(exact, .74) == pytest.approx(.74) and exact.supports(.74)


def test_gap_boundaries_compare_canonical_interval_counts_at_every_origin():
    # Detection, one absence, detection: an elapsed 0.74 ps that a 0.74 ps tolerance bridges.
    motif = [1, 0, 1, 0, 0, 0]
    codes = np.r_[0, np.tile(motif, 999)]
    times = GRID[:len(codes)]
    exact = _regular(codes, .74, times)
    assert len(exact.first) == 999 and set(exact.duration_ps) == {.74} and not exact.censored.any()
    assert len(_regular(codes, .74, times, canonical=False).first) > 999  # Some observed gaps exceed 0.74.
    # A two-interval confirmed absence before unknown coverage does not outlast a 0.74 ps tolerance,
    # so the residence is censored at every origin (and completed under a shorter tolerance).
    codes = np.r_[np.tile([0, 1, 1, 0, 0, -1], 999)]
    times = GRID[:len(codes)]
    for gap, censored in ((.74, True), (.37, False)):
        table = _regular(codes, gap, times)
        assert set(table.censored) == {censored} and set(table.duration_ps) == {.37}
    assert len(set(_regular(codes, .74, times, canonical=False).censored)) == 2


def test_canonical_episodes_do_not_depend_on_the_time_origin_and_irregular_spans_stay_exact():
    rng = np.random.default_rng(13)
    codes = np.where(rng.random(3000) < .05, -1, (rng.random(3000) < .6).astype(int))
    reference = _regular(codes, .74, GRID[:3000])
    for origin in (1000.123, -55.5, 12345.678, 2.5e5):
        shifted = _regular(codes, .74, origin + GRID[:3000])
        assert shifted.cadence_ps == .37
        for name in ("first", "last", "duration_ps", "onset_observed", "censored"):
            np.testing.assert_array_equal(getattr(shifted, name), getattr(reference, name), err_msg=name)
        np.testing.assert_array_equal(shifted.onset_ps, (origin + GRID[:3000])[shifted.first])
    # Exact horizon support: a residence censored after three intervals supports a 1.11 ps horizon,
    # which its observed span (1.1099999999999999 ps) would not.
    codes, times = [0, 1, 1, 0, 1, 1, 1, 1], GRID[:8]
    curve = survival_curve(_regular(codes, 0., times), np.zeros(1))
    raw = survival_curve(_regular(codes, 0., times, canonical=False), np.zeros(1))
    assert curve.knots.tolist() == [.37, 1.11] and curve.supports(1.11) and not raw.supports(1.11)
    assert restricted_mean(curve, 1.11) == pytest.approx(.37 + .5 * .74)
    # Genuinely irregular histories keep exact spans and are refused a cadence.
    irregular = [0., 3., 7., 12.]
    assert _episodes(_table([1, 1, 0, 1], 0, times=irregular))[0][2] == 3.
    with pytest.raises(ValueError, match="not sampled at one regular physical interval"):
        regular_cadence(irregular)
    events, grid = _events([1, 1, 0, 1], times=irregular)
    with pytest.raises(ValueError, match="not sampled at one regular physical interval"):
        extract_episodes(events, grid, gap_policy=GapPolicy(), cadence_ps=3.)
    with pytest.raises(ValueError, match="different sampling intervals"):
        regular_cadence(GRID * 2, .37)
