"""Saved-only episode, survival, RMST, state-conditioned mean and correlation inference (#355, #368)."""

from dataclasses import asdict, replace
import hashlib
import json
import re

import numpy as np
import pandas as pd
import pytest

from mdscope.analyses.derived import extract_episodes, survival_curve
from mdscope.config.runs import measurement_requests
from mdscope.contracts.measurements import DSSP_STATES, GapPolicy
from mdscope.contracts.outputs import (EvidenceBatch, EvidenceBinding, FrameGrid, ObservationState,
                                       PhysicalWindow)
from mdscope.contracts.statistics import ConditionalSupport, InferencePolicy, ReplicaSource
from mdscope.core.evidence_io import load_evidence_manifest, write_evidence
from mdscope.pipeline import streaming
from mdscope.pipeline.observers import evidence_root
from mdscope.reporting.saved_products import iter_statistical_records, read_statistics_inventory
from mdscope.statistics import derived
from mdscope.statistics.derived import infer_episodes, infer_paired
from mdscope.statistics.manifest import write_statistics
from mdscope.statistics.scalar import ordered_contrast

from coordination_fixture import publish_replica, solvated_replica
from tests.system_definitions import census_definition

OBSERVED, ABSENT, MISSING, INVALID = (ObservationState.OBSERVED, ObservationState.ABSENT_POPULATION,
                                      ObservationState.MISSING_OBSERVATION, ObservationState.INVALID_DENOMINATOR)
from analysis_runs import nested

X, Y = "X", "Y"
POLICY = InferencePolicy(seed=11, draws=200, block_frames=2, min_effective=2, min_blocks=2)
TYPED = {"left": "chainID A", "right": "resname SOL", "cutoff_A": 3., "axis_kinds": ["residue", "molecular_type"]}
RESIDUES = {"left": "chainID A", "right": "resname SOL", "cutoff_A": 3.}  # Residue × residue: physical pairs.
RUNS = {"bridge": {"estimator": "shared_entity_bridge_occupancy", **TYPED},
        "coordination": {"estimator": "coordination_count", **TYPED},
        "pairs": {"estimator": "contact_occupancy", **RESIDUES}}
BRIDGE = "contacts.shared_entity_bridge_occupancy.bridge"
EVENTS = "contacts.contact_occupancy.pairs"
PAIR = ("A:GLY:1", "A:GLY:2", "SOL")
# Water 1 resides at residue 1 whenever it bridges residues 1 and 2; water 2 never reaches residue 1.
RESIDENT, VACANT = ("A:GLY:1", "W:SOL:1"), ("A:GLY:1", "W:SOL:2")
DERIVED = {
    "rmst": {"estimator": "restricted_mean_episode_duration", "events": EVENTS, "horizon_ps": 2},
    "survival": {"estimator": "event_survival_function", "events": EVENTS, "horizon_ps": 2, "duration_step_ps": 1},
    "conditional": {"estimator": "state_conditioned_mean", "state": {"measurement": BRIDGE, "group": list(PAIR), "present": True},
                    "outcome": {"measurement": "contacts.coordination_count.coordination", "group": ["A:GLY:3", "SOL"]}},
    "correlation": {"estimator": "correlations", "method": "spearman",
                    "x": {"measurement": "contacts.coordination_count.coordination", "group": ["A:GLY:1", "SOL"]},
                    "y": {"measurement": "contacts.coordination_count.coordination", "group": ["A:GLY:3", "SOL"]}},
}
REQUESTS = {request.key.run_id: request for request in measurement_requests(
    {"analyses": {**nested("contacts", RUNS), **nested("derived", DERIVED)}})}
# W1 bridges residues 1 and 2 (it is also residue 1's partner); W2 is residue 3's partner.
# One-frame episodes, ties and an episode cut by the window end. None is an invalid frame.
W1 = {(X, "1"): [0, 1, 1, 1, 0, 1, 1, 0, 0, 1, 1, 1, 0, 1, 0, 1, 1, 0, 1, 1],
      (X, "2"): [0, 1, 1, 0, 1, 1, 1, 0, 1, 1, 0, 1, 1, 1, 0, 1, 0, 1, 1, 0],
      (Y, "1"): [0, 1, 0, 0, 1, 1, 0, 1, 0, 0, 1, 1, 1, 0, 1, 0, 0, 1, 0, 0],
      (Y, "2"): [1, 0, 1, 1, 1, 0, 0, 1, 1, 0, 1, 0, 1, 1, 1, 0, 1, 1, 0, 1]}
W2 = {replica: [int((7 * i + k) % 3 == 0) for i in range(20)] for k, replica in enumerate(W1)}


def _generator(seed, ordinal, *coordinate):
    """Independent statement of the canonical draw coordinate: a 128-bit identity key, one stream per ordinal."""
    payload = json.dumps([seed, *coordinate], separators=(",", ":"), ensure_ascii=True).encode()
    key = int.from_bytes(hashlib.blake2b(payload, digest_size=16).digest(), "little")
    bits = np.random.Philox(key=key)
    bits.state = {**bits.state, "state": {**bits.state["state"], "counter": np.array([0, 0, ordinal, 0], np.uint64)}}
    return np.random.Generator(bits)


def _build(tmp_path, w1=W1, w2=W2):
    # Derived runs are configured with the frame measurements: the frame stream must skip them.
    return {replica: solvated_replica(tmp_path, replica, w1[replica], w2[replica], RUNS, derived=DERIVED)
            for replica in w1}


def _sources(built, run):
    return {replica: runs[run][1] for replica, runs in built.items()}


def _episodes(request, built, **options):
    parent = next(iter(built.values()))["pairs"][0]
    return list(infer_episodes(request, parent, _sources(built, "pairs"), POLICY, **options))


def _paired(request, built, **options):
    parents = tuple(next(iter(built.values()))[run][0] for run in ("bridge", "coordination")
                    if next(iter(built.values()))[run][0].key in request.dependencies)
    sources = {parent.key: _sources(built, parent.key.run_id) for parent in parents}
    return list(infer_paired(request, parents, sources, POLICY, **options))


def _rows(records, group=None):
    return {(r.record_kind, r.replica or r.system, r.metric_coordinate): r for r in records
            if group is None or r.group == group}


def _oracle_episodes(codes):
    """Gap-0 episodes written from the definition: (span ps, onset observed, completed) per run of detections."""
    out, i = [], 0
    while i < len(codes):
        if codes[i] != 1:
            i += 1
            continue
        j = i
        while j + 1 < len(codes) and codes[j + 1] == 1:
            j += 1
        out.append((float(j - i), i > 0 and codes[i - 1] == 0, j + 1 < len(codes) and codes[j + 1] == 0))
        i = j + 1
    return out


def _oracle_survival(codes, t):
    episodes = [(d, completed) for d, onset, completed in _oracle_episodes(codes) if onset]
    survival = 1.
    for u in sorted({d for d, _ in episodes}):
        if u <= t:
            survival *= 1 - sum(d == u and c for d, c in episodes) / sum(d >= u for d, _ in episodes)
    return survival


def _oracle_rmst(codes, horizon):
    knots = sorted({0., horizon, *(d for d, onset, _ in _oracle_episodes(codes) if onset and d < horizon)})
    return sum(_oracle_survival(codes, a) * (b - a) for a, b in zip(knots, knots[1:]))


def _identity(request, window, manifests, *more):
    return (asdict(request.key), asdict(window), asdict(POLICY),
            [(r, m.scientific_id, *(other[r].scientific_id for other in more), asdict(manifests[r].system))
             for r, m in manifests.items()])


def test_saved_residence_episodes_reach_rmst_and_survival_with_replica_cluster_intervals(tmp_path):
    built = _build(tmp_path)
    records = _episodes(REQUESTS["rmst"], built, contrasts=((X, Y),))
    rows = _rows(records, RESIDENT)
    window = PhysicalWindow(0., 19.)
    rmst = {replica: _oracle_rmst(codes, 2.) for replica, codes in W1.items()}
    for replica, value in rmst.items():
        record = rows["replica", replica, ()]
        assert record.value == pytest.approx(value) and record.observation_status == OBSERVED
        assert record.window == window and record.units == "ps" and record.screening_status == "qualified"
        support = record.episode_support
        onsets = [e for e in _oracle_episodes(W1[replica]) if e[1]]
        assert (support.status, support.gap_ps, support.horizon_ps, support.convention) == (
            "supported", 0., 2., "observed_span")
        assert (support.episodes, support.completed, support.censored) == (
            len(onsets), sum(e[2] for e in onsets), sum(not e[2] for e in onsets))
        assert support.unobserved_onset == len(_oracle_episodes(W1[replica])) - len(onsets)
    assert rmst[(X, "1")] == pytest.approx(5 / 6 + 1 / 2)  # Hand-tallied in the PR record.
    # Equal-replica systems over one fixed membership; intervals resample replica curves, never episodes.
    sources = {r: s for r, s in _sources(built, "pairs").items()}
    manifests = {r: load_evidence_manifest(s.root) for r, s in sorted(sources.items())}
    # A system's replica clusters are keyed by its own replicas, then its own window.
    def identity(system):
        return ((asdict(REQUESTS["rmst"].key), asdict(POLICY),
                 [(r, m.scientific_id, asdict(sources[r].system)) for r, m in manifests.items() if r[0] == system]),
                asdict(window))
    draws = {}
    for system in (X, Y):
        members = [r for r in sorted(W1) if r[0] == system]
        record = rows["system", system, ()]
        assert record.value == pytest.approx(np.mean([rmst[r] for r in members]))
        assert record.contributing_replicas == tuple(members) and record.small_replica_warning
        assert record.replica_sd == pytest.approx(np.std([rmst[r] for r in members], ddof=1))
        draws[system] = np.array([np.mean([rmst[members[i]] for i in _generator(
            POLICY.seed, j, *identity(system), list(RESIDENT), system, "replica_clusters").integers(2, size=2)])
                                  for j in range(POLICY.draws)])
        assert record.confidence_interval == pytest.approx(tuple(np.quantile(draws[system], [.025, .975])))
        assert (record.interval_method, record.bootstrap_draws) == ("replica_cluster_percentile", POLICY.draws)
    contrast = rows["contrast", Y, ()]
    assert contrast.reference_system == X and contrast.value == pytest.approx(
        rows["system", Y, ()].value - rows["system", X, ()].value)
    assert contrast.confidence_interval == pytest.approx(tuple(np.quantile(draws[Y] - draws[X], [.025, .975])))
    assert contrast.interval_method == "direct_replica_cluster_percentile" and contrast.design == "independent"
    # An identity that never occurs has no episode and no RMST (not zero), and is screened.
    never = _rows(records, VACANT)
    assert {r.screening_status for r in never.values()} == {"screened"}
    assert all(r.value is None and r.confidence_interval is None for r in never.values())
    assert {never["replica", r, ()].episode_support.status for r in W1} == {"empty_risk_set"}
    assert {never["replica", r, ()].observation_status for r in W1} == {INVALID}
    assert never["system", X, ()].observation_status == INVALID
    # Reversal is exact on the same draws; every other record is unchanged.
    reversed_ = _rows(_episodes(REQUESTS["rmst"], built, contrasts=((Y, X),)), RESIDENT)
    assert reversed_.pop(("contrast", X, ())) == ordered_contrast(contrast, reference=Y, target=X)
    assert {k: v for k, v in rows.items() if k[0] != "contrast"} == reversed_
    # Deterministic and independent of the read lease size.
    assert _episodes(REQUESTS["rmst"], built, contrasts=((X, Y),), budget_bytes=8 << 20) == records
    # Both orders in one generation: each identity's system records, then the ordered contrasts in the
    # requested order, both projected from the one canonical record of the pair.
    both = _episodes(REQUESTS["rmst"], built, contrasts=((X, Y), (Y, X)))
    assert [r for r in both if r.record_kind != "contrast"] == [r for r in records if r.record_kind != "contrast"]
    assert [r for r in both if r.record_kind == "contrast"] == [
        row for forward in records if forward.record_kind == "contrast"
        for row in (forward, ordered_contrast(forward, reference=Y, target=X))]
    with pytest.raises(ValueError, match="requested more than once"):
        _episodes(REQUESTS["rmst"], built, contrasts=((X, Y), (X, Y)))


def test_partner_exchange_separates_physical_residence_from_grouped_contact_persistence(tmp_path):
    # Water 1 contacts residue 1 at 1–2 ps, then water 2 (the same type) at 3–5 ps.
    near, away = [-2, 0, 0], ([20, 20, 20], [20, 20, 26])
    waters = [[near if 1 <= t <= 2 else away[0], near if 3 <= t <= 5 else away[1]] for t in range(7)]
    runs = {"pairs": RUNS["pairs"], "typed": {"estimator": "contact_occupancy", **TYPED}}
    derived_runs = {"rmst": DERIVED["rmst"]}
    built = {replica: publish_replica(tmp_path, replica, waters, runs, derived=derived_runs)
             for replica in [(X, "1"), (X, "2")]}
    request = REQUESTS["rmst"]
    records = list(infer_episodes(request, built[(X, "1")]["pairs"][0], _sources(built, "pairs"), POLICY))
    # Physical residence: one completed episode per water, of 1 and 2 ps.
    for partner, span in (("W:SOL:1", 1.), ("W:SOL:2", 2.)):
        record = _rows(records, ("A:GLY:1", partner))["replica", (X, "1"), ()]
        support = record.episode_support
        assert (support.episodes, support.completed, support.censored, support.supported_through_ps) == (1, 1, 0, None)
        assert support.reaches_zero and record.value == pytest.approx(min(span, 2.))
    # The grouped residue × water-type presence runs 1–5 ps: one 4-ps grouped contact state, not a residence.
    typed, source = built[(X, "1")]["typed"]
    manifest = load_evidence_manifest(source.root)
    samples, state, values = derived._column(manifest, source.root, manifest.window, ("A:GLY:1", "SOL"),
                                             ("pair_presence",), 1 << 22)
    assert values["pair_presence"].tolist() == [0, 1, 1, 1, 1, 1, 0]
    grouped = extract_episodes(EvidenceBatch(manifest.binding, samples, "pair_presence", "indicator", ("event",),
                                             values["pair_presence"][:, None], state[:, None],
                                             (state == OBSERVED)[:, None]), samples, gap_policy=GapPolicy())
    assert grouped.duration_ps.tolist() == [4.] and not grouped.censored.any()
    # Saved inference refuses the grouped parent even when a request is forged around configuration.
    forged = replace(request, dependencies=(typed.key,))
    forged = replace(forged, key=replace(forged.key, scientific_id=forged.scientific_fingerprint()))
    with pytest.raises(ValueError, match="cannot define physical episodes: a molecular-type or union axis"):
        list(infer_episodes(forged, typed, _sources(built, "typed"), POLICY))


def test_survival_records_share_episodes_on_the_common_duration_grid(tmp_path):
    built = _build(tmp_path)
    rows = _rows(_episodes(REQUESTS["survival"], built, contrasts=((X, Y),)), RESIDENT)
    assert {key[2] for key in rows} == {(0.,), (1.,), (2.,)}
    for t in (0., 1., 2.):
        for replica, codes in W1.items():
            record = rows["replica", replica, (t,)]
            assert record.value == pytest.approx(_oracle_survival(codes, t)) and record.units == "Fraction"
            onsets = [(d, c) for d, o, c in _oracle_episodes(codes) if o]
            assert record.episode_support.at_risk == sum(d >= t for d, _ in onsets)
            assert record.episode_support.events_through == sum(d <= t and c for d, c in onsets)
            assert record.episode_support.censored_through == sum(d <= t and not c for d, c in onsets)
        for system in (X, Y):
            members = [r for r in W1 if r[0] == system]
            assert rows["system", system, (t,)].value == pytest.approx(
                np.mean([_oracle_survival(W1[r], t) for r in members]))
            assert rows["system", system, (t,)].episode_support.at_risk == sum(
                rows["replica", r, (t,)].episode_support.at_risk for r in members)
    # The integral of the reported survival grid is the RMST at the shared horizon.
    rmst = _rows(_episodes(REQUESTS["rmst"], built), RESIDENT)
    for replica in W1:
        assert rmst["replica", replica, ()].value == pytest.approx(
            rows["replica", replica, (0.,)].value + rows["replica", replica, (1.,)].value)


def test_unknown_coverage_horizon_support_and_absent_populations(tmp_path):
    w1 = {(X, "1"): [0, 1, 1, 1, 0, 1, 1, 0, 0, 1, 1, 1, 0, 1, 0, 1, 1, 0, 1, 1],
          # An invalid frame censors the episode before it and leaves the next onset unobserved.
          (X, "2"): [0, 1, 1, 0, 1, 1, 1, None, 1, 1, 0, 1, 1, 1, 0, 1, 0, 1, 1, 0],
          (Y, "1"): [0, 1, 0, 0, 1, 1, 0, 1, 0, 0, 1, 1, 1, 0, 1, 0, 0, 1, 0, 0],
          # Only one-frame episodes and a censored one-frame tail: support ends at 0 ps.
          (Y, "2"): [0, 1, 0, 1, 0, 0, 1, 0, 1, 0, 0, 1, 0, 0, 1, 0, 0, 0, 0, 1]}
    built = _build(tmp_path, w1, {replica: [0] * 20 for replica in w1})
    records = _episodes(REQUESTS["rmst"], built, contrasts=((X, Y),))
    rows = _rows(records, RESIDENT)
    x2 = rows["replica", (X, "2"), ()].episode_support
    codes = [-1 if c is None else c for c in w1[(X, "2")]]
    episodes = _oracle_episodes(codes)
    # 4-6 is censored by the invalid frame at 7, and 8-9 has no observed onset.
    assert (4., True, False) not in episodes and (2., True, False) in episodes
    assert x2.censored == sum(o and not c for _, o, c in episodes) == 1
    assert x2.unobserved_onset == sum(not o for _, o, _ in episodes) == 1
    assert rows["replica", (X, "2"), ()].value == pytest.approx(_oracle_rmst(codes, 2.))
    # A replica that does not support the horizon keeps its own record and leaves the fixed membership.
    y2 = rows["replica", (Y, "2"), ()]
    assert (y2.value, y2.observation_status, y2.episode_support.status) == (None, MISSING, "horizon_unsupported")
    assert y2.episode_support.supported_through_ps == 0.
    system = rows["system", Y, ()]
    assert system.value == pytest.approx(rows["replica", (Y, "1"), ()].value)
    assert system.expected_replicas == ((Y, "1"), (Y, "2")) and system.contributing_replicas == ((Y, "1"),)
    assert system.confidence_interval is None  # One supporting replica cannot be cluster-resampled.
    assert rows["contrast", Y, ()].confidence_interval is None
    # Water 2 never reaches residue 1: a canonical identity that is never detected
    # has an undefined RMST, not zero.
    assert {r.value for r in _rows(records, VACANT).values()} == {None}


def test_absent_identity_is_not_zero_and_within_system_inventories_must_agree(tmp_path):
    request = _episode_requests(rmst={"estimator": "restricted_mean_episode_duration", "horizon_ps": 2})["rmst"]
    rng = np.random.default_rng(6)
    codes = {replica: np.r_[0, (rng.random(60) < .6).astype(int), 0] for replica in
             [(X, "1"), (X, "2"), (Y, "1"), (Y, "2")]}
    # System Y publishes no (A, B) identity at all: an absent population, not zero.
    sources = _contact_sources(tmp_path / "absent", codes, publish={(Y, "1"): (1,), (Y, "2"): (1,)})
    rows = _rows(infer_episodes(request, CONTACTS, sources, POLICY, contrasts=((X, Y),)), ("A", "B"))
    assert {rows["replica", r, ()].observation_status for r in codes if r[0] == Y} == {ABSENT}
    assert {rows["replica", r, ()].episode_support.status for r in codes if r[0] == Y} == {"absent_population"}
    assert rows["system", Y, ()].observation_status == ABSENT and rows["system", Y, ()].value is None
    assert rows["contrast", Y, ()].observation_status == ABSENT and rows["contrast", Y, ()].value is None
    # The present system is still a qualified identity with intervals.
    assert rows["system", X, ()].confidence_interval is not None
    # One replica of a system without the identity its sibling publishes does not correspond.
    inconsistent = _contact_sources(tmp_path / "inconsistent", codes, publish={(Y, "2"): (1,)})
    with pytest.raises(ValueError, match="differ between replicas"):
        list(infer_episodes(request, CONTACTS, inconsistent, POLICY))


def test_state_conditioned_mean_and_occupancy_match_matched_frame_oracles(tmp_path):
    built = _build(tmp_path)
    request = REQUESTS["conditional"]
    records = _paired(request, built, contrasts=((X, Y),))
    group = ("coordination_count/coordination[A:GLY:3,SOL]", "present")
    assert {r.group for r in records} == {group}
    means, occupancy = _rows(r for r in records if not r.metric_coordinate), _rows(
        r for r in records if r.metric_coordinate == ("state_occupancy",))
    expected = {}
    for replica in W1:
        state, outcome = np.asarray(W1[replica], float), np.asarray(W2[replica], float)
        expected[replica] = outcome[state == 1].mean()
        assert means["replica", replica, ()].value == pytest.approx(expected[replica])
        assert occupancy["replica", replica, ("state_occupancy",)].value == pytest.approx(state.mean())
        assert occupancy["replica", replica, ("state_occupancy",)].units == "Fraction"
        assert means["replica", replica, ()].units == "Entities"  # The outcome's own units.
    for system in (X, Y):
        assert means["system", system, ()].value == pytest.approx(
            np.mean([expected[r] for r in W1 if r[0] == system]))
    # The conditional mean is recomputed (a ratio of in-state sums) inside each matched temporal draw.
    replica = (X, "1")
    record = means["replica", replica, ()]
    state, outcome = np.asarray(W1[replica], float), np.asarray(W2[replica], float)
    rows = np.column_stack([outcome * state, state])
    sources = {key: _sources(built, key.run_id) for key in request.dependencies}
    manifests = [{r: load_evidence_manifest(s.root) for r, s in sorted(sources[key].items())}
                 for key in request.dependencies]
    identity = ((asdict(request.key), asdict(POLICY),
                 [(r, *(m[r].scientific_id for m in manifests), asdict(sources[request.dependencies[0]][r].system))
                  for r in manifests[0] if r[0] == replica[0]]), asdict(record.window))
    block = record.block_lengths[0]
    draws = []
    for j in range(POLICY.draws):
        starts, stops = _blocks(len(rows), block, _generator(POLICY.seed, j, *identity, list(group), list(replica),
                                                              "temporal"))
        sample = np.concatenate([rows[a:b] for a, b in zip(starts, stops)])
        draws.append(sample[:, 0].sum() / sample[:, 1].sum() if sample[:, 1].sum() else np.nan)
    assert np.isfinite(draws).all()
    assert record.confidence_interval == pytest.approx(tuple(np.quantile(draws, [.025, .975])))


def _blocks(n, block, rng):
    """Moving blocks written independently: whole blocks, then one partial block for the remainder."""
    full, tail = divmod(n, block)
    starts = rng.integers(0, n - block + 1, size=full)
    stops = starts + block
    if tail:
        start = rng.integers(0, n - tail + 1)
        starts, stops = np.r_[starts, start], np.r_[stops, start + tail]
    return starts, stops


def test_paired_spearman_correlation_resamples_matched_rows_and_reverses_exactly(tmp_path):
    built = _build(tmp_path)
    request = REQUESTS["correlation"]
    records = _paired(request, built, contrasts=((X, Y),))
    rows = _rows(records)
    group = ("coordination_count/coordination[A:GLY:1,SOL]~coordination_count/coordination[A:GLY:3,SOL]",)
    assert {r.group for r in records} == {group}
    expected = {replica: pd.Series(W1[replica]).corr(pd.Series(W2[replica]), method="spearman") for replica in W1}
    for replica, value in expected.items():
        assert rows["replica", replica, ()].value == pytest.approx(value)
        assert rows["replica", replica, ()].units == "Dimensionless"
    for system in (X, Y):
        assert rows["system", system, ()].value == pytest.approx(np.mean([expected[r] for r in W1 if r[0] == system]))
    # Each draw re-ranks the same resampled (x, y) rows; x and y are never resampled independently.
    replica = (Y, "2")
    record = rows["replica", replica, ()]
    sources = _sources(built, "coordination")
    manifests = {r: load_evidence_manifest(s.root) for r, s in sorted(sources.items())}
    identity = ((asdict(request.key), asdict(POLICY),
                 [(r, m.scientific_id, m.scientific_id, asdict(sources[r].system)) for r, m in manifests.items()
                  if r[0] == replica[0]]), asdict(record.window))
    xy = np.column_stack([W1[replica], W2[replica]]).astype(float)
    draws = []
    for j in range(POLICY.draws):
        starts, stops = _blocks(len(xy), record.block_lengths[0],
                                _generator(POLICY.seed, j, *identity, list(group), list(replica), "temporal"))
        sample = pd.DataFrame(np.concatenate([xy[a:b] for a, b in zip(starts, stops)]))
        draws.append(sample[0].corr(sample[1], method="spearman"))
    if np.isfinite(draws).all():
        assert record.confidence_interval == pytest.approx(tuple(np.quantile(draws, [.025, .975])))
    else:
        assert record.confidence_interval is None  # A constant resample has no coefficient to rank.
    reversed_ = _rows(_paired(request, built, contrasts=((Y, X),)))
    assert reversed_.pop(("contrast", X, ())) == ordered_contrast(rows.pop(("contrast", Y, ())), reference=Y,
                                                                  target=X)
    assert rows == reversed_


def test_saved_records_round_trip_with_episode_support(tmp_path):
    built = _build(tmp_path / "evidence")
    records = _episodes(REQUESTS["survival"], built, contrasts=((X, Y),))
    records += _episodes(REQUESTS["rmst"], built, contrasts=((X, Y),))
    records += _paired(REQUESTS["conditional"], built, contrasts=((X, Y),))
    assert any(r.episode_support.steps for r in records if r.measurement == REQUESTS["rmst"].key
               and r.record_kind != "contrast")
    write_statistics(tmp_path / "statistics", records)
    _, _, inventory = read_statistics_inventory(tmp_path / "statistics", budget_bytes=1 << 22)
    plan = type("Plan", (), {"record_keys": tuple(inventory)})()
    assert list(iter_statistical_records(tmp_path / "statistics", inventory, plan, budget_bytes=1 << 22)) == records
    # Replica and system survival records carry their episode support; contrasts and paired records do not.
    assert all((r.episode_support is not None) == (r.measurement in (REQUESTS["survival"].key, REQUESTS["rmst"].key)
                                                   and r.record_kind != "contrast") for r in records)


def _synthetic(tmp_path, request, replica, role, unit, groups, values, state, ident="a" * 64, frames=None,
               source="c" * 64, chemistry="N,CA,C,O,CB"):
    """One valid saved generation (regenerated receipts); a SASA binding carries its bound site chemistry."""
    root = tmp_path / request.key.run_id / "-".join(replica)
    n = len(values)
    frames = np.arange(n) if frames is None else frames
    population = (tuple((f"{group[-1]}={chemistry}", 1) for group in groups)
                  if request.key.estimator_id == "sasa" else ())
    binding = EvidenceBinding(request.key, ident, ident, "b" * 64, False, request.grouping,
                              eligible_population=population)
    grid = FrameGrid(replica, frames, frames, frames.astype(float), np.ones(n, bool), source, "source",
                     "trajectory")
    batch = EvidenceBatch(binding, grid, role, unit, groups, values, state, state == OBSERVED)
    write_evidence(root, (batch,), request, encoding="npy")
    return ReplicaSource(root, binding, census_definition(binding.marker_population))


DSSP_RUNS = {"structure": {"dssp": {"backbone": {"selection": "all", "backend_version": "4.4.0"}},
                           "sasa": {"default": {"target_selection": "protein"}}}}


def _dssp_requests(codes="HG", label="helix", outcome_group=None):
    requests = measurement_requests({"analyses": {**DSSP_RUNS, "derived": {"state_conditioned_mean": {"helix": {
        "state": {"measurement": "structure.dssp.backbone", "group": ["A", "A:ALA:2"], "codes": codes, "label": label},
        "outcome": {"measurement": "structure.sasa.default", "group": outcome_group or ["A", "A:ALA:2"]}}}}}})
    return {request.key.estimator_id: request for request in requests}


def test_dssp_state_conditioned_sasa_distinguishes_absent_state_invalid_and_zero(tmp_path):
    requests = _dssp_requests()
    dssp, sasa, conditional = requests["dssp"], requests["sasa"], requests["state_conditioned_mean"]
    assert json.loads(dict(conditional.criterion_values)["state"])["codes"] == "HG"
    rng = np.random.default_rng(3)
    codes, areas, sources = {}, {}, {dssp.key: {}, sasa.key: {}}
    for k, replica in enumerate([(X, "1"), (X, "2"), (Y, "1"), (Y, "2")]):
        n = 40
        # Y2 never visits H or G: the in-state population is absent there.
        pool = "CEBT" if replica == (Y, "2") else "HGCE"
        codes[replica] = np.array([DSSP_STATES.index(c) for c in rng.choice(list(pool), n)], np.uint8)
        state = np.full((n, 1), OBSERVED, np.uint8)
        if replica == (X, "2"):
            state[5] = MISSING  # A frame without an assignment is not joint-valid and not a label.
        areas[replica] = np.where(np.arange(n) % 4 == 0, 0., rng.random(n)) * (k + 1)
        sources[dssp.key][replica] = _synthetic(tmp_path, dssp, replica, "residue_state", "DSSP code",
                                                (("A", "A:ALA:2"),), codes[replica][:, None], state)
        sources[sasa.key][replica] = _synthetic(tmp_path, sasa, replica, "residue_or_lipid_area", "nm²",
                                                (("A", "A:ALA:2"),), areas[replica][:, None],
                                                np.full((n, 1), OBSERVED, np.uint8))
    records = list(infer_paired(conditional, (dssp, sasa), sources, POLICY, contrasts=((X, Y),)))
    means = _rows(r for r in records if not r.metric_coordinate)
    occupancy = _rows(r for r in records if r.metric_coordinate)
    helix = [DSSP_STATES.index(c) for c in "HG"]
    for replica in codes:
        valid = np.ones(40, bool)
        if replica == (X, "2"):
            valid[5] = False
        inside = np.isin(codes[replica], helix) & valid
        mean = means["replica", replica, ()]
        if inside.any():
            assert mean.value == pytest.approx(areas[replica][inside].mean())
        assert occupancy["replica", replica, ("state_occupancy",)].value == pytest.approx(inside.sum() / valid.sum())
    absent = means["replica", (Y, "2"), ()]
    assert (absent.value, absent.observation_status) == (None, ABSENT)
    assert occupancy["replica", (Y, "2"), ("state_occupancy",)].value == 0.  # Occupancy is a measured zero.
    assert means["system", Y, ()].value == pytest.approx(means["replica", (Y, "1"), ()].value)
    assert means["system", Y, ()].contributing_replicas == ((Y, "1"),)
    assert means["replica", (X, "1"), ()].group == ("sasa/default[A,A:ALA:2]", "helix")


def _dssp_sasa(tmp_path, labels, areas, label_state=None, area_state=None, frames=None):
    """Saved DSSP labels and SASA outcomes at A:ALA:2 for each replica, written from code strings.

    ``frames`` optionally maps a replica to its frame ordinals (and times in ps); 0, 1, … by default.
    """
    requests = _dssp_requests()
    dssp, sasa = requests["dssp"], requests["sasa"]
    sources = {dssp.key: {}, sasa.key: {}}
    for replica, codes in labels.items():
        n = len(codes)
        lstate = np.full((n, 1), OBSERVED, np.uint8) if label_state is None else label_state[replica][:, None]
        astate = np.full((n, 1), OBSERVED, np.uint8) if area_state is None else area_state[replica][:, None]
        sources[dssp.key][replica] = _synthetic(tmp_path, dssp, replica, "residue_state", "DSSP code",
                                                (("A", "A:ALA:2"),), np.array([[DSSP_STATES.index(c)] for c in codes],
                                                                              np.uint8), lstate,
                                                frames=(frames or {}).get(replica))
        sources[sasa.key][replica] = _synthetic(tmp_path, sasa, replica, "residue_or_lipid_area", "nm²",
                                                (("A", "A:ALA:2"),), np.asarray(areas[replica], float)[:, None],
                                                astate, frames=(frames or {}).get(replica))
    return requests["state_conditioned_mean"], (dssp, sasa), sources


def _inefficiency(x):
    """Statistical inefficiency written independently: 1 + 2·(initial positive autocorrelations); 1 if constant."""
    x = np.asarray(x, float) - np.mean(x)
    if not np.any(x):
        return 1.
    n, total, c0 = len(x), 1., np.dot(x, x)
    for lag in range(1, n):
        rho = np.dot(x[:-lag], x[lag:]) / c0
        if rho <= 0:
            break
        total += 2 * rho
    return total


def _conditional_oracle(codes, areas):
    inside = np.array([c == "H" for c in codes], float)
    y = np.asarray(areas, float)
    mean = (y * inside).sum() / inside.sum()
    g = max(_inefficiency(inside * (y - mean)), _inefficiency(inside))
    return mean, inside.sum() / g


@pytest.mark.parametrize("case", ["rare", "clustered", "constant", "adequate"])
def test_conditional_effective_support_never_exceeds_in_state_observations(tmp_path, case):
    policy = InferencePolicy(seed=3, draws=200, block_frames=10)
    rng = np.random.default_rng(["rare", "clustered", "constant", "adequate"].index(case))
    n = 100 if case == "rare" else 400
    labels, areas = {}, {}
    for replica in [(X, "1"), (X, "2"), (Y, "1"), (Y, "2")]:
        if case == "rare":  # Every tenth frame: every ten-frame block holds one in-state outcome.
            codes = ["H" if t % 10 == 0 else "E" for t in range(n)]
        elif case == "clustered":  # Two long dwells: 200 in-state frames, few independent visits.
            codes = ["H" if (t // 100) % 2 == 0 else "E" for t in range(n)]
        else:
            codes = ["H" if u < .5 else "E" for u in rng.random(n)]
        labels[replica] = "".join(codes)
        areas[replica] = np.where([c == "H" for c in codes], 3. if case in ("rare", "constant")
                                  else 3. + rng.random(n), rng.random(n) + 10)
    request, parents, sources = _dssp_sasa(tmp_path, labels, areas)
    records = [r for r in infer_paired(request, parents, sources, policy, contrasts=((X, Y),))
               if not r.metric_coordinate]
    rows = _rows(records)
    for replica in labels:
        record = rows["replica", replica, ()]
        mean, effective = _conditional_oracle(labels[replica], areas[replica])
        support = record.conditional_support
        assert record.value == pytest.approx(mean) and support.status == "supported"
        assert support.in_state_outcomes == support.state_assigned == labels[replica].count("H")
        assert record.effective_observations[0] == pytest.approx(effective)
        assert record.effective_observations[0] <= support.in_state_outcomes
        assert (record.confidence_interval is not None) == (effective >= policy.min_effective)
    expected = {"rare": False, "clustered": False, "constant": True, "adequate": True}[case]
    assert (rows["system", X, ()].confidence_interval is not None) == expected
    assert (rows["contrast", Y, ()].confidence_interval is not None) == expected
    if case == "rare":
        assert {r.effective_observations[0] for k, r in rows.items() if k[0] == "replica"} == {10.}
    if case == "constant":
        assert rows["replica", (X, "1"), ()].confidence_interval == (3., 3.)


def test_conditional_mean_distinguishes_absent_state_missing_outcomes_and_labels(tmp_path):
    labels = {(X, "1"): "HEHE", (X, "2"): "EEEE", (Y, "1"): "HEHE", (Y, "2"): "HEHE"}
    areas = {(X, "1"): [1., 2., 3., 4.], (X, "2"): [1., 2., 3., 4.], (Y, "1"): [0., 5., 0., 5.],
             (Y, "2"): [1., 2., 3., 4.]}
    label_state = {replica: np.full(4, OBSERVED, np.uint8) for replica in labels}
    label_state[(Y, "2")][:] = MISSING  # No state-label coverage at all.
    area_state = {replica: np.full(4, OBSERVED, np.uint8) for replica in labels}
    area_state[(X, "1")][[0, 2]] = MISSING  # The state occurs, but both in-state outcomes are missing.
    request, parents, sources = _dssp_sasa(tmp_path, labels, areas, label_state, area_state)
    records = list(infer_paired(request, parents, sources, POLICY, contrasts=((X, Y),)))
    means = _rows(r for r in records if not r.metric_coordinate)
    occupancy = _rows(r for r in records if r.metric_coordinate)
    present = means["replica", (X, "1"), ()]
    assert (present.value, present.observation_status) == (None, MISSING)  # Not a state absence.
    assert present.conditional_support == ConditionalSupport(4, 2, 2, 0, "outcome_missing")
    assert occupancy["replica", (X, "1"), ("state_occupancy",)].value == pytest.approx(.5)
    absent = means["replica", (X, "2"), ()]
    assert (absent.value, absent.observation_status, absent.conditional_support.status) == (
        None, ABSENT, "state_absent")
    assert occupancy["replica", (X, "2"), ("state_occupancy",)].value == 0.
    zero = means["replica", (Y, "1"), ()]
    assert (zero.value, zero.observation_status, zero.conditional_support.status) == (0., OBSERVED, "supported")
    unlabelled = means["replica", (Y, "2"), ()]
    assert (unlabelled.value, unlabelled.observation_status) == (None, MISSING)
    assert unlabelled.conditional_support == ConditionalSupport(0, 0, 0, 0, "label_missing")
    assert occupancy["replica", (Y, "2"), ("state_occupancy",)].value is None
    # Systems keep explicit membership and support; neither is a complete population.
    assert means["system", X, ()].value is None and means["system", X, ()].observation_status == MISSING
    assert means["system", Y, ()].value == 0. and means["system", Y, ()].conditional_support.status == (
        "incomplete_support")
    assert means["system", Y, ()].contributing_replicas == ((Y, "1"),)
    # A published label group whose samples are all an absent population is no label population (as
    # an unpublished group), distinct from missing label coverage; mixed absent and missing is missing.
    label_state[(Y, "2")][:] = ABSENT
    request, parents, sources = _dssp_sasa(tmp_path / "absent-labels", labels, areas, label_state, area_state)
    records = list(infer_paired(request, parents, sources, POLICY, contrasts=((X, Y),)))
    unlabelled = _rows(r for r in records if not r.metric_coordinate)["replica", (Y, "2"), ()]
    assert (unlabelled.value, unlabelled.observation_status) == (None, ABSENT)
    assert unlabelled.conditional_support == ConditionalSupport(0, 0, 0, 0, "state_population_absent")
    occupied = _rows(r for r in records if r.metric_coordinate)["replica", (Y, "2"), ("state_occupancy",)]
    assert (occupied.value, occupied.observation_status) == (None, ABSENT)
    mixed = derived._conditional_support(np.zeros(2, bool), np.array([ABSENT, MISSING], np.uint8),
                                         np.array([OBSERVED, OBSERVED], np.uint8))
    assert mixed.status == "label_missing"
    # An observed in-state outcome with no positive denominator is invalid, not missing or absent.
    invalid = derived._conditional_support(np.array([True, False]), np.array([OBSERVED, OBSERVED], np.uint8),
                                           np.array([INVALID, OBSERVED], np.uint8))
    assert invalid == ConditionalSupport(2, 1, 1, 0, "outcome_invalid")


def test_paired_evidence_must_share_one_topology_grid_and_replica_set(tmp_path):
    requests = _dssp_requests()
    dssp, sasa, conditional = requests["dssp"], requests["sasa"], requests["state_conditioned_mean"]
    replicas = [(X, "1"), (X, "2"), (Y, "1"), (Y, "2")]
    state = np.full((10, 1), OBSERVED, np.uint8)
    labels = np.full((10, 1), DSSP_STATES.index("H"), np.uint8)
    here, there = ("A", "A:ALA:2"), ("A", "A:ALA:3")

    labelled = {replica: _synthetic(tmp_path / "dssp", dssp, replica, "residue_state", "DSSP code", (here,),
                                    labels, state) for replica in replicas}

    def sources(changed=(), group=here, **changes):
        """Valid saved SASA generations; ``changed`` replicas get ``changes`` (and may publish another group)."""
        root = tmp_path / str(len(list(tmp_path.iterdir())))
        return {dssp.key: dict(labelled), sasa.key: {replica: _synthetic(
            root, sasa, replica, "residue_or_lipid_area", "nm²", (group if replica in changed else here,),
            np.ones((10, 1)), state, **(changes if replica in changed else {})) for replica in replicas}}

    assert len(list(infer_paired(conditional, (dssp, sasa), sources(), POLICY))) == 2 * (len(replicas) + 2)
    # Topology, coordinate source and sample identity are checked on the manifests, also where the
    # selected outcome group is missing from that replica (the whole system Y lacks it below).
    for changes in ({"ident": "d" * 64}, {"source": "e" * 64}, {"frames": np.arange(10) + 1}):
        for group in (here, there):
            with pytest.raises(ValueError, match="one exact topology and sample grid"):
                list(infer_paired(conditional, (dssp, sasa), sources([(Y, "1"), (Y, "2")], group, **changes),
                                  POLICY))
    # A system that publishes no such outcome is an absent population; within one system it is inconsistent.
    rows = _rows(r for r in infer_paired(conditional, (dssp, sasa), sources([(Y, "1"), (Y, "2")], there), POLICY,
                                         contrasts=((X, Y),)) if not r.metric_coordinate)
    assert {rows["replica", r, ()].observation_status for r in replicas if r[0] == Y} == {ABSENT}
    assert rows["replica", (Y, "1"), ()].conditional_support.status == "outcome_absent"
    assert rows["contrast", Y, ()].observation_status == ABSENT
    with pytest.raises(ValueError, match="differ between replicas"):
        list(infer_paired(conditional, (dssp, sasa), sources([(Y, "2")], there), POLICY))
    # Bound SASA site chemistry is one within a system; a contrast needs its two systems to share it.
    other_chemistry = sources([(Y, "1"), (Y, "2")], chemistry="N,CA,C,O")
    with pytest.raises(ValueError, match="compatible residue or site chemistry"):
        list(infer_paired(conditional, (dssp, sasa), other_chemistry, POLICY, contrasts=((X, Y),)))
    reported = []
    rows = list(infer_paired(conditional, (dssp, sasa), other_chemistry, POLICY, contrasts=((X, Y),),
                             incompatible=lambda pair, reason: reported.append(pair)))
    assert reported == [(X, Y)] and not any(r.record_kind == "contrast" for r in rows)
    assert rows == list(infer_paired(conditional, (dssp, sasa), other_chemistry, POLICY))
    with pytest.raises(ValueError):
        list(infer_paired(conditional, (dssp, sasa), sources([(Y, "1")], chemistry="N,CA,C,O"), POLICY))
    partial = sources()
    partial[sasa.key].pop((Y, "2"))
    with pytest.raises(ValueError, match="same replicas"):
        list(infer_paired(conditional, (dssp, sasa), partial, POLICY))
    # The configured state group must be a canonical group of the saved parent.
    other = _dssp_requests(outcome_group=["A", "A:ALA:9"])["state_conditioned_mean"]
    with pytest.raises(ValueError, match="canonical group"):
        list(infer_paired(other, (dssp, sasa), sources(), POLICY))


def test_exact_parents_identity_and_budget_refusals(tmp_path):
    built = _build(tmp_path)
    request, parent = REQUESTS["rmst"], built[(X, "1")]["pairs"][0]
    coordination = built[(X, "1")]["coordination"][0]
    with pytest.raises(ValueError, match="exact configured saved parents"):
        list(infer_episodes(request, coordination, _sources(built, "coordination"), POLICY))
    with pytest.raises(ValueError, match="exact configured saved parents"):
        list(infer_episodes(REQUESTS["conditional"], parent, _sources(built, "pairs"), POLICY))
    stale = replace(request, criterion_values=tuple(
        (name, json.dumps(3.) if name == "horizon_ps" else value) for name, value in request.criterion_values))
    with pytest.raises(ValueError, match="Stale"):
        list(infer_episodes(stale, parent, _sources(built, "pairs"), POLICY))
    with pytest.raises(ValueError, match="independent systems"):
        list(infer_episodes(request, parent, _sources(built, "pairs"), POLICY, contrasts=((X, X),)))
    # The budget is enforced before any evidence column is decoded.
    monkey = pytest.MonkeyPatch()
    monkey.setattr(derived, "_column", lambda *args: pytest.fail("decoded before the budget check"))
    try:
        with pytest.raises(ValueError, match="Episode inference need"):
            list(infer_episodes(request, parent, _sources(built, "pairs"), replace(POLICY, draws=10 ** 7),
                                budget_bytes=8 << 20))
        request = REQUESTS["correlation"]
        coordination = built[(X, "1")]["coordination"][0]
        with pytest.raises(ValueError, match="Paired inference need"):
            list(infer_paired(request, (coordination,), {coordination.key: _sources(built, "coordination")},
                              replace(POLICY, draws=10 ** 7), budget_bytes=8 << 20))
    finally:
        monkey.undo()


@pytest.mark.recovery
def test_interrupted_parent_publication_is_refused_then_resumed_records_match(tmp_path, monkeypatch):
    reference = _episodes(REQUESTS["rmst"], _build(tmp_path / "reference"), contrasts=((X, Y),))
    save = streaming.atomic_json

    def interruption(path, checkpoint):
        if checkpoint.get("next_part") == 2:
            raise RuntimeError("injected checkpoint failure")
        save(path, checkpoint)

    replica = (Y, "2")
    built = {r: solvated_replica(tmp_path / "resumed", r, W1[r], W2[r], RUNS, derived=DERIVED)
             for r in W1 if r != replica}
    with monkeypatch.context() as patch:
        patch.setattr(streaming, "atomic_json", interruption)
        with pytest.raises(RuntimeError, match="checkpoint failure"):
            solvated_replica(tmp_path / "resumed", replica, W1[replica], W2[replica], RUNS, derived=DERIVED)
    # The interrupted replica has no complete parent manifest: saved inference refuses it.
    request, source = built[(X, "1")]["pairs"]
    stale = {**built, replica: {"pairs": (request, replace(
        source, root=evidence_root(tmp_path / "resumed" / "-".join(replica), request.key),
        system=source.system))}}
    with pytest.raises((ValueError, FileNotFoundError)):
        _episodes(REQUESTS["rmst"], stale)
    # Resuming publishes exactly the uninterrupted evidence, so every derived record matches.
    built[replica] = solvated_replica(tmp_path / "resumed", replica, W1[replica], W2[replica], RUNS, derived=DERIVED)
    assert _episodes(REQUESTS["rmst"], built, contrasts=((X, Y),)) == reference


def _smallest_budget(run, whole=False):
    """The least budget (to 64 KiB) whose admission and preflight accept the run.

    ``whole`` runs each candidate to the end, for runs whose later identities are re-admitted.
    """
    low, high = 1 << 18, 64 << 20
    while high - low > 1 << 16:
        middle = (low + high) // 2
        try:
            for _ in run(middle) if whole else (next(run(middle)),):
                pass
            high = middle
        except ValueError as error:
            assert re.search("byte budget|bytes of memory", str(error)), error
            low = middle
    return high


def _pinned(root):
    """Every evidence path part under ``root``, held so it stays interned between runs.

    Interned strings are mortal on Python 3.13: path parts freed after the warm-up run and interned
    again by the measured run take fresh slots of the interpreter-wide table, whose rebuild is
    interpreter-global memory, not memory the run owns.
    """
    return [path.parts for path in root.rglob("*")]


def _peak(run, budget, root):
    """Run-owned traced peak after a warm-up run (imports, caches and interned evidence paths)."""
    import gc
    import tracemalloc

    pinned = _pinned(root)
    reference = list(run(budget))
    gc.collect()
    tracemalloc.start()
    try:
        base = tracemalloc.get_traced_memory()[0]
        records = list(run(budget))
        peak = tracemalloc.get_traced_memory()[1] - base
    finally:
        tracemalloc.stop()
    assert pinned and records == reference
    return peak, records


PAIRS = "contacts.contact_occupancy.pairs"
CONTACT_CONFIG = {
    "contacts": {"contact_occupancy": {"pairs": {"left": "name CA", "right": "name CA", "cutoff_A": 4.}}},
    "derived": {"restricted_mean_episode_duration": {"rmst": {"events": PAIRS, "horizon_ps": 3}},
                "event_survival_function": {"survival": {"events": PAIRS, "horizon_ps": 20, "duration_step_ps": 1}},
                "correlations": {"correlation": {"x": {"measurement": PAIRS, "group": ["A", "B"]},
                                                 "y": {"measurement": PAIRS, "group": ["A", "C"]}}}}}
CONTACTS, CONTACT_RMST, CONTACT_SURVIVAL, CONTACT_CORRELATION = measurement_requests({"analyses": CONTACT_CONFIG})


def _contact_sources(tmp_path, presence, stripe=1000, times=None, publish=None):
    """Dense saved contact presence of groups (A, B) and (A, C) per replica, written in fixed stripes.

    ``times`` optionally maps a replica to its sample times in ps (one per frame by default) and
    ``publish`` to the indices of the groups it publishes (both by default).
    """
    sources = {}
    for replica, column in presence.items():
        chosen = list((publish or {}).get(replica, (0, 1)))
        groups = tuple((("A", "B"), ("A", "C"))[i] for i in chosen)
        column = np.asarray(column, np.int64).reshape(len(column), -1)[:, [0, -1]][:, chosen]
        n, root = len(column), tmp_path / "-".join(replica)
        time = np.arange(n, dtype=float) if times is None or replica not in times else np.asarray(times[replica])
        binding = EvidenceBinding(CONTACTS.key, "a" * 64, "a" * 64, "b" * 64, False, CONTACTS.grouping)

        def batches():
            for lo in range(0, n, stripe):
                f = np.arange(lo, min(n, lo + stripe))
                grid = FrameGrid(replica, f, f, time[f], np.ones(len(f), bool), "c" * 64, "source", "trajectory")
                state = np.full((len(f), len(groups)), OBSERVED, np.uint8)
                support = np.ones((len(f), len(groups)), bool)
                yield EvidenceBatch(binding, grid, "pair_presence", "indicator", groups, column[f], state, support)
                yield EvidenceBatch(binding, grid, "pair_eligibility", "eligibility", groups, support, state, support)

        write_evidence(root, batches(), CONTACTS, encoding="npy", max_part_bytes=1 << 16)
        sources[replica] = ReplicaSource(root, binding, census_definition(binding.marker_population))
    return sources


def test_system_intervals_resample_replica_clusters_on_canonical_streams(tmp_path):
    # Five replicas per system: the percentile bounds fall inside the replica range, so they
    # depend on the exact canonical cluster stream of each system and ordinal.
    rng = np.random.default_rng(8)
    codes = {(system, str(j)): (rng.random(120) < p).astype(int)
             for system, p in ((X, .5), (Y, .6)) for j in range(1, 6)}
    sources = _contact_sources(tmp_path, codes)
    rows = _rows(infer_episodes(CONTACT_RMST, CONTACTS, sources, POLICY, contrasts=((X, Y),)), ("A", "B"))
    rmst = {replica: _oracle_rmst(list(column), 3.) for replica, column in codes.items()}
    manifests = {r: load_evidence_manifest(s.root) for r, s in sorted(sources.items())}
    def identity(system):
        return ((asdict(CONTACT_RMST.key), asdict(POLICY),
                 [(r, m.scientific_id, asdict(sources[r].system)) for r, m in manifests.items() if r[0] == system]),
                asdict(PhysicalWindow(0., 119.)))
    draws = {}
    for system in (X, Y):
        members = sorted(r for r in codes if r[0] == system)
        values = np.array([rmst[r] for r in members])
        draws[system] = np.array([values[_generator(POLICY.seed, j, *identity(system), ["A", "B"], system,
                                                    "replica_clusters").integers(5, size=5)].mean()
                                  for j in range(POLICY.draws)])
        record = rows["system", system, ()]
        assert record.value == pytest.approx(values.mean()) and not record.small_replica_warning
        low, high = record.confidence_interval
        assert values.min() < low < high < values.max()
        assert (low, high) == pytest.approx(tuple(np.quantile(draws[system], [.025, .975])))
    assert rows["contrast", Y, ()].confidence_interval == pytest.approx(
        tuple(np.quantile(draws[Y] - draws[X], [.025, .975])))


def _episode_requests(**runs):
    """Derived episode requests on the synthetic residue × residue contact parent."""
    events = "contacts.contact_occupancy.pairs"
    requests = measurement_requests({"analyses": {"contacts": CONTACT_CONFIG["contacts"], **nested("derived", {
        name: {**run, "events": events} for name, run in runs.items()})}})
    assert requests[0] == CONTACTS
    return {request.key.run_id: request for request in requests[1:]}


def _step_integral(coordinates, values, horizon):
    """The finite step sum of a saved right-continuous curve: each value holds until the next coordinate."""
    edges = np.r_[coordinates, horizon]
    return float(np.dot(values, np.diff(edges)))


def _steps_integral(steps, horizon):
    knots = [s.duration_ps for s in steps if s.duration_ps < horizon]
    values = [s.survival for s in steps if s.duration_ps < horizon]
    return float(np.dot([1., *values], np.diff([0., *knots, horizon])))


def test_saved_survival_steps_integrate_exactly_off_grid_and_on_irregular_durations(tmp_path):
    requests = _episode_requests(
        rmst={"estimator": "restricted_mean_episode_duration", "horizon_ps": 4},
        gridded={"estimator": "event_survival_function", "horizon_ps": 4, "duration_step_ps": 2},
        exact={"estimator": "event_survival_function", "horizon_ps": 4})
    # Two completed episodes lasting 1 and 3 ps: exact RMST(4) = 1 + 0.5·2 = 2 ps, whereas the
    # regular 2-ps grid alone ([1, 0.5, 0] at [0, 2, 4]) would integrate to 3 ps.
    codes = [0, 1, 1, 0, 1, 1, 1, 1, 0, 0]
    sources = _contact_sources(tmp_path / "offgrid", {(X, "1"): codes, (X, "2"): codes})
    rmst = _rows(infer_episodes(requests["rmst"], CONTACTS, sources, POLICY), ("A", "B"))
    assert rmst["replica", (X, "1"), ()].value == pytest.approx(2.)
    steps = rmst["replica", (X, "1"), ()].episode_support.steps
    assert [(s.duration_ps, s.at_risk, s.completed, s.censored, s.survival) for s in steps] == [
        (1., 2, 1, 0, .5), (3., 1, 1, 0, 0.)]
    for name in ("gridded", "exact"):
        rows = _rows(infer_episodes(requests[name], CONTACTS, sources, POLICY), ("A", "B"))
        coordinates = sorted(key[2][0] for key in rows if key[:2] == ("replica", (X, "1")))
        assert coordinates == ([0., 1., 2., 3., 4.] if name == "gridded" else [0., 1., 3., 4.])
        values = [rows["replica", (X, "1"), (t,)].value for t in coordinates]
        assert _step_integral(coordinates[:-1], values[:-1], 4.) == pytest.approx(2.)
    # Irregular physical durations (0.4-ps sampling) on many replicas: every saved survival curve, replica
    # or system, integrates to its saved RMST, which equals the exact kernel integral and its saved steps.
    rng = np.random.default_rng(12)
    codes = {(system, str(j)): (rng.random(90) < .55).astype(int) for system in (X, Y) for j in range(1, 4)}
    times = {replica: np.arange(90) * .4 for replica in codes}
    sources = _contact_sources(tmp_path / "irregular", codes, times=times)
    requests = _episode_requests(rmst={"estimator": "restricted_mean_episode_duration", "horizon_ps": 1.4},
                                 survival={"estimator": "event_survival_function", "horizon_ps": 1.4,
                                           "duration_step_ps": .7})
    rmst = _rows(infer_episodes(requests["rmst"], CONTACTS, sources, POLICY, contrasts=((X, Y),)), ("A", "B"))
    survival = _rows(infer_episodes(requests["survival"], CONTACTS, sources, POLICY, contrasts=((X, Y),)), ("A", "B"))
    for kind, who in [*(("replica", r) for r in codes), ("system", X), ("system", Y), ("contrast", Y)]:
        coordinates = sorted(key[2][0] for key in survival if key[:2] == (kind, who))
        values = [survival[kind, who, (t,)].value for t in coordinates]
        assert coordinates[-1] == 1.4 and None not in values
        assert _step_integral(coordinates[:-1], values[:-1], 1.4) == pytest.approx(rmst[kind, who, ()].value)
        if kind != "contrast":
            assert _steps_integral(rmst[kind, who, ()].episode_support.steps, 1.4) == pytest.approx(
                rmst[kind, who, ()].value)
    for replica, column in codes.items():
        oracle = [(d * .4, c) for d, o, c in _oracle_episodes(list(column)) if o]
        knots = sorted({round(d, 9) for d, _ in oracle if d < 1.4})
        assert set(knots) <= {round(t, 9) for t in coordinates}
        assert rmst["replica", replica, ()].episode_support.sampling_interval_ps == pytest.approx(.4)


def _canonical(counts):
    """k · 0.37 ps written to 12 significant digits, independently of the kernel."""
    return [float(f"{k * .37:.12g}") for k in counts]


def test_regular_grid_steps_and_rmst_match_interval_count_oracles_and_reconstruct_from_provenance(tmp_path):
    # Four replicas at 0.37-ps sampling from a shifted origin; RMST to three intervals (1.11 ps).
    origin, horizon = 1000.123, 1.11
    rng = np.random.default_rng(31)
    codes = {replica: np.r_[0, (rng.random(400) < .7).astype(int), 0]
             for replica in [(X, "1"), (X, "2"), (Y, "1"), (Y, "2")]}
    sources = _contact_sources(tmp_path, codes, times={r: origin + np.arange(402) * .37 for r in codes})
    requests = _episode_requests(rmst={"estimator": "restricted_mean_episode_duration", "horizon_ps": horizon},
                                 survival={"estimator": "event_survival_function", "horizon_ps": horizon})
    rmst = _rows(infer_episodes(requests["rmst"], CONTACTS, sources, POLICY, contrasts=((X, Y),)), ("A", "B"))
    survival = _rows(infer_episodes(requests["survival"], CONTACTS, sources, POLICY, contrasts=((X, Y),)), ("A", "B"))
    for replica, column in codes.items():
        record = rmst["replica", replica, ()]
        # Interval-count oracle: Kaplan–Meier on whole intervals, scaled by the cadence.
        assert record.value == pytest.approx(.37 * _oracle_rmst(list(column), 3), abs=1e-12)
        steps = record.episode_support.steps
        counts = sorted({d for d, onset, _ in _oracle_episodes(list(column)) if onset})
        kept = [k for k in counts if k <= 3]
        assert [s.duration_ps for s in steps] == _canonical(kept)
        assert [s.survival for s in steps] == pytest.approx([_oracle_survival(list(column), k) for k in kept])
        assert _steps_integral(steps, horizon) == pytest.approx(record.value, abs=1e-12)
        assert record.episode_support.sampling_interval_ps == .37 and record.episode_support.supported_through_ps \
            in (None, *(s.duration_ps for s in steps))
        coordinates = sorted(key[2][0] for key in survival if key[:2] == ("replica", replica))
        assert set(_canonical(k for k in counts if 0 < k < 3)) <= set(coordinates) and coordinates[-1] == horizon
        values = [survival["replica", replica, (t,)].value for t in coordinates]
        assert _step_integral(coordinates[:-1], values[:-1], horizon) == pytest.approx(record.value, abs=1e-12)
        # Episode bound tables are not duplicated: the record's provenance (receipts, window, gap
        # policy, cadence and identity) reconstructs them, and their steps, from the immutable parent.
        source = sources[replica]
        manifest = load_evidence_manifest(source.root)
        assert (manifest.grid_sha256,) == record.coverage_receipts
        assert (manifest.scientific_id,) == record.scientific_evidence_receipts
        support = record.episode_support
        samples, state, values = derived._column(manifest, source.root, record.window, record.group,
                                                 ("pair_presence",), 1 << 22)
        table = extract_episodes(
            EvidenceBatch(manifest.binding, samples, "pair_presence", "indicator", ("event",),
                          values["pair_presence"][:, None], state[:, None], (state == OBSERVED)[:, None]),
            samples, gap_policy=GapPolicy(support.gap_ps, support.convention), cadence_ps=support.sampling_interval_ps)
        oracle = _oracle_episodes(list(column))
        assert table.duration_ps.tolist() == _canonical(d for d, _, _ in oracle)
        assert table.onset_observed.tolist() == [o for _, o, _ in oracle]
        assert (~table.censored).tolist() == [c for _, _, c in oracle]
        np.testing.assert_array_equal(table.onset_ps, samples.time_ps[table.first])
        onset = table.onset_observed
        assert (support.episodes, support.completed, support.censored, support.unobserved_onset) == (
            int(onset.sum()), int((onset & ~table.censored).sum()), int((onset & table.censored).sum()),
            int((~onset).sum()))
        assert derived._steps(survival_curve(table, np.zeros(1)).restricted(horizon), horizon) == steps
    # System means, steps and contrasts keep their exact relations.
    for system in (X, Y):
        record = rmst["system", system, ()]
        members = [r for r in codes if r[0] == system]
        assert record.value == pytest.approx(np.mean([rmst["replica", r, ()].value for r in members]))
        assert _steps_integral(record.episode_support.steps, horizon) == pytest.approx(record.value)
    assert rmst["contrast", Y, ()].value == pytest.approx(rmst["system", Y, ()].value - rmst["system", X, ()].value)


def test_incomplete_horizon_support_keeps_descriptive_means_without_population_intervals(tmp_path):
    request = _episode_requests(rmst={"estimator": "restricted_mean_episode_duration", "horizon_ps": 3})["rmst"]
    rng = np.random.default_rng(4)

    def supported():
        return np.r_[0, (rng.random(80) < .6).astype(int), 0]

    unsupported = np.r_[[0] * 80, 1, 1]  # One episode censored at 1 ps: support ends before the horizon.
    codes = {**{(X, str(j)): supported() if j <= 3 else unsupported for j in range(1, 6)},
             **{(Y, str(j)): supported() if j <= 2 else unsupported for j in range(1, 6)}}
    sources = _contact_sources(tmp_path, codes)
    rows = _rows(infer_episodes(request, CONTACTS, sources, POLICY, contrasts=((X, Y),)), ("A", "B"))
    for system, count in ((X, 3), (Y, 2)):
        members = [(system, str(j)) for j in range(1, 6)]
        record = rows["system", system, ()]
        assert record.expected_replicas == tuple(members) and record.contributing_replicas == tuple(members[:count])
        assert record.value == pytest.approx(np.mean([rows["replica", r, ()].value for r in members[:count]]))
        assert record.confidence_interval is None and record.uncertainty_status == "unsupported"
        assert record.episode_support.status == "incomplete_support" and record.small_replica_warning
        assert {rows["replica", r, ()].episode_support.status for r in members[count:]} == {"horizon_unsupported"}
    contrast = rows["contrast", Y, ()]
    assert contrast.value == pytest.approx(rows["system", Y, ()].value - rows["system", X, ()].value)
    assert contrast.confidence_interval is None and contrast.small_replica_warning
    # With every expected replica supporting the horizon, the same five replicas get an interval.
    complete = {replica: supported() for replica in codes}
    rows = _rows(infer_episodes(request, CONTACTS, _contact_sources(tmp_path / "complete", complete), POLICY,
                                contrasts=((X, Y),)), ("A", "B"))
    assert rows["system", X, ()].episode_support.status == "supported"
    assert rows["system", X, ()].confidence_interval is not None and not rows["system", X, ()].small_replica_warning
    assert rows["contrast", Y, ()].confidence_interval is not None


def test_episode_histories_need_one_common_regular_sampling_interval(tmp_path):
    request = _episode_requests(rmst={"estimator": "restricted_mean_episode_duration", "horizon_ps": 3})["rmst"]
    codes = {replica: np.tile([0, 1, 1, 1, 0], 6) for replica in [(X, "1"), (X, "2"), (Y, "1"), (Y, "2")]}
    coarse = _contact_sources(tmp_path / "coarse", codes, times={(Y, "2"): np.arange(30) * 2.})
    with pytest.raises(ValueError, match="different sampling intervals"):
        list(infer_episodes(request, CONTACTS, coarse, POLICY, contrasts=((X, Y),)))
    # A missing trajectory interval (frames 10–14 absent) is not bridged.
    gap = np.r_[np.arange(10), np.arange(15, 35)].astype(float)
    missing = _contact_sources(tmp_path / "missing", codes, times={(X, "1"): gap})
    with pytest.raises(ValueError, match="not sampled at one regular physical interval"):
        list(infer_episodes(request, CONTACTS, missing, POLICY))


def test_bounded_episode_and_paired_inference_peaks_at_the_least_accepted_budget(tmp_path):
    # Four replicas of 8000 frames of two dense contact identities, written in 1000-frame stripes.
    rng = np.random.default_rng(5)
    sources = _contact_sources(tmp_path, {
        replica: np.column_stack([np.convolve(rng.random(8000) < .2, np.ones(4), "same") > 0 for _ in range(2)])
        for replica in [(X, "1"), (X, "2"), (Y, "1"), (Y, "2")]})
    policy = replace(POLICY, draws=100)

    def episodes(budget):
        return infer_episodes(CONTACT_SURVIVAL, CONTACTS, sources, policy, contrasts=((X, Y),), budget_bytes=budget)

    def paired(budget):
        return infer_paired(CONTACT_CORRELATION, (CONTACTS,), {CONTACTS.key: sources}, policy, contrasts=((X, Y),),
                            budget_bytes=budget)

    for run, count in ((episodes, 2 * 21 * 7), (paired, 7)):
        budget = _smallest_budget(run)
        peak, records = _peak(run, budget, tmp_path)
        assert len(records) == count and peak <= budget, (run.__name__, peak, budget)


def _streamed_peak(run, budget, root):
    """Run-owned traced peak while records are consumed one at a time (the caller keeps none).

    Returns the peak, the record count and a digest of every record's value and interval, which
    must match an unmeasured warm-up run.
    """
    import gc
    import tracemalloc

    def consume():
        digest, count = hashlib.sha256(), 0
        for record in run(budget):
            digest.update(repr((record.record_kind, record.replica, record.metric_coordinate, record.value,
                                record.confidence_interval)).encode())
            count += 1
            del record
        return count, digest.hexdigest()

    pinned = _pinned(root)
    reference = consume()
    gc.collect()
    tracemalloc.start()
    try:
        base = tracemalloc.get_traced_memory()[0]
        measured = consume()
        peak = tracemalloc.get_traced_memory()[1] - base
    finally:
        tracemalloc.stop()
    assert pinned and measured == reference
    return peak, measured[0]


def _released_columns(monkeypatch, tag):
    """Watch every decoded column: when a column is decoded, count the arrays of earlier decodes
    (another ``tag``) that are still alive. Only one replica's columns may be live at a time."""
    import weakref

    decoded, overlaps = [], []
    column = derived._column

    def watched(manifest, root, window, group, roles, budget):
        current = tag(manifest.replica, group)
        overlaps.append(sum(ref() is not None for owner, ref in decoded if owner != current))
        loaded = column(manifest, root, window, group, roles, budget)
        if loaded is not None:
            grid, state, values = loaded
            decoded.extend((current, weakref.ref(array)) for array in (
                grid.ordinals, grid.source_indices, grid.time_ps, grid.valid, state, *values.values()))
        return loaded

    monkeypatch.setattr(derived, "_column", watched)
    return overlaps


@pytest.mark.parametrize("kind", ["conditional", "correlation", "episodes"])
def test_decoded_columns_are_released_before_the_next_replica_is_decoded(tmp_path, monkeypatch, kind):
    # Paired features of one replica are decoded together; nothing of an earlier replica (or, for
    # episodes, of an earlier identity) may still be referenced across the generator's yields when
    # the next column is decoded, so one replica's columns bound the run-owned decode memory.
    if kind == "conditional":
        rng = np.random.default_rng(8)
        labels = {replica: "".join(rng.choice(list("HE"), 50)) for replica in [(X, "1"), (X, "2"), (Y, "1"),
                                                                               (Y, "2")]}
        request, parents, sources = _dssp_sasa(tmp_path, labels, {r: rng.random(50) for r in labels})
        overlaps = _released_columns(monkeypatch, lambda replica, group: replica)
        records = list(infer_paired(request, parents, sources, POLICY, contrasts=((X, Y),)))
    else:
        rng = np.random.default_rng(9)
        sources = _contact_sources(tmp_path, {replica: (rng.random((60, 2)) < .5).astype(int)
                                              for replica in [(X, "1"), (X, "2"), (Y, "1"), (Y, "2")]})
        if kind == "correlation":
            overlaps = _released_columns(monkeypatch, lambda replica, group: replica)
            records = list(infer_paired(CONTACT_CORRELATION, (CONTACTS,), {CONTACTS.key: sources}, POLICY,
                                        contrasts=((X, Y),)))
        else:
            overlaps = _released_columns(monkeypatch, lambda replica, group: (replica, group))
            records = list(infer_episodes(CONTACT_SURVIVAL, CONTACTS, sources, POLICY, contrasts=((X, Y),)))
    assert records and len(overlaps) >= 8 and not any(overlaps), overlaps


def test_oversized_survival_grid_is_refused_before_any_grid_or_column_is_built(tmp_path, monkeypatch):
    # 2**30 grid durations (an exact binary step dividing a 2**20-ps horizon) are counted from the
    # configuration's dimensions and refused before the grid or any parent column exists.
    requests = _episode_requests(
        oversized={"estimator": "event_survival_function", "horizon_ps": 2 ** 20, "duration_step_ps": 2 ** -10},
        coarse={"estimator": "event_survival_function", "horizon_ps": 2 ** 20, "duration_step_ps": 2 ** 18})
    sources = _contact_sources(tmp_path, {replica: [0, 1, 1, 0, 1, 0] for replica in [(X, "1"), (X, "2")]})

    def never(*args, **kwargs):
        raise AssertionError("built before admission")

    with monkeypatch.context() as patch:
        patch.setattr(derived, "_column", never)
        patch.setattr(derived, "_durations", never)
        patch.setattr(np, "arange", never)
        with pytest.raises(ValueError, match="bytes of memory.*coarsen duration_step_ps"):
            next(infer_episodes(requests["oversized"], CONTACTS, sources, POLICY, budget_bytes=1 << 30))
    # The same horizon on a five-point grid is admitted at the default budget.
    assert list(infer_episodes(requests["coarse"], CONTACTS, sources, POLICY))


def _many_durations(tmp_path, replicas, n=6000, origin=0.):
    """Residences of 1–80 frames separated by 1–3 vacant frames at 0.37-ps sampling: over a hundred
    episodes per replica and identity, whose observed spans split nominal ties in their last bits."""
    rng = np.random.default_rng(21)

    def history():
        column = []
        while len(column) < n:
            column += [1] * int(rng.integers(1, 81)) + [0] * int(rng.integers(1, 4))
        return column[:n]

    return _contact_sources(tmp_path, {replica: np.column_stack([history(), history()]) for replica in replicas},
                            times={replica: origin + np.arange(n) * .37 for replica in replicas})


def test_many_canonical_durations_and_replica_curves_are_admitted_before_any_decode(tmp_path, monkeypatch):
    # Six replicas per system of 6000 frames. Canonical regular-grid durations tie every nominal
    # span, so a 30-ps horizon keeps at most ⌊30/0.37⌋ + 2 = 83 knots per curve: the bound admitted
    # from the manifests before decoding is exact, and nothing is re-admitted afterwards.
    replicas = [(system, str(j)) for system in (X, Y) for j in range(1, 7)]
    sources = _many_durations(tmp_path, replicas)
    requests = _episode_requests(survival={"estimator": "event_survival_function", "horizon_ps": 30},
                                 rmst={"estimator": "restricted_mean_episode_duration", "horizon_ps": 30})
    policy = replace(POLICY, draws=50)
    charged = []
    charge = derived._episode_charge
    monkeypatch.setattr(derived, "_episode_charge", lambda *args, **kw: charged.append(dict(args[-1])) or charge(*args, **kw))
    for name in ("survival", "rmst"):
        def run(budget, request=requests[name]):
            return infer_episodes(request, CONTACTS, sources, policy, contrasts=((X, Y),), budget_bytes=budget)

        budget = _smallest_budget(run)
        charged.clear()
        peak, count = _streamed_peak(run, budget, tmp_path)
        assert peak <= budget, (name, peak, budget)
        # One admission per run (warm-up and measured), on the manifest bound of 83 knots per replica;
        # it already holds every identity's X−Y contrast unit.
        assert len(charged) == 2 and charged[0] == {replica: 83 for replica in replicas}, charged
        coordinates = count // (2 * (len(replicas) + 3))
        assert 40 < coordinates <= 2 + 81 if name == "survival" else coordinates == 1, (name, count)
        # Just below the least budget, the refusal precedes every column decode.
        with monkeypatch.context() as patch:
            patch.setattr(derived, "_column", lambda *args: pytest.fail("decoded before admission"))
            with pytest.raises(ValueError, match="byte budget|bytes of memory"):
                next(run(budget - (1 << 16)))


def test_knot_bound_is_corrected_from_the_validated_cadence_before_a_curve_is_built(tmp_path, monkeypatch):
    # A missing interval outside the inference window: the manifest's mean spacing (2.69 ps) bounds
    # the curve at 13 knots, but the projected history is regular at 0.37 ps and keeps up to 83. The
    # validated cadence corrects the bound and is charged before that replica's curve exists.
    replicas = [(X, "1"), (X, "2")]
    split = {replica: np.r_[np.arange(200) * .37, 1000 + np.arange(200) * .37] for replica in replicas}
    sources = _contact_sources(tmp_path / "split", {
        replica: np.column_stack([np.tile([0, 1, 1, 1, 1, 1, 0, 1], 50)] * 2) for replica in replicas},
        times=split)
    request = _episode_requests(rmst={"estimator": "restricted_mean_episode_duration", "horizon_ps": 30})["rmst"]
    policy = replace(POLICY, window_ps=(0., 199 * .37))
    curves, charged = [], []
    build, charge = derived._replica_curve, derived._episode_charge
    monkeypatch.setattr(derived, "_replica_curve", lambda *args: curves.append(1) or build(*args))
    monkeypatch.setattr(derived, "_episode_charge", lambda *args, **kw: charged.append(dict(args[-1])) or charge(*args, **kw))
    records = list(infer_episodes(request, CONTACTS, sources, policy))
    assert records and charged[0] == {replica: 13 for replica in replicas}
    assert charged[-1] == {replica: 83 for replica in replicas}
    # Knots dominate the charge here, so a budget that admits the manifest bound but not the
    # corrected one exists: each correction is charged after decoding times and before its curve.
    monkeypatch.setattr(derived, "KNOT_BYTES", 100_000)
    budget = _smallest_budget(lambda b: infer_episodes(request, CONTACTS, sources, policy, budget_bytes=b))
    curves.clear()
    charged.clear()
    with pytest.raises(ValueError, match="byte budget|bytes of memory"):
        list(infer_episodes(request, CONTACTS, sources, policy, budget_bytes=budget - (1 << 16)))
    # The first replica's corrected bound was admitted before its curve; the second replica's
    # correction is refused before its curve is built.
    assert len(curves) == 1 and charged == [{replica: 13 for replica in replicas}, {(X, "1"): 83, (X, "2"): 13},
                                            {replica: 83 for replica in replicas}], charged


def test_parent_manifests_are_charged_from_file_sizes_before_they_are_loaded(tmp_path, monkeypatch):
    from mdscope.core.evidence_io import manifest_retained_bytes
    from mdscope.statistics import common

    replicas = [(X, "1"), (X, "2"), (Y, "1"), (Y, "2")]
    sources = _contact_sources(tmp_path, {replica: np.tile([0, 1, 1, 0], 10) for replica in replicas})
    charge = sum(manifest_retained_bytes(source.root) for source in sources.values())
    request = _episode_requests(rmst={"estimator": "restricted_mean_episode_duration", "horizon_ps": 2})["rmst"]

    def episodes(budget):
        return list(infer_episodes(request, CONTACTS, sources, POLICY, budget_bytes=budget))

    def paired(budget):
        return list(infer_paired(CONTACT_CORRELATION, (CONTACTS,), {CONTACTS.key: sources}, POLICY,
                                 budget_bytes=budget))

    for run in (episodes, paired):
        with monkeypatch.context() as patch:
            patch.setattr(common, "load_evidence_manifest", lambda *args, **kwargs: pytest.fail("loaded"))
            # Half the budget is the decoder lease; the other half must cover the manifests first.
            with pytest.raises(ValueError, match="before its parent manifests are loaded"):
                run(2 * charge - 2)
        assert run(64 << 20)


def _identity_sources(tmp_path, labels, frames, stripe, replicas=None):
    """Saved contact presence of many residue-pair identities (A, label), two replicas per system.

    Each identity alternates geometric contact and no-contact dwells. Short stripes give one part
    per role, identity and stripe, so the manifests outweigh the decoded columns. ``stripe`` may map
    a replica to its own stripe length (an equal scientific identity in another physical layout),
    and ``replicas`` restricts the replicas written.
    """
    groups, sources = tuple(("A", label) for label in labels), {}
    for k, system in enumerate((X, Y)):
        for j in (1, 2):
            replica, rng = (system, str(j)), np.random.default_rng(10 * k + j)
            if replicas is not None and replica not in replicas:
                continue
            length = stripe[replica] if isinstance(stripe, dict) else stripe
            presence = np.zeros((frames, len(groups)), np.int64)
            for g in range(len(groups)):
                t, state = 0, rng.random() < .5
                while t < frames:
                    dwell = int(rng.geometric(.15 if state else .25))
                    presence[t:t + dwell, g], t, state = state, t + dwell, not state
            binding = EvidenceBinding(CONTACTS.key, "a" * 64, "a" * 64, "b" * 64, False, CONTACTS.grouping)

            def batches(presence=presence, replica=replica, binding=binding, length=length):
                for lo in range(0, frames, length):
                    f = np.arange(lo, min(frames, lo + length))
                    grid = FrameGrid(replica, f, f, f.astype(float), np.ones(len(f), bool), "c" * 64, "source",
                                     "trajectory")
                    state = np.full((len(f), len(groups)), OBSERVED, np.uint8)
                    support = np.ones(state.shape, bool)
                    yield EvidenceBatch(binding, grid, "pair_presence", "indicator", groups, presence[f], state, support)
                    yield EvidenceBatch(binding, grid, "pair_eligibility", "eligibility", groups, support, state, support)

            root = tmp_path / "-".join(replica)
            write_evidence(root, batches(), CONTACTS, encoding="npy", max_part_bytes=1 << 16)
            sources[replica] = ReplicaSource(root, binding, census_definition(binding.marker_population))
    return sources


def _manifest_split(sources, budget):
    """The decoder lease, the rest, the persistent charge and the reload allowance, from file sizes alone.

    Each retained manifest is charged 16 KiB + 5 bytes per file byte and one whole decode 16 KiB + 10
    bytes per file byte; the lease is half the budget or the largest reload allowance.
    """
    sizes = [(source.root / "manifest.json").stat().st_size for source in sources.values()]
    persistent, reload = sum(16384 + 5 * size for size in sizes), max(16384 + 10 * size for size in sizes)
    lease = max(budget // 2, reload)
    return lease, budget - lease, persistent, reload


def _identity_run(kind, sources):
    def run(budget):
        if kind == "episodes":
            return infer_episodes(CONTACT_SURVIVAL, CONTACTS, sources, POLICY, budget_bytes=budget)
        return infer_paired(CONTACT_CORRELATION, (CONTACTS,), {CONTACTS.key: sources}, POLICY, budget_bytes=budget)
    return run


def _least_accepted(run, low, high, resolution):
    """The least accepted budget in (low, high], to ``resolution`` bytes; low must be refused."""
    def accepted(budget):
        try:
            for _ in run(budget):
                pass
        except ValueError as error:
            assert re.search("byte budget|bytes of memory", str(error)), error
            return False
        return True

    assert accepted(high) and not accepted(low)
    while high - low > resolution:
        middle = (low + high) // 2
        low, high = (low, middle) if accepted(middle) else (middle, high)
    return high


def _refused_before_loading(monkeypatch, run, budget):
    from mdscope.statistics import common

    with monkeypatch.context() as patch:
        patch.setattr(common, "load_evidence_manifest", lambda *args, **kwargs: pytest.fail("loaded"))
        with pytest.raises(ValueError, match="before its parent manifests are loaded.* run with more memory"):
            next(run(budget))


def _traced_reloads(monkeypatch, run, budget):
    """Run once under tracemalloc and check every manifest reload of iter_evidence.

    iter_evidence reloads each admitted manifest once, when its first column is decoded (to refuse
    stale evidence), while every admitted manifest is retained; later columns reuse that check. The
    reload must come before any stripe of its column is read, after the previous column's generator
    is exhausted (so the lease is idle), and be released before the next. Returns the run-owned peak, the record count and each reload's
    live bytes at entry and transient peak. Callers warm the run first and pin evidence paths.
    """
    import gc
    import tracemalloc
    import weakref

    from mdscope.core import evidence_io

    load, events, previous, peaks = evidence_io.load_evidence_manifest, [], [], [0]
    read, iterate = evidence_io._read_rows, derived.iter_evidence

    def reload(root, **kwargs):
        assert all(ref() is None for ref in previous)
        before, peaks[0] = tracemalloc.get_traced_memory()[0], max(peaks[0], tracemalloc.get_traced_memory()[1])
        tracemalloc.reset_peak()
        manifest = load(root, **kwargs)
        events.append(("reload", before - base, tracemalloc.get_traced_memory()[1] - before))
        previous[:] = [weakref.ref(manifest)]
        return manifest

    def column(*args, **kwargs):
        events.append(("open",))
        try:
            yield from iterate(*args, **kwargs)
        finally:
            events.append(("close",))

    with monkeypatch.context() as patch:
        patch.setattr(evidence_io, "load_evidence_manifest", reload)
        patch.setattr(evidence_io, "_read_rows", lambda *args: events.append(("read",)) or read(*args))
        patch.setattr(derived, "iter_evidence", column)
        gc.collect()
        tracemalloc.start()
        try:
            base = tracemalloc.get_traced_memory()[0]
            count = sum(1 for _ in run(budget))
            peak = max(peaks[0], tracemalloc.get_traced_memory()[1]) - base
        finally:
            tracemalloc.stop()
    opened = [i for i, event in enumerate(events) if event == ("open",)]
    reloads = [event[1:] for event in events if event[0] == "reload"]
    assert count and opened and reloads and len(reloads) <= len(opened)
    assert all(events[i - 1] == ("open",) for i, event in enumerate(events) if event[0] == "reload")
    assert [event for event in events if event[0] in ("open", "close")] == [("open",), ("close",)] * len(opened)
    return peak, count, reloads


@pytest.mark.parametrize("kind", ["episodes", "paired"])
def test_metadata_heavy_parents_fit_the_metadata_half_and_reload_in_the_idle_lease(tmp_path, monkeypatch, kind):
    # Four replicas of six pair identities in 4-frame stripes: 300 parts per replica manifest, whose
    # persistent charge (not the decoded columns) decides the least accepted budget. Their lease
    # (half the budget) already holds the reload allowance, so the budget is not raised for it.
    sources = _identity_sources(tmp_path, ["B", "C", "R00", "R01", "R02", "R03"], 100, 4)
    run = _identity_run(kind, sources)
    persistent = _manifest_split(sources, 0)[2]
    _refused_before_loading(monkeypatch, run, 2 * persistent - 2)
    pinned = _pinned(tmp_path)
    budget = _least_accepted(run, 2 * persistent - 2, 2 * persistent + (1 << 20), 1 << 16)
    lease, available, _, reload = _manifest_split(sources, budget)
    assert lease == budget // 2 > reload
    peak, _, reloads = _traced_reloads(monkeypatch, run, budget)
    assert pinned and len(reloads) == len(sources)  # one stale-evidence check per manifest
    # Run-owned peak, after the search runs warmed imports, caches and interned evidence paths.
    assert peak <= budget
    for live, transient in reloads:
        assert live <= available and transient <= reload <= lease


@pytest.mark.parametrize("kind", ["episodes", "paired"])
def test_a_single_metadata_bound_replica_holds_its_reload_at_the_exact_least_budget(tmp_path, monkeypatch, kind):
    import sys

    # One replica of four pair identities in 1-frame stripes (480 parts): its reload, not half the
    # budget, sets the lease. On Python 3.11 that decode needs up to 1.6 times the manifest's
    # persistent charge, which the former half-budget lease covered only through unused retained
    # capacity.
    sources = _identity_sources(tmp_path, ["B", "C", "R00", "R01"], 60, 1, replicas=[(X, "1")])
    run = _identity_run(kind, sources)
    _, _, persistent, reload = _manifest_split(sources, 0)
    _refused_before_loading(monkeypatch, run, persistent + reload - 1)
    pinned = _pinned(tmp_path)
    budget = _least_accepted(run, persistent + reload - 1, persistent + reload + (1 << 18), 1)
    lease, available, _, _ = _manifest_split(sources, budget)
    assert lease == reload > budget // 2
    with pytest.raises(ValueError, match="byte budget|bytes of memory"):
        next(run(budget - 1))
    peak, _, reloads = _traced_reloads(monkeypatch, run, budget)
    assert pinned and len(reloads) == 1
    assert peak <= budget
    for live, transient in reloads:
        assert live <= available and transient <= lease
    if sys.version_info < (3, 12):
        assert max(transient for _, transient in reloads) > persistent


@pytest.mark.parametrize("kind", ["episodes", "paired"])
def test_unequal_parent_manifests_size_the_lease_by_the_largest_reload(tmp_path, monkeypatch, kind):
    # One replica written in 1-frame stripes (480 parts) and three in 30-frame stripes (16 parts
    # each), all of one scientific identity: the persistent charge of the four replicas no longer
    # bounds the largest reload, so the lease is raised to it before any manifest loads.
    big = (X, "1")
    sources = _identity_sources(tmp_path, ["B", "C", "R00", "R01"], 60,
                                {(system, j): 1 if (system, j) == big else 30 for system in (X, Y) for j in "12"})
    run = _identity_run(kind, sources)
    _, _, persistent, reload = _manifest_split(sources, 0)
    assert reload > persistent
    _refused_before_loading(monkeypatch, run, persistent + reload - 1)
    pinned = _pinned(tmp_path)
    budget = _least_accepted(run, persistent + reload - 1, persistent + reload + (1 << 20), 1 << 16)
    lease, available, _, _ = _manifest_split(sources, budget)
    assert lease == reload > budget // 2
    peak, _, reloads = _traced_reloads(monkeypatch, run, budget)
    assert pinned and len(reloads) == len(sources)
    assert peak <= budget
    for live, transient in reloads:
        assert live <= available and transient <= lease


def test_identity_curves_and_evaluations_are_released_before_the_next_identity_is_decoded(tmp_path, monkeypatch):
    import weakref

    rng = np.random.default_rng(9)
    sources = _contact_sources(tmp_path, {replica: (rng.random((80, 2)) < .6).astype(int)
                                          for replica in [(X, "1"), (X, "2"), (Y, "1"), (Y, "2")]})
    owned, overlaps = [], []
    unit, column = derived._EpisodeUnit, derived._column

    class WatchedUnit(unit):
        def __init__(self, *args):
            super().__init__(*args)
            curves = self.curves.values()
            owned.extend((self.group, weakref.ref(array)) for curve in curves if curve is not None
                         for array in (curve.knots, curve.survival, curve.values, curve.risk_at,
                                       curve.events_through))
            owned.append((self.group, weakref.ref(self.durations)))

    def watched_column(manifest, root, window, group, roles, budget):
        overlaps.append(sum(ref() is not None for owner, ref in owned if owner != group))
        return column(manifest, root, window, group, roles, budget)

    monkeypatch.setattr(derived, "_EpisodeUnit", WatchedUnit)
    monkeypatch.setattr(derived, "_column", watched_column)
    for name, run in _episode_requests(
            survival={"estimator": "event_survival_function", "horizon_ps": 6},
            rmst={"estimator": "restricted_mean_episode_duration", "horizon_ps": 6}).items():
        owned.clear()
        overlaps.clear()
        assert list(infer_episodes(run, CONTACTS, sources, POLICY, contrasts=((X, Y),)))
        # Four replicas per identity; the second identity's decodes see nothing of the first.
        assert len(overlaps) == 8 and owned and not any(overlaps), (name, overlaps)


@pytest.mark.parametrize(("run", "message"), [
    ({"estimator": "restricted_mean_episode_duration", "events": EVENTS}, "needs horizon_ps"),
    ({"estimator": "restricted_mean_episode_duration", "events": EVENTS, "horizon_ps": 2, "gap_ps": -1},
     "gap_ps must be a finite number ≥ 0"),
    ({"estimator": "restricted_mean_episode_duration", "events": EVENTS, "horizon_ps": 2, "hysteresis_A": 1},
     "does not use 'hysteresis_A'"),
    ({"estimator": "event_survival_function", "events": EVENTS, "horizon_ps": 2, "duration_step_ps": .3},
     "divide horizon_ps"),
    ({"estimator": "restricted_mean_episode_duration", "events": "contacts.coordination_count.coordination", "horizon_ps": 2},
     "cannot use coordination_count"),
    ({"estimator": "restricted_mean_episode_duration", "events": "contacts.contact_occupancy.x",
      "horizon_ps": 2}, "is not configured"),
    # Grouped presence persists over exchangeable partners: not one physical residence.
    ({"estimator": "restricted_mean_episode_duration", "events": BRIDGE, "horizon_ps": 2},
     "cannot define physical episodes: the shared bridge partner entity may change"),
    ({"estimator": "event_survival_function", "events": "contacts.contact_occupancy.typed",
      "horizon_ps": 2}, "cannot define physical episodes: a molecular-type or union axis"),
    ({"estimator": "restricted_mean_episode_duration", "events": "contacts.coordination_occupancy.occupied", "horizon_ps": 2},
     "cannot define physical episodes: coordination occupancy"),
    ({"estimator": "state_conditioned_mean", "state": {"measurement": BRIDGE, "group": list(PAIR)},
      "outcome": {"measurement": "contacts.coordination_count.coordination", "group": ["A:GLY:3", "SOL"]}},
     "present: true or false"),
    ({"estimator": "state_conditioned_mean", "state": {"measurement": BRIDGE, "group": list(PAIR), "present": True},
      "outcome": {"measurement": "contacts.coordination_count.coordination", "group": []}},
     "exact canonical group"),
    ({"estimator": "correlations", "x": {"measurement": "contacts.coordination_count.coordination", "group": ["A:GLY:1", "SOL"]},
      "y": {"measurement": "contacts.coordination_count.coordination", "group": ["A:GLY:1", "SOL"]}},
     "two different observables"),
    ({"estimator": "correlations", "method": "kendall",
      "x": {"measurement": "contacts.coordination_count.coordination", "group": ["A:GLY:1", "SOL"]},
      "y": {"measurement": "contacts.coordination_count.coordination", "group": ["A:GLY:3", "SOL"]}},
     "method must be one of pearson, spearman"),
    ({"estimator": "correlations", "x": {"measurement": "geometry.dihedral.phi", "group": ["a"]},
      "y": {"measurement": "contacts.coordination_count.coordination", "group": ["A:GLY:3", "SOL"]}},
     "cannot use dihedral"),
])
def test_derived_configuration_refusals(run, message):
    runs = {**RUNS, "typed": {"estimator": "contact_occupancy", **TYPED},
            "occupied": {"estimator": "coordination_occupancy", **TYPED, "axis_kinds": ["residue", "molecular_type"]}}
    with pytest.raises(ValueError, match=message):
        measurement_requests({"analyses": {**nested("contacts", runs), **nested("derived", {"bad": run})}})


def test_dssp_states_need_canonical_codes_and_population_targets_are_not_residences():
    for codes in ("HX", "HH"):
        with pytest.raises(ValueError, match="distinct codes"):
            _dssp_requests(codes=codes)
    with pytest.raises(ValueError, match="state.codes must be a nonblank string"):
        _dssp_requests(codes="")
    assert json.loads(dict(_dssp_requests(codes="GH")["state_conditioned_mean"].criterion_values)["state"])[
        "codes"] == "HG"  # Canonical DSSP order: the same state set has one identity.
    population = {"occupied": {"estimator": "coordination_occupancy", "left": "resname SOL", "right": "chainID A",
                               "cutoff_A": 3., "axis_kinds": ["molecular_type", "union"]}}
    with pytest.raises(ValueError, match="cannot define physical episodes: coordination occupancy"):
        measurement_requests({"analyses": {**nested("contacts", population), "derived": {
            "restricted_mean_episode_duration": {"rmst": {
                "horizon_ps": 2, "events": "contacts.coordination_occupancy.occupied"}}}}})
    # Derived requests depend only on their exact parents and are saved-only.
    for request in (REQUESTS[name] for name in DERIVED):
        assert request.coordinate_role == "saved" and not request.selections
    assert REQUESTS["rmst"].dependencies == (REQUESTS["pairs"].key,)
    assert REQUESTS["correlation"].dependencies == (REQUESTS["coordination"].key,)
    assert REQUESTS["conditional"].dependencies == (REQUESTS["bridge"].key, REQUESTS["coordination"].key)
