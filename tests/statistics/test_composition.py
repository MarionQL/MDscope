"""Composition-enrichment inference against independent pooled-fold and moving-block references (#365)."""

from dataclasses import asdict
from hashlib import sha256

import numpy as np
import pytest

from mdscope.config.runs import measurement_requests
from mdscope.contracts.outputs import EvidenceBatch, EvidenceBinding, FrameGrid, ObservationState
from mdscope.contracts.statistics import InferencePolicy, ReplicaSource
from mdscope.core.evidence_io import write_evidence
from mdscope.statistics import common
from tests.system_definitions import census_definition
from mdscope.statistics.composition import infer_composition

REQUEST, = measurement_requests({"analyses": {"contacts": {"composition_enrichment": {"shell": {
    "left": "name CA", "right": "resname SOL SOD CHL",
    "reference": "name CB", "cutoff_A": 4.}}}}})
TYPES = ("CHL", "SOD", "SOL")
SYSTEMS = ("apo", "holo")
OBSERVED = ObservationState.OBSERVED
POLICY = InferencePolicy(seed=7, draws=200, block_frames=4)


def saved(tmp_path, system, number, local, available, missing=()):
    """One replica's matched counts: ``local`` and ``available`` are (frames, types) arrays."""
    replica = (system, str(number))
    identity = sha256("/".join(replica).encode()).hexdigest()
    binding = EvidenceBinding(REQUEST.key, identity, identity, identity, True, ("molecular_type", "region"))
    n = len(local)
    grid = FrameGrid(replica, np.arange(n), np.arange(n), np.arange(n) * 2., np.ones(n, bool), identity, "source",
                     "trajectory")
    state = np.full(local.shape, OBSERVED, np.uint8)
    state[list(missing)] = ObservationState.MISSING_OBSERVATION
    observed = state == OBSERVED
    totals = {"local_count": local, "available_count": available,
              "local_total": np.repeat(np.where(observed, local, 0).sum(axis=1, keepdims=True), len(TYPES), 1),
              "available_total": np.repeat(np.where(observed, available, 0).sum(axis=1, keepdims=True), len(TYPES), 1)}
    root = tmp_path / "-".join(replica)
    write_evidence(root, (EvidenceBatch(binding, grid, role, "molecules", tuple((t, "contact") for t in TYPES),
                                        values.astype(np.int64), state, observed)
                          for role, values in totals.items()), REQUEST, encoding="npy")
    return replica, ReplicaSource(root, binding, census_definition(binding.marker_population))


def pooled_fold(local, available, column, keep):
    """Independent reference: (ΣC_s/ΣΣC)/(ΣA_s/ΣΣA) over the kept frames, None when undefined."""
    c, a = local[keep], available[keep]
    if c.sum() == 0 or a[:, column].sum() == 0:
        return None
    return (c[:, column].sum() / c.sum()) / (a[:, column].sum() / a.sum())


def counts(rng, n, scale):
    local = rng.poisson(scale, (n, len(TYPES)))
    local[:, 0] = 0  # CHL never reaches the contact shell: a measured zero composition share.
    available = rng.poisson(3, (n, len(TYPES))) + 1
    return local, available


def fixture(tmp_path, n=60):
    rng = np.random.default_rng(5)
    data = {(system, j): counts(rng, n, 1 + side + .5 * j) for side, system in enumerate(SYSTEMS) for j in (1, 2, 3)}
    sources = dict(saved(tmp_path, system, j, *data[system, j]) for system, j in data)
    return data, sources


def test_replica_system_and_contrast_folds_match_pooled_references(tmp_path):
    data, sources = fixture(tmp_path)
    records = list(infer_composition(REQUEST, sources, POLICY, contrasts=(SYSTEMS,)))
    for column, kind in enumerate(TYPES):
        rows = [r for r in records if r.group == (kind, "contact")]
        replicas = {r.replica: r for r in rows if r.record_kind == "replica"}
        points = {}
        for (system, j), (local, available) in data.items():
            expected = pooled_fold(local, available, column, slice(None))
            record = replicas[(system, str(j))]
            assert record.value == pytest.approx(expected) and record.units == "Fold"
            points.setdefault(system, []).append(expected)
        systems = {r.system: r for r in rows if r.record_kind == "system"}
        for system, values in points.items():
            assert systems[system].value == pytest.approx(np.mean(values))
        contrast, = (r for r in rows if r.record_kind == "contrast")
        assert contrast.value == pytest.approx(np.mean(points[SYSTEMS[1]]) - np.mean(points[SYSTEMS[0]]))
        assert all(r.screening_status == "not_applicable" for r in rows)
    # A type that never reaches a nonempty shell has fold zero, not an undefined fold, and its
    # all-zero draws are valid: the interval is the supported point interval (0, 0).
    chl = [r for r in records if r.group == ("CHL", "contact") and r.record_kind == "system"]
    assert all(r.value == 0. and r.confidence_interval == (0., 0.) for r in chl)


def test_moving_block_draws_resample_paired_frames_and_reverse_exactly(tmp_path):
    data, sources = fixture(tmp_path)
    forward = list(infer_composition(REQUEST, sources, POLICY, contrasts=(SYSTEMS,)))
    reverse = list(infer_composition(REQUEST, dict(reversed(tuple(sources.items()))), POLICY,
                                     contrasts=(SYSTEMS[::-1],)))
    for f, r in zip((x for x in forward if x.record_kind == "contrast"),
                    (x for x in reverse if x.record_kind == "contrast")):
        lo, hi = f.confidence_interval
        assert r.value == -f.value and r.confidence_interval == (-hi, -lo)
        assert f.interval_method == "direct_hierarchical_moving_block"
    # Independent replica reference: whole frames (all four counts) are resampled in moving
    # blocks and the pooled fold is recomputed from the resampled counts in every draw. A replica's
    # draws are keyed by its own system's replicas and window only.
    replica = (SYSTEMS[1], "2")
    window = asdict(next(x for x in forward if x.replica == replica).window)
    identity = (asdict(REQUEST.key), asdict(POLICY),
                [(other, source_manifest_id(source), asdict(source.system))
                 for other, source in sorted(sources.items()) if other[0] == replica[0]])
    local, available = data[SYSTEMS[1], 2]
    group = ("SOL", "contact")
    key = common.draw_key(POLICY.seed, identity, window, group, replica, "temporal")
    draws = []
    for ordinal in range(POLICY.draws):
        starts, stops = common.moving_blocks(len(local), 4, common.draw_rng(key, ordinal))
        rows = np.concatenate([np.arange(a, b) for a, b in zip(starts, stops)])
        draws.append(pooled_fold(local[rows], available[rows], 2, slice(None)))
    record, = (x for x in forward if x.record_kind == "replica" and x.replica == replica and x.group == group)
    assert record.confidence_interval == pytest.approx(tuple(np.quantile(draws, [.025, .975])))
    assert record.interval_method == "moving_block" and record.block_lengths == (4,)


def source_manifest_id(source):
    from mdscope.core.evidence_io import load_evidence_manifest
    return load_evidence_manifest(source.root).scientific_id


def test_empty_compositions_and_absent_references_are_undefined_and_draws_are_never_conditioned(tmp_path):
    rng = np.random.default_rng(9)
    n = 60
    sources = {}
    # Entirely empty local composition: every type's fold is undefined, never zero.
    empty = np.zeros((n, len(TYPES)), np.int64)
    sources.update([saved(tmp_path, SYSTEMS[0], 1, empty, rng.poisson(3, (n, 3)) + 1)])
    # A reference region that never holds SOD: the SOD fold is undefined, the others are defined.
    local, available = counts(rng, n, 2)
    available[:, 1] = 0
    sources.update([saved(tmp_path, SYSTEMS[0], 2, local, available)])
    # Contacts in one block only: resamples that miss it have an empty composition, so the
    # interval is unsupported rather than computed from the defined draws alone.
    sparse = np.zeros((n, len(TYPES)), np.int64)
    sparse[:4, 2] = 3
    sources.update([saved(tmp_path, SYSTEMS[1], 1, sparse, rng.poisson(3, (n, 3)) + 1)])
    # Missing frames keep the point estimate on the observed frames and remove temporal draws.
    local, available = counts(rng, n, 2)
    sources.update([saved(tmp_path, SYSTEMS[1], 2, local, available, missing=(7,))])
    records = {(r.replica, r.group): r for r in infer_composition(REQUEST, sources, POLICY)
               if r.record_kind == "replica"}
    for kind in TYPES:
        record = records[(SYSTEMS[0], "1"), (kind, "contact")]
        assert record.value is None and record.observation_status == ObservationState.INVALID_DENOMINATOR
    sod = records[(SYSTEMS[0], "2"), ("SOD", "contact")]
    assert sod.value is None and sod.observation_status == ObservationState.INVALID_DENOMINATOR
    assert records[(SYSTEMS[0], "2"), ("SOL", "contact")].value is not None
    sparse_sol = records[(SYSTEMS[1], "1"), ("SOL", "contact")]
    assert sparse_sol.value is not None and sparse_sol.confidence_interval is None
    assert sparse_sol.uncertainty_status == "unsupported"
    gap = records[(SYSTEMS[1], "2"), ("SOL", "contact")]
    keep = np.arange(n) != 7
    assert gap.value == pytest.approx(pooled_fold(local, available, 2, keep))
    assert gap.confidence_interval is None and gap.eligible_count == n - 1


def test_composition_inference_refuses_other_requests(tmp_path):
    other, = measurement_requests({"analyses": {"contacts": {"coordination_count": {"count": {
        "left": "name CA", "right": "resname SOL", "cutoff_A": 4.}}}}})
    with pytest.raises(ValueError, match="composition-enrichment"):
        list(infer_composition(other, {}))
