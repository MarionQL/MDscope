"""Exact 20% union screen, unfiltered pair points and screened bounded inference (#366)."""

from dataclasses import asdict, replace
from fractions import Fraction

import MDAnalysis as mda
from MDAnalysis.coordinates.memory import MemoryReader
import numpy as np
import pytest

from mdscope.config.runs import measurement_requests
from mdscope.contracts.outputs import EvidenceBatch, EvidenceBinding, FrameGrid, ObservationState, PhysicalWindow
from mdscope.contracts.statistics import InferencePolicy
from mdscope.core.evidence_io import iter_evidence, load_evidence_manifest, write_evidence
from mdscope.pipeline import streaming
from mdscope.pipeline.observers import build_observers, evidence_root, plan_replica
from mdscope.statistics.common import interval, moving_block_mean, selected_rng
from mdscope.statistics.pairwise import PairSource, infer_pairwise
from mdscope.statistics.scalar import ordered_contrast
from mdscope.statistics.selection import occupancy_union

OBSERVED, ABSENT, MISSING = (ObservationState.OBSERVED, ObservationState.ABSENT_POPULATION,
                             ObservationState.MISSING_OBSERVATION)
X, Y = ("project", "X"), ("project", "Y")
POLICY = InferencePolicy(seed=11, draws=200, block_frames=2, min_effective=2, min_blocks=2)
HBONDS = {"left": "chainID A", "right": "chainID A", "hydrogens": "name H", "acceptors": "name O"}
COUNT, = measurement_requests({"analyses": {"hydrogen_bonds": {"runs": {
    "count": {"estimator": "hydrogen_bond_count", **HBONDS}}}}})
N = 20


def test_union_screen_is_exact_inclusive_and_separates_unresolved_support():
    assert occupancy_union({X: Fraction(1, 5)}).status == "qualified"
    assert occupancy_union({X: Fraction(7, 40), Y: Fraction(0)}).status == "screened"
    assert occupancy_union({X: 0.2}).status == "qualified"
    assert occupancy_union({X: np.nextafter(0.2, 0)}).status == "screened"
    # A qualifying system keeps a measured zero and an unresolved counterpart in inference.
    assert occupancy_union({X: Fraction(0), Y: Fraction(1, 5)}).qualifying == (Y,)
    assert occupancy_union({X: None, Y: Fraction(1, 2)}).status == "qualified"
    # No qualifier but unknown support is not a confirmed below-threshold identity.
    unresolved = occupancy_union({X: None, Y: Fraction(1, 10)})
    assert (unresolved.status, unresolved.unresolved) == ("unresolved", (X,))
    assert occupancy_union({}).status == "unavailable"
    assert occupancy_union({X: Fraction(1, 10)}, threshold=0.1).status == "qualified"
    with pytest.raises(ValueError, match="fraction"):
        occupancy_union({X: Fraction(6, 5)})


# Each group's per-replica present frames (out of N) or a non-observed state: X1, X2, Y1, Y2.
PRESENT = {
    ("exact", "p"): (4, 4, 0, 0),          # X = 1/5 qualifies; Y's legitimate zero keeps inference.
    ("below", "p"): (4, 3, 0, 0),          # X = 7/40, the next attainable value below 1/5: screened.
    ("low", "p"): (1, 0, 8, 8),            # A low valid X is retained because Y qualifies.
    ("absent", "p"): ("absent", "absent", 2, 2),  # Absent X is not zero; Y = 1/10 is a confirmed screen.
    ("absent", "q"): ("absent", "absent", 10, 10),
    ("gap", "p"): ("missing", 1, 2, 2),    # X has a missing frame: unresolved, never zero.
}


def _write(tmp_path, replica, column):
    root = tmp_path / "-".join(replica)
    ident = f"{hash(replica) & (2 ** 64 - 1):064x}"
    binding = EvidenceBinding(COUNT.key, ident, ident, ident, False, COUNT.grouping)
    grid = FrameGrid(replica, np.arange(N), np.arange(N), np.arange(N, dtype=float), np.ones(N, bool),
                     ident, "source", "trajectory")
    groups = tuple(PRESENT)
    presence = np.zeros((N, len(groups)), dtype=np.int64)
    state = np.full(presence.shape, OBSERVED, dtype=np.uint8)
    rng = np.random.default_rng(column)
    for j, entry in enumerate(PRESENT.values()):
        value = entry[column]
        if value == "absent":
            state[:, j] = ABSENT
            continue
        if value == "missing":
            state[3, j], value = MISSING, 0
        frames = rng.choice(np.flatnonzero(state[:, j] == OBSERVED), size=value, replace=False)
        presence[frames, j] = 1
    support = state == OBSERVED
    sparse = np.argwhere((presence > 0) & support)
    batches = (EvidenceBatch(binding, grid, "triplet_count", "triplets", groups, 2 * presence, state, support),
               EvidenceBatch(binding, grid, "pair_presence", "indicator", groups, np.ones(len(sparse), np.uint8),
                             state, support, sparse_indices=sparse, omitted_zero=True),
               EvidenceBatch(binding, grid, "pair_eligibility", "eligibility", groups, support, state, support))
    write_evidence(root, batches, COUNT, encoding="npy")
    return replica, PairSource(root, binding, f"fixture {replica[1]}")


def _sources(tmp_path):
    replicas = [(*X, "1"), (*X, "2"), (*Y, "1"), (*Y, "2")]
    return dict(_write(tmp_path, replica, column) for column, replica in enumerate(replicas))


def _by_group(records):
    out = {}
    for record in records:
        out.setdefault(record.group, []).append(record)
    return out


def test_screen_skips_only_inference_and_keeps_every_unfiltered_point(tmp_path):
    sources = _sources(tmp_path)
    screened = _by_group(infer_pairwise(COUNT, sources, POLICY, contrast=(X, Y)))
    everything = _by_group(infer_pairwise(COUNT, sources, POLICY, contrast=(X, Y), threshold=0))
    assert set(screened) == set(PRESENT)
    status = {group: {r.screening_status for r in records} for group, records in screened.items()}
    assert status == {("exact", "p"): {"qualified"}, ("below", "p"): {"screened"}, ("low", "p"): {"qualified"},
                      ("absent", "p"): {"screened"}, ("absent", "q"): {"qualified"},
                      ("gap", "p"): {"unresolved"}}
    for group, records in screened.items():
        # Count-only prerequisite: occupancy screens the count without producing occupancy records.
        assert {r.measurement for r in records} == {COUNT.key}
        assert len(records) == 7
        # The screen never changes a point, a state or a support count.
        assert [(r.value, r.observation_status, r.eligible_count) for r in records] == [
            (r.value, r.observation_status, r.eligible_count) for r in everything[group]]
        if status[group] != {"qualified"}:
            assert all(r.confidence_interval is None and r.bootstrap_draws == 0 for r in records)
    exact = {(r.record_kind, r.system): r for r in screened["exact", "p"]}
    # Two triplets per present frame: the count is twice the 1/5 occupancy.
    assert exact["system", X].value == pytest.approx(.4)
    assert exact["system", X].confidence_interval is not None
    # The qualifying identity keeps the other system's legitimate zero with its own interval.
    assert (exact["system", Y].value, exact["system", Y].confidence_interval) == (0., (0., 0.))
    below = {(r.record_kind, r.system): r for r in screened["below", "p"]}
    assert below["system", X].value == pytest.approx(2 * 7 / 40)
    low = {(r.record_kind, r.system): r for r in screened["low", "p"]}
    assert low["system", X].value == pytest.approx(2 * 1 / 40) and low["system", X].confidence_interval
    absent = {(r.record_kind, r.system): r for r in screened["absent", "q"]}
    assert (absent["system", X].value, absent["system", X].observation_status) == (None, ABSENT)
    assert absent["contrast", Y].value is None and absent["system", Y].confidence_interval is not None
    gap = {(r.record_kind, r.replica): r for r in screened["gap", "p"]}
    assert gap["replica", (*X, "1")].value == 0. and gap["replica", (*X, "1")].eligible_count == N - 1


def test_tiles_and_reversal_reuse_canonical_draws_and_exact_percentiles(tmp_path):
    sources = _sources(tmp_path)
    reference = list(infer_pairwise(COUNT, sources, POLICY, contrast=(X, Y)))
    assert list(infer_pairwise(COUNT, sources, POLICY, contrast=(X, Y), tile_groups=1)) == reference
    reversed_ = list(infer_pairwise(COUNT, sources, POLICY, contrast=(Y, X), tile_groups=2))
    for forward, backward in zip(reference, reversed_):
        if forward.record_kind != "contrast":
            assert forward == backward
            continue
        assert backward == ordered_contrast(forward, reference=Y, target=X)
        if forward.confidence_interval is not None:
            assert backward.value == -forward.value
            assert backward.confidence_interval == (-forward.confidence_interval[1], -forward.confidence_interval[0])
    # Independent replica draws for one qualifying group: exact linear percentiles of all draws.
    replica = (*X, "1")
    manifests = {r: load_evidence_manifest(s.root) for r, s in sorted(sources.items())}
    identity = (asdict(COUNT.key), asdict(PhysicalWindow(0., N - 1.)), asdict(POLICY),
                [(r, m.scientific_id, sources[r].definition) for r, m in manifests.items()])
    record = next(r for r in reference if r.group == ("exact", "p") and r.replica == replica)
    series = _count_series(sources[replica])
    rng = selected_rng(POLICY.seed, identity, ("exact", "p"), replica, "temporal")
    prefix = np.r_[0., np.cumsum(series)]
    draws = [moving_block_mean(prefix, 2, rng) for _ in range(POLICY.draws)]
    assert record.confidence_interval == interval(draws)
    assert record.value == series.mean()


def _count_series(source):
    manifest = load_evidence_manifest(source.root)
    batch, = iter_evidence(manifest, source.root, replica=manifest.replica, key=COUNT.key, window=manifest.window,
                           groups=(("exact", "p"),), roles=("triplet_count",), budget_bytes=64 << 20)
    return batch.values[:, 0].astype(float).filled(np.nan)


def test_budget_and_identity_refusals(tmp_path):
    sources = _sources(tmp_path)
    with pytest.raises(ValueError, match="exceed the inference budget"):
        list(infer_pairwise(COUNT, sources, replace(POLICY, draws=10 ** 6)))
    with pytest.raises(ValueError, match="independent systems"):
        list(infer_pairwise(COUNT, sources, POLICY, contrast=(X, X)))
    key = (*X, "2")
    sources[key] = replace(sources[key], definition="another chemistry")
    with pytest.raises(ValueError, match="Incompatible scientific pair definitions"):
        list(infer_pairwise(COUNT, sources, POLICY))
    occupancy, = measurement_requests({"analyses": {"contacts": {"runs": {
        "x": {"estimator": "coordination_count", "left": "all", "right": "all", "cutoff_A": 3.}}}}})
    with pytest.raises(ValueError, match="screened pair request"):
        list(infer_pairwise(occupancy, sources, POLICY))


# Positive end-to-end fixture: one N-H donor residue and one O acceptor residue.
ON, OFF = [[0, 0, 0], [1, 0, 0], [2.9, 0, 0]], [[0, 0, 0], [1, 0, 0], [8, 0, 0]]


def _hbond_replica(tmp_path, replica, pattern):
    topo = mda.Universe.empty(3, n_residues=2, atom_resindex=[0, 0, 1], trajectory=True)
    topo.add_TopologyAttr("bonds", [(0, 1)])
    topo.add_TopologyAttr("names", ["N", "H", "O"])
    topo.add_TopologyAttr("chainIDs", ["A"] * 3)
    requests = measurement_requests({"analyses": {"hydrogen_bonds": {"runs": {
        "occupancy": {"estimator": "hydrogen_bond_occupancy", **HBONDS},
        "count": {"estimator": "hydrogen_bond_count", **HBONDS}}}}})
    root = tmp_path / "-".join(replica)
    plan = plan_replica(requests, topo, root, replica=replica, trajectory_id="-".join(replica))
    frames = np.array([ON if on else OFF for on in pattern], dtype=float)

    def reader():
        return topo.copy().load_new(frames, format=MemoryReader,
                                    dimensions=np.tile([20, 20, 20, 90, 90, 90], (len(frames), 1)))

    manifests = streaming.run_replica(plan, build_observers(plan), reader, root, chunk_frames=4, encoding="npy")
    return {key.run_id: (requests[[r.key for r in requests].index(key)],
                         PairSource(evidence_root(root, key), manifest.binding, "N-H/O fixture"))
            for key, manifest in manifests.items()}


def test_hydrogen_bond_evidence_reaches_screened_pair_rows(tmp_path):
    patterns = {(*X, "1"): [1, 0, 1, 1, 0, 0, 1, 0, 1, 0, 0, 1], (*X, "2"): [0, 1, 1, 0, 0, 1, 0, 1, 0, 0, 1, 0],
                (*Y, "1"): [0] * 12, (*Y, "2"): [0] * 11 + [1]}
    runs = {replica: _hbond_replica(tmp_path, replica, pattern) for replica, pattern in patterns.items()}
    for run_id in ("occupancy", "count"):
        request = runs[(*X, "1")][run_id][0]
        sources = {replica: run[run_id][1] for replica, run in runs.items()}
        records = _by_group(infer_pairwise(request, sources, POLICY, contrast=(X, Y)))
        pair = {(r.record_kind, r.system): r for r in records["A:0", "A:1"]}
        assert {r.screening_status for r in records["A:0", "A:1"]} == {"qualified"}
        # One triplet per present frame, so the count equals the occupancy here.
        assert pair["system", X].value == pytest.approx((6 / 12 + 5 / 12) / 2)
        assert pair["system", Y].value == pytest.approx(1 / 24)
        assert pair["contrast", Y].value == pytest.approx(1 / 24 - 11 / 24)
        assert pair["system", X].confidence_interval is not None
        # Same-residue groups have no possible pair in any system: unavailable, never zero.
        for group in (("A:0", "A:0"), ("A:1", "A:1")):
            assert {r.screening_status for r in records[group]} == {"unavailable"}
            assert {r.observation_status for r in records[group] if r.record_kind != "contrast"} == {ABSENT}
