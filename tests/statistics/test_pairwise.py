"""Exact 20% union screen, unfiltered pair points and screened bounded inference (#366)."""

from dataclasses import asdict, replace
from fractions import Fraction
import hashlib
import json

import MDAnalysis as mda
from MDAnalysis.coordinates.memory import MemoryReader
import numpy as np
import pytest

from mdscope.config.runs import measurement_requests
from mdscope.contracts.measurements import estimator_definition
from mdscope.contracts.outputs import EvidenceBatch, EvidenceBinding, FrameGrid, ObservationState, PhysicalWindow
from mdscope.contracts.statistics import InferencePolicy, ReplicaSource
from mdscope.core.evidence_io import iter_evidence, load_evidence_manifest, write_evidence
from mdscope.pipeline import streaming
from mdscope.pipeline.observers import build_observers, evidence_root, plan_replica
from mdscope.statistics.common import DrawStream, draw_key, draw_rng, interval
from mdscope.statistics import pairwise
from mdscope.statistics.pairwise import infer_pairwise
from mdscope.statistics.scalar import ordered_contrast
from mdscope.statistics.selection import occupancy_union

from coordination_fixture import solvated_replica
from tests.resampling_oracle import moving_block_mean
from tests.system_definitions import census_definition
from analysis_runs import nested

OBSERVED, ABSENT, MISSING = (ObservationState.OBSERVED, ObservationState.ABSENT_POPULATION,
                             ObservationState.MISSING_OBSERVATION)
X, Y = "X", "Y"
POLICY = InferencePolicy(seed=11, draws=200, block_frames=2, min_effective=2, min_blocks=2)
HBONDS = {"left": "chainID A", "right": "chainID A", "hydrogens": "name H", "acceptors": "name O"}
COUNT, = measurement_requests({"analyses": {"hydrogen_bonds": {"hydrogen_bond_count": {"count": {**HBONDS}}}}})
N = 20


def _generator(seed, ordinal, *coordinate):
    """Independent statement of the canonical draw coordinate: a 128-bit identity key, one stream per ordinal."""
    payload = json.dumps([seed, *coordinate], separators=(",", ":"), ensure_ascii=True).encode()
    key = int.from_bytes(hashlib.blake2b(payload, digest_size=16).digest(), "little")
    bits = np.random.Philox(key=key)
    bits.state = {**bits.state, "state": {**bits.state["state"], "counter": np.array([0, 0, ordinal, 0], np.uint64)}}
    return np.random.Generator(bits)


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
    return replica, ReplicaSource(root, binding, census_definition(binding.marker_population))


def _system(binding, extra=None):
    """The census the binding attests; ``extra`` adds an unbound species, making another definition."""
    return census_definition({**dict(binding.marker_population), **(extra or {})})


def _sources(tmp_path):
    replicas = [(X, "1"), (X, "2"), (Y, "1"), (Y, "2")]
    return dict(_write(tmp_path, replica, column) for column, replica in enumerate(replicas))


def _by_group(records):
    out = {}
    for record in records:
        out.setdefault(record.group, []).append(record)
    return out


def test_screen_skips_only_inference_and_keeps_every_unfiltered_point(tmp_path):
    sources = _sources(tmp_path)
    screened = _by_group(infer_pairwise(COUNT, sources, POLICY, contrasts=((X, Y),)))
    everything = _by_group(infer_pairwise(COUNT, sources, POLICY, contrasts=((X, Y),), threshold=0))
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
    assert gap["replica", (X, "1")].value == 0. and gap["replica", (X, "1")].eligible_count == N - 1


def test_tiles_and_reversal_reuse_canonical_draws_and_exact_percentiles(tmp_path, monkeypatch):
    sources = _sources(tmp_path)
    reference = list(infer_pairwise(COUNT, sources, POLICY, contrasts=((X, Y),)))
    assert list(infer_pairwise(COUNT, sources, POLICY, contrasts=((X, Y),), tile_groups=1)) == reference
    reversed_ = list(infer_pairwise(COUNT, sources, POLICY, contrasts=((Y, X),), tile_groups=2))
    for forward, backward in zip(reference, reversed_):
        if forward.record_kind != "contrast":
            assert forward == backward
            continue
        assert backward == ordered_contrast(forward, reference=Y, target=X)
        if forward.confidence_interval is not None:
            assert backward.value == -forward.value
            assert backward.confidence_interval == (-forward.confidence_interval[1], -forward.confidence_interval[0])
    # Each replica decodes only the scheduled tile, one replica at a time.
    tiles = []
    read = pairwise._read_tile
    monkeypatch.setattr(pairwise, "_read_tile", lambda *a, **k: tiles.append(len(a[5])) or read(*a, **k))
    assert list(infer_pairwise(COUNT, sources, POLICY, contrasts=((X, Y),), tile_groups=2)) == reference
    assert max(tiles) == 2 and sum(tiles) == len(sources) * len(PRESENT)
    # Independent replica draws for one qualifying group: exact linear percentiles of all draws.
    replica = (X, "1")
    manifests = {r: load_evidence_manifest(s.root) for r, s in sorted(sources.items())}
    # A replica's draws are keyed by its own system's replicas, then its system's window.
    identity = ((asdict(COUNT.key), asdict(POLICY),
                 [(r, m.scientific_id, asdict(sources[r].system)) for r, m in manifests.items() if r[0] == X]),
                asdict(PhysicalWindow(0., N - 1.)))
    record = next(r for r in reference if r.group == ("exact", "p") and r.replica == replica)
    series = _count_series(sources[replica])
    prefix = np.r_[0., np.cumsum(series)]
    draws = [moving_block_mean(prefix, 2, _generator(POLICY.seed, j, *identity, ("exact", "p"), replica, "temporal"))
             for j in range(POLICY.draws)]
    assert record.confidence_interval == interval(draws)
    # Each ordinal is seekable: computing the draws in two batches, the later one first, changes nothing.
    batches = [moving_block_mean(prefix, 2, draw_rng(draw_key(POLICY.seed, *identity, ("exact", "p"), replica,
                                                               "temporal"), j))
               for j in (*range(100, 200), *range(100))]
    assert batches[100:] + batches[:100] == draws
    assert record.value == series.mean()


def _count_series(source):
    manifest = load_evidence_manifest(source.root)
    batch, = iter_evidence(manifest, source.root, replica=manifest.replica, key=COUNT.key, window=manifest.window,
                           groups=(("exact", "p"),), roles=("triplet_count",), budget_bytes=64 << 20)
    return batch.values[:, 0].astype(float).filled(np.nan)


def test_budget_and_identity_refusals(tmp_path):
    sources = _sources(tmp_path)
    with pytest.raises(ValueError, match="evidence and draws need"):
        list(infer_pairwise(COUNT, sources, replace(POLICY, draws=10 ** 6), budget_bytes=64 << 20))
    with pytest.raises(ValueError, match="independent systems"):
        list(infer_pairwise(COUNT, sources, POLICY, contrasts=((X, X),)))
    key = (X, "2")
    sources[key] = replace(sources[key], system=_system(sources[key].binding, {"POPC": 0}))
    with pytest.raises(ValueError, match="Incompatible scientific replica definitions"):
        list(infer_pairwise(COUNT, sources, POLICY))
    # Composition enrichment is a categorical matched-reference fold, not a pair or coordination product.
    composition, = measurement_requests({"analyses": {"contacts": {"composition_enrichment": {"x": {"left": "all", "right": "all", "cutoff_A": 3.,
              "axis_kinds": ["union", "molecular_type"]}}}}})
    with pytest.raises(ValueError, match="pair or coordination request"):
        list(infer_pairwise(composition, sources, POLICY))
    # Evidence of another measurement is refused at admission, before any read.
    coordination, = measurement_requests({"analyses": {"contacts": {"coordination_count": {"x": {"left": "all", "right": "all", "cutoff_A": 3.}}}}})
    with pytest.raises(ValueError, match="Incompatible saved coordination_count identity"):
        list(infer_pairwise(coordination, sources, POLICY))


# Positive end-to-end fixture: one N-H donor residue (SER 1) and one O acceptor residue (ALA 2).
ON, OFF = [[0, 0, 0], [1, 0, 0], [2.9, 0, 0]], [[0, 0, 0], [1, 0, 0], [8, 0, 0]]
PAIR = ("A:ALA:2", "A:SER:1")


def _hbond_replica(tmp_path, replica, pattern, *, acceptor_first=False, resids=(1, 2)):
    # The same chemistry in either topology order: the acceptor residue may come first.
    order = [2, 0, 1] if acceptor_first else [0, 1, 2]
    names, elements, residue = (np.array(["N", "H", "O"])[order], np.array(["N", "H", "O"])[order],
                                np.array([0, 0, 1])[order])
    atom_resindex = residue if not acceptor_first else 1 - residue
    topo = mda.Universe.empty(3, n_residues=2, atom_resindex=atom_resindex, trajectory=True)
    topo.add_TopologyAttr("bonds", [(order.index(0), order.index(1))])
    topo.add_TopologyAttr("names", names)
    topo.add_TopologyAttr("elements", elements)
    topo.add_TopologyAttr("chainIDs", ["A"] * 3)
    topo.add_TopologyAttr("resids", list(resids)[::-1] if acceptor_first else list(resids))
    topo.add_TopologyAttr("resnames", ["ALA", "SER"] if acceptor_first else ["SER", "ALA"])
    requests = measurement_requests({"analyses": {"hydrogen_bonds": {"hydrogen_bond_occupancy": {"occupancy": {**HBONDS}}, "hydrogen_bond_count": {"count": {**HBONDS}, "participation": {**HBONDS, "axis_kinds": ["residue", "union"]}}}}})
    root = tmp_path / "-".join(replica)
    plan = plan_replica(requests, topo, root, replica=replica, trajectory_id="-".join(replica))
    frames = np.array([np.array(ON if on else OFF)[order] for on in pattern], dtype=float)

    def reader():
        return topo.copy().load_new(frames, format=MemoryReader,
                                    dimensions=np.tile([20, 20, 20, 90, 90, 90], (len(frames), 1)))

    manifests = streaming.run_replica(plan, build_observers(plan), reader, root, chunk_frames=4, encoding="npy")
    return {key.run_id: (requests[[r.key for r in requests].index(key)],
                         ReplicaSource(evidence_root(root, key), manifest.binding, _system(manifest.binding)))
            for key, manifest in manifests.items()}


PATTERNS = {(X, "1"): [1, 0, 1, 1, 0, 0, 1, 0, 1, 0, 0, 1], (X, "2"): [0, 1, 1, 0, 0, 1, 0, 1, 0, 0, 1, 0],
            (Y, "1"): [0] * 12, (Y, "2"): [0] * 11 + [1]}


def test_hydrogen_bond_evidence_reaches_screened_pair_rows(tmp_path):
    # System Y binds the same residues in the opposite topology order.
    runs = {replica: _hbond_replica(tmp_path, replica, pattern, acceptor_first=replica[0] == Y)
            for replica, pattern in PATTERNS.items()}
    for run_id in ("occupancy", "count"):
        request = runs[(X, "1")][run_id][0]
        sources = {replica: run[run_id][1] for replica, run in runs.items()}
        records = _by_group(infer_pairwise(request, sources, POLICY, contrasts=((X, Y),)))
        pair = {(r.record_kind, r.system): r for r in records[PAIR]}
        assert {r.screening_status for r in records[PAIR]} == {"qualified"}
        # One triplet per present frame, so the count equals the occupancy here.
        assert pair["system", X].value == pytest.approx((6 / 12 + 5 / 12) / 2)
        assert pair["system", Y].value == pytest.approx(1 / 24)
        assert pair["contrast", Y].value == pytest.approx(1 / 24 - 11 / 24)
        assert pair["system", X].confidence_interval is not None
        # Same-residue groups have no possible pair in any system: unavailable, never zero.
        for group in (("A:ALA:2", "A:ALA:2"), ("A:SER:1", "A:SER:1")):
            assert {r.screening_status for r in records[group]} == {"unavailable"}
            assert {r.observation_status for r in records[group] if r.record_kind != "contrast"} == {ABSENT}


def test_participation_profiles_are_not_screened_as_pair_identities(tmp_path):
    runs = {replica: _hbond_replica(tmp_path, replica, pattern) for replica, pattern in PATTERNS.items()}
    inferred = {}
    for run_id in ("count", "participation"):
        request = runs[(X, "1")][run_id][0]
        sources = {replica: run[run_id][1] for replica, run in runs.items()}
        # A threshold above every occupancy screens each residue pair out of inference.
        inferred[run_id] = _by_group(infer_pairwise(request, sources, POLICY, contrasts=((X, Y),), threshold=.9))
    assert {r.screening_status for r in inferred["count"][PAIR]} == {"screened"}
    assert all(r.confidence_interval is None for r in inferred["count"][PAIR])
    # A residue's participation (every incident triplet, whatever its partner) is a residue profile,
    # not an interaction identity: no occupancy screen, and its inference runs.
    for residue in ("A:SER:1", "A:ALA:2"):
        rows = {(r.record_kind, r.system): r for r in inferred["participation"][residue, "union"]}
        assert {r.screening_status for r in rows.values()} == {"not_applicable"}
        assert rows["system", X].value == pytest.approx((6 / 12 + 5 / 12) / 2)
        assert rows["system", X].confidence_interval is not None


def test_pair_correspondence_is_canonical_not_topology_local(tmp_path):
    # Replica X2 numbers its residues differently: topology-local pair (0, 1) is not the same pair.
    runs = {replica: _hbond_replica(tmp_path, replica, pattern, resids=(5, 6) if replica == (X, "2") else (1, 2))
            for replica, pattern in PATTERNS.items()}
    request = runs[(X, "1")]["count"][0]
    sources = {replica: run["count"][1] for replica, run in runs.items()}
    with pytest.raises(ValueError, match="Pair identities differ between replicas"):
        list(infer_pairwise(request, sources, POLICY))
    # Across systems, an identity one system lacks is an absent population there, not a mismatch.
    del sources[(X, "2")]
    sources[(X, "1")] = _hbond_replica(tmp_path / "renumbered", (X, "1"), PATTERNS[(X, "1")],
                                        resids=(5, 6))["count"][1]
    records = _by_group(infer_pairwise(request, sources, POLICY))
    renumbered = {(r.record_kind, r.system): r for r in records["A:ALA:6", "A:SER:5"]}
    assert renumbered["system", Y].observation_status == ABSENT
    assert renumbered["system", X].value == pytest.approx(6 / 12)


# Five waters, three SOL and two TIP. Bonded frames: W1→W2 (SOL–SOL), W2→W4 (SOL→TIP), W5→W3 (TIP→SOL).
WATER_CENTERS = {"on": [[0, 0, 0], [2.9, 0, 0], [2.9, 10, 6], [5.8, 0, 0], [0, 10, 0]],
                 "off": [[0, 0, 0], [2.9, 0, 8], [2.9, 10, 6], [5.8, 0, -8], [0, 10, 0]]}
WATER_CENTERS["on"][2] = [2.9, 10, 0]
WATERS = {"hydrogens": "name H1 H2", "acceptors": "name O"}


def _water_replica(tmp_path, replica, pattern, runs):
    topo = mda.Universe.empty(15, n_residues=5, atom_resindex=np.repeat(np.arange(5), 3), trajectory=True)
    topo.add_TopologyAttr("bonds", [(3 * i, 3 * i + k) for i in range(5) for k in (1, 2)])
    topo.add_TopologyAttr("names", ["O", "H1", "H2"] * 5)
    topo.add_TopologyAttr("elements", ["O", "H", "H"] * 5)
    topo.add_TopologyAttr("resnames", ["SOL"] * 3 + ["TIP"] * 2)
    topo.add_TopologyAttr("resids", [1, 2, 3, 4, 5])
    topo.add_TopologyAttr("chainIDs", ["W"] * 15)
    requests = measurement_requests({"analyses": nested("hydrogen_bonds", runs)})
    root = tmp_path / "-".join(replica)
    plan = plan_replica(requests, topo, root, replica=replica, trajectory_id="-".join(replica),
                        species_anchors={"SOL": np.array([0, 3, 6]), "TIP": np.array([9, 12])})
    shape = np.array([[0, 0, 0], [.96, 0, 0], [0, .96, 0]])
    frames = np.array([(np.array(WATER_CENTERS["on" if on else "off"])[:, None] + shape).reshape(15, 3)
                       for on in pattern], dtype=float)

    def reader():
        return topo.copy().load_new(frames, format=MemoryReader,
                                    dimensions=np.tile([20, 20, 20, 90, 90, 90], (len(frames), 1)))

    manifests = streaming.run_replica(plan, build_observers(plan), reader, root, chunk_frames=5, encoding="npy")
    return {key.run_id: (next(r for r in requests if r.key == key),
                         ReplicaSource(evidence_root(root, key), manifest.binding,
                                       census_definition(manifest.binding.marker_population)))
            for key, manifest in manifests.items()}


def test_same_type_and_disjoint_directional_normalization_match_hand_references(tmp_path):
    typed = {"axis_kinds": ["molecular_type", "molecular_type"]}
    runs = {"same": {"estimator": "hbonds_per_reference_entity", "left": "resname SOL", "right": "resname SOL"},
            "disjoint": {"estimator": "hbonds_per_reference_entity", "left": "resname SOL", "right": "resname TIP"},
            "reverse": {"estimator": "hbonds_per_reference_entity", "left": "resname TIP", "right": "resname SOL"},
            "mixed": {"estimator": "hbonds_per_reference_entity", "left": "all", "right": "all"},
            "neighbors": {"estimator": "hbonded_neighbors_per_entity", "left": "all", "right": "all"}}
    runs = {name: {**spec, **WATERS, **typed} for name, spec in runs.items()}
    patterns = {(X, "1"): [1, 1, 0, 1, 0, 1, 1, 0, 1, 1], (X, "2"): [1, 0, 1, 1, 1, 0, 1, 1, 0, 1],
                (Y, "1"): [0, 0, 1, 0, 0, 0, 1, 0, 0, 0], (Y, "2"): [0, 1, 0, 0, 0, 0, 0, 0, 1, 0]}
    built = {replica: _water_replica(tmp_path, replica, pattern, runs) for replica, pattern in patterns.items()}
    bonded = {replica: sum(pattern) / len(pattern) for replica, pattern in patterns.items()}
    # Per bonded frame: H_SS = 1, H_ST = 2 (one donated each way), N_SOL = 3, N_TIP = 2.
    per_frame = {("same", ("SOL", "SOL")): 2 * 1 / 3, ("disjoint", ("SOL", "TIP")): 2 / 3,
                 ("reverse", ("TIP", "SOL")): 2 / 2, ("mixed", ("SOL", "SOL")): 2 * 1 / 3,
                 ("mixed", ("SOL", "TIP")): 2 / 3, ("mixed", ("TIP", "SOL")): 2 / 2, ("mixed", ("TIP", "TIP")): 0.,
                 ("neighbors", ("SOL", "SOL")): 2 * 1 / 3, ("neighbors", ("SOL", "TIP")): 2 / 3,
                 ("neighbors", ("TIP", "SOL")): 2 / 2}
    for run_id in runs:
        request = built[(X, "1")][run_id][0]
        sources = {replica: run[run_id][1] for replica, run in built.items()}
        records = _by_group(infer_pairwise(request, sources, POLICY, contrasts=((X, Y),), threshold=0))
        for (name, group), value in per_frame.items():
            if name != run_id:
                continue
            rows = {(r.record_kind, r.replica or r.system): r for r in records[group]}
            for replica in patterns:
                assert rows["replica", replica].value == pytest.approx(bonded[replica] * value)
            systems = {s: np.mean([bonded[r] * value for r in patterns if r[0] == s]) for s in (X, Y)}
            assert rows["system", X].value == pytest.approx(systems[X])
            assert rows["contrast", Y].value == pytest.approx(systems[Y] - systems[X])


def test_unique_hbonded_partners_are_screened_per_residue_type_identity(tmp_path):
    runs = {"unique": {"estimator": "unique_hbonded_partner_count", "left": "resname SOL", "right": "resname TIP",
                       "axis_kinds": ["residue", "molecular_type"], **WATERS}}
    patterns = {(X, "1"): [1, 1, 0, 1, 0, 1, 1, 0, 1, 1], (X, "2"): [1, 0, 1, 1, 1, 0, 1, 1, 0, 1],
                (Y, "1"): [0, 0, 1, 0, 0, 0, 1, 0, 0, 0], (Y, "2"): [0, 1, 0, 0, 0, 0, 0, 0, 1, 0]}
    built = {replica: _water_replica(tmp_path, replica, pattern, runs) for replica, pattern in patterns.items()}
    request = built[(X, "1")]["unique"][0]
    sources = {replica: run["unique"][1] for replica, run in built.items()}
    records = _by_group(infer_pairwise(request, sources, POLICY, contrasts=((X, Y),)))
    bonded = {replica: np.mean(pattern) for replica, pattern in patterns.items()}
    # Per bonded frame SOL 2 donates to TIP 4 and TIP 5 donates to SOL 3; SOL 1 bonds only SOL 2.
    for residue, per_frame, status in (("W:SOL:2", 1., "qualified"), ("W:SOL:3", 1., "qualified"),
                                       ("W:SOL:1", 0., "screened")):
        rows = {(r.record_kind, r.replica or r.system): r for r in records[residue, "TIP"]}
        assert {r.screening_status for r in rows.values()} == {status}
        for replica in patterns:
            assert rows["replica", replica].value == pytest.approx(bonded[replica] * per_frame)
        assert (rows["contrast", Y].confidence_interval is None) == (status == "screened")


def test_hbond_population_estimators_reach_screened_equal_target_means(tmp_path):
    typed = {"left": "resname SOL", "right": "resname TIP", "axis_kinds": ["molecular_type", "molecular_type"],
             **WATERS}
    runs = {"unique": {"estimator": "unique_hbonded_partner_count", **typed},
            "fraction": {"estimator": "connected_partner_fraction", **typed}}
    patterns = {(X, "1"): [1, 1, 0, 1, 0, 1, 1, 0, 1, 1], (X, "2"): [1, 0, 1, 1, 1, 0, 1, 1, 0, 1],
                (Y, "1"): [0, 0, 1, 0, 0, 0, 1, 0, 0, 0], (Y, "2"): [0, 1, 0, 0, 0, 0, 0, 0, 1, 0]}
    built = {replica: _water_replica(tmp_path, replica, pattern, runs) for replica, pattern in patterns.items()}
    bonded = {replica: np.mean(pattern) for replica, pattern in patterns.items()}
    # Per bonded frame SOL 2 donates to TIP 4 and TIP 5 to SOL 3. All three SOL entities are eligible,
    # each for both TIP entities: unique partners (1 + 1 + 0) / 3, fractions (1/2 + 1/2 + 0) / 3.
    for run_id, per_frame in (("unique", 2 / 3), ("fraction", 1 / 3)):
        request = built[(X, "1")][run_id][0]
        sources = {replica: run[run_id][1] for replica, run in built.items()}
        rows = {(r.record_kind, r.replica or r.system): r
                for r in infer_pairwise(request, sources, POLICY, contrasts=((X, Y),))}
        # A population × type group is an interaction identity, screened on any SOL-TIP H-bond.
        assert {r.screening_status for r in rows.values()} == {"qualified"}
        for replica in patterns:
            assert rows["replica", replica].value == pytest.approx(bonded[replica] * per_frame)
        systems = {s: np.mean([bonded[r] * per_frame for r in patterns if r[0] == s]) for s in (X, Y)}
        assert rows["contrast", Y].value == pytest.approx(systems[Y] - systems[X])
        assert rows["system", X].units == estimator_definition(request.key.estimator_id).units


def _enrichment_sources(tmp_path, counts, possible):
    """Synthetic enrichment evidence: ``counts[replica]`` are per-frame C_ab over GROUPS, ``possible`` P_ab."""
    request, = measurement_requests({"analyses": {"contacts": {"contact_pair_enrichment": {"e": {
        "left": "all", "right": "all", "cutoff_A": 3.,
        "axis_kinds": ["molecular_type", "molecular_type"]}}}}})
    definition = estimator_definition("contact_pair_enrichment")
    sources = {}
    for replica, frame_counts in counts.items():
        n = len(frame_counts)
        ident = f"{hash(replica) & (2 ** 64 - 1):064x}"
        binding = EvidenceBinding(request.key, ident, ident, ident, False, request.grouping)
        grid = FrameGrid(replica, np.arange(n), np.arange(n), np.arange(n, dtype=float), np.ones(n, bool),
                         ident, "source", "trajectory")
        state = np.full(frame_counts.shape, OBSERVED, dtype=np.uint8)
        support = state == OBSERVED
        payload = {"physical_pair_count": frame_counts,
                   "contact_total": np.repeat(frame_counts.sum(axis=1)[:, None], len(GROUPS), axis=1),
                   "observed_possible_pairs": np.broadcast_to(possible, frame_counts.shape),
                   "possible_total": np.full(frame_counts.shape, possible.sum()), "pair_eligibility": support}
        batches = []
        for role in definition.required_evidence_roles:
            unit = definition.evidence_role(role).unit
            if role == "pair_presence":
                sparse = np.argwhere(frame_counts > 0)
                batches.append(EvidenceBatch(binding, grid, role, unit, GROUPS, np.ones(len(sparse), np.uint8),
                                             state, support, sparse_indices=sparse, omitted_zero=True))
            else:
                batches.append(EvidenceBatch(binding, grid, role, unit, GROUPS, payload[role], state, support))
        root = tmp_path / "-".join(replica)
        write_evidence(root, batches, request, encoding="npy")
        sources[replica] = ReplicaSource(root, binding, _system(binding))
    return request, sources


GROUPS = (("L", "L"), ("L", "W"), ("W", "W"))
POSSIBLE = np.array([6, 12, 3])


def _reference_ratio(rows):
    """(Σ C_ab P_total) / (Σ C_total P_ab) for (C_ab, C_total) rows of one group."""
    denominator = (rows[:, 1] * POSSIBLE[GROUP]).sum()
    return (rows[:, 0] * POSSIBLE.sum()).sum() / denominator if denominator else np.nan


GROUP = 1


def _reference_blocks(n, block, rng):
    # Independent statement of the moving-block recipe: full blocks, then one tail block.
    full, tail = divmod(n, block)
    starts = list(rng.integers(0, n - block + 1, size=full))
    spans = [(int(s), int(s) + block) for s in starts]
    if tail:
        s = int(rng.integers(0, n - tail + 1))
        spans.append((s, s + tail))
    return spans


def _reference_system_draws(rows_by_replica, identity, system):
    replicas = sorted(rows_by_replica)
    draws = []
    for j in range(POLICY.draws):
        chosen = _generator(POLICY.seed, j, *identity(system), GROUPS[GROUP], system, "occurrences").integers(
            len(replicas), size=len(replicas))
        values = []
        for occurrence, index in enumerate(chosen):
            rows = rows_by_replica[replicas[index]]
            rng = _generator(POLICY.seed, j, *identity(system), GROUPS[GROUP], system, occurrence, replicas[index],
                             "temporal")
            spans = _reference_blocks(len(rows), POLICY.block_frames, rng)
            values.append(_reference_ratio(np.concatenate([rows[a:b] for a, b in spans])))
        draws.append(np.mean(values))
    return np.array(draws)


def test_pair_enrichment_ratio_of_sums_and_hierarchical_contrast_match_independent_reference(tmp_path):
    rng = np.random.default_rng(7)
    replicas = [(X, "1"), (X, "2"), (X, "3"), (Y, "1"), (Y, "2"), (Y, "3")]
    counts = {r: rng.poisson([1.5, 2.5, .7] if r[0] == X else [.8, 3.5, 1.2], size=(40, 3)) for r in replicas}
    request, sources = _enrichment_sources(tmp_path, counts, POSSIBLE)
    records = _by_group(infer_pairwise(request, sources, POLICY, contrasts=((X, Y),)))
    rows = {r: np.column_stack([c[:, GROUP], c.sum(axis=1)]) for r, c in counts.items()}
    got = {(r.record_kind, r.replica or r.system): r for r in records[GROUPS[GROUP]]}
    points = {r: _reference_ratio(rows[r]) for r in replicas}
    for replica in replicas:
        assert got["replica", replica].value == pytest.approx(points[replica], rel=1e-12)
    systems = {s: np.mean([points[r] for r in replicas if r[0] == s]) for s in (X, Y)}
    assert got["system", X].value == pytest.approx(systems[X], rel=1e-12)
    assert got["contrast", Y].value == pytest.approx(systems[Y] - systems[X], rel=1e-12)
    # Direct hierarchical contrast: replica occurrences and moving blocks resampled within each system.
    manifests = {r: load_evidence_manifest(s.root) for r, s in sorted(sources.items())}
    # A system's draws are keyed by its own replicas, then its own window.
    def identity(system):
        return ((asdict(request.key), asdict(POLICY),
                 [(r, m.scientific_id, asdict(sources[r].system)) for r, m in manifests.items() if r[0] == system]),
                asdict(PhysicalWindow(0., 39.)))
    draws = {s: _reference_system_draws({r: rows[r] for r in replicas if r[0] == s}, identity, s) for s in (X, Y)}
    assert got["system", X].confidence_interval == pytest.approx(interval(draws[X]), rel=1e-12)
    assert got["contrast", Y].confidence_interval == pytest.approx(interval(draws[Y] - draws[X]), rel=1e-12)
    assert got["contrast", Y].interval_method == "direct_hierarchical_moving_block"
    reversed_ = {(r.record_kind, r.system): r for r in infer_pairwise(request, sources, POLICY, contrasts=((Y, X),))
                 if r.group == GROUPS[GROUP]}
    assert reversed_["contrast", X].confidence_interval == pytest.approx(
        tuple(-x for x in interval(draws[Y] - draws[X])[::-1]), rel=1e-12)


def test_undefined_enrichment_draws_make_the_interval_unsupported(tmp_path):
    rng = np.random.default_rng(3)
    replicas = [(X, "1"), (X, "2"), (Y, "1"), (Y, "2")]
    counts = {r: rng.poisson([1.5, 2.5, .7], size=(40, 3)) for r in replicas}
    # X1 contacts only in frame 0: most resamples miss it and have no defined enrichment.
    counts[(X, "1")][1:] = 0
    request, sources = _enrichment_sources(tmp_path, counts, POSSIBLE)
    got = {(r.record_kind, r.replica or r.system): r for r in infer_pairwise(request, sources, POLICY,
                                                                              contrasts=((X, Y),))
           if r.group == GROUPS[GROUP]}
    first = counts[(X, "1")][0]
    # The point is defined; no draw with a zero summed denominator is dropped or ranked.
    assert got["replica", (X, "1")].value == pytest.approx(
        first[GROUP] * POSSIBLE.sum() / (first.sum() * POSSIBLE[GROUP]))
    for key in (("replica", (X, "1")), ("system", X), ("contrast", Y)):
        record = got[key]
        assert (record.confidence_interval, record.uncertainty_status, record.bootstrap_draws) == (
            None, "unsupported", 0)
    assert got["system", Y].confidence_interval is not None
    assert all(np.isfinite(got["system", Y].confidence_interval))


def test_empty_window_projection_is_refused_explicitly(tmp_path):
    sources = _sources(tmp_path)
    # The common window lies between two sampled frames.
    with pytest.raises(ValueError, match="no sampled frame in the inference window"):
        list(infer_pairwise(COUNT, sources, replace(POLICY, window_ps=(2.25, 2.75))))
    with pytest.raises(ValueError, match="share no physical coverage"):
        list(infer_pairwise(COUNT, sources, replace(POLICY, window_ps=(N + 1., N + 2.))))


# Three single-site protein residues and two single-site waters. W1 touches residues 1 and 2 (a bridge) on
# its pattern's frames; W2 touches residue 3 on its frames. Nothing else is within 3 Å.
def test_coordination_products_and_bridges_reach_inference_with_shape_aware_screening(tmp_path):
    contact = {"left": "chainID A", "right": "resname SOL", "cutoff_A": 3.}
    typed = {**contact, "axis_kinds": ["residue", "molecular_type"]}
    runs = {"coordination": {"estimator": "coordination_count", **typed},
            "union": {"estimator": "normalized_coordination_count", **contact,
                      "axis_kinds": ["union", "molecular_type"]},
            "fraction": {"estimator": "connected_partner_fraction", **typed},
            "occlusion": {"estimator": "residue_occlusion", **typed},
            "bridge": {"estimator": "shared_entity_bridge_occupancy", **typed},
            "occupancy": {"estimator": "coordination_occupancy", **typed},
            # Population targets (#347 amendment): the two waters are the SOL target population.
            "occupied": {"estimator": "coordination_occupancy", "left": "resname SOL", "right": "chainID A",
                         "cutoff_A": 3., "axis_kinds": ["molecular_type", "union"]},
            "fractions": {"estimator": "connected_partner_fraction", "left": "resname SOL", "right": "chainID A",
                          "cutoff_A": 3., "axis_kinds": ["molecular_type", "union"]}}
    # W2 meets residue 3 on exactly 1 of 10 frames in every replica: below 0.20 everywhere.
    w1 = {(X, "1"): [1, 1, 0, 1, 0, 1, 1, 0, 1, 0], (X, "2"): [0, 1, 1, 0, 1, 1, 0, 1, 1, 0],
          (Y, "1"): [0, 1, 0, 0, 0, 0, 1, 0, 0, 0], (Y, "2"): [1, 0, 0, 0, 0, 0, 0, 0, 1, 0]}
    w2 = {replica: [0] * index + [1] + [0] * (9 - index) for index, replica in enumerate(w1)}
    built = {replica: solvated_replica(tmp_path, replica, w1[replica], w2[replica], runs) for replica in w1}
    mean = {replica: (np.mean(w1[replica]), np.mean(w2[replica])) for replica in w1}

    def system(s, f):
        return np.mean([f(*mean[r]) for r in w1 if r[0] == s])

    # Per-frame references: one site per residue, two waters, three union sites; W1 counts once in the union.
    expected = {
        ("coordination", ("A:GLY:1", "SOL")): lambda a, b: a, ("coordination", ("A:GLY:3", "SOL")): lambda a, b: b,
        ("union", ("union", "SOL")): lambda a, b: (a + b) / 3,
        ("fraction", ("A:GLY:2", "SOL")): lambda a, b: a / 2, ("fraction", ("A:GLY:3", "SOL")): lambda a, b: b / 2,
        ("occlusion", ("A:GLY:1", "SOL")): lambda a, b: a, ("occlusion", ("A:GLY:3", "SOL")): lambda a, b: b,
        ("bridge", ("A:GLY:1", "A:GLY:2", "SOL")): lambda a, b: a,
        ("bridge", ("A:GLY:1", "A:GLY:3", "SOL")): lambda a, b: 0.,
        ("occupancy", ("A:GLY:1", "SOL")): lambda a, b: a, ("occupancy", ("A:GLY:3", "SOL")): lambda a, b: b,
        # Equal-target means over the two waters: W1 reaches residues 1 and 2, W2 residue 3, each
        # of the three residues eligible for both, so W1's fraction is 2/3 and W2's 1/3.
        ("occupied", ("SOL", "union")): lambda a, b: (a + b) / 2,
        ("fractions", ("SOL", "union")): lambda a, b: (2 * a / 3 + b / 3) / 2,
    }
    status = {("A:GLY:1", "SOL"): "qualified", ("A:GLY:2", "SOL"): "qualified", ("A:GLY:3", "SOL"): "screened",
              ("union", "SOL"): "not_applicable", ("A:GLY:1", "A:GLY:2", "SOL"): "qualified",
              ("A:GLY:1", "A:GLY:3", "SOL"): "screened", ("SOL", "union"): "not_applicable"}
    for run_id in runs:
        request = built[(X, "1")][run_id][0]
        sources = {replica: run[run_id][1] for replica, run in built.items()}
        records = _by_group(infer_pairwise(request, sources, POLICY, contrasts=((X, Y),)))
        for (name, group), f in expected.items():
            if name != run_id:
                continue
            rows = {(r.record_kind, r.replica or r.system): r for r in records[group]}
            assert {r.screening_status for r in rows.values()} == {status[group]}
            for replica in w1:
                assert rows["replica", replica].value == pytest.approx(f(*mean[replica]))
            assert rows["contrast", Y].value == pytest.approx(system(Y, f) - system(X, f))
            # Screened identities keep every point and skip only their draws.
            assert (rows["system", X].confidence_interval is None) == (status[group] == "screened")


def test_contact_counts_and_neighbors_per_entity_reach_inference(tmp_path):
    contact = {"right": "resname SOL", "cutoff_A": 3.}
    runs = {"count": {"estimator": "contact_count", "left": "chainID A", **contact,
                      "axis_kinds": ["residue", "molecular_type"]},
            "atoms": {"estimator": "atom_pair_contact_count", "left": "chainID A", **contact,
                      "axis_kinds": ["residue", "molecular_type"]},
            "neighbors": {"estimator": "contact_neighbors_per_entity", "left": "resname GLY", **contact,
                          "axis_kinds": ["molecular_type", "molecular_type"]}}
    w1 = {(X, "1"): [1, 1, 0, 1, 0, 1, 1, 0, 1, 0], (X, "2"): [0, 1, 1, 0, 1, 1, 0, 1, 1, 0],
          (Y, "1"): [0, 1, 0, 0, 0, 0, 1, 0, 0, 0], (Y, "2"): [1, 0, 0, 0, 0, 0, 0, 0, 1, 0]}
    w2 = {replica: [1] * 5 + [0] * 5 for replica in w1}
    built = {replica: solvated_replica(tmp_path, replica, w1[replica], w2[replica], runs, species=("GLY", "SOL"))
             for replica in w1}
    mean = {replica: (np.mean(w1[replica]), np.mean(w2[replica])) for replica in w1}
    # One atom per glycine and water: W1 meets glycines 1 and 2, W2 glycine 3, so physical and atom pair
    # counts agree per residue; each of the three glycines counts its SOL neighbours.
    expected = {("count", ("A:GLY:1", "SOL")): lambda a, b: a, ("count", ("A:GLY:3", "SOL")): lambda a, b: b,
                ("atoms", ("A:GLY:2", "SOL")): lambda a, b: a, ("atoms", ("A:GLY:3", "SOL")): lambda a, b: b,
                ("neighbors", ("GLY", "SOL")): lambda a, b: (2 * a + b) / 3}
    for (run_id, group), f in expected.items():
        request = built[(X, "1")][run_id][0]
        rows = {(r.record_kind, r.replica or r.system): r for r in _by_group(infer_pairwise(
            request, {replica: run[run_id][1] for replica, run in built.items()}, POLICY, contrasts=((X, Y),)))[group]}
        for replica in w1:
            assert rows["replica", replica].value == pytest.approx(f(*mean[replica]))
        systems = {s: np.mean([f(*mean[r]) for r in w1 if r[0] == s]) for s in (X, Y)}
        assert rows["contrast", Y].value == pytest.approx(systems[Y] - systems[X])
        assert rows["system", X].confidence_interval is not None
        assert rows["system", X].units == estimator_definition(request.key.estimator_id).units


PER_REFERENCE, = measurement_requests({"analyses": {"hydrogen_bonds": {"hbonds_per_reference_entity": {"r": {
    "left": "all", "right": "all", **{k: HBONDS[k] for k in (
        "hydrogens", "acceptors")}, "axis_kinds": ["molecular_type", "molecular_type"]}}}}})


def _wide_replica(tmp_path, replica, n, groups, seed):
    """Normalized pair evidence with large eligible reference populations, written in 500-frame stripes."""
    ident = f"{abs(hash(replica)):064x}"[-64:]
    binding = EvidenceBinding(PER_REFERENCE.key, ident, ident, ident, False, PER_REFERENCE.grouping)
    presence = (np.random.default_rng(seed).random((n, len(groups))) < .5).astype(np.int64)

    def batches():
        for lo in range(0, n, 500):
            f = np.arange(lo, min(n, lo + 500))
            grid = FrameGrid(replica, f, f, f.astype(float), np.ones(len(f), bool), ident, "source", "trajectory")
            state = np.full((len(f), len(groups)), OBSERVED, np.uint8)
            support = np.ones(state.shape, bool)
            sparse = np.argwhere(presence[f] > 0)
            population = np.broadcast_to(np.arange(len(groups)) + 10 ** 6, state.shape)
            yield EvidenceBatch(binding, grid, "triplet_incidence", "triplets", groups, 3 * presence[f], state, support)
            yield EvidenceBatch(binding, grid, "incidence_population", "entities", groups, population, state, support)
            yield EvidenceBatch(binding, grid, "pair_presence", "indicator", groups, np.ones(len(sparse), np.uint8),
                                state, support, sparse_indices=sparse, omitted_zero=True)
            yield EvidenceBatch(binding, grid, "pair_eligibility", "eligibility", groups, support, state, support)

    root = tmp_path / "-".join(replica)
    write_evidence(root, batches(), PER_REFERENCE, encoding="npy", max_part_bytes=1 << 17)
    return replica, ReplicaSource(root, binding, census_definition(binding.marker_population))


def test_completed_tiles_are_released_before_the_next_is_decoded(tmp_path, monkeypatch):
    import tracemalloc
    import weakref

    # Four replicas of 4000 frames and twelve normalized identities with populations above 10**6:
    # Force two groups per tile and verify that no completed column survives into the next tile.
    groups = tuple((f"T{i:02d}", f"U{i:02d}") for i in range(12))
    sources = dict(_wide_replica(tmp_path, (system, str(j)), 4000, groups, 3 * k + j)
                   for k, system in enumerate((X, Y)) for j in (1, 2))
    policy = replace(POLICY, draws=20, block_frames=4)
    budget = 10 << 20
    # One group per tile first, as the reference every tiled record must reproduce exactly. It also
    # makes the run's one-time imports and caches and interns every evidence part path: pathlib
    # interns each path component, and growing the interpreter-wide interned-string table is one
    # block (3.8 MB at 2**18 slots, 7.7 MB at 2**19 on Python 3.13) whose timing the strings
    # earlier tests interned decide, not memory the measured run owns.
    reference = [r.value for r in infer_pairwise(PER_REFERENCE, sources, policy, contrasts=((X, Y),),
                                                 budget_bytes=budget, tile_groups=1)]
    # Interned path parts are mortal on Python 3.13: freed after the reference run and interned again
    # by the next, each insertion takes a fresh slot of the interpreter-wide table, so its rebuild
    # could land inside the measured run. Holding every evidence path part keeps them interned.
    pinned = [path.parts for path in tmp_path.rglob("*")]
    tiles, completed, retained = [], [], []
    read = pairwise._read_tile

    def read_tile(*args, **kwargs):
        if not tiles or args[5] != tiles[-1]:
            retained.append(sum(column() is not None for column in completed))
            completed.clear()
        tiles.append(args[5])
        loaded = read(*args, **kwargs)
        completed.extend(weakref.ref(column) for times, state, values in loaded.values()
                         for column in (times, state, *(values or {}).values()))
        return loaded

    monkeypatch.setattr(pairwise, "_read_tile", read_tile)
    records = []
    tracemalloc.start()
    try:
        base = tracemalloc.get_traced_memory()[0]
        for record in infer_pairwise(PER_REFERENCE, sources, policy, contrasts=((X, Y),), budget_bytes=budget, tile_groups=2):
            records.append(record.value)
            del record
        peak = tracemalloc.get_traced_memory()[1] - base
    finally:
        tracemalloc.stop()
    assert len(tiles) // len(sources) >= 3 and max(map(len, tiles)) < len(groups)
    assert len(retained) >= 3 and not any(retained), retained
    assert pinned and peak <= budget, peak
    # Tiling never changes a record.
    assert records == reference


@pytest.mark.parametrize("ordinal", [0, 1, 7, 1999, 2 ** 32 + 5, 2 ** 63 - 1])
def test_draw_streams_are_the_jumped_philox_streams(ordinal):
    # Saved draws are defined as Philox(key).jumped(ordinal): constructing the stream at its counter
    # must give the same state and the same integers, so records never depend on how a draw is built.
    key = draw_key(POLICY.seed, ("identity",), ("group",), ("s", "r1"), "temporal")
    jumped = np.random.Philox(key=key).jumped(ordinal)
    built = draw_rng(key, ordinal)
    # A repositioned stream discards what an earlier ordinal left: here half of a 64-bit word.
    stream = DrawStream(key)
    stream.at(3).integers(0, 97, size=5, dtype=np.uint32)
    np.testing.assert_array_equal(stream.at(ordinal).integers(0, 97, size=64),
                                  draw_rng(key, ordinal).integers(0, 97, size=64))
    assert np.array_equal(built.bit_generator.state["state"]["counter"], jumped.state["state"]["counter"])
    assert np.array_equal(built.bit_generator.state["state"]["key"], jumped.state["state"]["key"])
    np.testing.assert_array_equal(built.integers(0, 97, size=64), np.random.Generator(jumped).integers(0, 97, size=64))
