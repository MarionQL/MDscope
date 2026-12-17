"""Unique partners, touched sites, matched composition and shared-entity bridges (#365)."""

import MDAnalysis as mda
from MDAnalysis.coordinates.memory import MemoryReader
import numpy as np
import pytest

from mdscope.analyses.contacts import pairs
from mdscope.analyses.contacts.bridges import bridge_presence
from mdscope.core.resources import Allowance, MemoryLimitError
from mdscope.config.runs import measurement_requests
from mdscope.contracts.outputs import ObservationState
from mdscope.core.evidence_io import iter_evidence
from mdscope.pipeline import streaming
from mdscope.pipeline.observers import build_observers, evidence_root, plan_replica
from analysis_runs import nested

REPLICA = ("s", "r")
OBSERVED, ABSENT, MISSING = (ObservationState.OBSERVED, ObservationState.ABSENT_POPULATION,
                             ObservationState.MISSING_OBSERVATION)
TARGETS, PARTNERS = "chainID A", "name OW NA"
ANCHORS = {"SOL": np.array([3, 6]), "SOD": np.array([9]), "CHL": np.array([], dtype=int)}
# Frame 0: water W1 touches both target residues (T0 at two sites); W2 and the ion are far.
# Frame 1: W1 touches only residue 0 and W2 only residue 1; the ion is still far.
FRAMES = [[[0, 0, 0], [1, 0, 0], [4, 0, 0], [2, 1, 0], [2, 1.9, 0], [2, 1, .9],
           [10, 10, 10], [10, 10.9, 10], [10, 10, 10.9], [15, 15, 15]],
          [[0, 0, 0], [1, 0, 0], [4, 0, 0], [-1.5, 0, 0], [-1.5, .9, 0], [-1.5, 0, .9],
           [5.5, 0, 0], [5.5, .9, 0], [5.5, 0, .9], [15, 15, 15]]]


def _topology():
    topo = mda.Universe.empty(10, n_residues=5, atom_resindex=[0, 0, 1, 2, 2, 2, 3, 3, 3, 4], trajectory=True)
    topo.add_TopologyAttr("bonds", [(3, 4), (3, 5), (6, 7), (6, 8)])
    topo.add_TopologyAttr("names", ["C", "C", "C", "OW", "HW", "HW", "OW", "HW", "HW", "NA"])
    topo.add_TopologyAttr("chainIDs", ["A"] * 3 + ["W"] * 6 + ["I"])
    topo.add_TopologyAttr("resnames", ["GLY", "GLY", "SOL", "SOL", "SOD"])
    topo.add_TopologyAttr("resids", [1, 2, 1, 2, 1])
    return topo


def _run(tmp_path, runs, frames=FRAMES, *, observers=build_observers, chunk=1):
    requests = measurement_requests({"analyses": nested("contacts", runs)})
    topo = _topology()
    plan = plan_replica(requests, topo, tmp_path, replica=REPLICA, trajectory_id="coordination",
                        species_anchors=ANCHORS)
    frames = np.asarray(frames, dtype=float)

    def reader():
        return topo.copy().load_new(frames, format=MemoryReader,
                                    dimensions=np.tile([20, 20, 20, 90, 90, 90], (len(frames), 1)))

    manifests = streaming.run_replica(plan, observers(plan), reader, tmp_path, chunk_frames=chunk, encoding="npy")
    out = {}
    for key, manifest in manifests.items():
        for stream in manifest.streams:
            stripes = list(iter_evidence(manifest, evidence_root(tmp_path, key), replica=REPLICA, key=key,
                                         window=manifest.window, groups=(stream.group,), roles=(stream.role,),
                                         budget_bytes=4 << 20))
            out[key.run_id, stream.role, stream.group] = (
                np.ma.concatenate([batch.values[:, 0] for batch in stripes]).tolist(),
                np.concatenate([batch.state[:, 0] for batch in stripes]).tolist())
    return manifests, out


def _run_spec(estimator, **options):
    return {"estimator": estimator, "left": TARGETS, "right": PARTNERS, "cutoff_A": 3.,
            "axis_groups": [[], ["CHL", "SOD", "SOL"]], **options}


def test_unique_partners_touched_sites_and_one_shared_search(tmp_path, monkeypatch):
    calls = []
    original = pairs.contact_pairs

    def tracked(*args, **kwargs):
        calls.append(kwargs["cutoff"])
        return original(*args, **kwargs)

    monkeypatch.setattr(pairs, "contact_pairs", tracked)
    runs = {"union": _run_spec("coordination_count"),
            "residue": _run_spec("coordination_count", axis_kinds=["residue", "molecular_type"]),
            "normalized": _run_spec("normalized_coordination_count", axis_kinds=["residue", "molecular_type"]),
            "connected": _run_spec("connected_partner_fraction"),
            "occupancy": _run_spec("coordination_occupancy", axis_kinds=["residue", "molecular_type"]),
            "occlusion": _run_spec("residue_occlusion", axis_kinds=["residue", "union"], axis_groups=[[], []]),
            "pairs": {"estimator": "contact_count", "left": TARGETS, "right": PARTNERS, "cutoff_A": 3.,
                      "axis_kinds": ["residue", "molecular_type"]},
            "bridge": _run_spec("shared_entity_bridge_occupancy", axis_kinds=["residue", "molecular_type"])}
    _, values = _run(tmp_path, runs)
    # Every run shares the target × partner atoms: one search per frame at the common cutoff.
    assert calls == [3., 3.]
    # One water touching both residues (and two sites of residue 0) is one union partner.
    assert values["union", "unique_partner_count", ("union", "SOL")] == ([1, 2], [OBSERVED] * 2)
    assert values["residue", "unique_partner_count", ("A:GLY:1", "SOL")] == ([1, 1], [OBSERVED] * 2)
    assert values["residue", "unique_partner_count", ("A:GLY:2", "SOL")] == ([1, 1], [OBSERVED] * 2)
    assert values["residue", "unique_partner_count", ("A:GLY:1", "SOD")] == ([0, 0], [OBSERVED] * 2)
    # The declared but absent species is unsupported, never a measured zero.
    assert values["residue", "unique_partner_count", ("A:GLY:1", "CHL")] == ([None, None], [ABSENT] * 2)
    assert values["normalized", "site_population", ("A:GLY:1", "SOL")] == ([2, 2], [OBSERVED] * 2)
    assert values["connected", "partner_population", ("union", "SOL")] == ([2, 2], [OBSERVED] * 2)
    # A residue target is one target unit: occupancy is its 0/1 occupied count over one eligible target.
    assert values["occupancy", "occupied_target_count", ("A:GLY:2", "SOD")] == ([0, 0], [OBSERVED] * 2)
    assert values["occupancy", "occupied_target_count", ("A:GLY:2", "SOL")] == ([1, 1], [OBSERVED] * 2)
    assert values["occupancy", "target_population", ("A:GLY:2", "SOL")] == ([1, 1], [OBSERVED] * 2)
    # The union's one connected fraction: 1 of 2 eligible waters, then both.
    assert values["connected", "connected_fraction_sum", ("union", "SOL")] == ([.5, 1.], [OBSERVED] * 2)
    assert values["connected", "target_population", ("union", "SOL")] == ([1, 1], [OBSERVED] * 2)
    assert values["occlusion", "touched_site_count", ("A:GLY:1", "union")] == ([2, 2], [OBSERVED] * 2)
    assert values["occlusion", "touched_site_count", ("A:GLY:2", "union")] == ([1, 1], [OBSERVED] * 2)
    assert values["occlusion", "site_population", ("A:GLY:1", "union")] == ([2, 2], [OBSERVED] * 2)
    # The same water bridges both residues in frame 0; distinct waters in frame 1 do not.
    assert values["bridge", "shared_presence", ("A:GLY:1", "A:GLY:2", "SOL")] == ([1, 0], [OBSERVED] * 2)
    assert values["bridge", "shared_presence", ("A:GLY:1", "A:GLY:2", "CHL")] == ([None, None], [ABSENT] * 2)


def test_composition_counts_are_matched_exposures(tmp_path):
    _, values = _run(tmp_path, {"composition": _run_spec("composition_enrichment")})
    sol = {role: values["composition", role, ("SOL", "contact")][0] for role in
           ("local_count", "available_count", "local_total", "available_total")}
    assert sol == {"local_count": [1, 2], "available_count": [2, 2], "local_total": [1, 2],
                   "available_total": [3, 3]}
    assert values["composition", "local_count", ("SOD", "contact")][0] == [0, 0]
    assert values["composition", "local_count", ("CHL", "contact")][1] == [ABSENT] * 2
    # Matched fold (C_s/ΣC)/(A_s/ΣA) in frame 0: SOL (1/1)/(2/3) = 1.5, SOD 0.
    fold = (np.array(sol["local_count"]) / sol["local_total"]) / (np.array(sol["available_count"]) / 3)
    np.testing.assert_allclose(fold, [1.5, 1.5])


def test_empty_populations_publish_unavailable_evidence_not_zeros(tmp_path):
    # A partner (or target) selection matching no atoms has no eligible group: every
    # cell is an absent population, never a measured zero, for every estimator.
    estimators = {"coordination_count": {}, "composition_enrichment": {}, "connected_partner_fraction": {},
                  "normalized_coordination_count": {"axis_kinds": ["residue", "molecular_type"]},
                  "coordination_occupancy": {"axis_kinds": ["residue", "molecular_type"]},
                  "residue_occlusion": {"axis_kinds": ["residue", "union"], "axis_groups": [[], []]},
                  "shared_entity_bridge_occupancy": {"axis_kinds": ["residue", "molecular_type"]}}
    for side in ("right", "left"):
        runs = {estimator: _run_spec(estimator, **options, **{side: "name XYZ"})
                for estimator, options in estimators.items()
                if not (side == "left" and estimator == "shared_entity_bridge_occupancy")}
        _, values = _run(tmp_path / side, runs)
        assert {run for run, _, _ in values} == set(runs)
        for (run, role, group), (cells, states) in values.items():
            assert cells == [None, None] and states == [ABSENT] * 2, (side, run, role, group)
    with pytest.raises(ValueError, match="at least two target residues"):
        _run(tmp_path / "bridge", {"bridge": _run_spec("shared_entity_bridge_occupancy", left="name XYZ",
                                                       axis_kinds=["residue", "molecular_type"])})


def test_population_variants_are_explicit(tmp_path):
    population = ["molecular_type", "molecular_type"]
    with pytest.raises(ValueError, match="normalized_coordination_count"):
        measurement_requests({"analyses": nested("contacts", {
            "population": _run_spec("coordination_count", axis_kinds=population)})})
    # The approved population means (#347 amendment) are accepted.
    for estimator in ("coordination_occupancy", "connected_partner_fraction"):
        request, = measurement_requests({"analyses": nested("contacts", {
            "population": _run_spec(estimator, axis_kinds=population)})})
        assert request.key.estimator_id == estimator


def test_overlapping_occlusion_requires_explicit_sequence_exclusion(tmp_path):
    spec = {"estimator": "residue_occlusion", "left": TARGETS, "right": TARGETS, "cutoff_A": 3.,
            "axis_kinds": ["residue", "union"]}
    requests = measurement_requests({"analyses": nested("contacts", {"bad": spec})})
    plan = plan_replica(requests, _topology(), tmp_path / "bad", replica=REPLICA, trajectory_id="x",
                        species_anchors=ANCHORS)
    with pytest.raises(ValueError, match="exclude_neighbors"):
        build_observers(plan)
    # Protein self-occlusion: T0b and T1a touch at exactly 3 Å in both directions;
    # same-residue sites (T0a-T0b) are always excluded, sequence neighbours only at separation 1.
    _, values = _run(tmp_path / "near", {"all": {**spec, "exclude_neighbors": 0},
                                         "far": {**spec, "exclude_neighbors": 1}})
    assert values["all", "touched_site_count", ("A:GLY:1", "union")][0] == [1, 1]
    assert values["all", "touched_site_count", ("A:GLY:2", "union")][0] == [1, 1]
    # With separation 1 no partner residue may touch A1: its sites have no eligible partner,
    # so the group is an absent population rather than a measured zero over two sites.
    assert values["far", "touched_site_count", ("A:GLY:1", "union")] == ([None, None], [ABSENT] * 2)
    assert values["far", "site_population", ("A:GLY:1", "union")][1] == [ABSENT] * 2
    assert values["all", "site_population", ("A:GLY:1", "union")][0] == [2, 2]


def test_bridge_join_requires_the_same_entity():
    rows = np.array([[0, 7], [1, 7], [0, 8], [2, 9], [1, 9], [1, 9]])
    np.testing.assert_array_equal(bridge_presence(rows, max_joins=64), [[0, 1, 7], [1, 2, 9]])
    assert bridge_presence(np.array([[0, 7], [1, 8]]), max_joins=64).shape == (0, 3)
    # Three targets on one entity expand to 3² join rows before deduplication.
    with pytest.raises(ValueError, match="needs 9 joins"):
        bridge_presence(np.array([[0, 7], [1, 7], [2, 7]]), max_joins=8)


def test_invalid_frames_stay_missing_and_resume_matches(tmp_path, monkeypatch):
    frames = [FRAMES[0], [[np.nan, 0, 0]] + FRAMES[1][1:], FRAMES[1]]
    runs = {"union": _run_spec("coordination_count"),
            "bridge": _run_spec("shared_entity_bridge_occupancy", axis_kinds=["residue", "molecular_type"])}
    reference, values = _run(tmp_path / "reference", runs, frames, chunk=2)
    assert values["union", "unique_partner_count", ("union", "SOL")] == ([1, None, 2], [OBSERVED, MISSING, OBSERVED])
    assert values["bridge", "shared_presence", ("A:GLY:1", "A:GLY:2", "SOL")] == ([1, None, 0],
                                                                        [OBSERVED, MISSING, OBSERVED])
    save = streaming.atomic_json

    def interruption(path, checkpoint):
        if checkpoint["next_part"] == 1:
            raise RuntimeError("injected coordination checkpoint failure")
        save(path, checkpoint)

    with monkeypatch.context() as patch:
        patch.setattr(streaming, "atomic_json", interruption)
        with pytest.raises(RuntimeError, match="checkpoint failure"):
            _run(tmp_path / "resumed", runs, frames, chunk=2)
    resumed, _ = _run(tmp_path / "resumed", runs, frames, chunk=2)
    assert {key: m.physical_id for key, m in resumed.items()} == {key: m.physical_id for key, m in reference.items()}


def _mixed_topology():
    """L0 spans residues 0-1, L1 is residue 2; two single-atom ions; P0 and P1 are protein sites."""
    topo = mda.Universe.empty(7, n_residues=7, atom_resindex=np.arange(7), trajectory=True)
    topo.add_TopologyAttr("bonds", [(0, 1)])
    topo.add_TopologyAttr("names", ["C1", "C2", "C1", "NA", "NA", "CA", "CA"])
    topo.add_TopologyAttr("resnames", ["LIA", "LIB", "LIA", "SOD", "SOD", "GLY", "GLY"])
    topo.add_TopologyAttr("resids", [1, 2, 3, 1, 2, 1, 2])
    topo.add_TopologyAttr("chainIDs", ["L", "L", "L", "I", "I", "P", "P"])
    return topo, {"LIP": np.array([0, 2]), "SOD": np.array([3, 4])}


def _mixed_run(tmp_path, runs, frame):
    topo, anchors = _mixed_topology()
    requests = measurement_requests({"analyses": nested("contacts", runs)})
    plan = plan_replica(requests, topo, tmp_path, replica=REPLICA, trajectory_id="mixed", species_anchors=anchors)
    manifests = streaming.run_replica(
        plan, build_observers(plan), lambda: topo.copy().load_new(np.asarray([frame], float), format=MemoryReader,
                                                                   dimensions=[[30, 30, 30, 90, 90, 90]]),
        tmp_path, chunk_frames=1, encoding="npy")
    out = {}
    for key, manifest in manifests.items():
        for stream in manifest.streams:
            batch, = iter_evidence(manifest, evidence_root(tmp_path, key), replica=REPLICA, key=key,
                                   window=manifest.window, groups=(stream.group,), roles=(stream.role,),
                                   budget_bytes=4 << 20)
            out[key.run_id, stream.role, stream.group] = (batch.values[0, 0], int(batch.state[0, 0]))
    return out


def test_partner_denominators_exclude_a_target_residues_own_molecule(tmp_path):
    # Residue L:LIA:1 (atom 0) touches its own molecule's second residue and L1.
    frame = [[0, 0, 0], [1, 0, 0], [0, 1, 0], [20, 20, 20], [25, 25, 25], [10, 10, 10], [12, 12, 12]]
    spec = {"left": "index 0", "right": "index 1 2", "cutoff_A": 2., "axis_kinds": ["residue", "molecular_type"]}
    values = _mixed_run(tmp_path, {"fraction": {**spec, "estimator": "connected_partner_fraction"}}, frame)
    group = ("L:LIA:1", "LIP")
    # Only L1 is an eligible partner: the residue never counts its own lipid.
    assert values["fraction", "partner_population", group] == (1, OBSERVED)
    assert values["fraction", "unique_partner_count", group] == (1, OBSERVED)


def test_population_normalized_coordination_is_a_per_entity_mean(tmp_path):
    # L0 touches both ions, L1 touches one: (2 + 1) entity pairs over two lipids.
    frame = [[0, 0, 0], [10.5, 1, 0], [10, 0, 0], [10, 1.5, 0], [0, 1, 0], [20, 20, 20], [25, 25, 25]]
    spec = {"estimator": "normalized_coordination_count", "left": "index 0:2", "right": "index 3 4",
            "cutoff_A": 1.6, "axis_kinds": ["molecular_type", "molecular_type"]}
    values = _mixed_run(tmp_path, {"population": spec}, frame)
    assert values["population", "unique_partner_count", ("LIP", "SOD")] == (3, OBSERVED)
    assert values["population", "site_population", ("LIP", "SOD")] == (2, OBSERVED)


def test_matched_local_reference_composition(tmp_path):
    # Target P0 has L1 and an ion nearby; the reference P1 has only the other ion nearby.
    frame = [[20, 20, 20], [22, 22, 22], [0, 1, 0], [1, 0, 0], [11, 10, 10], [0, 0, 0], [10, 10, 10]]
    spec = {"estimator": "composition_enrichment", "left": "index 5", "right": "index 0:4",
            "reference": "index 6", "cutoff_A": 1.5, "axis_kinds": ["union", "molecular_type"]}
    values = _mixed_run(tmp_path, {"matched": spec}, frame)
    lip, sod = (("LIP", "contact"), ("SOD", "contact"))
    # Local: one lipid and one ion; reference: no lipid and one ion. The local total
    # counts every observed type, so the ion fold is (1/2)/(1/1) = 0.5.
    assert values["matched", "local_count", sod] == (1, OBSERVED)
    assert values["matched", "local_total", sod] == (2, OBSERVED)
    assert values["matched", "available_count", sod] == (1, OBSERVED)
    assert values["matched", "available_total", sod] == (1, OBSERVED)
    fold = (values["matched", "local_count", sod][0] / values["matched", "local_total", sod][0]) / (
        values["matched", "available_count", sod][0] / values["matched", "available_total", sod][0])
    assert fold == pytest.approx(.5)
    # No lipid contacts the reference region in this frame: a measured zero, kept with the
    # frame's matched counts; inference judges the pooled fold, never this one frame.
    assert values["matched", "local_count", lip] == (1, OBSERVED)
    assert values["matched", "available_count", lip] == (0, OBSERVED)
    with pytest.raises(ValueError, match="coordination_count.*does not use 'reference'"):
        measurement_requests({"analyses": nested("contacts", {"bad": {**spec, "estimator": "coordination_count"}})})


def _crowd(tmp_path):
    """30 target residues around one water: 435 residue-pair groups, 900 joins in the bridged frame."""
    topo = mda.Universe.empty(31, n_residues=31, atom_resindex=np.arange(31), trajectory=True)
    topo.add_TopologyAttr("bonds", [])
    topo.add_TopologyAttr("names", ["CA"] * 30 + ["OW"])
    topo.add_TopologyAttr("resnames", ["GLY"] * 30 + ["SOL"])
    topo.add_TopologyAttr("resids", [*range(1, 31), 1])
    topo.add_TopologyAttr("chainIDs", ["A"] * 30 + ["W"])
    requests = measurement_requests({"analyses": {"contacts": {"shared_entity_bridge_occupancy": {"bridge": {
        "left": "chainID A", "right": "name OW", "cutoff_A": 3.,
        "axis_kinds": ["residue", "molecular_type"]}}}}})
    plan = plan_replica(requests, topo, tmp_path, replica=REPLICA, trajectory_id="bridges",
                        species_anchors={"SOL": np.array([30])})
    directions = np.random.default_rng(3).normal(size=(30, 3))
    frame = np.vstack([10 + 2.5 * directions / np.linalg.norm(directions, axis=1)[:, None], [[10, 10, 10]]])

    def reader():
        return topo.copy().load_new(frame[None], format=MemoryReader, dimensions=[[20, 20, 20, 90, 90, 90]])

    return plan, reader


def test_bridge_groups_and_joins_are_sized_within_the_allowance(tmp_path):
    # 435 groups (111 kB) are reserved before they are built: beside the search's batch a 120 kB
    # allowance cannot hold them.
    plan, _ = _crowd(tmp_path / "groups")
    with pytest.raises(MemoryLimitError, match="435 eligible bridge groups"):
        build_observers(plan, Allowance(120_000))
    # At 260 kB the groups, the search's batch and a frame of rows fit, but what the frame's tallies leave of
    # its share holds fewer than its 900 joins (57.6 kB), so the expansion is refused before it is allocated.
    plan, reader = _crowd(tmp_path / "joins")
    with pytest.raises(MemoryLimitError, match="900 joins"):
        streaming.run_replica(plan, build_observers(plan, Allowance(260_000)), reader, tmp_path / "joins",
                              chunk_frames=1, encoding="npy")
    plan, reader = _crowd(tmp_path / "fits")
    manifest, = streaming.run_replica(plan, build_observers(plan, Allowance(400_000)), reader, tmp_path / "fits",
                                      chunk_frames=1, encoding="npy").values()
    assert len(manifest.streams) == 435


def _population_topology():
    """L0 (two residues, bonded), L1, L2 lipids; one cholesterol C0; three waters."""
    topo = mda.Universe.empty(8, n_residues=8, atom_resindex=np.arange(8), trajectory=True)
    topo.add_TopologyAttr("bonds", [(0, 1)])
    topo.add_TopologyAttr("names", ["C1", "C2", "C1", "C1", "O3", "OW", "OW", "OW"])
    topo.add_TopologyAttr("resnames", ["LIA", "LIB", "LIA", "LIA", "CHL", "SOL", "SOL", "SOL"])
    topo.add_TopologyAttr("resids", [1, 2, 3, 4, 1, 1, 2, 3])
    topo.add_TopologyAttr("chainIDs", ["L", "L", "L", "L", "C", "W", "W", "W"])
    molecule = np.array([0, 0, 1, 2, 3, 4, 5, 6])
    kind = np.array(["LIP"] * 4 + ["CHL"] + ["SOL"] * 3)
    return topo, {"LIP": np.array([0, 2, 3]), "CHL": np.array([4]), "SOL": np.array([5, 6, 7])}, molecule, kind


def _population_oracle(frame, box, target, partner, cutoff):
    """Brute-force per-target-entity coordination of one frame, independent of the reduction.

    Each target molecule's eligible partners are the partner molecules other
    than itself; its connected partners are eligible molecules with any atom
    within ``cutoff`` Å (minimum image, inclusive).
    """
    _, _, molecule, kind = _population_topology()
    frame = np.asarray(frame, float)
    out = {}
    for t_type in sorted(set(kind[target])):
        for p_type in sorted(set(kind[partner])):
            units = sorted({molecule[a] for a in target if kind[a] == t_type})
            sums = dict(count=0, occupied=0, fraction=0., targets=0)
            eligible_partners = set()
            for unit in units:
                atoms = [a for a in target if molecule[a] == unit]
                candidates = {molecule[b] for b in partner if kind[b] == p_type and molecule[b] != unit}
                eligible_partners |= candidates
                touched = set()
                for b in partner:
                    if molecule[b] in candidates:
                        d = frame[b] - frame[atoms]
                        d -= box * np.round(d / box)
                        if (np.linalg.norm(d, axis=1) <= cutoff).any():
                            touched.add(molecule[b])
                if candidates:
                    sums["targets"] += 1
                    sums["fraction"] += len(touched) / len(candidates)
                sums["count"] += len(touched)
                sums["occupied"] += bool(touched)
            out[t_type, p_type] = (sums, len(eligible_partners))
    return out


def test_population_means_divide_per_target_evidence_by_eligible_targets(tmp_path):
    # Targets L0, L1 and C0; partners L1, L2 and three waters. L1 is both a target and a partner, so it
    # never counts itself: L0 and C0 have two eligible lipid partners, L1 only one (unequal per-target
    # denominators), and the lipid group has two targets while the cholesterol group has one.
    topo, anchors, molecule, kind = _population_topology()
    target, partner = [0, 1, 2, 4], [2, 3, 5, 6, 7]
    box, cutoff = 9., 3.
    frames = np.random.default_rng(11).uniform(0, box, (6, 8, 3))
    spec = {"left": "index 0 1 2 4", "right": "index 2 3 5 6 7", "cutoff_A": cutoff, "exclude_neighbors": 0,
            "axis_kinds": ["molecular_type", "molecular_type"]}
    runs = {name: {**spec, "estimator": estimator} for name, estimator in (
        ("occupancy", "coordination_occupancy"), ("fraction", "connected_partner_fraction"),
        ("mean", "normalized_coordination_count"))}
    runs["union"] = {**spec, "estimator": "connected_partner_fraction", "left": "index 0 1 2",
                     "axis_kinds": ["union", "molecular_type"]}
    requests = measurement_requests({"analyses": nested("contacts", runs)})
    plan = plan_replica(requests, topo, tmp_path, replica=REPLICA, trajectory_id="population", species_anchors=anchors)
    manifests = streaming.run_replica(
        plan, build_observers(plan), lambda: topo.copy().load_new(frames, format=MemoryReader,
                                                                   dimensions=np.tile([box] * 3 + [90] * 3, (6, 1))),
        tmp_path, chunk_frames=4, encoding="npy")
    values = {}
    for key, manifest in manifests.items():
        for stream in manifest.streams:
            cells = np.ma.concatenate([b.values[:, 0] for b in iter_evidence(
                manifest, evidence_root(tmp_path, key), replica=REPLICA, key=key, window=manifest.window,
                groups=(stream.group,), roles=(stream.role,), budget_bytes=4 << 20)])
            values[key.run_id, stream.role, stream.group] = cells
    oracle = [_population_oracle(frame, box, target, partner, cutoff) for frame in frames]
    checked = set()
    for group in (("LIP", "LIP"), ("LIP", "SOL"), ("CHL", "LIP"), ("CHL", "SOL")):
        sums = [o[group][0] for o in oracle]
        np.testing.assert_array_equal(values["occupancy", "occupied_target_count", group], [s["occupied"] for s in sums])
        np.testing.assert_array_equal(values["occupancy", "target_population", group], [s["targets"] for s in sums])
        np.testing.assert_allclose(values["fraction", "connected_fraction_sum", group], [s["fraction"] for s in sums])
        np.testing.assert_array_equal(values["fraction", "unique_partner_count", group], [s["count"] for s in sums])
        np.testing.assert_array_equal(values["fraction", "partner_population", group], [o[group][1] for o in oracle])
        np.testing.assert_array_equal(values["mean", "site_population", group], [s["targets"] for s in sums])
        checked.add(group)
    # The lipid group's denominators differ by target: L1 has one eligible lipid partner, L0 two.
    lipids = oracle[0]["LIP", "LIP"]
    assert lipids[0]["targets"] == 2 and lipids[1] == 2
    # The population mean is not the union's single connected fraction over the same atoms.
    population = np.asarray(values["fraction", "connected_fraction_sum", ("LIP", "LIP")]) / 2
    union = values["union", "connected_fraction_sum", ("union", "LIP")]
    assert checked and not np.allclose(population, union)


def test_unit_partner_reach_is_charged_before_it_is_allocated(tmp_path):
    # 4000 single-atom residues × 4000 waters: the eligibility pass keeps a 16 MB residue × water
    # reach until every class row is seen. It is one batch of the allowance: refused before
    # allocation when a 12 MB allowance cannot hold it, and within reserved structures and one batch
    # when it can. Its row chunks are construction scratch: the batch minimum it leaves for the stream
    # is the reach and one row, not the larger chunk, so retained rows are not squeezed after setup.
    import tracemalloc

    n = 4000
    topo = mda.Universe.empty(2 * n, n_residues=2 * n, atom_resindex=np.arange(2 * n), trajectory=True)
    topo.add_TopologyAttr("bonds", [])
    topo.add_TopologyAttr("names", ["CA"] * n + ["OW"] * n)
    topo.add_TopologyAttr("resnames", ["GLY"] * n + ["SOL"] * n)
    topo.add_TopologyAttr("resids", [*range(1, n + 1), *range(1, n + 1)])
    topo.add_TopologyAttr("chainIDs", ["A"] * n + ["W"] * n)

    def build(allowance):
        runs = {"c": {"estimator": "coordination_count", "left": "chainID A", "right": "name OW", "cutoff_A": 3.,
                      "axis_kinds": ["residue", "molecular_type"]}}
        plan = plan_replica(measurement_requests({"analyses": nested("contacts", runs)}), topo,
                            tmp_path / str(allowance.total), replica=REPLICA, trajectory_id="reach",
                            species_anchors={"SOL": np.arange(n, 2 * n)})
        tracemalloc.start()
        try:
            observer, = build_observers(plan, allowance)
            return observer, tracemalloc.get_traced_memory()[1]
        finally:
            tracemalloc.stop()

    with pytest.raises(MemoryLimitError, match="4000 target units × 4000 partner entities.*Run with more memory"):
        build(Allowance(12_000_000))
    allowance = Allowance(1 << 28)
    _, peak = build(allowance)
    assert allowance.needed < peak <= allowance.reserved + allowance.batch
    # The construction chunk is not claimed as a batch minimum: only the one row the pass cannot divide.
    claims = []
    claim = Allowance.require_batch
    Allowance.require_batch = lambda self, what, needed, remedy: claims.append((what, needed)) or claim(
        self, what, needed, remedy)
    try:
        build(Allowance(1 << 28))
    finally:
        Allowance.require_batch = claim
    eligibility = [needed for what, needed in claims if what.startswith("Coordination exclusion eligibility")]
    assert len(eligibility) == 1 and eligibility[0] < peak


def _absent_category_peak(tmp_path, allowance, n=2000, absent=999):
    """Traced peak of building and updating one frame of a population coordination search.

    ``n`` one-atom SOL molecules form the population target; the partner axis
    declares the one present ion type and ``absent`` types with no molecule,
    so per-unit arrays span ``n × (absent + 1)`` unit × partner groups.
    """
    import tracemalloc

    from mdscope.core.coordinate_contracts import FrameView

    topo = mda.Universe.empty(n + 1, n_residues=n + 1, atom_resindex=np.arange(n + 1), trajectory=True)
    topo.add_TopologyAttr("bonds", [])
    topo.add_TopologyAttr("names", ["OW"] * n + ["NA"])
    topo.add_TopologyAttr("resnames", ["SOL"] * n + ["NA"])
    topo.add_TopologyAttr("resids", np.arange(1, n + 2))
    topo.add_TopologyAttr("chainIDs", ["W"] * n + ["I"])
    declared = ["NA", *(f"X{i:04d}" for i in range(absent))]
    runs = {name: {"estimator": estimator, "left": "resname SOL", "right": "resname NA", "cutoff_A": 3.,
                   "axis_kinds": ["molecular_type", "molecular_type"], "axis_groups": [[], declared]}
            for name, estimator in (("occupancy", "coordination_occupancy"),
                                    ("fraction", "connected_partner_fraction"))}
    plan = plan_replica(measurement_requests({"analyses": nested("contacts", runs)}), topo,
                        tmp_path / str(allowance.total), replica=REPLICA, trajectory_id="absent",
                        species_anchors={"SOL": np.arange(n), "NA": np.array([n])})
    # Waters on a 2.5 Å lattice in a 40 Å cell; the ion sits in one lattice cube, 2.17 Å from its
    # eight corner waters and over 4 Å from every other water.
    lattice = np.stack(np.meshgrid(*[np.arange(13) * 2.5] * 3, indexing="ij"), -1).reshape(-1, 3)[:n]
    positions = np.vstack([lattice, [[1.25, 1.25, 1.25]]])
    positions.flags.writeable = False
    tracemalloc.start()
    try:
        observer, = build_observers(plan, allowance)
        observer.update(FrameView(0, 0, 0., positions, np.eye(3) * 40, "source", True))
        return observer, tracemalloc.get_traced_memory()[1], positions
    finally:
        tracemalloc.stop()


def test_population_counts_with_absent_categories_fit_the_allowance_or_are_refused(tmp_path):
    # 2000 target units × 1000 declared partner types, only one present. The two runs' per-unit
    # denominators (16 MB each) are reserved for the stream; per-frame counts are chunked by unit
    # within one batch, and eligibility sizes class rows without the declared categories.
    allowance = Allowance(1 << 27)
    observer, peak, positions = _absent_category_peak(tmp_path, allowance)
    assert peak <= allowance.reserved + allowance.batch
    (_, reduction, _, rows), = observer.reductions
    # Chunked counts still give every unit its own result (the units span many count chunks).
    assert reduction.count_units() < 2000
    partners, touched, occupied, fractions = rows[-1]
    near = int((np.linalg.norm(positions[:-1] - positions[-1], axis=1) <= 3.).sum())
    na = reduction.groups.index(("SOL", "NA"))
    # Each near water has the one ion as its only eligible partner: fraction 1 each.
    assert near == 8 and (partners[na], occupied[na]) == (near, near) and fractions[na] == pytest.approx(near)
    assert occupied.sum() == near and reduction.target_population[na] == 2000
    # Declared absent types are absent populations, never eligible zeros.
    assert reduction.target_population.sum() == 2000 and reduction.eligible.sum() == 1
    # An allowance that cannot hold the runs' per-unit denominators is refused before they are
    # allocated, with guidance.
    with pytest.raises(MemoryLimitError, match="per-target denominators.*Run with more memory"):
        _absent_category_peak(tmp_path, Allowance(1 << 24))
