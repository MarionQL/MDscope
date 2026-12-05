"""Unique partners, touched sites, matched composition and shared-entity bridges (#365)."""

import MDAnalysis as mda
from MDAnalysis.coordinates.memory import MemoryReader
import numpy as np
import pytest

from mdscope.analyses.contacts import pairs
from mdscope.analyses.contacts.bridges import bridge_presence
from mdscope.config.runs import measurement_requests
from mdscope.contracts.outputs import ObservationState
from mdscope.core.evidence_io import iter_evidence
from mdscope.pipeline import streaming
from mdscope.pipeline.observers import build_observers, evidence_root, plan_replica

REPLICA = ("p", "s", "r")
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
    return topo


def _run(tmp_path, runs, frames=FRAMES, *, observers=build_observers, chunk=1):
    requests = measurement_requests({"analyses": {"contacts": {"runs": runs}}})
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
    assert values["residue", "unique_partner_count", ("A:0", "SOL")] == ([1, 1], [OBSERVED] * 2)
    assert values["residue", "unique_partner_count", ("A:1", "SOL")] == ([1, 1], [OBSERVED] * 2)
    assert values["residue", "unique_partner_count", ("A:0", "SOD")] == ([0, 0], [OBSERVED] * 2)
    # The declared but absent species is unsupported, never a measured zero.
    assert values["residue", "unique_partner_count", ("A:0", "CHL")] == ([None, None], [ABSENT] * 2)
    assert values["normalized", "site_population", ("A:0", "SOL")] == ([2, 2], [OBSERVED] * 2)
    assert values["connected", "partner_population", ("union", "SOL")] == ([2, 2], [OBSERVED] * 2)
    assert values["occupancy", "target_presence", ("A:1", "SOD")] == ([0, 0], [OBSERVED] * 2)
    assert values["occupancy", "target_presence", ("A:1", "SOL")] == ([1, 1], [OBSERVED] * 2)
    assert values["occlusion", "touched_site_count", ("A:0", "union")] == ([2, 2], [OBSERVED] * 2)
    assert values["occlusion", "touched_site_count", ("A:1", "union")] == ([1, 1], [OBSERVED] * 2)
    assert values["occlusion", "site_population", ("A:0", "union")] == ([2, 2], [OBSERVED] * 2)
    # The same water bridges both residues in frame 0; distinct waters in frame 1 do not.
    assert values["bridge", "shared_presence", ("A:0", "A:1", "SOL")] == ([1, 0], [OBSERVED] * 2)
    assert values["bridge", "shared_presence", ("A:0", "A:1", "CHL")] == ([None, None], [ABSENT] * 2)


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


def test_overlapping_occlusion_requires_explicit_sequence_exclusion(tmp_path):
    spec = {"estimator": "residue_occlusion", "left": TARGETS, "right": TARGETS, "cutoff_A": 3.,
            "axis_kinds": ["residue", "union"]}
    requests = measurement_requests({"analyses": {"contacts": {"runs": {"bad": spec}}}})
    plan = plan_replica(requests, _topology(), tmp_path / "bad", replica=REPLICA, trajectory_id="x",
                        species_anchors=ANCHORS)
    with pytest.raises(ValueError, match="exclude_neighbors"):
        build_observers(plan)
    # Protein self-occlusion: T0b and T1a touch at exactly 3 Å in both directions;
    # same-residue sites (T0a-T0b) are always excluded, sequence neighbours only at separation 1.
    _, values = _run(tmp_path / "near", {"all": {**spec, "exclude_neighbors": 0},
                                         "far": {**spec, "exclude_neighbors": 1}})
    assert values["all", "touched_site_count", ("A:0", "union")][0] == [1, 1]
    assert values["all", "touched_site_count", ("A:1", "union")][0] == [1, 1]
    assert values["far", "touched_site_count", ("A:0", "union")][0] == [0, 0]
    assert values["far", "site_population", ("A:0", "union")][0] == [2, 2]


def test_bridge_join_requires_the_same_entity():
    rows = np.array([[0, 7], [1, 7], [0, 8], [2, 9], [1, 9], [1, 9]])
    np.testing.assert_array_equal(bridge_presence(rows), [[0, 1, 7], [1, 2, 9]])
    assert bridge_presence(np.array([[0, 7], [1, 8]])).shape == (0, 3)


def test_invalid_frames_stay_missing_and_resume_matches(tmp_path, monkeypatch):
    frames = [FRAMES[0], [[np.nan, 0, 0]] + FRAMES[1][1:], FRAMES[1]]
    runs = {"union": _run_spec("coordination_count"),
            "bridge": _run_spec("shared_entity_bridge_occupancy", axis_kinds=["residue", "molecular_type"])}
    reference, values = _run(tmp_path / "reference", runs, frames, chunk=2)
    assert values["union", "unique_partner_count", ("union", "SOL")] == ([1, None, 2], [OBSERVED, MISSING, OBSERVED])
    assert values["bridge", "shared_presence", ("A:0", "A:1", "SOL")] == ([1, None, 0],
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
