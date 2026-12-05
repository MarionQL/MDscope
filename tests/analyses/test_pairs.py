"""Independent periodic, multiplicity, eligibility and recovery checks for geometric pairs."""

import itertools
import shutil

import MDAnalysis as mda
from MDAnalysis.coordinates.memory import MemoryReader
from MDAnalysis.lib.mdamath import triclinic_vectors
import numpy as np
import pytest

from mdscope.analyses.contacts import pairs
from mdscope.config.runs import measurement_requests
from mdscope.contracts.outputs import ObservationState
from mdscope.core.evidence_io import iter_evidence, load_evidence_manifest
from mdscope.core.periodic import PeriodicCell
from mdscope.pipeline import streaming
from mdscope.pipeline.observers import build_observers, evidence_root, plan_replica

REPLICA = ("p", "s", "r")
ESTIMATORS = ("contact_count", "atom_pair_contact_count", "contact_neighbors_per_entity",
              "contact_pair_enrichment", "contact_occupancy")


def _oracle(box, positions, left, right, cutoff, unordered):
    """All atom pairs with any lattice image within ``cutoff``, by exhaustive enumeration."""
    shifts = np.array(list(itertools.product(range(-2, 3), repeat=3))) @ box
    hits = {}
    for i, a in enumerate(left):
        delta = positions[right] - positions[a]
        delta = delta - np.rint(delta @ np.linalg.inv(box)) @ box
        delta = delta[None] + shifts[:, None]
        d2 = np.einsum("sjk,sjk->sj", delta, delta).min(axis=0)
        for j in np.flatnonzero(d2 <= cutoff ** 2):
            if right[j] != a and (not unordered or a < right[j]):
                hits[i, int(j)] = d2[j]
    return hits


def _hits(cell, positions, left, right, cutoff, unordered, chunk=3):
    found = {}
    for li, ri, d2 in pairs.contact_pairs(cell, positions, left, right, cutoff=cutoff, chunk=chunk,
                                          unordered=unordered):
        found.update(zip(zip(li.tolist(), ri.tolist()), d2.tolist()))
    return found


@pytest.mark.reference
@pytest.mark.parametrize("angles", [(90, 90, 90), (70, 80, 110), (60, 60, 90)])
def test_candidate_hits_equal_exhaustive_periodic_oracle(angles):
    rng = np.random.default_rng(sum(angles))
    for _ in range(20):
        box = triclinic_vectors(np.r_[rng.uniform(18, 30, 3), angles]).astype(float)
        cell = PeriodicCell(box)
        # Positions straddle several images, so wrapping is part of the test.
        positions = rng.uniform(-1, 2, (70, 3)) @ box
        left, right = np.arange(0, 70, 2), np.arange(1, 70, 2)
        for a, b, unordered in ((left, right, False), (np.arange(70), np.arange(70), True)):
            found = _hits(cell, positions, a, b, 5., unordered)
            expected = _oracle(box, positions, a, b, 5., unordered)
            assert found.keys() == expected.keys()
            np.testing.assert_allclose([found[k] for k in expected], list(expected.values()), rtol=1e-12)
            # Candidate reuse: exact filtering of the larger search equals a direct smaller search.
            smaller = _hits(cell, positions, a, b, 3.5, unordered, chunk=70)
            assert smaller == {k: d2 for k, d2 in found.items() if d2 <= 3.5 ** 2}


@pytest.mark.reference
def test_cutoff_equality_and_cell_width_limits():
    cell = PeriodicCell(np.eye(3) * 10)
    coords = np.array([[9, 0, 0], [1, 0, 0], [5, 0, 0.]])
    atoms = np.arange(3)
    (li, ri, d2), = pairs.contact_pairs(cell, coords, atoms, atoms, cutoff=2, chunk=8, unordered=True)
    assert (li.tolist(), ri.tolist(), d2.tolist()) == ([0], [1], [4.0])
    assert not np.any(d2 < 4.0)  # The strict convention filters this exact boundary hit.
    with pytest.raises(ValueError, match="wider than"):
        list(pairs.contact_pairs(cell, coords, atoms, atoms, cutoff=5, chunk=8))


def _topology(n, residues, bonds=(), names=None, resnames=None, chains=None):
    topo = mda.Universe.empty(n, n_residues=max(residues) + 1, atom_resindex=residues, trajectory=True)
    if bonds:
        topo.add_TopologyAttr("bonds", bonds)
    topo.add_TopologyAttr("names", names or ["C"] * n)
    if resnames:
        topo.add_TopologyAttr("resnames", resnames)
    if chains:
        topo.add_TopologyAttr("chainIDs", chains)
    return topo


def _run(tmp_path, topo, frames, runs, *, anchors=None, boxes=None, observers=None, **stream):
    requests = measurement_requests({"analyses": {"contacts": {"runs": runs}}})
    plan = plan_replica(requests, topo, tmp_path, replica=REPLICA, trajectory_id="pair-fixture",
                        species_anchors=anchors)
    frames = np.asarray(frames, dtype=float)
    dims = np.tile([10, 10, 10, 90, 90, 90], (len(frames), 1)) if boxes is None else boxes

    def reader():
        return topo.copy().load_new(frames, format=MemoryReader, dimensions=dims)

    observed = build_observers(plan) if observers is None else observers(plan)
    return plan, streaming.run_replica(plan, observed, reader, tmp_path, chunk_frames=stream.get("chunk", 1),
                                       encoding="npy")


def _read(tmp_path, manifests):
    """(estimator, run, role, group) -> (values, states) over all frames."""
    out = {}
    for key, manifest in manifests.items():
        for stream in manifest.streams:
            stripes = list(iter_evidence(manifest, evidence_root(tmp_path, key), replica=REPLICA, key=key,
                                         window=manifest.window, groups=(stream.group,), roles=(stream.role,),
                                         budget_bytes=4 << 20))
            out[key.estimator_id, key.run_id, stream.role, stream.group] = (
                np.ma.concatenate([batch.values[:, 0] for batch in stripes]),
                np.concatenate([batch.state[:, 0] for batch in stripes]))
    return out


def _lipids():
    """Three bonded two-atom lipids: LIP 0-1 and 2-3 span two residues each; 4-5 is one residue."""
    topo = _topology(6, [0, 1, 2, 3, 4, 4], bonds=[(0, 1), (2, 3), (4, 5)], names=["P", "C"] * 3)
    return topo, {"LIP": np.array([0, 2, 4]), "ABS": np.array([], dtype=int)}


def test_grouped_counts_share_one_search_across_estimators_and_cutoffs(tmp_path, monkeypatch):
    topo, anchors = _lipids()
    base = {"left": "all", "right": "all", "axis_kinds": ["molecular_type", "molecular_type"],
            "axis_groups": [["LIP", "ABS"], ["LIP", "ABS"]], "cutoff_A": 1.}
    runs = {name: {**base, "estimator": name} for name in ESTIMATORS}
    runs["near"] = {**base, "estimator": "contact_count", "cutoff_A": .45, "inclusive": False}
    # Two atom hits (0-2, 1-3) join one physical pair across the boundary; 4-5 is intramolecular.
    frames = [[[9.8, 0, 0], [9.8, 1.5, 0], [.2, 0, 0], [.2, 1.5, 0], [5, 0, 0], [5, .5, 0]],
              [[1, 0, 0], [1, 1.5, 0], [4, 0, 0], [4, 1.5, 0], [7, 0, 0], [7, .5, 0]]]
    searches = []
    original = pairs.contact_pairs

    def tracked(*args, **kwargs):
        searches.append(kwargs["cutoff"])
        return original(*args, **kwargs)

    monkeypatch.setattr(pairs, "contact_pairs", tracked)
    plan, manifests = _run(tmp_path, topo, frames, runs, anchors=anchors)
    assert len(build_observers(plan)) == 1 and searches == [1., 1.]
    values = _read(tmp_path, manifests)
    expected = {"physical_pair_count": [1, 0], "atom_pair_count": [2, 0], "incidence_count": [2, 0],
                "incidence_population": [3, 3], "observed_possible_pairs": [3, 3], "contact_total": [1, 0],
                "possible_total": [3, 3], "pair_presence": [1, 0], "pair_eligibility": [True, True]}
    for (estimator, run, role, group), (data, state) in values.items():
        if "ABS" in group:
            assert (state == ObservationState.ABSENT_POPULATION).all()
        elif run == "near":
            # Filtered from the shared 1 Å search; the 0.5 Å pairs of frame 1's neighbors are excluded.
            np.testing.assert_equal(data, {"physical_pair_count": [1, 0], "pair_presence": [1, 0],
                                           "pair_eligibility": [True, True]}[role])
        else:
            np.testing.assert_equal(data, expected[role])
    assert {role for (_, run, role, group) in values if run == "contact_occupancy"} == {
        "pair_presence", "pair_eligibility"}


def test_identical_types_count_two_incidences_and_multi_residue_lipids_stay_whole(tmp_path):
    topo, anchors = _lipids()
    # 0-1/2-3 and 2-3/4-5 contact; 0-1/4-5 does not: two pairs among three molecules.
    frame = [[0, 0, 0], [0, 1, 0], [.5, 0, 0], [.5, 1, 0], [1, 0, 0], [1, 1, 0]]
    common = {"left": "all", "right": "all", "cutoff_A": .6}
    runs = {"neighbors": {**common, "estimator": "contact_neighbors_per_entity",
                          "axis_kinds": ["molecular_type", "molecular_type"]},
            "molecules": {**common, "estimator": "atom_pair_contact_count",
                          "axis_kinds": ["molecular_type", "molecular_type"]},
            "residues": {**common, "estimator": "contact_count"}}
    _, manifests = _run(tmp_path, topo, [frame], runs, anchors=anchors)
    values = {key: data.tolist() for key, (data, _) in _read(tmp_path, manifests).items()}
    group = ("LIP", "LIP")
    assert values["contact_neighbors_per_entity", "neighbors", "incidence_count", group] == [4]
    assert values["contact_neighbors_per_entity", "neighbors", "incidence_population", group] == [3]
    # Four atom pairs (0-2, 1-3, 2-4, 3-5) on two physical pairs; intramolecular 0-1 pairs never count.
    assert values["atom_pair_contact_count", "molecules", "atom_pair_count", group] == [4]
    # Residue axes split the bonded lipids: residues 0|1 and 2|3 are separate entities.
    residue = {key[3]: v for key, v in values.items() if key[1] == "residues" and key[2] == "physical_pair_count"}
    assert residue[("?:0", "?:2")] == residue[("?:1", "?:3")] == residue[("?:2", "?:4")] == [1]
    assert residue[("?:0", "?:1")] == [0] and residue[("?:0", "?:4")] == [0]


def test_atom_and_physical_multiplicities_differ_and_disjoint_neighbors_are_directed(tmp_path):
    # A: molecules 0-1 and 2-3; B: molecules 4-5 and 6-7. A0-B0 has two atom hits, A1-B1 one.
    topo = _topology(8, [0, 0, 1, 1, 2, 2, 3, 3], bonds=[(0, 1), (2, 3), (4, 5), (6, 7)])
    anchors = {"A": np.array([0, 2]), "B": np.array([4, 6])}
    frame = [[0, 0, 0], [0, 3, 0], [5, 0, 0], [5, 3, 0], [.5, 0, 0], [.5, 3, 0], [5.5, 0, 0], [8, 5, 5]]
    runs = {"directed": {"estimator": "contact_neighbors_per_entity", "left": "index 0:3", "right": "index 4:7",
                         "axis_kinds": ["molecular_type", "molecular_type"], "cutoff_A": .6},
            "atoms": {"estimator": "atom_pair_contact_count", "left": "index 0:3", "right": "index 4:7",
                      "cutoff_A": .6},
            "physical": {"estimator": "contact_count", "left": "index 0:3", "right": "index 4:7",
                         "cutoff_A": .6}}
    _, manifests = _run(tmp_path, topo, [frame], runs, anchors=anchors)
    values = {key: data.tolist() for key, (data, _) in _read(tmp_path, manifests).items()}
    assert {key[3] for key in values if key[1] == "directed"} == {("A", "B")}
    assert values["contact_neighbors_per_entity", "directed", "incidence_count", ("A", "B")] == [2]
    assert values["contact_neighbors_per_entity", "directed", "incidence_population", ("A", "B")] == [2]
    assert values["atom_pair_contact_count", "atoms", "atom_pair_count", ("?:0", "?:2")] == [2]
    assert values["atom_pair_contact_count", "atoms", "atom_pair_count", ("?:1", "?:3")] == [1]
    assert values["contact_count", "physical", "physical_pair_count", ("?:0", "?:2")] == [1]
    assert values["contact_count", "physical", "physical_pair_count", ("?:1", "?:3")] == [1]


def test_unsupported_frames_stay_missing_and_event_free_frames_are_zero(tmp_path):
    topo, anchors = _lipids()
    apart = [[0, 0, 0], [0, 1, 0], [3, 0, 0], [3, 1, 0], [6, 0, 0], [6, 1, 0]]
    invalid = [[np.nan, 0, 0]] + apart[1:]
    boxes = np.array([[10, 10, 10, 90, 90, 90], [10, 10, 10, 90, 90, 90], [0, 0, 0, 0, 0, 0]], dtype=float)
    runs = {"occupancy": {"estimator": "contact_occupancy", "left": "all", "right": "all", "cutoff_A": 1.,
                          "axis_kinds": ["molecular_type", "molecular_type"]}}
    _, manifests = _run(tmp_path, topo, [apart, invalid, apart], runs, anchors=anchors, boxes=boxes)
    values = _read(tmp_path, manifests)
    data, state = values["contact_occupancy", "occupancy", "pair_presence", ("LIP", "LIP")]
    assert state.tolist() == [ObservationState.OBSERVED, ObservationState.MISSING_OBSERVATION,
                              ObservationState.MISSING_OBSERVATION]
    assert data[0] == 0 and data.mask[1:].all()


def test_sequence_neighbor_exclusion_and_validated_salt_bridge(tmp_path):
    names = ["CA", "OD1", "CA", "CA", "NZ"]
    topo = _topology(5, [0, 0, 1, 2, 2], names=names, resnames=["ASP", "GLY", "LYS"], chains=["A"] * 5)
    frame = [[0, 0, 0], [1, 0, 0], [0, .5, 0], [3, 3, 3], [3.5, 0, 0]]
    runs = {"chain": {"estimator": "contact_occupancy", "left": "name CA", "right": "name CA",
                      "cutoff_A": 1., "exclude_neighbors": 1},
            "bridge": {"estimator": "contact_occupancy", "left": "name OD1", "right": "name NZ",
                       "chemistry": "salt_bridge", "cutoff_A": 4.}}
    _, manifests = _run(tmp_path, topo, [frame], runs)
    values = _read(tmp_path, manifests)
    _, state = values["contact_occupancy", "chain", "pair_presence", ("A:0", "A:1")]
    assert state.tolist() == [ObservationState.ABSENT_POPULATION]  # Excluded, though within 0.5 Å.
    data, state = values["contact_occupancy", "chain", "pair_presence", ("A:0", "A:2")]
    assert (data.tolist(), state.tolist()) == ([0], [ObservationState.OBSERVED])
    assert values["contact_occupancy", "bridge", "pair_presence", ("A:0", "A:2")][0].tolist() == [1]
    with pytest.raises(ValueError, match="residue-axis sequence"):
        measurement_requests({"analyses": {"contacts": {"runs": {"bad": {
            "estimator": "contact_count", "left": "all", "right": "all", "cutoff_A": 1., "exclude_neighbors": 1,
            "axis_kinds": ["molecular_type", "molecular_type"]}}}}})


def test_overlap_and_inorganic_salt_roles_require_preflight(tmp_path):
    topo = mda.Universe.empty(4, n_residues=3, atom_resindex=[0, 0, 1, 2], trajectory=True)
    topo.add_TopologyAttr("names", ["OD1", "OD2", "NZ", "NA"])
    topo.add_TopologyAttr("resnames", ["ASP", "LYS", "SOD"])
    for left, right, chemistry, reason in [
        ("index 0", "index 1", "geometric", "disjoint physical"),
        ("index 0", "index 3", "salt_bridge", "opposing validated"),
    ]:
        request, = measurement_requests({"analyses": {"contacts": {"runs": {"pair": {
            "estimator": "contact_occupancy", "left": left, "right": right,
            "chemistry": chemistry, "cutoff_A": 3,
        }}}}})
        plan = plan_replica((request,), topo, tmp_path, replica=REPLICA, trajectory_id="preflight")
        with pytest.raises(ValueError, match=reason):
            build_observers(plan)
    assert not list(tmp_path.iterdir())


@pytest.mark.recovery
def test_interrupted_contacts_resume_and_replay_only_missing_evidence(tmp_path, monkeypatch):
    topo, anchors = _lipids()
    rng = np.random.default_rng(7)
    frames = rng.uniform(0, 10, (5, 6, 3))
    runs = {name: {"estimator": name, "left": "all", "right": "all", "cutoff_A": 2.5,
                   "axis_kinds": ["molecular_type", "molecular_type"]} for name in ESTIMATORS}
    reference = tmp_path / "reference"
    _, expected = _run(reference, topo, frames, runs, anchors=anchors, chunk=2)
    save = streaming.atomic_json

    def interruption(path, checkpoint):
        if checkpoint["next_part"] == 2:
            raise RuntimeError("injected contact checkpoint failure")
        save(path, checkpoint)

    resumed = tmp_path / "resumed"
    with monkeypatch.context() as patch:
        patch.setattr(streaming, "atomic_json", interruption)
        with pytest.raises(RuntimeError, match="checkpoint failure"):
            _run(resumed, topo, frames, runs, anchors=anchors, chunk=2)
    _, manifests = _run(resumed, topo, frames, runs, anchors=anchors, chunk=2)
    for key, manifest in manifests.items():
        assert (manifest.scientific_id, manifest.physical_id) == (expected[key].scientific_id,
                                                                  expected[key].physical_id)
    occupancy = next(key for key in manifests if key.estimator_id == "contact_occupancy")
    sibling = next(key for key in manifests if key.estimator_id == "contact_count")
    shutil.rmtree(evidence_root(resumed, occupancy))
    sibling_bytes = {p.name: p.read_bytes() for p in evidence_root(resumed, sibling).iterdir()}
    plan, replayed = _run(resumed, topo, frames, runs, anchors=anchors, chunk=2)
    assert plan.pending == {occupancy} and set(replayed) == {occupancy}
    assert replayed[occupancy].physical_id == expected[occupancy].physical_id
    assert {p.name: p.read_bytes() for p in evidence_root(resumed, sibling).iterdir()} == sibling_bytes
    assert load_evidence_manifest(evidence_root(resumed, sibling)).physical_id == expected[sibling].physical_id
