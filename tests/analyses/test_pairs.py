"""Independent periodic, multiplicity, eligibility and recovery checks for geometric pairs."""

from collections import Counter
import itertools
import shutil

import MDAnalysis as mda
from MDAnalysis.coordinates.memory import MemoryReader
from MDAnalysis.lib.mdamath import triclinic_vectors
import numpy as np
import pytest
from scipy.spatial import cKDTree

from mdscope.analyses.contacts import pairs
from mdscope.config.runs import measurement_requests
from mdscope.contracts.outputs import ObservationState
from mdscope.core.evidence_io import iter_evidence, load_evidence_manifest
from mdscope.core.periodic import PeriodicCell
from mdscope.core.resources import Allowance, MemoryLimitError, flush_frames
from mdscope.pipeline import streaming
from mdscope.pipeline.observers import build_observers, evidence_root, plan_replica
from analysis_runs import nested

REPLICA = ("s", "r")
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


def _hits(cell, positions, left, right, cutoff, unordered, scratch=1 << 14):
    found = {}
    for li, ri, d2 in pairs.contact_pairs(cell, positions, left, right, cutoff=cutoff, scratch_bytes=scratch,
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
            smaller = _hits(cell, positions, a, b, 3.5, unordered, scratch=1 << 20)
            assert smaller == {k: d2 for k, d2 in found.items() if d2 <= 3.5 ** 2}


@pytest.mark.reference
def test_cutoff_equality_and_cell_width_limits():
    cell = PeriodicCell(np.eye(3) * 10)
    coords = np.array([[9, 0, 0], [1, 0, 0], [5, 0, 0.]])
    atoms = np.arange(3)
    (li, ri, d2), = pairs.contact_pairs(cell, coords, atoms, atoms, cutoff=2, scratch_bytes=1 << 12,
                                        unordered=True)
    assert (li.tolist(), ri.tolist(), d2.tolist()) == ([0], [1], [4.0])
    assert not np.any(d2 < 4.0)  # The strict convention filters this exact boundary hit.
    with pytest.raises(ValueError, match="wider than"):
        list(pairs.contact_pairs(cell, coords, atoms, atoms, cutoff=5, scratch_bytes=1 << 12))


@pytest.mark.reference
@pytest.mark.parametrize("angles", [(90, 90, 90), (70, 80, 110)])
def test_far_unwrapped_coordinates_find_the_same_pairs_at_the_supported_cutoff(angles):
    """The candidate band depends on the cell, not on how far coordinates are unwrapped.

    A cutoff just below half the narrowest width is supported in the primary cell; the same
    physical frame translated by up to 1e5 Å of whole lattice vectors gives identical hits.
    """
    rng = np.random.default_rng(3)
    box = triclinic_vectors(np.r_[20., 21., 22., angles]).astype(float)
    cell = PeriodicCell(box)
    cutoff = .95 * cell.width / 2
    positions = rng.uniform(0, 1, (60, 3)) @ box
    left, right = np.arange(0, 60, 2), np.arange(1, 60, 2)
    expected = _oracle(box, positions, left, right, cutoff, False)
    assert expected
    for scale in (1, 50, 5000):
        far = positions + rng.integers(-scale, scale + 1, (60, 3)) @ box
        assert scale < 5000 or np.abs(far).max() > 5e4
        found = _hits(cell, far, left, right, cutoff, False)
        assert found.keys() == expected.keys()
        np.testing.assert_allclose([found[k] for k in expected], list(expected.values()), rtol=1e-9)
    assert pairs._guard(cell, cutoff) < 1e-2


def _topology(n, residues, bonds=(), names=None, resnames=None, chains=None, resids=None):
    topo = mda.Universe.empty(n, n_residues=max(residues) + 1, atom_resindex=residues, trajectory=True)
    topo.add_TopologyAttr("resids", np.arange(1, max(residues) + 2) if resids is None else resids)
    if bonds:
        topo.add_TopologyAttr("bonds", bonds)
    topo.add_TopologyAttr("names", names or ["C"] * n)
    if resnames:
        topo.add_TopologyAttr("resnames", resnames)
    if chains:
        topo.add_TopologyAttr("chainIDs", chains)
    return topo


def _run(tmp_path, topo, frames, runs, *, anchors=None, boxes=None, observers=None, **stream):
    requests = measurement_requests({"analyses": nested("contacts", runs)})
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
    assert residue[("?::1", "?::3")] == residue[("?::2", "?::4")] == residue[("?::3", "?::5")] == [1]
    assert residue[("?::1", "?::2")] == [0] and residue[("?::1", "?::5")] == [0]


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
    assert values["atom_pair_contact_count", "atoms", "atom_pair_count", ("?::1", "?::3")] == [2]
    assert values["atom_pair_contact_count", "atoms", "atom_pair_count", ("?::2", "?::4")] == [1]
    assert values["contact_count", "physical", "physical_pair_count", ("?::1", "?::3")] == [1]
    assert values["contact_count", "physical", "physical_pair_count", ("?::2", "?::4")] == [1]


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
    _, state = values["contact_occupancy", "chain", "pair_presence", ("A:ASP:1", "A:GLY:2")]
    assert state.tolist() == [ObservationState.ABSENT_POPULATION]  # Excluded, though within 0.5 Å.
    data, state = values["contact_occupancy", "chain", "pair_presence", ("A:ASP:1", "A:LYS:3")]
    assert (data.tolist(), state.tolist()) == ([0], [ObservationState.OBSERVED])
    assert values["contact_occupancy", "bridge", "pair_presence", ("A:ASP:1", "A:LYS:3")][0].tolist() == [1]
    with pytest.raises(ValueError, match="residue-axis sequence"):
        measurement_requests({"analyses": {"contacts": {"contact_count": {"bad": {
            "left": "all", "right": "all", "cutoff_A": 1., "exclude_neighbors": 1,
            "axis_kinds": ["molecular_type", "molecular_type"]}}}}})


def test_overlap_and_inorganic_salt_roles_require_preflight(tmp_path):
    topo = mda.Universe.empty(4, n_residues=3, atom_resindex=[0, 0, 1, 2], trajectory=True)
    topo.add_TopologyAttr("names", ["OD1", "OD2", "NZ", "NA"])
    topo.add_TopologyAttr("resnames", ["ASP", "LYS", "SOD"])
    for left, right, chemistry, reason in [
        ("index 0", "index 1", "geometric", "disjoint physical"),
        ("index 0", "index 3", "salt_bridge", "opposing validated"),
    ]:
        request, = measurement_requests({"analyses": {"contacts": {"contact_occupancy": {"pair": {
            "left": left, "right": right,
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


class _RecordingNS:
    """FastNS wrapper recording each chunk's candidate count against the census bound."""

    calls = []

    def __init__(self, *args, **kwargs):
        self.grid = _FastNS(*args, **kwargs)

    def search(self, positions):
        result = self.grid.search(positions)
        _RecordingNS.calls.append((len(positions), len(result.get_pairs())))
        return result


_FastNS = pairs.FastNS


@pytest.mark.reference
@pytest.mark.parametrize("angles", [(90, 90, 90), (70, 80, 110)])
def test_candidate_census_bounds_every_grid_candidate(angles):
    rng = np.random.default_rng(7)
    box = triclinic_vectors(np.r_[24, 26, 28, angles]).astype(float)
    cell = PeriodicCell(box)
    positions = rng.uniform(-1, 2, (300, 3)) @ box
    # A dense cluster makes some sites far busier than the mean.
    positions[:120] = positions[0] + rng.uniform(-.4, .4, (120, 3))
    left, right = np.arange(0, 300, 3), np.arange(300)
    radius = 5.
    bounds = pairs.candidate_bounds(cell, positions, left, right, radius)
    exact = _oracle(box, positions, left, right, radius, False)
    within = np.bincount([i for i, _ in exact], minlength=len(left)) + 1  # plus the atom itself
    assert np.all(bounds >= within)
    grid = _FastNS(radius, positions[right].astype(np.float32),
                   np.r_[np.linalg.norm(box, axis=1), angles].astype(np.float32), pbc=True)
    found = np.bincount(grid.search(positions[left].astype(np.float32)).get_pairs()[:, 0], minlength=len(left))
    assert np.all(bounds >= found)


def test_dense_contacts_are_chunked_before_allocation_or_refused(monkeypatch):
    rng = np.random.default_rng(3)
    cell = PeriodicCell(np.eye(3) * 30)
    positions = np.r_[rng.uniform(0, .5, (200, 3)), rng.uniform(0, 30, (200, 3))]
    atoms = np.arange(400)
    monkeypatch.setattr(pairs, "FastNS", _RecordingNS)
    _RecordingNS.calls.clear()
    scratch = 240 * pairs.CANDIDATE_BYTES
    found = _hits(cell, positions, atoms, atoms, 4., True, scratch=scratch)
    # Every chunk's real candidates stayed within the declared candidate scratch.
    assert len(_RecordingNS.calls) > 1 and max(n for _, n in _RecordingNS.calls) <= 240
    assert found.keys() == _oracle(cell.box, positions, atoms, atoms, 4., True).keys()
    _RecordingNS.calls.clear()
    with pytest.raises(ValueError, match="grid candidates; one candidate batch holds 150"):
        _hits(cell, positions, atoms, atoms, 4., True, scratch=150 * pairs.CANDIDATE_BYTES)
    assert not _RecordingNS.calls  # Refused before any search allocated candidates.


def test_live_reductions_and_searches_reserve_from_one_allowance(tmp_path):
    # 20 one-atom residues on one chain: 210 unordered residue-pair groups (53.8 kB) per reduction.
    topo = _topology(20, list(range(20)), chains=["A"] * 20)
    frames = [np.random.default_rng(1).uniform(0, 10, (20, 3))] * 3
    run = {"estimator": "contact_count", "left": "all", "right": "all", "axis_kinds": ["residue", "residue"]}
    one = {"a": {**run, "cutoff_A": 3.}}
    reserved = 210 * pairs.GROUP_BYTES
    # 120 kB holds one reduction's groups beside the search and a frame of its rows, not two.
    _run(tmp_path / "one", topo, frames, one, observers=lambda plan: build_observers(plan, Allowance(120_000)))
    # A second criterion on the same search is a second live reduction.
    two = {**one, "b": {**run, "cutoff_A": 4.}}
    with pytest.raises(MemoryLimitError, match=f"210 eligible pair groups.*{reserved / 1024:.1f} KiB already "
                                               "held by the other measurements"):
        _run(tmp_path / "two", topo, frames, two, observers=lambda plan: build_observers(plan, Allowance(120_000)))
    # So is a reduction of another search: the allowance is one bound for every live observer, its
    # tables and the rows they retain together.
    other = {**one, "c": {**run, "left": "resid 1:19", "right": "resid 1:19", "cutoff_A": 3.}}
    with pytest.raises(MemoryLimitError, match="already held by the other measurements"):
        _run(tmp_path / "other", topo, frames, other, observers=lambda plan: build_observers(plan, Allowance(100_000)))
    with pytest.raises(MemoryLimitError, match="One frame of retained evidence for all live measurements"):
        _run(tmp_path / "rows", topo, frames, other, observers=lambda plan: build_observers(plan, Allowance(120_000)))
    _run(tmp_path / "both", topo, frames, two, observers=lambda plan: build_observers(plan, Allowance(250_000)))
    # One frame's per-atom search structures (40 × 384 B) are one batch, refused before any frame is read.
    with pytest.raises(MemoryLimitError, match="contact search over 40 atoms"):
        _run(tmp_path / "sites", topo, frames, one, observers=lambda plan: build_observers(plan, Allowance(15_000)))


def test_every_criterion_of_one_search_bounds_its_frame_tallies_together(tmp_path):
    # Two criteria share one search: both frame tallies are live until the frame is counted. Each
    # alone fits ``spare``; together they do not, and the frame is refused before it is counted.
    from mdscope.core.coordinate_contracts import FrameView

    topo = _topology(20, list(range(20)), chains=["A"] * 20)
    positions = np.random.default_rng(1).uniform(0, 10, (20, 3))
    run = {"estimator": "contact_count", "left": "all", "right": "all", "axis_kinds": ["residue", "residue"]}
    runs = {"a": {**run, "cutoff_A": 3.}, "b": {**run, "cutoff_A": 3.5}}
    plan = plan_replica(measurement_requests({"analyses": nested("contacts", runs)}), topo, tmp_path,
                        replica=REPLICA, trajectory_id="pair-fixture")
    allowance = Allowance(1 << 24)
    search, = build_observers(plan, allowance)
    assert len(search.reductions) == 2
    view = FrameView(0, 0, 0., positions, triclinic_vectors([10, 10, 10, 90, 90, 90]), "source", True)
    search.update(view)
    sizes = []
    for options, reduction, _, _ in search.reductions:
        tally = reduction.tally()
        for li, ri, d2 in search._hits(PeriodicCell(view.box), positions):
            keep = search._qualifies(options, d2)
            reduction.add(tally, li[keep], ri[keep])
        sizes.append(reduction.tally_rows(tally) * pairs.ROW_BYTES)
    assert min(sizes) > 0
    # Hold rows so that spare fits either criterion's tally, not both; a larger batch claimed by another
    # measurement leaves the search's own candidate chunks their room.
    allowance.needed += 1 << 16
    allowance.held = allowance.total - allowance.reserved - allowance.needed - 2 * (max(sizes) + min(sizes) // 2)
    assert max(sizes) <= allowance.spare < sum(sizes)
    with pytest.raises(MemoryLimitError, match="observed physical pair identities .*held by the search's other "
                                               "criteria"):
        search.update(view)


def test_reported_membrane_search_of_33468_sites_runs_within_ample_memory(tmp_path):
    # The reported refusal: 33,468 searched atoms × 384 B exceeded the fixed eighth (8 MiB) of a
    # 64 MiB per-run budget before any frame was read. The search's per-atom structures now take
    # one batch of the process allowance, and a still-configured budget_bytes is accepted unused.
    n = 33_468
    # Two-atom bonded lipids of two species, alternating.
    topo = _topology(n, (np.arange(n) // 2).tolist(), bonds=[(i, i + 1) for i in range(0, n, 2)],
                     resnames=["POPC", "CHOL"] * (n // 4))
    anchors = {"POPC": np.arange(0, n, 4), "CHOL": np.arange(2, n, 4)}
    rng = np.random.default_rng(11)
    frames = rng.uniform(0, 70, (2, n, 3))
    runs = {"lipids": {"estimator": "atom_pair_contact_count", "left": "all", "right": "all", "cutoff_A": 4.,
                       "axis_kinds": ["molecular_type", "molecular_type"], "budget_bytes": 64 << 20}}
    allowance = Allowance(256 << 20)
    plan, manifests = _run(tmp_path, topo, frames, runs, anchors=anchors,
                           boxes=np.tile([70, 70, 70, 90, 90, 90], (2, 1)),
                           observers=lambda plan: build_observers(plan, allowance), chunk=2)
    values = _read(tmp_path, manifests)
    (key,) = manifests
    # Independent count on the first frame: every unordered atom pair within 4 Å of two different
    # lipids, by species pair.
    found = cKDTree(frames[0], boxsize=70).query_pairs(4., output_type="ndarray")
    found = found[found[:, 0] // 2 != found[:, 1] // 2]
    species = np.where(np.arange(n) // 2 % 2, "CHOL", "POPC")
    expected = Counter(tuple(sorted(pair)) for pair in species[found].tolist())
    groups = {g: v for (_, _, role, g), v in values.items() if role == "atom_pair_count"}
    assert {tuple(sorted(g)) for g in groups} == set(expected)
    for group, (counts, states) in groups.items():
        assert counts[0] == expected[tuple(sorted(group))] and (states == ObservationState.OBSERVED).all()


def test_candidate_census_bins_only_the_searched_atoms():
    import tracemalloc

    rng = np.random.default_rng(4)
    cell = PeriodicCell(np.eye(3) * 40)
    positions = rng.uniform(0, 40, (500_000, 3))
    atoms = np.arange(64)
    tracemalloc.start()
    try:
        found = _hits(cell, positions, atoms, atoms, 4., True, scratch=1 << 16)
        peak = tracemalloc.get_traced_memory()[1]
    finally:
        tracemalloc.stop()
    assert found.keys() == _oracle(cell.box, positions[:64], atoms, atoms, 4., True).keys()
    # A whole-frame fractional transform would allocate 12 MB; the searched atoms need a few kB.
    assert peak < 1 << 20


def test_measured_frame_allocations_stay_within_the_declared_budget(tmp_path):
    import tracemalloc

    from mdscope.contracts.outputs import FrameGrid
    from mdscope.core.coordinate_contracts import FrameView

    rng = np.random.default_rng(6)
    n = 120
    topo = _topology(n, list(range(n)), chains=["A"] * n)
    allowance = Allowance(1 << 24)
    runs = {name: {"estimator": "contact_count", "left": "all", "right": "all", "cutoff_A": cutoff,
                   "axis_kinds": ["residue", "residue"]}
            for name, cutoff in (("near", 3.), ("far", 6.))}
    plan = plan_replica(measurement_requests({"analyses": nested("contacts", runs)}), topo, tmp_path,
                        replica=REPLICA, trajectory_id="measured")
    observer, = build_observers(plan, allowance)
    box = np.eye(3) * 20
    # As many frames as the stream would retain before flushing them.
    frames = flush_frames(allowance, observer.frame_bytes, 1 << 20)
    tracemalloc.start()
    try:
        for index in range(frames):
            positions = rng.uniform(0, 20, (n, 3))
            positions.flags.writeable = False
            observer.update(FrameView(index, index, float(index), positions, box, "source", True))
        grid = FrameGrid(REPLICA, np.arange(frames), np.arange(frames), np.arange(frames, dtype=float),
                         np.ones(frames, bool), "x", "source", "trajectory")
        batches = list(observer.flush(grid))
        peak = tracemalloc.get_traced_memory()[1]
    finally:
        tracemalloc.stop()
    assert frames >= 1 and batches and peak <= allowance.total


def _cluster_update_peak(tmp_path, runs, residues, per_residue, allowance, family="contacts"):
    """Python-traced peak of one frame update of an adversarial dense cluster, above the observer's baseline.

    Every atom lies within 2 Å of every other, so each grid candidate bound is
    an exact hit and the candidate chunks fill their share.
    """
    import tracemalloc

    from mdscope.core.coordinate_contracts import FrameView

    n = residues * per_residue
    topo = _topology(n, np.repeat(np.arange(residues), per_residue).tolist(), chains=["A"] * n)
    plan = plan_replica(measurement_requests({"analyses": nested(family, runs)}), topo, tmp_path,
                        replica=REPLICA, trajectory_id="cluster")
    observer, = build_observers(plan, allowance)
    positions = 30 + np.random.default_rng(8).uniform(-1, 1, (n, 3))
    positions.flags.writeable = False
    tracemalloc.start()
    try:
        base = tracemalloc.get_traced_memory()[0]
        observer.update(FrameView(0, 0, 0., positions, np.eye(3) * 60, "source", True))
        peak = tracemalloc.get_traced_memory()[1] - base
    finally:
        tracemalloc.stop()
    return observer, peak


def test_dense_chunk_transients_stay_within_one_batch(tmp_path):
    # Ten residues of 60 atoms in one cluster: about 1.8e5 exact hits in chunks that fill one
    # batch, while only 45 residue pairs accumulate. The search releases its pair array and
    # displacement vectors before reductions consume each chunk.
    runs = {"pairs": {"estimator": "contact_count", "left": "all", "right": "all", "cutoff_A": 4.5,
                      "axis_kinds": ["residue", "residue"]}}
    allowance = Allowance(8_000_000)
    observer, peak = _cluster_update_peak(tmp_path, runs, 10, 60, allowance)
    assert peak <= allowance.batch


def test_a_configured_contact_budget_is_accepted_and_unused():
    plain, *budgeted = (measurement_requests({"analyses": {"contacts": {"contact_count": {"pair": {
        "left": "all", "right": "all", "cutoff_A": 4., **extra}}}}})[0]
        for extra in ({}, {"budget_bytes": 1 << 12}, {"budget_bytes": 1 << 30}))
    assert all(request == plain for request in budgeted) and plain.resources == ()


def test_sequence_neighbors_follow_biological_resids(tmp_path):
    # Topology order 10, 30, 11 on chain A and 11 on chain B: A10/A11 are sequence
    # neighbors although not adjacent in topology; A10/A30 and A11/B11 are not.
    topo = _topology(4, [0, 1, 2, 3], names=["CA"] * 4, resnames=["GLY"] * 4, chains=["A", "A", "A", "B"],
                     resids=[10, 30, 11, 11])
    frame = [[0, 0, 0], [.3, 0, 0], [0, .3, 0], [0, 0, .3]]
    runs = {"chain": {"estimator": "contact_count", "left": "all", "right": "all", "cutoff_A": 1.,
                      "exclude_neighbors": 1}}
    _, manifests = _run(tmp_path, topo, [frame], runs)
    values = {key[3]: (data.tolist(), state.tolist()) for key, (data, state) in _read(tmp_path, manifests).items()
              if key[2] == "physical_pair_count"}
    assert values[("A:GLY:10", "A:GLY:11")] == ([None], [ObservationState.ABSENT_POPULATION])
    assert values[("A:GLY:10", "A:GLY:30")] == ([1], [ObservationState.OBSERVED])
    assert values[("A:GLY:11", "B:GLY:11")] == ([1], [ObservationState.OBSERVED])
    for chains, resids, icodes, reason in (
            (["A"] * 4, [10, 30, 11, 11], None, "one biological resid"),
            (None, [10, 30, 11, 12], None, "chain or segment labels"),
            (["A"] * 4, [10, 30, 11, 12], ["", "", "A", ""], "without insertion codes")):
        bad = _topology(4, [0, 1, 2, 3], names=["CA"] * 4, resnames=["GLY", "ALA", "GLY", "SER"], chains=chains,
                        resids=resids)
        if icodes:
            bad.add_TopologyAttr("icodes", icodes)
        request, = measurement_requests({"analyses": nested("contacts", runs)})
        plan = plan_replica((request,), bad, tmp_path / reason, replica=REPLICA, trajectory_id="bad")
        with pytest.raises(ValueError, match=reason):
            build_observers(plan)


def test_mixed_residue_and_type_axes_exclude_a_residue_from_its_own_molecule(tmp_path):
    topo, anchors = _lipids()
    # Residue 1 (atom 0) of lipid 0 against every LIP molecule: its own molecule
    # (atom 1) is a self pair, lipid 1 is in contact and lipid 2 is far away.
    frame = [[0, 0, 0], [0, .2, 0], [.3, 0, 0], [.3, .3, 0], [5, 5, 5], [5, 5.5, 5]]
    runs = {"mixed": {"estimator": "contact_count", "left": "index 0", "right": "index 1:5", "cutoff_A": .6,
                      "axis_kinds": ["residue", "molecular_type"]}}
    plan, manifests = _run(tmp_path, topo, [frame], runs, anchors=anchors)
    values = {key[2]: data.tolist() for key, (data, _) in _read(tmp_path, manifests).items()
              if key[3] == ("?::1", "LIP")}
    assert values["physical_pair_count"] == [1]
    (_, reduction, _, _), = build_observers(plan)[0].reductions
    assert reduction.groups == (("?::1", "LIP"),) and reduction.possible.tolist() == [2]


def test_an_oversized_site_is_searched_alone_within_what_the_batch_leaves_now(monkeypatch):
    # Site 0 has far more grid candidates than one packing share; the other sites have few. Site 0
    # gets a chunk of its own, the others are still packed within the share, and the hits are exact.
    rng = np.random.default_rng(4)
    cell = PeriodicCell(np.eye(3) * 30)
    positions = rng.uniform(0, 30, (400, 3))
    positions[200:350] = positions[0] + rng.uniform(-1.5, 1.5, (150, 3))
    left, right = np.arange(0, 100), np.arange(100, 400)
    radius = 3. + pairs._guard(cell, 3.)
    bounds = pairs.candidate_bounds(cell, positions, left, right, radius * (1 + 1e-4) + 1e-3)
    capacity = 4 * int(np.median(bounds))
    assert bounds[0] > capacity
    searched = []
    grid = pairs.FastNS

    class Recording:
        def __init__(self, *args, **kwargs):
            self.grid = grid(*args, **kwargs)

        def search(self, query):
            searched.append(len(query))
            return self.grid.search(query)

    monkeypatch.setattr(pairs, "FastNS", Recording)
    limits = []

    def limit():
        limits.append(True)
        return int(bounds.max()) * pairs.CANDIDATE_BYTES

    hits = list(pairs.contact_pairs(cell, positions, left, right, cutoff=3., scratch_bytes=capacity
                                    * pairs.CANDIDATE_BYTES, limit_bytes=limit))
    found = {(int(left[i]), int(right[j])) for li, ri, _ in hits for i, j in zip(li, ri)}
    tree = cKDTree(positions % 30, boxsize=30)
    expected = {(int(a), int(b)) for a in left for b in tree.query_ball_point(positions[a] % 30, 3.)
                if b in set(right.tolist())}
    assert found == expected
    starts = np.cumsum([0, *searched])
    assert searched[0] == 1 and limits
    for start, size in zip(starts[1:], searched[1:]):
        assert size == 1 or bounds[start:start + size].sum() <= capacity
    # What the batch leaves when that site is reached decides: less than its candidates is refused.
    with pytest.raises(MemoryLimitError, match=f"has {int(bounds.max())} grid candidates"):
        list(pairs.contact_pairs(cell, positions, left, right, cutoff=3., scratch_bytes=capacity
                                 * pairs.CANDIDATE_BYTES, limit_bytes=lambda: int(bounds.max() - 1)
                                 * pairs.CANDIDATE_BYTES))


def test_an_oversized_site_reached_after_tallies_grow_is_refused_before_its_search():
    # The oversized site is the last left atom: earlier chunks are searched first, and the caller's
    # live tallies grow with their hits. The site's limit is read when it is reached, so it is refused
    # there, after the earlier chunks, even though the same limit at the start of the frame would fit.
    rng = np.random.default_rng(4)
    cell = PeriodicCell(np.eye(3) * 30)
    positions = rng.uniform(0, 30, (400, 3))
    # The other left atoms keep well away from the crowd around the last one.
    positions[99] = 15.
    far = np.linalg.norm(cell.minimum_image(positions[:99] - positions[99]), axis=1) < 12
    positions[:99][far] = (positions[:99][far] + 15.) % 30
    positions[200:350] = positions[99] + rng.uniform(-1.5, 1.5, (150, 3))
    left, right = np.arange(0, 100), np.arange(100, 400)
    radius = 3. + pairs._guard(cell, 3.)
    bounds = pairs.candidate_bounds(cell, positions, left, right, radius * (1 + 1e-4) + 1e-3)
    capacity = 4 * int(np.median(bounds))
    assert int(np.argmax(bounds)) == 99 and bounds[99] > capacity
    batch, live = (int(bounds[99]) + 10) * pairs.CANDIDATE_BYTES, [0]
    assert batch // pairs.CANDIDATE_BYTES >= bounds[99]
    seen = []
    with pytest.raises(MemoryLimitError, match=f"has {int(bounds[99])} grid candidates"):
        for li, _, _ in pairs.contact_pairs(cell, positions, left, right, cutoff=3.,
                                            scratch_bytes=capacity * pairs.CANDIDATE_BYTES,
                                            limit_bytes=lambda: batch - live[0]):
            seen.extend(li.tolist())
            live[0] += len(li) * pairs.ROW_BYTES
    # Earlier chunks were searched and grew the tallies; the oversized site never was.
    assert seen and live[0] > 10 * pairs.CANDIDATE_BYTES and 99 not in seen


def test_a_contact_search_deducts_its_live_tallies_from_an_oversized_site():
    topo = _topology(20, list(range(20)), chains=["A"] * 20)
    run = {"estimator": "contact_count", "left": "all", "right": "all", "axis_kinds": ["residue", "residue"],
           "cutoff_A": 3.}
    plan = plan_replica(measurement_requests({"analyses": nested("contacts", {"a": run})}), topo,
                        "/nonexistent-pairs", replica=REPLICA, trajectory_id="pair-fixture")
    search, = build_observers(plan, Allowance(1 << 20))
    before = search.candidate_limit()
    search.live = 4096
    assert search.candidate_limit() == before - 4096
