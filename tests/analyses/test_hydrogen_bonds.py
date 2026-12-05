"""Hydrogen-bond triplets, chemical eligibility and shared pair/partner evidence (#351)."""

import itertools

import MDAnalysis as mda
from MDAnalysis.coordinates.memory import MemoryReader
from MDAnalysis.lib.mdamath import triclinic_vectors
import numpy as np
import pytest

from mdscope.analyses import hydrogen_bonds
from mdscope.analyses.contacts.pairs import CANDIDATE_BYTES, UndefinedGeometry
from mdscope.config.runs import measurement_requests
from mdscope.contracts.outputs import ObservationState
from mdscope.core.evidence_io import iter_evidence
from mdscope.core.periodic import PeriodicCell
from mdscope.pipeline import streaming
from mdscope.pipeline.observers import build_observers, evidence_root, plan_replica

REPLICA = ("p", "s", "r")
OBSERVED, ABSENT, MISSING = (ObservationState.OBSERVED, ObservationState.ABSENT_POPULATION,
                             ObservationState.MISSING_OBSERVATION)
ROLES = {"hydrogens": "name H HG HW", "acceptors": "name O OD OW"}
WATERS = "resname SOL NA"
ANCHORS = {"SOL": np.array([7, 10]), "SOD": np.array([13])}
# Residue 0 (SER) donates N-H and OG-HG; residue 1 (GLY) accepts at O and OD.
# Two waters donate and accept; the ion has no hydrogen-bond role.
NAMES = ["N", "H", "OG", "HG", "O", "OD", "CA", "OW", "HW", "HW", "OW", "HW", "HW", "NA"]
ELEMENTS = ["N", "H", "O", "H", "O", "O", "C", "O", "H", "H", "O", "H", "H", "Na"]
SER, GLY, W3, W4, ION = "A:SER:1", "A:GLY:2", "W:SOL:3", "W:SOL:4", "I:NA:5"
# Frame 0: N-H···O and OG-HG···OD (two triplets, one residue pair); water 1
# donates to OD at exactly 3 Å. Frame 1: residue 1 is far (measured zero);
# OG-HG···OW1 and OW1-HW···OW2 at exactly 3 Å.
FRAMES = [[[0, 0, 0], [1, 0, 0], [0, 5, 0], [1, 5, 0], [2.9, 0, 0], [2.9, 5, 0], [2.9, 2.5, 0],
           [2.9, 8, 0], [2.9, 7.04, 0], [3.86, 8, 0], [10, 10, 10], [10.96, 10, 10], [10, 10.96, 10],
           [15, 15, 15]],
          [[0, 0, 0], [1, 0, 0], [0, 5, 0], [1, 5, 0], [8.9, 0, 0], [8.9, 12, 0], [8.9, 2.5, 0],
           [2.95, 5, 0], [2.95, 5.96, 0], [3.91, 5, 0], [5.95, 5, 0], [5.95, 5.96, 0], [6.91, 5, 0],
           [15, 15, 15]]]


def _topology(bonds=((0, 1), (2, 3), (4, 6), (5, 6), (7, 8), (7, 9), (10, 11), (10, 12)), names=NAMES,
              elements=ELEMENTS):
    topo = mda.Universe.empty(14, n_residues=5, atom_resindex=[0] * 4 + [1] * 3 + [2] * 3 + [3] * 3 + [4],
                              trajectory=True)
    topo.add_TopologyAttr("bonds", list(bonds))
    topo.add_TopologyAttr("names", names)
    if elements is not None:
        topo.add_TopologyAttr("elements", elements)
    topo.add_TopologyAttr("resids", [1, 2, 3, 4, 5])
    topo.add_TopologyAttr("resnames", ["SER", "GLY", "SOL", "SOL", "NA"])
    topo.add_TopologyAttr("chainIDs", ["A"] * 7 + ["W"] * 6 + ["I"])
    return topo


def _plan(tmp_path, runs, topo):
    requests = measurement_requests({"analyses": {"hydrogen_bonds": {"runs": runs}}})
    return plan_replica(requests, topo, tmp_path, replica=REPLICA, trajectory_id="hbonds", species_anchors=ANCHORS)


def _run(tmp_path, runs, frames=FRAMES, *, chunk=1):
    topo = _topology()
    plan = _plan(tmp_path, runs, topo)
    frames = np.asarray(frames, dtype=float)

    def reader():
        return topo.copy().load_new(frames, format=MemoryReader,
                                    dimensions=np.tile([20, 20, 20, 90, 90, 90], (len(frames), 1)))

    manifests = streaming.run_replica(plan, build_observers(plan), reader, tmp_path, chunk_frames=chunk,
                                      encoding="npy")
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


def _spec(estimator, left="chainID A", right="chainID A", **options):
    return {"estimator": estimator, "left": left, "right": right, **ROLES, **options}


def _oracle(box, positions, donors, hydrogens, acceptors, cutoff):
    """Every D–H···A triplet by exhaustive lattice images, angles from the nearest D and A images of H."""
    shifts = np.array(list(itertools.product(range(-2, 3), repeat=3))) @ box
    inverse = np.linalg.inv(box)

    def nearest(delta):
        delta = delta - np.rint(delta @ inverse) @ box
        candidates = delta + shifts
        return candidates[np.argmin(np.einsum("ij,ij->i", candidates, candidates))]

    found = {}
    for d, h in zip(donors, hydrogens):
        bond = nearest(positions[h] - positions[d])
        for a in acceptors:
            if a == d:
                continue
            reach = nearest(positions[a] - positions[d])
            if reach @ reach <= cutoff ** 2:
                to_donor, to_acceptor = -bond, reach - bond
                cosine = to_donor @ to_acceptor / np.linalg.norm(to_donor) / np.linalg.norm(to_acceptor)
                found[d, h, a] = (reach @ reach, np.degrees(np.arccos(np.clip(cosine, -1, 1))))
    return found


@pytest.mark.reference
@pytest.mark.parametrize("angles", [(90, 90, 90), (70, 80, 110)])
def test_triplets_equal_exhaustive_periodic_oracle(angles):
    rng = np.random.default_rng(sum(angles))
    for _ in range(10):
        box = triclinic_vectors(np.r_[rng.uniform(16, 20, 3), angles]).astype(float)
        cell = PeriodicCell(box)
        heavy = rng.uniform(-1, 2, (60, 3)) @ box
        # Two hydrogens on each of the first 20 donors and one on the next 10, about 1 Å away.
        donors = np.r_[np.repeat(np.arange(20), 2), np.arange(20, 30)]
        bonds = rng.normal(size=(len(donors), 3))
        hydrogens = 60 + np.arange(len(donors))
        positions = np.vstack([heavy, heavy[donors] + bonds / np.linalg.norm(bonds, axis=1)[:, None]])
        acceptors = np.arange(10, 60)  # Donors 10-29 also accept, never from their own hydrogens.
        found = {}
        for d, h, a, d2, angle in hydrogen_bonds.hydrogen_bond_triplets(
                cell, positions, donors, hydrogens, acceptors, cutoff=4., scratch_bytes=64 * CANDIDATE_BYTES):
            found.update({key: value for key, value in zip(zip(d.tolist(), h.tolist(), a.tolist()), zip(d2, angle))})
        expected = _oracle(box, positions, donors, hydrogens, acceptors, 4.)
        assert expected and found.keys() == expected.keys()
        np.testing.assert_allclose([found[k] for k in expected], list(expected.values()), rtol=1e-10, atol=1e-9)


def test_two_triplets_one_pair_reversal_and_chemical_eligibility(tmp_path, monkeypatch):
    calls = []
    original = hydrogen_bonds.contact_pairs

    def tracked(*args, **kwargs):
        calls.append(kwargs["cutoff"])
        return original(*args, **kwargs)

    monkeypatch.setattr(hydrogen_bonds, "contact_pairs", tracked)
    typed = {"axis_kinds": ["residue", "molecular_type"]}
    runs = {"occupancy": _spec("hydrogen_bond_occupancy"),
            "count": _spec("hydrogen_bond_count"),
            "reverse": _spec("hydrogen_bond_count", left="resid 2", right="resid 1"),
            "water": _spec("hydrogen_bond_count", right=WATERS, **typed),
            "strict": _spec("hydrogen_bond_count", right=WATERS, inclusive=False, **typed),
            "partners": _spec("unique_hbonded_partner_count", right=WATERS, **typed)}
    _, values = _run(tmp_path, runs)
    # Runs on the same four selections share one triplet search per frame: three populations, two frames.
    assert calls == [3.] * 6
    # Two qualifying triplets between residues 0 and 1: two events, one occupied physical pair.
    assert values["count", "triplet_count", (GLY, SER)] == ([2, 0], [OBSERVED] * 2)
    assert values["occupancy", "pair_presence", (GLY, SER)] == ([1, 0], [OBSERVED] * 2)
    assert values["occupancy", "pair_eligibility", (GLY, SER)] == ([True, True], [OBSERVED] * 2)
    # Same-residue pairs are excluded entities, not measured zeros.
    assert values["count", "triplet_count", (SER, SER)] == ([None, None], [ABSENT] * 2)
    # Chemical reversal: residue 1 accepts on the left, residue 0 donates on the right.
    assert values["reverse", "triplet_count", (GLY, SER)] == ([2, 0], [OBSERVED] * 2)
    # Water donates to residue 1 at exactly 3 Å; the strict convention rejects the boundary.
    assert values["water", "triplet_count", (GLY, "SOL")] == ([1, 0], [OBSERVED] * 2)
    assert values["water", "triplet_count", (SER, "SOL")] == ([0, 1], [OBSERVED] * 2)
    assert values["strict", "triplet_count", (GLY, "SOL")] == ([0, 0], [OBSERVED] * 2)
    assert values["strict", "triplet_count", (SER, "SOL")] == ([0, 1], [OBSERVED] * 2)
    # The ion has no donor or acceptor: its groups are unavailable, never event-free zeros.
    assert values["water", "triplet_count", (SER, "SOD")] == ([None, None], [ABSENT] * 2)
    assert values["partners", "unique_partner_count", (GLY, "SOL")] == ([1, 0], [OBSERVED] * 2)
    assert values["partners", "unique_partner_count", (SER, "SOD")] == ([None, None], [ABSENT] * 2)


def test_identical_molecular_types_normalize_per_reference(tmp_path):
    typed = {"axis_kinds": ["molecular_type", "molecular_type"]}
    runs = {"per_reference": _spec("hbonds_per_reference_entity", left=WATERS, right=WATERS, **typed),
            "neighbors": _spec("hbonded_neighbors_per_entity", left=WATERS, right=WATERS, **typed)}
    _, values = _run(tmp_path, runs)
    # One intermolecular water triplet in frame 1: 2 H_AA / N_A = 2 * 1 / 2.
    assert values["per_reference", "triplet_incidence", ("SOL", "SOL")] == ([0, 2], [OBSERVED] * 2)
    assert values["per_reference", "incidence_population", ("SOL", "SOL")] == ([2, 2], [OBSERVED] * 2)
    assert values["neighbors", "incidence_count", ("SOL", "SOL")] == ([0, 2], [OBSERVED] * 2)
    for direction in (("SOL", "SOD"), ("SOD", "SOL")):
        assert values["per_reference", "triplet_incidence", direction] == ([None, None], [ABSENT] * 2)


def test_angle_threshold_equality_convention(tmp_path):
    # O of residue 1 at (1, 2.5, 0) sits exactly perpendicular to both N–H and
    # OG–HG at their hydrogens (D–A √7.25 Å); OD is moved out of reach.
    frame = np.array(FRAMES[0])
    frame[4], frame[5] = [1, 2.5, 0], [10, 15, 5]
    runs = {"inclusive": _spec("hydrogen_bond_count", angle_deg=90),
            "strict": _spec("hydrogen_bond_count", angle_deg=90, inclusive=False),
            "default": _spec("hydrogen_bond_count")}
    _, values = _run(tmp_path, runs, [frame])
    assert values["inclusive", "triplet_count", (GLY, SER)][0] == [2]
    assert values["strict", "triplet_count", (GLY, SER)][0] == [0]
    assert values["default", "triplet_count", (GLY, SER)][0] == [0]


def test_unverified_roles_are_refused_before_frames(tmp_path):
    runs = {"count": _spec("hydrogen_bond_count")}
    hydrogen_acceptor = {"count": {**_spec("hydrogen_bond_count"), "acceptors": "name O OD H"}}
    carbon = list(ELEMENTS)
    carbon[1] = "C"
    cases = {"exactly one bonded donor": (_topology(bonds=((2, 3), (4, 6))), runs),
             # A hydrogen bonded to a hydrogen, or to a carbon, has no validated donor.
             "bonded donor must be": (_topology(bonds=((1, 3), (4, 6))), runs),
             "bonded donor must be ": (_topology(bonds=((1, 6), (2, 3), (4, 6))), runs),
             "acceptors must be": (_topology(), hydrogen_acceptor),
             # Atom names never stand in for elements: H-named carbon and element-free topologies.
             "must have element H": (_topology(elements=carbon), runs),
             "need topology elements": (_topology(elements=None), runs)}
    for index, (message, (topo, spec)) in enumerate(cases.items()):
        plan = _plan(tmp_path / str(index), spec, topo)
        with pytest.raises(ValueError, match=message.strip()):
            build_observers(plan)
    # A donor and its hydrogen split across disjoint populations is not a validated D–H bond.
    split = _spec("unique_hbonded_partner_count", left="name OW", right="name HW",
                  axis_kinds=["union", "molecular_type"])
    plan = _plan(tmp_path / "split", {"split": split}, _topology())
    with pytest.raises(ValueError, match="same population"):
        build_observers(plan)
    with pytest.raises(ValueError, match="hydrogen_bond"):
        measurement_requests({"analyses": {"hydrogen_bonds": {"runs": {"x": _spec("hydrogen_bond_count",
                                                                                  chemistry="geometric")}}}})
    with pytest.raises(ValueError, match="angle_deg"):
        measurement_requests({"analyses": {"hydrogen_bonds": {"runs": {"x": _spec("hydrogen_bond_count",
                                                                                  angle_deg=180)}}}})


def test_invalid_frames_stay_missing_and_resume_matches(tmp_path, monkeypatch):
    frames = [FRAMES[0], [[np.nan, 0, 0]] + FRAMES[1][1:], FRAMES[1]]
    runs = {"count": _spec("hydrogen_bond_count"),
            "partners": _spec("unique_hbonded_partner_count", right=WATERS,
                              axis_kinds=["residue", "molecular_type"])}
    reference, values = _run(tmp_path / "reference", runs, frames, chunk=2)
    assert values["count", "triplet_count", (GLY, SER)] == ([2, None, 0], [OBSERVED, MISSING, OBSERVED])
    assert values["partners", "unique_partner_count", (SER, "SOL")] == ([0, None, 1],
                                                                          [OBSERVED, MISSING, OBSERVED])
    save = streaming.atomic_json

    def interruption(path, checkpoint):
        if checkpoint["next_part"] == 1:
            raise RuntimeError("injected hydrogen-bond checkpoint failure")
        save(path, checkpoint)

    with monkeypatch.context() as patch:
        patch.setattr(streaming, "atomic_json", interruption)
        with pytest.raises(RuntimeError, match="checkpoint failure"):
            _run(tmp_path / "resumed", runs, frames, chunk=2)
    resumed, _ = _run(tmp_path / "resumed", runs, frames, chunk=2)
    assert {key: m.physical_id for key, m in resumed.items()} == {key: m.physical_id for key, m in reference.items()}


def test_degenerate_angular_geometry_is_rejected_not_ninety_degrees(tmp_path):
    cell = PeriodicCell(np.diag([20., 20., 20.]))
    positions = np.array(FRAMES[0], dtype=float)
    donors, hydrogens, acceptors = np.array([0, 2]), np.array([1, 3]), np.array([4, 5])
    for atom, onto in ((1, 0), (1, 4)):
        # A hydrogen on its donor, or on a candidate acceptor, has no D–H···A angle.
        degenerate = positions.copy()
        degenerate[atom] = degenerate[onto]
        with pytest.raises(UndefinedGeometry, match="undefined"):
            list(hydrogen_bonds.hydrogen_bond_triplets(cell, degenerate, donors, hydrogens, acceptors, cutoff=3.,
                                                       scratch_bytes=1 << 16))
    # In a run, such a frame is an unobserved frame, never a 90° bond decision or a measured zero.
    coincident = np.array(FRAMES[0])
    coincident[1] = coincident[0]
    _, values = _run(tmp_path, {"count": _spec("hydrogen_bond_count", angle_deg=90)},
                     [FRAMES[0], coincident, FRAMES[1]])
    assert values["count", "triplet_count", (GLY, SER)] == ([2, None, 0], [OBSERVED, MISSING, OBSERVED])


def test_eligibility_is_entity_level_after_self_and_intramolecular_exclusions(tmp_path):
    # Only water 3 carries roles: it donates and accepts, but only to itself.
    partial = {"hydrogens": "name H HG or (name HW and resid 3)", "acceptors": "name O OD or (name OW and resid 3)"}
    typed = {"axis_kinds": ["molecular_type", "molecular_type"]}
    runs = {"pairs": {**_spec("hydrogen_bond_count", left=WATERS, right=WATERS, **typed), **partial},
            "full": _spec("hydrogen_bond_count", left=WATERS, right=WATERS, **typed),
            "partners": {**_spec("unique_hbonded_partner_count", left=WATERS, right=WATERS,
                                 axis_kinds=["union", "molecular_type"], exclude_neighbors=0), **partial},
            "all_partners": _spec("unique_hbonded_partner_count", left=WATERS, right=WATERS,
                                  axis_kinds=["union", "molecular_type"], exclude_neighbors=0)}
    _, values = _run(tmp_path, runs)
    # The type has both roles, yet no pair of distinct water molecules can face: unavailable, not zero.
    assert values["pairs", "triplet_count", ("SOL", "SOL")] == ([None, None], [ABSENT] * 2)
    assert values["partners", "unique_partner_count", ("union", "SOL")] == ([None, None], [ABSENT] * 2)
    # With both waters declared, the same groups are measured.
    assert values["full", "triplet_count", ("SOL", "SOL")] == ([0, 1], [OBSERVED] * 2)
    assert values["all_partners", "unique_partner_count", ("union", "SOL")] == ([0, 2], [OBSERVED] * 2)


def test_selection_wide_and_participation_counts_share_the_triplet_detector(tmp_path, monkeypatch):
    calls = []
    original = hydrogen_bonds.contact_pairs

    def tracked(*args, **kwargs):
        calls.append(kwargs["cutoff"])
        return original(*args, **kwargs)

    monkeypatch.setattr(hydrogen_bonds, "contact_pairs", tracked)
    runs = {"pairs": _spec("hydrogen_bond_count", left="all", right="all"),
            "total": _spec("hydrogen_bond_count", left="all", right="all", axis_kinds=["union", "union"]),
            "residues": _spec("hydrogen_bond_count", left="all", right="all", axis_kinds=["residue", "union"]),
            "types": _spec("hydrogen_bond_count", left=WATERS, right=WATERS,
                           axis_kinds=["molecular_type", "union"]),
            "protein": _spec("hydrogen_bond_count", right=WATERS, axis_kinds=["residue", "union"])}
    _, values = _run(tmp_path, runs)
    # One triplet search per frame for each population, whatever the grouping.
    assert calls == [3.] * 6
    # Independent reference: the residue × residue triplet grid.
    grid = {group: counts for (run, role, group), (counts, _) in values.items()
            if run == "pairs" and role == "triplet_count" and None not in counts}
    for frame, total in enumerate((3, 2)):
        assert sum(counts[frame] for counts in grid.values()) == total
    assert values["total", "triplet_count", ("union", "union")] == ([3, 2], [OBSERVED] * 2)
    for residue in (SER, GLY, W3, W4):
        incident = [sum(counts[frame] for group, counts in grid.items() if residue in group) for frame in (0, 1)]
        assert values["residues", "triplet_count", (residue, "union")] == (incident, [OBSERVED] * 2)
    # Each triplet counts once for each residue it touches, so the profile exceeds the total.
    assert values["residues", "triplet_count", (SER, "union")][0] == [2, 1]
    assert values["residues", "pair_presence", (W4, "union")][0] == [0, 1]
    # The ion has no donor or acceptor: unavailable, not an event-free zero.
    assert values["residues", "triplet_count", (ION, "union")] == ([None, None], [ABSENT] * 2)
    # A water–water triplet touches one type once.
    assert values["types", "triplet_count", ("SOL", "union")] == ([0, 1], [OBSERVED] * 2)
    # Disjoint populations: protein residues' participation with any water partner.
    assert values["protein", "triplet_count", (GLY, "union")] == ([1, 0], [OBSERVED] * 2)
    assert values["protein", "triplet_count", (SER, "union")] == ([0, 1], [OBSERVED] * 2)
