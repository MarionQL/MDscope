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
from mdscope.core.resources import Allowance
from mdscope.pipeline import streaming
from mdscope.pipeline.observers import build_observers, evidence_root, plan_replica
from analysis_runs import nested

REPLICA = ("s", "r")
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
    requests = measurement_requests({"analyses": nested("hydrogen_bonds", runs)})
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
        # Room for 64 donor–acceptor candidates, each expanded to the two hydrogens of the richest donor.
        scratch = 64 * (CANDIDATE_BYTES + 2 * hydrogen_bonds.TRIPLET_BYTES)
        for d, h, a, d2, angle in hydrogen_bonds.hydrogen_bond_triplets(
                cell, positions, donors, hydrogens, acceptors, cutoff=4., scratch_bytes=scratch):
            # Every chunk's expansion stays within the scratch it was sized for.
            assert len(d) <= 128
            found.update({key: value for key, value in zip(zip(d.tolist(), h.tolist(), a.tolist()), zip(d2, angle))})
        expected = _oracle(box, positions, donors, hydrogens, acceptors, 4.)
        assert expected and found.keys() == expected.keys()
        np.testing.assert_allclose([found[k] for k in expected], list(expected.values()), rtol=1e-10, atol=1e-9)


def test_dense_hydrogen_expansion_is_sized_before_it_is_allocated():
    # 40 donors with three hydrogens each and 40 acceptors in one 3 Å cluster: every donor–acceptor
    # candidate is a hit and expands three times.
    rng = np.random.default_rng(8)
    cell = PeriodicCell(np.eye(3) * 20)
    heavy = 10 + rng.uniform(-1.5, 1.5, (80, 3))
    donors = np.repeat(np.arange(40), 3)
    bonds = rng.normal(size=(120, 3))
    positions = np.vstack([heavy, heavy[donors] + bonds / np.linalg.norm(bonds, axis=1)[:, None]])
    hydrogens, acceptors = 80 + np.arange(120), np.arange(40, 80)
    scratch = 100 * (CANDIDATE_BYTES + 3 * hydrogen_bonds.TRIPLET_BYTES)
    sizes, found = [], set()
    for d, h, a, _, _ in hydrogen_bonds.hydrogen_bond_triplets(cell, positions, donors, hydrogens, acceptors,
                                                               cutoff=4.5, scratch_bytes=scratch):
        sizes.append(len(d))
        found |= set(zip(d.tolist(), h.tolist(), a.tolist()))
    # Sized for the raw candidates alone, a chunk would expand to about 2000 triplets.
    assert len(sizes) > 1 and max(sizes) <= 300
    assert found == set(_oracle(cell.box, positions, donors, hydrogens, acceptors, 4.5))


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


def test_directional_incidence_denominators_count_chemically_eligible_references(tmp_path):
    # Alcohols R1, R2 donate and accept; R3's roles are undeclared, so it can never H-bond.
    # Ethers E1, E2 only accept; amine M only donates (its N is not an acceptor).
    topo, anchors, frame, roles = _mixed_chemistry()
    every = "all"
    typed = {"axis_kinds": ["molecular_type", "molecular_type"], "cutoff_A": 3.5, "angle_deg": 150.}
    runs = {"neighbors": {"estimator": "hbonded_neighbors_per_entity", "left": every, "right": every, **roles,
                          **typed},
            "per_reference": {"estimator": "hbonds_per_reference_entity", "left": every, "right": every,
                              **roles, **typed}}
    values = _single_frame(tmp_path, topo, anchors, frame, runs)
    # Hand-derived directed references: each entity of the reference type with at least one
    # facing partner entity of the partner type, never itself.
    expected = {("ROH", "ROH"): (0, 2), ("ROH", "ETH"): (1, 2), ("ROH", "AMN"): (1, 2),
                ("ETH", "ROH"): (1, 2), ("ETH", "AMN"): (0, 2), ("AMN", "ROH"): (1, 1), ("AMN", "ETH"): (0, 1)}
    for group, (incidences, references) in expected.items():
        assert values["neighbors", "incidence_count", group] == (incidences, OBSERVED), group
        assert values["neighbors", "incidence_population", group] == (references, OBSERVED), group
        assert values["per_reference", "triplet_incidence", group] == (incidences, OBSERVED), group
        assert values["per_reference", "incidence_population", group] == (references, OBSERVED), group
    # Acceptor-only ethers and the lone donor-only amine have no facing partner of their own type.
    for group in (("ETH", "ETH"), ("AMN", "AMN")):
        assert values["neighbors", "incidence_count", group][1] == ABSENT


def _mixed_chemistry():
    """Alcohols R1-R3 (R3 undeclared), acceptor-only ethers E1-E2, donor-only amine M; one frame."""
    names = ["O", "H", "C"] * 3 + ["O", "C", "C"] * 2 + ["N", "H", "C"]
    topo = mda.Universe.empty(18, n_residues=6, atom_resindex=np.repeat(np.arange(6), 3), trajectory=True)
    topo.add_TopologyAttr("names", names)
    topo.add_TopologyAttr("elements", names)
    topo.add_TopologyAttr("bonds", [(0, 1), (0, 2), (3, 4), (3, 5), (6, 7), (6, 8), (9, 10), (9, 11),
                                    (12, 13), (12, 14), (15, 16), (15, 17)])
    topo.add_TopologyAttr("resids", [1, 2, 3, 4, 5, 6])
    topo.add_TopologyAttr("resnames", ["ROH"] * 3 + ["ETH"] * 2 + ["AMN"])
    topo.add_TopologyAttr("chainIDs", ["M"] * 18)
    anchors = {"ROH": np.array([0, 3, 6]), "ETH": np.array([9, 12]), "AMN": np.array([15])}
    # R1 O-H···O E1 and M N-H···O R2, both linear at 2.8-2.9 Å; everything else apart.
    frame = [[0, 0, 0], [1, 0, 0], [-1.4, 0, 0],
             [12.9, 0, 0], [13.4, .85, 0], [14, -1, 0],
             [0, 10, 0], [1, 10, 0], [-1.4, 10, 0],
             [2.8, 0, 0], [3.5, 1.2, 0], [3.5, -1.2, 0],
             [0, 20, 0], [.7, 21.2, 0], [.7, 18.8, 0],
             [10, 0, 0], [11, 0, 0], [8.6, 0, 0]]
    roles = {"hydrogens": "name H and not resid 3", "acceptors": "name O and not resid 3"}
    return topo, anchors, frame, roles


def _single_frame(tmp_path, topo, anchors, frame, runs):
    requests = measurement_requests({"analyses": nested("hydrogen_bonds", runs)})
    plan = plan_replica(requests, topo, tmp_path, replica=REPLICA, trajectory_id="mixed", species_anchors=anchors)
    manifests = streaming.run_replica(
        plan, build_observers(plan), lambda: topo.copy().load_new(np.asarray([frame], float), format=MemoryReader,
                                                                   dimensions=[[30, 30, 30, 90, 90, 90]]),
        tmp_path, chunk_frames=1, encoding="npy")
    values = {}
    for key, manifest in manifests.items():
        for stream in manifest.streams:
            batch, = iter_evidence(manifest, evidence_root(tmp_path, key), replica=REPLICA, key=key,
                                   window=manifest.window, groups=(stream.group,), roles=(stream.role,),
                                   budget_bytes=4 << 20)
            values[key.run_id, stream.role, stream.group] = (batch.values[0, 0], int(batch.state[0, 0]))
    return values


def test_hbond_population_estimators_divide_per_target_evidence_by_eligible_targets(tmp_path):
    topo, anchors, frame, roles = _mixed_chemistry()
    every = "all"
    options = {"cutoff_A": 3.5, "angle_deg": 150., "exclude_neighbors": 0, **roles}
    runs = {name: {"estimator": estimator, "left": "resname ROH", "right": every,
                   "axis_kinds": ["molecular_type", partner], **options}
            for name, estimator, partner in (
                ("unique", "unique_hbonded_partner_count", "molecular_type"),
                ("fraction", "connected_partner_fraction", "molecular_type"),
                ("unique_union", "unique_hbonded_partner_count", "union"),
                ("fraction_union", "connected_partner_fraction", "union"))}
    values = _single_frame(tmp_path, topo, anchors, frame, runs)
    # Independent set oracle: an entity pair is eligible when either side donates to the other's
    # acceptor (R3 is undeclared) and they differ; the frame's triplets connect R1-E1 and M-R2.
    kind = {"R1": "ROH", "R2": "ROH", "R3": "ROH", "E1": "ETH", "E2": "ETH", "M": "AMN"}
    donates, accepts = {"R1", "R2", "M"}, {"R1", "R2", "E1", "E2"}
    bonded = {frozenset(("R1", "E1")), frozenset(("M", "R2"))}
    targets = ("R1", "R2", "R3")
    for partner_kind in ("ETH", "AMN", "ROH", "union"):
        eligible = {t: {p for p in kind if p != t and (partner_kind == "union" or kind[p] == partner_kind)
                        and (t in donates and p in accepts or p in donates and t in accepts)} for t in targets}
        connected = {t: {p for p in eligible[t] if frozenset((t, p)) in bonded} for t in targets}
        population = sum(bool(eligible[t]) for t in targets)
        unique = sum(len(connected[t]) for t in targets)
        fraction = sum(len(connected[t]) / len(eligible[t]) for t in targets if eligible[t])
        suffix = "_union" if partner_kind == "union" else ""
        group = ("ROH", partner_kind)
        assert values["unique" + suffix, "target_population", group] == (population, OBSERVED), group
        assert values["unique" + suffix, "unique_partner_count", group] == (unique, OBSERVED), group
        assert values["fraction" + suffix, "target_population", group] == (population, OBSERVED), group
        assert values["fraction" + suffix, "connected_fraction_sum", group][0] == pytest.approx(fraction), group
    # The hand-derived figures behind the oracle: R3 never counts, and the targets' own
    # denominators differ for the union partner axis (R1 and R2 each reach E1, E2, M and the other).
    assert values["fraction", "connected_fraction_sum", ("ROH", "ETH")][0] == pytest.approx(.5)
    assert values["fraction", "target_population", ("ROH", "ETH")] == (2, OBSERVED)
    assert values["fraction_union", "connected_fraction_sum", ("ROH", "union")][0] == pytest.approx(.5)
    assert values["unique_union", "unique_partner_count", ("ROH", "union")] == (2, OBSERVED)


def _overlapping_alcohols():
    """Alcohols A, B, C (resids 1-3); A's O-H donates linearly to B's O at 2.8 Å, B's O-H points away, C is apart."""
    names = ["O", "H", "C"] * 3
    topo = mda.Universe.empty(9, n_residues=3, atom_resindex=np.repeat(np.arange(3), 3), trajectory=True)
    topo.add_TopologyAttr("names", names)
    topo.add_TopologyAttr("elements", names)
    topo.add_TopologyAttr("bonds", [(0, 1), (0, 2), (3, 4), (3, 5), (6, 7), (6, 8)])
    topo.add_TopologyAttr("resids", [1, 2, 3])
    topo.add_TopologyAttr("resnames", ["ROH"] * 3)
    topo.add_TopologyAttr("chainIDs", ["M"] * 9)
    frame = [[0, 0, 0], [1, 0, 0], [-1.4, 0, 0],
             [2.8, 0, 0], [2.8, 1, 0], [4.2, 0, 0],
             [0, 10, 0], [1, 10, 0], [-1.4, 10, 0]]
    return topo, {"ROH": np.array([0, 3, 6])}, frame


OVERLAP = {"left": "resid 1 2", "right": "resname ROH", "cutoff_A": 3.5, "angle_deg": 150., "exclude_neighbors": 0,
           "hydrogens": "name H", "acceptors": "name O"}


def test_partially_overlapping_targets_each_count_a_shared_hydrogen_bond(tmp_path):
    """Targets A, B and partners A, B, C: one A→B bond connects each target to the other."""
    topo, anchors, frame = _overlapping_alcohols()
    residue, population = ["residue", "molecular_type"], ["molecular_type", "molecular_type"]
    runs = {"unique": {"estimator": "unique_hbonded_partner_count", "axis_kinds": residue, **OVERLAP},
            "fraction": {"estimator": "connected_partner_fraction", "axis_kinds": residue, **OVERLAP},
            "unique_pop": {"estimator": "unique_hbonded_partner_count", "axis_kinds": population, **OVERLAP},
            "fraction_pop": {"estimator": "connected_partner_fraction", "axis_kinds": population, **OVERLAP},
            "occupancy": {"estimator": "hydrogen_bond_occupancy", "left": "resname ROH", "right": "resname ROH",
                          "cutoff_A": 3.5, "angle_deg": 150., "hydrogens": "name H", "acceptors": "name O"},
            "count": {"estimator": "hydrogen_bond_count", "left": "resname ROH", "right": "resname ROH",
                      "cutoff_A": 3.5, "angle_deg": 150., "hydrogens": "name H", "acceptors": "name O"}}
    values = _single_frame(tmp_path, topo, anchors, frame, runs)
    # Independent set oracle: every distinct entity pair faces (all three donate and accept);
    # the frame's only qualifying triplet is A's O-H···O of B.
    bonded = {frozenset("AB")}
    eligible = {t: {p for p in "ABC" if p != t} for t in "AB"}
    connected = {t: {p for p in eligible[t] if frozenset((t, p)) in bonded} for t in "AB"}
    for target, resid in (("A", 1), ("B", 2)):
        group = (f"M:ROH:{resid}", "ROH")
        assert values["unique", "unique_partner_count", group] == (len(connected[target]), OBSERVED)
        assert values["unique", "target_population", group] == (1, OBSERVED)
        assert values["fraction", "partner_population", group] == (len(eligible[target]), OBSERVED)
        assert values["fraction", "connected_fraction_sum", group][0] == pytest.approx(
            len(connected[target]) / len(eligible[target]))
    # Population targets: each target's partners and fractions summed over A and B, and both occupied.
    group = ("ROH", "ROH")
    assert values["unique_pop", "unique_partner_count", group] == (2, OBSERVED)
    assert values["unique_pop", "target_population", group] == (2, OBSERVED)
    assert values["fraction_pop", "partner_population", group] == (3, OBSERVED)
    assert values["fraction_pop", "connected_fraction_sum", group][0] == pytest.approx(1.)
    # On identical populations the triplet is still one unordered physical pair and one triplet.
    pair = ("M:ROH:1", "M:ROH:2")
    assert values["occupancy", "pair_presence", pair] == (1, OBSERVED)
    assert values["count", "triplet_count", pair] == (1, OBSERVED)
    assert values["count", "triplet_count", ("M:ROH:1", "M:ROH:3")] == (0, OBSERVED)


def test_partially_overlapping_pair_populations_stay_refused(tmp_path):
    topo, anchors, frame = _overlapping_alcohols()
    runs = {"occupancy": {"estimator": "hydrogen_bond_occupancy", **OVERLAP}}
    with pytest.raises(ValueError, match="exact identical sets or disjoint physical populations"):
        _single_frame(tmp_path, topo, anchors, frame, runs)


@pytest.mark.parametrize("roles", [{"hydrogens": "name HZ"}, {"acceptors": "name OZ"}])
def test_empty_declared_roles_leave_overlapping_partner_groups_absent(tmp_path, roles):
    topo, anchors, frame = _overlapping_alcohols()
    runs = {"unique": {"estimator": "unique_hbonded_partner_count", "axis_kinds": ["residue", "molecular_type"],
                       **OVERLAP, **roles},
            "fraction_pop": {"estimator": "connected_partner_fraction",
                             "axis_kinds": ["molecular_type", "molecular_type"], **OVERLAP, **roles}}
    values = _single_frame(tmp_path, topo, anchors, frame, runs)
    assert len(values) == 8
    # No facing donor and acceptor survives the exclusions: unavailable, never a measured zero.
    assert {state for _, state in values.values()} == {ABSENT}


def test_water_bridges_need_two_donated_hydrogens_from_the_shared_detector(tmp_path):
    # SER 1 (O acceptor, N-H donor), GLY 2 (O acceptor), ALA 3 (no acceptor) and one water.
    names = ["O", "N", "H", "O", "C", "C", "OW", "HW", "HW"]
    topo = mda.Universe.empty(9, n_residues=4, atom_resindex=[0, 0, 0, 1, 1, 2, 3, 3, 3], trajectory=True)
    topo.add_TopologyAttr("names", names)
    topo.add_TopologyAttr("elements", [name[0] for name in names])
    topo.add_TopologyAttr("bonds", [(0, 1), (1, 2), (3, 4), (6, 7), (6, 8)])
    topo.add_TopologyAttr("resids", [1, 2, 3, 4])
    topo.add_TopologyAttr("resnames", ["SER", "GLY", "ALA", "SOL"])
    topo.add_TopologyAttr("chainIDs", ["A"] * 6 + ["W"] * 3)
    water = np.array([[10, 10, 10], [10.96, 10, 10], [9.76, 10.93, 10]])
    along = (water[2] - water[0]) / np.linalg.norm(water[2] - water[0])

    def frame(ser_o, ser_n, ser_h, gly_o):
        return [ser_o, ser_n, ser_h, gly_o, gly_o + [0, 0, 1.2], [20, 20, 20], *water]

    tilt = 2.9 * np.array([np.cos(np.radians(10)), np.sin(np.radians(10)), 0])
    frames = [
        # 0: HW1 donates to SER O and HW2 to GLY O: a water bridge.
        frame([12.9, 10, 10], [14.2, 10, 10], [15.2, 10, 10], water[0] + 2.9 * along),
        # 1: one hydrogen donates to both acceptors (bifurcated): not a water bridge.
        frame(water[0] + tilt, [20, 10, 10], [21, 10, 10], water[0] + tilt * [1, -1, 1]),
        # 2: SER N-H donates to the water, which donates to GLY: one-sided, not a water bridge.
        frame([5.8, 10, 10], [7.1, 10, 10], [8.1, 10, 10], water[0] + 2.9 * along)]
    common = {"left": "chainID A", "right": "resname SOL", "cutoff_A": 3.5, "axis_kinds": ["residue", "molecular_type"]}
    # One estimator in two chemistries: H-bond-qualified water bridges and geometric bridges.
    config = {"hydrogen_bonds": {"shared_entity_bridge_occupancy": {"water": {
                  **common, "hydrogens": "name H HW", "acceptors": "name O OW"}}},
              "contacts": {"shared_entity_bridge_occupancy": {"geometric": common}}}
    requests = measurement_requests({"analyses": config})
    plan = plan_replica(requests, topo, tmp_path, replica=REPLICA, trajectory_id="bridges",
                        species_anchors={"SOL": np.array([6])})
    manifests = streaming.run_replica(
        plan, build_observers(plan), lambda: topo.copy().load_new(np.asarray(frames, float), format=MemoryReader,
                                                                   dimensions=np.tile([30, 30, 30, 90, 90, 90],
                                                                                      (3, 1))),
        tmp_path, chunk_frames=3, encoding="npy")
    values = {}
    for key, manifest in manifests.items():
        for stream in manifest.streams:
            batch, = iter_evidence(manifest, evidence_root(tmp_path, key), replica=REPLICA, key=key,
                                   window=manifest.window, groups=(stream.group,), roles=(stream.role,),
                                   budget_bytes=4 << 20)
            values[key.run_id, stream.group] = (np.ma.asarray(batch.values[:, 0]).tolist(), batch.state[:, 0].tolist())
    pair = ("A:GLY:2", "A:SER:1", "SOL")
    assert values["water", pair] == ([1, 0, 0], [OBSERVED] * 3)
    # The geometric bridge sees one shared water in every frame.
    assert values["geometric", pair] == ([1, 1, 1], [OBSERVED] * 3)
    # ALA has no acceptor: its water-bridge groups are unavailable, while geometric ones are measured.
    for group in (("A:ALA:3", "A:GLY:2", "SOL"), ("A:ALA:3", "A:SER:1", "SOL")):
        assert values["water", group][1] == [ABSENT] * 3
        assert values["geometric", group] == ([0, 0, 0], [OBSERVED] * 3)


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
        measurement_requests({"analyses": nested("hydrogen_bonds", {"x": _spec("hydrogen_bond_count",
                                                                               chemistry="geometric")})})
    with pytest.raises(ValueError, match="angle_deg"):
        measurement_requests({"analyses": nested("hydrogen_bonds", {"x": _spec("hydrogen_bond_count",
                                                                               angle_deg=180)})})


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


def _construction_peak(tmp_path, n, runs, allowance):
    """Python-traced peak of building one H-bond search over ``n`` one-water residues of a chain."""
    import tracemalloc

    topo = mda.Universe.empty(2 * n, n_residues=n, atom_resindex=np.repeat(np.arange(n), 2), trajectory=True)
    topo.add_TopologyAttr("bonds", [(2 * i, 2 * i + 1) for i in range(n)])
    topo.add_TopologyAttr("names", ["OW", "HW"] * n)
    topo.add_TopologyAttr("elements", ["O", "H"] * n)
    topo.add_TopologyAttr("resids", np.arange(1, n + 1))
    topo.add_TopologyAttr("resnames", ["SOL"] * n)
    topo.add_TopologyAttr("chainIDs", ["W"] * 2 * n)
    for spec in runs.values():
        spec.update(hydrogens="name HW", acceptors="name OW")
    plan = plan_replica(measurement_requests({"analyses": nested("hydrogen_bonds", runs)}), topo, tmp_path,
                        replica=REPLICA, trajectory_id="construction")
    tracemalloc.start()
    try:
        base = tracemalloc.get_traced_memory()[0]
        observer, = build_observers(plan, allowance)
        peak = tracemalloc.get_traced_memory()[1] - base
    finally:
        tracemalloc.stop()
    return observer, peak


def test_participation_profiles_never_build_directional_reference_arrays(tmp_path):
    # 2000 residue labels: a participation profile has 2000 groups, but the directional
    # reference used to be built for every pair reduction as label × label × class arrays
    # (128 MB each), far above a 32 MB allowance.
    runs = {"profile": {"estimator": "hydrogen_bond_count", "left": "all", "right": "all",
                        "axis_kinds": ["residue", "union"]}}
    allowance = Allowance(1 << 25)
    observer, peak = _construction_peak(tmp_path, 2000, runs, allowance)
    (_, reduction, _, _), = observer.reductions
    assert reduction.participation and "reference" not in vars(reduction)
    assert peak <= allowance.reserved + allowance.batch


def test_sequence_exclusion_pairs_are_sized_before_they_are_built(tmp_path):
    # 10000 residues excluding 200 sequence neighbors each: about two million excluded pairs,
    # once collected as Python tuples (about 0.3 GB), now counted in chunks within one batch of a
    # 128 MB allowance.
    n, k = 10000, 200
    runs = {"total": {"estimator": "hydrogen_bond_count", "left": "all", "right": "all",
                      "axis_kinds": ["union", "union"], "exclude_neighbors": k}}
    allowance = Allowance(1 << 27)
    observer, peak = _construction_peak(tmp_path, n, runs, allowance)
    (_, reduction, _, _), = observer.reductions
    # Independent count: every unordered pair of distinct waters, less those within k in sequence.
    assert reduction.possible.tolist() == [n * (n - 1) // 2 - sum(n - d for d in range(1, k + 1))]
    assert peak <= allowance.reserved + allowance.batch
