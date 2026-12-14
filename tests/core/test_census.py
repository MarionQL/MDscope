"""Topology-derived population census: counts, signatures and what it refuses (#406)."""
import MDAnalysis as mda
import pytest

from mdscope.contracts.statistics import SystemDefinition
from mdscope.core.census import SCHEME, canonical_form, check_census, population_census, resolve_anchors
from mdscope.pipeline.runner import check_system_censuses

# Molecule templates: (resname, atom names, masses, charges, internal bonds).
LIPA = ("LIPA", ("P", "C1", "C2"), (30.97, 12.01, 12.01), (-.5, .25, .25), ((0, 1), (1, 2)))
LIPB = ("LIPB", ("P", "C1", "C3"), (30.97, 12.01, 12.01), (-.5, .25, .25), ((0, 1), (1, 2)))
SOL = ("SOL", ("OW", "HW1", "HW2"), (16.0, 1.008, 1.008), (-.8, .4, .4), ((0, 1), (0, 2)))
POPULATIONS = {"A": "resname LIPA and name P", "B": "resname LIPB and name P"}


def universe(*molecules, bonds=True, charge_shift=0.):
    """A topology of whole molecules in order; ``molecules`` repeats templates."""
    names, resnames, masses, charges, resindex, pairs = [], [], [], [], [], []
    for index, (resname, atoms, mass, charge, internal) in enumerate(molecules):
        start = len(names)
        names += atoms
        masses += mass
        charges += [value + (charge_shift if resname == "LIPA" else 0.) for value in charge]
        resindex += [index] * len(atoms)
        resnames.append(resname)
        pairs += [(start + a, start + b) for a, b in internal]
    u = mda.Universe.empty(len(names), n_residues=len(molecules), atom_resindex=resindex, trajectory=True)
    u.add_TopologyAttr("names", names)
    u.add_TopologyAttr("resnames", resnames)
    u.add_TopologyAttr("masses", masses)
    u.add_TopologyAttr("charges", charges)
    if bonds:
        u.add_TopologyAttr("bonds", pairs)
    return u


def census(u, populations=POPULATIONS):
    return population_census(u, resolve_anchors(u, populations))


def test_counts_and_signatures_come_from_bonded_molecules():
    first = census(universe(LIPA, LIPB, LIPA, SOL, SOL))
    assert {name: entry["count"] for name, entry in first["species"].items()} == {"A": 2, "B": 1}
    assert first["attributes"] == ["charges", "masses", "names", "resnames"]
    # Other solvent counts and a different molecule order bind an equal census.
    second = census(universe(SOL, LIPB, SOL, SOL, LIPA, LIPA))
    assert second == first
    check_system_censuses({("s", "r1"): first, ("s", "r2"): second})
    definition = SystemDefinition.from_census(first)
    assert definition.counts() == {"A": 2, "B": 1}
    assert {name for name, _, signature in definition.census if signature} == {"A", "B"}


def test_equal_counts_with_different_molecular_attributes_differ_between_replicas():
    reference = census(universe(LIPA, LIPB))
    shifted = census(universe(LIPA, LIPB, charge_shift=.1))
    assert {k: v["count"] for k, v in shifted["species"].items()} == {"A": 1, "B": 1}
    assert shifted != reference
    with pytest.raises(ValueError, match="equal counts but different molecular signatures"):
        check_system_censuses({("s", "r1"): reference, ("s", "r2"): shifted})
    with pytest.raises(ValueError, match=r"A=1, B=1 versus A=2, B=1"):
        check_system_censuses({("s", "r1"): reference, ("s", "r2"): census(universe(LIPA, LIPB, LIPA))})
    # Different systems may legitimately differ.
    check_system_censuses({("s", "r1"): reference, ("t", "r1"): shifted})


@pytest.mark.parametrize("populations, molecules, message", [
    ({"A": "resname LIPA and nme P"}, (LIPA,), "cannot be evaluated on this topology.*not an absent population"),
    ({"A": "resname LIPA and name P", "X": "name P and resname LIPA"}, (LIPA,), "anchor of populations A and X"),
    ({"A": "resname LIPA and name P C1"}, (LIPA,), "more than one anchor in one bonded molecule"),
    ({"A": "name P"}, (LIPA, LIPB), "anchors 2 different molecule types"),
    ({"A": "resname LIPA and name P and index 0"}, (LIPA, LIPA), "anchors 1 of the 2 bonded molecules"),
    ({"A": "(resname LIPA and name P and index 0) or (resname LIPA and name C1 and index 4)"}, (LIPA, LIPA),
     "different anchor atoms"),
])
def test_ambiguous_or_failed_selections_are_refused_not_counted(populations, molecules, message):
    u = universe(*molecules)
    with pytest.raises(ValueError, match=message):
        census(u, populations)


def test_missing_bonds_are_refused():
    with pytest.raises(ValueError, match="requires topology bonds"):
        census(universe(LIPA, bonds=False), {"A": "resname LIPA and name P"})


def test_zero_counts_need_an_explicit_absence_and_declared_counts_must_match():
    bound = census(universe(LIPA, LIPA))
    assert bound["species"]["B"] == {"count": 0, "signature": None}
    with pytest.raises(ValueError, match="populations.B binds no anchor.*composition: {B: 0}"):
        check_census(bound, None, "s", "s/r1")
    check_census(bound, {"B": 0}, "s", "s/r1")
    check_census(bound, {"A": 2, "B": 0}, "s", "s/r1")
    with pytest.raises(ValueError, match="populations.A binds 2 molecules, but systems.s.composition expects 3"):
        check_census(bound, {"A": 3, "B": 0}, "s", "s/r1")
    with pytest.raises(ValueError, match="populations.B binds 0 molecules, but systems.s.composition expects 1"):
        check_census(bound, {"B": 1}, "s", "s/r1")
    # Without populations there is nothing to count; the census is empty, not a placeholder.
    assert census(universe(LIPA), {}) == {"scheme": SCHEME, "attributes": ["charges", "masses", "names", "resnames"],
                                          "species": {}}


# Equivalence independent of topology order ------------------------------------------------------------------------

def permuted(template, order):
    """``template`` with its atoms written in ``order`` and bonds remapped (and listed in reverse)."""
    resname, atoms, masses, charges, internal = template
    position = {old: new for new, old in enumerate(order)}
    return (resname, tuple(atoms[i] for i in order), tuple(masses[i] for i in order),
            tuple(charges[i] for i in order), tuple((position[b], position[a]) for a, b in reversed(internal)))


def test_atom_order_within_a_molecule_does_not_change_its_signature():
    written = census(universe(LIPA, LIPB, SOL))
    for order in ((2, 1, 0), (1, 0, 2), (1, 2, 0)):
        reordered = census(universe(permuted(LIPA, order), LIPB, permuted(SOL, order)))
        assert reordered == written
    # Mixed atom orders of one species in one topology are one molecule type.
    mixed = census(universe(LIPA, permuted(LIPA, (2, 0, 1)), LIPB))
    assert mixed["species"]["A"]["count"] == 2
    check_system_censuses({("s", "r1"): census(universe(LIPA, LIPA, LIPB)), ("s", "r2"): mixed})


def test_a_reordered_molecule_without_its_anchor_is_still_found_missing():
    with pytest.raises(ValueError, match="anchors 1 of the 2 bonded molecules"):
        census(universe(LIPA, permuted(LIPA, (2, 1, 0))), {"A": "resname LIPA and name P and index 0"})


def peptide(order=(0, 1)):
    """A two-residue molecule (ALA then GLY, bonded across the residues), residues written in ``order``."""
    residues = [("ALA", ("N", "CA", "C"), (14.01, 12.01, 12.01), (-.3, .1, .2), ((0, 1), (1, 2))),
                ("GLY", ("N", "CA", "C"), (14.01, 12.01, 12.01), (-.3, .1, .2), ((0, 1), (1, 2)))]
    names, resnames, masses, charges, resindex, bonds, first = [], [], [], [], [], [], {}
    for slot, residue in enumerate(order):
        resname, atoms, mass, charge, internal = residues[residue]
        first[residue] = len(names)
        names += atoms
        masses += mass
        charges += charge
        resindex += [slot] * 3
        resnames.append(resname)
        bonds += [(first[residue] + a, first[residue] + b) for a, b in internal]
    bonds.append((first[0] + 2, first[1]))  # ALA C – GLY N
    u = mda.Universe.empty(len(names), n_residues=2, atom_resindex=resindex, trajectory=True)
    for name, values in (("names", names), ("resnames", resnames), ("masses", masses), ("charges", charges),
                         ("bonds", bonds)):
        u.add_TopologyAttr(name, values)
    return u


def test_residue_order_within_a_molecule_does_not_change_its_signature():
    populations = {"P": "resname ALA and name CA"}
    forward, reverse = (population_census(u, resolve_anchors(u, populations)) for u in (peptide(), peptide((1, 0))))
    assert forward == reverse and forward["species"]["P"]["count"] == 1


@pytest.mark.parametrize("first,second", [
    # Equal counts of the wrong molecules: the same index selection binds LIPB in the second replica.
    (((LIPA, LIPA, LIPB, LIPB), "name P and index 0 3"), ((LIPB, LIPB, LIPA, LIPA), "name P and index 0 3")),
    # Equal counts on another atom of the right molecules.
    (((LIPA, LIPA), "resname LIPA and name P"), ((LIPA, LIPA), "resname LIPA and name C1")),
])
def test_count_preserving_wrong_selections_differ_between_replicas(first, second):
    (one, two) = (census(universe(*molecules), {"A": selection}) for molecules, selection in (first, second))
    assert one["species"]["A"]["count"] == two["species"]["A"]["count"] == 2
    with pytest.raises(ValueError, match="equal counts but different molecular signatures"):
        check_system_censuses({("s", "r1"): one, ("s", "r2"): two})


@pytest.mark.parametrize("variant", [
    ("LIPA", ("P", "C1", "C2"), (30.97, 12.01, 12.01), (-.5, .25, .25), ((0, 2), (2, 1))),  # P–C2–C1: an isomer
    ("LIPA", ("P", "C1", "C2"), (30.97, 13.00, 12.01), (-.5, .25, .25), ((0, 1), (1, 2))),  # an isotope mass
    ("LIPA", ("P", "C1", "C2"), (30.97, 12.01, 12.01), (-.4, .2, .2), ((0, 1), (1, 2))),    # other charges
    ("LIPA", ("P", "C1", "C2"), (30.97, 12.01, 12.01), (-.5, .25, .25), ((0, 1), (1, 2), (0, 2))),  # a ring
])
def test_genuine_chemical_differences_change_the_signature(variant):
    reference = census(universe(LIPA), {"A": "resname LIPA and name P"})
    other = census(universe(variant), {"A": "resname LIPA and name P"})
    assert other["species"]["A"]["count"] == 1 and other != reference


def test_symmetric_atoms_share_one_canonical_order_and_anchor_position():
    ring = [("C",)] * 6
    bonds = [(i, (i + 1) % 6) for i in range(6)]
    forms = {json_form(canonical_form(ring, bonds, anchor)) for anchor in range(6)}
    assert len(forms) == 1  # Every atom of a ring of equal atoms is the same anchor position.
    water = [("OW",), ("HW",), ("HW",)]
    assert canonical_form(water, [(0, 1), (0, 2)], 1) == canonical_form(water, [(0, 2), (0, 1)], 2)


def json_form(form):
    import json

    return json.dumps(form, sort_keys=True)


def test_random_relabelling_gives_one_canonical_form():
    import numpy as np

    rng = np.random.default_rng(7)
    labels = [(element,) for element in rng.choice(["C", "N", "O", "H"], 40)]
    bonds = [(i, int(rng.integers(0, i))) for i in range(1, 40)] + [(3, 17), (5, 29)]
    reference = canonical_form(labels, bonds, 4)
    for _ in range(10):
        order = rng.permutation(40)
        position = np.empty(40, dtype=int)
        position[order] = np.arange(40)
        relabelled = canonical_form([labels[i] for i in order], [(int(position[a]), int(position[b]))
                                                                for a, b in bonds], int(position[4]))
        assert relabelled == reference


def _relabelled(labels, bonds, order, anchor=None):
    """The molecule written in another atom order: new atom ``i`` is old atom ``order[i]``."""
    position = {old: new for new, old in enumerate(order)}
    return ([labels[i] for i in order], [(position[a], position[b]) for a, b in bonds],
            None if anchor is None else position[anchor])


def _isomorphic(first, second):
    """Independent oracle: an exhaustive search for a label-, bond- and anchor-preserving atom map."""
    from itertools import permutations

    (labels, bonds, anchor), (other_labels, other_bonds, other_anchor) = first, second
    edges, other_edges = {frozenset(b) for b in bonds}, {frozenset(b) for b in other_bonds}
    if sorted(labels) != sorted(other_labels) or len(edges) != len(other_edges):
        return False
    return any(all(labels[i] == other_labels[m[i]] for i in range(len(labels)))
               and {frozenset((m[a], m[b])) for a, b in bonds} == other_edges
               and (anchor is None) == (other_anchor is None) and (anchor is None or m[anchor] == other_anchor)
               for m in permutations(range(len(labels))))


# Reported in the independent review of #408: every atom alike, so refinement alone cannot order them, and
# the earlier first-versus-last check accepted these two orders with two different forms.
REVIEW_GRAPH = [(0, 1), (0, 6), (0, 7), (1, 3), (1, 7), (2, 4), (2, 5), (2, 7), (3, 4), (3, 6), (4, 5), (5, 6)]


def test_the_reviewed_graph_has_one_canonical_form_in_every_atom_order():
    import numpy as np

    labels = [("C",)] * 8
    first = canonical_form(*_relabelled(labels, REVIEW_GRAPH, [5, 7, 2, 4, 1, 6, 3, 0])[:2])
    second = canonical_form(*_relabelled(labels, REVIEW_GRAPH, [7, 1, 5, 4, 0, 6, 3, 2])[:2])
    assert first == second == canonical_form(labels, REVIEW_GRAPH)
    rng = np.random.default_rng(406)
    for _ in range(50):
        assert canonical_form(*_relabelled(labels, REVIEW_GRAPH, rng.permutation(8).tolist())[:2]) == first


# Vertex-transitive, asymmetric regular, and attributed graphs in which every atom has the same number of bonds.
HARD_GRAPHS = {
    "reviewed": ([("C",)] * 8, REVIEW_GRAPH),
    "cube": ([("C",)] * 8, [(0, 1), (1, 2), (2, 3), (3, 0), (4, 5), (5, 6), (6, 7), (7, 4), (0, 4), (1, 5), (2, 6),
                            (3, 7)]),
    "wagner": ([("C",)] * 8, [(i, (i + 1) % 8) for i in range(8)] + [(i, i + 4) for i in range(4)]),
    "two squares": ([("C",)] * 8, [(0, 1), (1, 2), (2, 3), (3, 0), (4, 5), (5, 6), (6, 7), (7, 4), (0, 2), (4, 6)]),
    "octagon": ([("C",)] * 8, [(i, (i + 1) % 8) for i in range(8)]),
    "labelled cube": ([("C",), ("N",)] * 4, [(0, 1), (1, 2), (2, 3), (3, 0), (4, 5), (5, 6), (6, 7), (7, 4),
                                             (0, 4), (1, 5), (2, 6), (3, 7)]),
}


@pytest.mark.parametrize("anchor", [None, 0, 5])
def test_canonical_forms_are_equal_exactly_for_isomorphic_molecules(anchor):
    import numpy as np

    rng = np.random.default_rng(8)
    variants = [(name, _relabelled(labels, bonds, rng.permutation(len(labels)).tolist(), anchor))
                for name, (labels, bonds) in HARD_GRAPHS.items() for _ in range(2)]
    for index, (_, first) in enumerate(variants):
        for _, second in variants[index:]:
            assert (canonical_form(*first) == canonical_form(*second)) == _isomorphic(first, second)


def test_symmetric_graphs_beyond_refinement_are_canonical_within_the_search_bound():
    import numpy as np

    # The Frucht graph (no symmetry), the Petersen graph (120 symmetries) and forty identical pairs of
    # atoms that the bonds cannot tell apart (2**40 orders, found equivalent by searched automorphisms).
    frucht = [(i, (i + 1) % 7) for i in range(7)] + [(0, 7), (1, 7), (2, 8), (3, 9), (4, 9), (5, 10), (6, 10),
                                                    (7, 11), (8, 11), (8, 9), (10, 11)]
    petersen = [(i, (i + 1) % 5) for i in range(5)] + [(i, i + 5) for i in range(5)] + [
        (5 + i, 5 + (i + 2) % 5) for i in range(5)]
    chain = [(i, i + 1) for i in range(39)] + [(i, 40 + 2 * i + k) for i in range(40) for k in (0, 1)]
    rng = np.random.default_rng(9)
    for labels, bonds in (([("C",)] * 12, frucht), ([("C",)] * 10, petersen),
                          ([("C",)] * 40 + [("H",)] * 80, chain)):
        reference = canonical_form(labels, bonds)
        for _ in range(5):
            assert canonical_form(*_relabelled(labels, bonds, rng.permutation(len(labels)).tolist())[:2]) == reference


def test_a_molecule_beyond_the_search_bound_is_refused(monkeypatch):
    from mdscope.core import census as module

    monkeypatch.setattr(module, "CANONICAL_NODES", 3)
    with pytest.raises(ValueError, match="was not established within 3 search nodes"):
        canonical_form([("C",)] * 8, REVIEW_GRAPH)
    monkeypatch.setattr(module, "CANONICAL_NODES", 4096)
    monkeypatch.setattr(module, "CANONICAL_WORK", 8 * 3)  # Three nodes of an eight-atom molecule.
    with pytest.raises(ValueError, match="24 node-atoms"):
        canonical_form([("C",)] * 8, REVIEW_GRAPH)
    monkeypatch.setattr(module, "CANONICAL_WORK", 2 ** 22)
    monkeypatch.setattr(module, "CANONICAL_DEPTH", 1)  # The reviewed graph needs two individualized atoms.
    with pytest.raises(ValueError, match="1 individualized atoms"):
        canonical_form([("C",)] * 8, REVIEW_GRAPH)
    # A molecule the bonded graph orders completely needs one node and no individualized atom.
    monkeypatch.setattr(module, "CANONICAL_NODES", 1)
    monkeypatch.setattr(module, "CANONICAL_DEPTH", 0)
    assert canonical_form([("P",), ("C1",), ("C2",)], [(0, 1), (1, 2)])["atoms"]


# Replica-specific populations -------------------------------------------------------------------------------------

SOLVATED = {**POPULATIONS, "W": "resname SOL and name OW"}


def test_a_replica_specific_population_keeps_its_molecule_type_but_not_its_count():
    from mdscope.core.census import system_census

    first = census(universe(LIPA, LIPB, SOL, SOL), SOLVATED)
    more = census(universe(LIPA, SOL, LIPB, SOL, SOL), SOLVATED)
    with pytest.raises(ValueError, match=r"A=1, B=1, W=2 versus A=1, B=1, W=3.*composition: \{<population>: "
                                         "replica_specific}"):
        check_system_censuses({("s", "r1"): first, ("s", "r2"): more})
    check_system_censuses({("s", "r1"): first, ("s", "r2"): more}, {"s": frozenset({"W"})})
    definitions = {SystemDefinition.from_census(system_census(c, frozenset({"W"}))) for c in (first, more)}
    assert len(definitions) == 1
    (definition,) = definitions
    assert definition.counts() == {"A": 1, "B": 1, "W": None} and definition.replica_specific() == {"W"}
    # The declaration is per system; another system's replicas still need equal counts.
    with pytest.raises(ValueError, match="of system t bind different molecular populations"):
        check_system_censuses({("t", "r1"): first, ("t", "r2"): more}, {"s": frozenset({"W"})})


def test_a_replica_specific_population_must_be_one_molecule_type_and_present():
    other_model = ("SOL", ("OW", "HW1", "HW2"), (16.0, 1.008, 1.008), (-.834, .417, .417), ((0, 1), (0, 2)))
    first = census(universe(LIPA, LIPB, SOL, SOL), SOLVATED)
    with pytest.raises(ValueError, match="different molecular signatures"):
        check_system_censuses({("s", "r1"): first, ("s", "r2"): census(universe(LIPA, LIPB, other_model), SOLVATED)},
                              {"s": frozenset({"W"})})
    # Fixed populations still need equal counts beside a replica-specific one.
    with pytest.raises(ValueError, match="A=1, B=1, W=2 versus A=2, B=1, W=1"):
        check_system_censuses({("s", "r1"): first, ("s", "r2"): census(universe(LIPA, LIPA, LIPB, SOL), SOLVATED)},
                              {"s": frozenset({"W"})})
    dry = census(universe(LIPA, LIPB), SOLVATED)
    with pytest.raises(ValueError, match="declares it replica_specific: a replica-specific population must be present"):
        check_census(dry, {"W": "replica_specific"}, "s", "s/r2")
    check_census(first, {"W": "replica_specific", "A": 1}, "s", "s/r1")


def test_composition_accepts_counts_and_replica_specific_only(tmp_path):
    from mdscope.config import resolve_config

    raw = {"systems": {"s": {"topology": "s.pdb", "composition": {"W": "variable"},
                             "replicas": {"r1": {"trajectory": "s.xtc"}}}},
           "populations": {"W": "resname SOL and name OW"},
           "analyses": {"geometry": {"endpoint_distance": {"span": {"sites": ["index 0", "index 1"]}}}}}
    with pytest.raises(ValueError, match="nonnegative counts or replica_specific"):
        resolve_config(raw)
    raw["systems"]["s"]["composition"]["W"] = "replica_specific"
    assert resolve_config(raw)
