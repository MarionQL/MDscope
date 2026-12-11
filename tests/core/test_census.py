"""Topology-derived population census: counts, signatures and what it refuses (#406)."""
import MDAnalysis as mda
import pytest

from mdscope.contracts.statistics import SystemDefinition
from mdscope.core.census import check_census, population_census, resolve_anchors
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
    assert census(universe(LIPA), {}) == {"attributes": ["charges", "masses", "names", "resnames"], "species": {}}
