"""Topology-derived molecular census of the configured populations (#406).

A population is a molecular species named in ``populations`` with a selection
of one anchor atom per molecule. Its census on one topology is the number of
bonded molecules its anchors identify and the signature of that molecule
type. Counts come from topology binding only, never from trajectory frames or
from declared values; a declared ``composition`` is an independent assertion
checked against them.

What a census refuses, rather than interpreting as absence:

- a selection MDAnalysis cannot evaluate (a failed selector);
- an atom selected as the anchor of two species (ambiguous ownership);
- a topology without bonds (molecules cannot be identified);
- two anchors in one bonded molecule (duplicate anchors);
- anchors on molecules of different types (heterogeneous species);
- a molecule of the anchored type that carries no anchor (incomplete coverage).

A selection that binds no atom yields a count of zero. Whether that zero is
an established absence or a selector that misses its molecules cannot be told
from the topology alone, so callers accept it only where the configuration
asserts it explicitly (``composition: {species: 0}``).

The molecular signature is a digest of the molecule's atoms in topology order
(name, residue name, and the type, element, mass and charge attributes the
topology provides), its internal bonds and its anchor position. It compares
molecules across replicas and topologies; it does not prove that two
topologies share a force field or a simulation protocol.
"""
from __future__ import annotations

from hashlib import sha256
import json

import MDAnalysis as mda
import numpy as np

# Per-atom attributes a signature records when the topology provides them.
SIGNATURE_ATTRIBUTES = ("names", "resnames", "types", "elements", "masses", "charges")


def resolve_anchors(universe, populations, where=""):
    """Anchor atom indices of each configured population; a selection that cannot be evaluated is refused."""
    anchors = {}
    for species, expression in (populations or {}).items():
        try:
            anchors[species] = np.unique(universe.select_atoms(expression).indices).astype(np.int64)
        except Exception as exc:  # MDAnalysis raises several types for a malformed selection
            raise ValueError(f"{where}populations.{species} ({expression!r}) cannot be evaluated on this topology: "
                             f"{exc}. A failed selection is not an absent population") from exc
    return anchors


def _attributes(atoms):
    available = {}
    for name in SIGNATURE_ATTRIBUTES:
        try:
            values = getattr(atoms, name)
        except (AttributeError, mda.exceptions.NoDataError):
            continue
        available[name] = [repr(float(value)) for value in values] if name in ("masses", "charges") else [
            str(value) for value in values]
    return available


def _fragments(universe):
    """Fragment index of every atom and the atoms of each fragment in topology order."""
    try:
        fragment = np.asarray(universe.atoms.fragindices, dtype=np.int64)
        bonds = np.asarray(universe.bonds.indices, dtype=np.int64).reshape(-1, 2)
    except (AttributeError, mda.exceptions.NoDataError) as exc:
        raise ValueError("Population census requires topology bonds to identify molecules") from exc
    order = np.argsort(fragment, kind="stable")
    sizes = np.bincount(fragment, minlength=int(fragment.max()) + 1 if fragment.size else 0)
    starts = np.concatenate(([0], np.cumsum(sizes)))
    rank = np.empty_like(order)
    rank[order] = np.arange(order.size) - starts[fragment[order]]
    return fragment, order, starts, sizes, rank, bonds


def population_census(universe, anchors, where=""):
    """``{"attributes": [...], "species": {name: {"count": n, "signature": hex | None}}}`` of one topology.

    ``anchors`` maps each configured species to its anchor atom indices (see
    ``resolve_anchors``). Every refusal names the population and the reason.
    """
    owner = {}
    for species, indices in sorted(anchors.items()):
        for index in map(int, indices):
            if index in owner:
                raise ValueError(f"{where}atom {index} is the anchor of populations {owner[index]} and {species}; "
                                 "an anchor identifies one species")
            owner[index] = species
    attributes = _attributes(universe.atoms)
    census = {"attributes": sorted(attributes), "species": {}}
    if not owner:
        census["species"] = {species: {"count": 0, "signature": None} for species in sorted(anchors)}
        return census
    fragment, order, starts, sizes, rank, bonds = _fragments(universe)
    bond_fragment = fragment[bonds[:, 0]] if bonds.size else np.empty(0, dtype=np.int64)
    bond_order = np.argsort(bond_fragment, kind="stable")
    bond_starts = np.searchsorted(bond_fragment[bond_order], np.arange(sizes.size + 1))

    def signature(index, anchor=None):
        atoms = order[starts[index]:starts[index + 1]]
        local = rank[bonds[bond_order[bond_starts[index]:bond_starts[index + 1]]]]
        payload = {name: [values[i] for i in atoms] for name, values in attributes.items()}
        payload["bonds"] = sorted(map(sorted, local.tolist()))
        payload["anchor"] = None if anchor is None else int(rank[anchor])
        return sha256(json.dumps(payload, sort_keys=True).encode()).hexdigest()

    anchored = {}
    for index, species in sorted(owner.items()):
        molecule = int(fragment[index])
        if molecule in anchored:
            other, _ = anchored[molecule]
            raise ValueError(f"{where}populations.{species} and populations.{other} anchor one bonded molecule "
                             "twice; each molecule needs exactly one anchor" if other != species else
                             f"{where}populations.{species} selects more than one anchor in one bonded molecule; "
                             "select exactly one atom per molecule")
        anchored[molecule] = (species, index)
    types = {}
    for molecule, (species, anchor) in anchored.items():
        types.setdefault(species, {}).setdefault(signature(molecule), []).append((molecule, anchor))
    for species in sorted(anchors):
        found = types.get(species, {})
        if len(found) > 1:
            raise ValueError(f"{where}populations.{species} anchors {len(found)} different molecule types "
                             f"({', '.join(str(len(v)) for v in found.values())} molecules); a population is one "
                             "molecular species: split it or narrow its anchor selection")
        if not found:
            census["species"][species] = {"count": 0, "signature": None}
            continue
        (_, members), = found.items()
        # Anchor-position-free type signature, to find molecules of this type that carry no anchor.
        molecule, anchor = members[0]
        anchored_type = signature(molecule)
        size = sizes[molecule]
        candidates = [int(i) for i in np.flatnonzero(sizes == size) if int(i) not in anchored]
        missing = sum(signature(i) == anchored_type for i in candidates)
        if missing:
            raise ValueError(f"{where}populations.{species} anchors {len(members)} of the {len(members) + missing} "
                             "bonded molecules of its type; select exactly one anchor in every molecule of the "
                             "species")
        if any(rank[a] != rank[anchor] for _, a in members):
            raise ValueError(f"{where}populations.{species} selects different anchor atoms in molecules of one type; "
                             "select the same atom in every molecule")
        census["species"][species] = {"count": len(members), "signature": signature(molecule, anchor)}
    return census


def census_counts(census):
    """``{species: count}`` of a census."""
    return {species: entry["count"] for species, entry in census["species"].items()}


def check_census(census, expected, system, where):
    """Hold a census to the configuration's explicit expectations.

    ``expected`` is ``systems.<name>.composition`` (or empty). A declared count
    must equal the bound count; a population that binds nothing is accepted
    only where the composition declares it zero.
    """
    counts = census_counts(census)
    for species, count in sorted((expected or {}).items()):
        if counts.get(species) != count:
            raise ValueError(f"{where}: populations.{species} binds {counts.get(species, 0)} molecules, but "
                             f"systems.{system}.composition expects {count}")
    for species, count in sorted(counts.items()):
        if count == 0 and (expected or {}).get(species) != 0:
            raise ValueError(f"{where}: populations.{species} binds no anchor. A selection that matches nothing is "
                             "not taken as an absent population: correct the selection, or declare the absence "
                             f"with systems.{system}.composition: {{{species}: 0}}")


def describe_census(census):
    """One line: species=count for every configured population."""
    return ", ".join(f"{species}={entry['count']}" for species, entry in census["species"].items()) or "none"
