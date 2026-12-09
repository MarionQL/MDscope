"""Whole bonded lipid ownership shared by contacts, environments and H bonds.

IDs are the minimum full-topology atom index of each connected molecule. A
selection can restrict contact sites without splitting molecular identity.
Species come from explicit anchor selections; single-residue lipids also have
an unambiguous residue name. Multi-residue species need explicit configuration.
"""
from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass
from hashlib import sha256
import json

import MDAnalysis as mda
import numpy as np
from numpy.typing import NDArray

from .sequence import chain_label


def lipid_ownership(universe, atoms, species_selections=None):
    """Map full bonded fragments to topology-stable owners and species.

    Arrays cover the full topology; unselected fragments retain -1/empty
    sentinels. A selected atom brings its entire bonded fragment into the
    map. Each fragment needs exactly one species label; missing bonds or
    ambiguous species fail rather than guessing molecular identities.
    """
    anchor_species = {}
    for label, selection in (species_selections or {}).items():
        for atom in universe.select_atoms(selection):
            if atom.index in anchor_species and anchor_species[atom.index] != label:
                raise ValueError("Lipid species anchor selections overlap")
            anchor_species[atom.index] = str(label)
    return _bonded_ownership(universe, atoms, anchor_species, explicit=bool(species_selections))


def _bonded_ownership(universe, atoms, anchor_species, *, explicit):
    owners = np.full(len(universe.atoms), -1, dtype=np.int64)
    species = np.full(len(universe.atoms), "", dtype=object)
    try:
        fragments = atoms.fragments
    except (AttributeError, mda.exceptions.NoDataError) as exc:
        raise ValueError("Lipid molecule identification requires topology bonds") from exc
    for fragment in fragments:
        labels = {anchor_species[int(ix)] for ix in fragment.indices if int(ix) in anchor_species}
        if not explicit:
            # Existing CHARMM-GUI public naming preset. Explicit anchor maps
            # take precedence; no chain label is used as a molecular ID.
            try:
                labels = set(fragment.chainIDs) & {"GM1a", "BGAL", "CER160"}
            except (AttributeError, mda.exceptions.NoDataError):
                labels = set()
            if not labels and len(fragment.residues) == 1:
                labels = {str(fragment.resnames[0])}
        if len(labels) != 1:
            raise ValueError(f"Each lipid molecule requires one species identity; found {sorted(labels)} for residues {sorted(set(fragment.resnames))}")
        identifier = int(fragment.indices.min())
        owners[fragment.indices] = identifier
        species[fragment.indices] = labels.pop()
    return owners, species.astype(str)


def lipid_anchor_map(universe, atoms, anchor_resindices):
    """Full-topology atom-to-anchor map for every selected bonded molecule."""
    by_residue = {int(residue): i for i, residue in enumerate(anchor_resindices)}
    atom_map = np.full(len(universe.atoms), -1, dtype=np.int64)
    seen = set()
    try:
        fragments = atoms.fragments
    except (AttributeError, mda.exceptions.NoDataError) as exc:
        raise ValueError("Lipid contacts require bonded molecule identities") from exc
    for fragment in fragments:
        anchors = {by_residue[int(r)] for r in fragment.resindices if int(r) in by_residue}
        if len(anchors) != 1:
            raise ValueError(f"Every selected lipid molecule needs exactly one anchor residue; found {len(anchors)}")
        anchor = anchors.pop()
        if anchor in seen:
            raise ValueError("One anchor cannot identify multiple lipid molecules")
        seen.add(anchor)
        atom_map[fragment.indices] = anchor
    if len(seen) != len(anchor_resindices):
        raise ValueError("Lipid contact selection does not cover every anchor molecule")
    return atom_map


@dataclass(frozen=True, eq=False)
class IdentityTable:
    """Immutable topology-indexed membership. Labels never serve as join keys."""

    topology_id: str
    grouping_id: str
    bonded_population_bound: bool
    atom_index: NDArray[np.int64]
    residue_index: NDArray[np.int64]
    chain_id: NDArray[np.str_]
    # Biological residue identity shared across independently built replica
    # topologies: resid number and the canonical ``chain:RESNAME:resid[icode]``
    # key (chain label as in ``core.sequence.chain_label``). Topology indices
    # are local to one topology; these keys are the cross-replica
    # correspondence. Separators keep a resname ending in a digit unambiguous.
    residue_number: NDArray[np.int64]
    residue_key: NDArray[np.str_]
    molecule_id: NDArray[np.int64]
    molecule_type: NDArray[np.str_]
    site_roles: tuple[tuple[str, ...], ...]
    absent_species: tuple[str, ...]
    anchor_indices: NDArray[np.int64]
    atom_mass: NDArray[np.float64]
    atom_name: NDArray[np.str_]
    atom_element: NDArray[np.str_]
    residue_name: NDArray[np.str_]
    # Sorted unique topology bonds as (lower, higher) atom index rows; empty
    # when the topology declares none. Periodic reconstruction and chemical
    # roles (D–H) bind to these.
    bonds: NDArray[np.int64]


def _atom_indices(indices, size, label):
    indices = np.asarray(indices)
    if indices.ndim != 1 or not np.issubdtype(indices.dtype, np.integer):
        raise ValueError(f"{label}: expected a one-dimensional integer atom-index array")
    if (np.any(indices < 0) or np.any(indices >= size)
            or np.any(indices[1:] <= indices[:-1])):
        raise ValueError(f"{label}: atom indices must be unique, ordered and in range")
    return indices.astype(np.int64, copy=False)


def topology_identity(universe: mda.Universe) -> tuple[str, tuple[str, ...]]:
    """Return the ordered topology identity and its chain labels without coordinates."""
    atoms = universe.atoms
    chains = tuple(chain_label(atom) for atom in atoms)
    try:
        bonds = sorted(tuple(sorted(map(int, pair))) for pair in universe.bonds.indices)
    except mda.exceptions.NoDataError:
        bonds = None
    topology = {
        "residue_index": atoms.resindices.tolist(),
        "segment_index": atoms.segindices.tolist(),
        "chain": chains,
        "bonds": bonds,
        "atom": {field: getattr(atoms, field, np.empty(0)).tolist() for field in (
            "names", "resnames", "resids", "icodes", "elements", "types", "masses", "charges",
        )},
    }
    return sha256(json.dumps(topology, sort_keys=True).encode()).hexdigest(), chains


def _residue_identity(atoms, chains):
    size = len(atoms)
    try:
        numbers = np.asarray(atoms.resids, dtype=np.int64)
    except (AttributeError, mda.exceptions.NoDataError):
        numbers = np.full(size, -1, dtype=np.int64)
    names = np.asarray(getattr(atoms, "resnames", [""] * size), dtype=str)
    try:
        icodes = [str(code or "").strip() for code in atoms.icodes]
    except (AttributeError, mda.exceptions.NoDataError):
        icodes = [""] * size
    keys = np.asarray([f"{chain}:{name}:{number}{code}"
                       for chain, name, number, code in zip(chains, names, numbers, icodes)], dtype=str)
    return numbers, keys


def atom_labels(universe: mda.Universe) -> tuple[tuple[str, str], ...]:
    """Ordered canonical chain and local residue/atom labels for coordinate correspondence."""
    atoms = universe.atoms
    chains = tuple(chain_label(atom) for atom in atoms)
    _, keys = _residue_identity(atoms, chains)
    return tuple((chain, f"{key[len(chain) + 1:]}:{name}")
                 for chain, key, name in zip(chains, keys, atoms.names))


def validate_atom_correspondence(topology, reference):
    """Require ordered atom correspondence, allowing only uniquely identified chain renames."""
    expected, found = atom_labels(topology), atom_labels(reference)
    if len(found) != len(expected):
        raise ValueError(f"holds {len(found)} atoms; the topology has {len(expected)}")

    def signatures(labels):
        chains = {}
        for chain, site in labels:
            chains.setdefault(chain, []).append(site)
        return {chain: tuple(sites) for chain, sites in chains.items()}

    target, source = signatures(expected), signatures(found)
    shared = target.keys() & source.keys()
    # Existing canonical identities take precedence. Unmatched labels can be
    # renamed only when one remaining chain on each side has that signature.
    renamed = {}
    if target.keys() != source.keys():
        from collections import Counter

        target_counts = Counter(target[chain] for chain in target.keys() - shared)
        source_counts = Counter(source[chain] for chain in source.keys() - shared)
        unique = {target[chain]: chain for chain in target.keys() - shared
                  if target_counts[target[chain]] == source_counts[target[chain]] == 1}
        for chain in source.keys() - shared:
            if source[chain] not in unique:
                raise ValueError("has ambiguous or incompatible chain correspondence")
            renamed[chain] = unique[source[chain]]
    for index, ((chain, site), (other_chain, other_site)) in enumerate(zip(expected, found)):
        if (chain, site) != (renamed.get(other_chain, other_chain), other_site):
            raise ValueError(f"does not follow the topology's atom order at atom {index}: "
                             f"{other_chain}:{other_site} differs from {chain}:{site}")
    if any(len(sites) != len(set(sites)) for sites in target.values()):
        raise ValueError("has ambiguous repeated atom identities within a chain")


def residue_number(key: str) -> int:
    """Biological resid of a canonical residue key (insertion code dropped)."""
    number = key.rsplit(":", 1)[-1]
    return int(number.rstrip("ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz"))


def residue_keys(table: IdentityTable, residues, *, atoms=None) -> dict[int, str]:
    """Canonical cross-replica keys of topology residues, refusing collisions.

    ``residues`` are topology residue indices. Two distinct topology residues
    with one canonical identity (unlabelled chains sharing resids, a wrapped
    resid) cannot be joined across replicas, so they stop binding rather than
    merge. Pass selected ``atoms`` covering the requested residues to limit the
    lookup to a local selection.
    """
    source = table.residue_index if atoms is None else table.residue_index[atoms]
    unique, first = np.unique(source, return_index=True)
    if atoms is not None:
        first = atoms[first]
    first = dict(zip(unique.tolist(), first.tolist()))
    keys = {}
    owners = {}
    for residue in sorted({int(r) for r in residues}):
        key = str(table.residue_key[first[residue]])
        if key in owners:
            raise ValueError(f"Residue identity {key} is not unique across the bound residues; "
                             "give each polymer a chainID or segid and unique resids")
        owners[key] = residue
        keys[residue] = key
    return keys


def build_identity_table(
    universe: mda.Universe,
    atom_selections: Mapping[str, NDArray[np.int64]],
    *,
    species_anchors: Mapping[str, NDArray[np.int64]] | None,
) -> IdentityTable:
    """Bind exact role memberships and bonded lipid owners without coordinates."""
    atoms = universe.atoms
    size = len(atoms)
    memberships = [[] for _ in atoms]
    for role, indices in sorted(atom_selections.items()):
        if not isinstance(role, str) or not role.strip():
            raise ValueError("A site role must be a nonempty name")
        for index in _atom_indices(indices, size, role):
            memberships[index].append(role)

    anchors = {}
    absent = []
    for species, indices in sorted((species_anchors or {}).items()):
        if not isinstance(species, str) or not species.strip():
            raise ValueError("A lipid species must be a nonempty name")
        indices = _atom_indices(indices, size, species)
        if not indices.size:
            absent.append(species)
        for index in indices:
            if index in anchors:
                raise ValueError("A lipid anchor must identify one species")
            anchors[index] = species
    anchor_indices = np.asarray(sorted(anchors), dtype=np.int64)
    if anchors:
        molecule_id, molecule_type = _bonded_ownership(
            universe, atoms[anchor_indices], anchors, explicit=True,
        )
        if np.unique(molecule_id[anchor_indices]).size != len(anchor_indices):
            raise ValueError("A bonded lipid must have exactly one species anchor")
    else:
        molecule_id = np.full(size, -1, dtype=np.int64)
        molecule_type = np.full(size, "", dtype=str)

    rows = np.arange(size, dtype=np.int64)
    residues = np.asarray(atoms.resindices, dtype=np.int64)
    topology_id, labels = topology_identity(universe)
    chains = np.asarray(labels, dtype=str)
    residue_number, residue_key = _residue_identity(atoms, labels)
    atom_mass = np.asarray(getattr(atoms, "masses", np.full(size, np.nan)), dtype=float)
    names = np.asarray(getattr(atoms, "names", [""] * size), dtype=str)
    elements = np.asarray(getattr(atoms, "elements", [""] * size), dtype=str)
    residue_names = np.asarray(getattr(atoms, "resnames", [""] * size), dtype=str)
    try:
        bonds = np.unique(np.sort(np.asarray(universe.bonds.indices, dtype=np.int64).reshape(-1, 2), axis=1), axis=0)
    except mda.exceptions.NoDataError:
        bonds = np.empty((0, 2), dtype=np.int64)
    # An unbound population is distinct from an explicit empty/absent cohort.
    # The selected marker within each bonded fragment also defines geometry.
    owned = molecule_id >= 0
    grouping = {
        "topology": topology_id,
        "bonded_population_bound": species_anchors is not None,
        "owned_indices": rows[owned].tolist(),
        "molecule_ids": molecule_id[owned].tolist(),
        "species": molecule_type[owned].tolist(),
        "absent_species": absent,
        "anchor_indices": anchor_indices.tolist(),
    }
    grouping_id = sha256(json.dumps(grouping, sort_keys=True).encode()).hexdigest()
    for array in (rows, residues, chains, residue_number, residue_key, molecule_id, molecule_type,
                  anchor_indices, atom_mass, names, elements, residue_names, bonds):
        array.flags.writeable = False
    return IdentityTable(topology_id, grouping_id, species_anchors is not None,
                         rows, residues, chains, residue_number, residue_key, molecule_id, molecule_type,
                         tuple(map(tuple, memberships)), tuple(absent), anchor_indices, atom_mass, names, elements,
                         residue_names, bonds)
