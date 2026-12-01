"""Whole bonded lipid ownership shared by contacts, environments and H bonds.

IDs are the minimum full-topology atom index of each connected molecule. A
selection can restrict contact sites without splitting molecular identity.
Species come from explicit anchor selections; single-residue lipids also have
an unambiguous residue name. Multi-residue species need explicit configuration.
"""
import MDAnalysis as mda
import numpy as np


def lipid_ownership(universe, atoms, species_selections=None):
    """Map full bonded fragments to topology-stable owners and species.

    Arrays cover the full topology; unselected fragments retain -1/empty
    sentinels. A selected atom brings its entire bonded fragment into the
    map. Each fragment needs exactly one species label; missing bonds or
    ambiguous species fail rather than guessing molecular identities.
    """
    owners = np.full(len(universe.atoms), -1, dtype=np.int64)
    species = np.full(len(universe.atoms), "", dtype=object)
    anchor_species = {}
    for label, selection in (species_selections or {}).items():
        for atom in universe.select_atoms(selection):
            if atom.index in anchor_species and anchor_species[atom.index] != label:
                raise ValueError("Lipid species anchor selections overlap")
            anchor_species[atom.index] = str(label)
    try:
        fragments = atoms.fragments
    except (AttributeError, mda.exceptions.NoDataError) as exc:
        raise ValueError("Lipid molecule identification requires topology bonds") from exc
    for fragment in fragments:
        labels = {anchor_species[int(ix)] for ix in fragment.indices if int(ix) in anchor_species}
        if not species_selections:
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
