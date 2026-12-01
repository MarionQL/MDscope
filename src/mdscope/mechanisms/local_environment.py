"""Protein–lipid/HS local environment estimator shared by execution paths.

All measurements use source coordinates, Angstrom cutoffs and topology residue
indices. Scientific geometry is defined here; fused and standalone runners
only own trajectory traversal and persistence.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from MDAnalysis.lib.distances import capped_distance, distance_array

from ..config import time_ps
from ..core.atom_selection import select_heavy_atoms
from ..core.motifs import resolve_motifs
from ..core.persistence import atomic_parquet, ensure_dir
from ..core.sequence import sequence_chain_label


def box_of(u):
    b = np.asarray(u.dimensions, dtype=float)
    return b if b.shape==(6,) and np.all(b[:3]>0) else None

def heavy(ag):
    return select_heavy_atoms(ag, policy="biophysical")

def atom_contacts(a,b,cutoff,box=None):
    if len(a)==0 or len(b)==0: return np.empty((0,2),int)
    return capped_distance(a.positions,b.positions,max_cutoff=float(cutoff),box=box,return_distances=False)

def collapse_atom_pairs_to_residues(atom_pairs, left_resindices, right_resindices):
    """Unique topology-residue pairs from local atom-pair indices.

    Inputs are array indices into the *selected* left and right atom groups;
    residue IDs are topology indices, never potentially repeated resid labels.
    Returns a stable lexicographically sorted (n_pairs, 2) integer array.
    """
    pairs = np.asarray(atom_pairs, dtype=np.intp).reshape(-1, 2)
    if not len(pairs):
        return np.empty((0, 2), dtype=np.intp)
    left = np.asarray(left_resindices, dtype=np.intp)
    right = np.asarray(right_resindices, dtype=np.intp)
    return np.unique(
        np.column_stack((left[pairs[:, 0]], right[pairs[:, 1]])), axis=0
    )


def residue_pairs(a,b,cutoff,box=None):
    """Unique topology-residue contacts within cutoff (Å), with optional PBC."""
    return collapse_atom_pairs_to_residues(
        atom_contacts(a,b,cutoff,box), a.resindices, b.resindices
    )


LOCAL_RESIDUE_COLUMNS = ["time_ps", "resindex", "n_lipid_residues", "n_lipid_molecules", "n_atom_pairs", "any_contact"]

DEFAULT_MOTIFS = {"nxip": "N.IP", "gxxxg": "G...G", "hs_candidate": "SG"}


def motif_groups(universe, settings, shared, protein_selection):
    """Heavy-atom groups for local-environment motifs, via the shared matcher.

    A regex string matches within ``protein_selection`` (non-overlapping, zero
    matches allowed); ``{motif: name}`` uses that ``selections.motifs``
    definition with its own scope and policies. Keys stay
    ``motif_<label>_<segid>_<first resid>`` (the saved column identities; the
    former matcher read a residue-level chainID that does not exist and so
    always fell back to segid), ordered by chain, motif, position.
    """
    configured = settings.get("motifs", DEFAULT_MOTIFS)
    definitions = {
        label: shared[value["motif"]] if isinstance(value, dict)
        else {"pattern": value, "selection": protein_selection,
              "overlap": False, "missing": "allow"}
        for label, value in configured.items()
    }
    if not definitions:
        return {}
    first = {}
    for residue in universe.select_atoms(protein_selection).residues:
        first.setdefault((sequence_chain_label(residue.atoms[0]), residue.segindex), residue.ix)
    rank = {label: i for i, label in enumerate(definitions)}
    hits = sorted(
        ((label, identity, hit) for label, found in resolve_motifs(universe, definitions).items()
         for identity, hit in found.items()),
        key=lambda item: (first.get((item[2]["chain"], item[2]["segindex"]), item[2]["resindices"][0]),
                          rank[item[0]], item[2]["resindices"][0]),
    )
    groups = {}
    for label, _, hit in hits:
        key = f"motif_{label}_{hit['segid'].strip() or 'unknown'}_{hit['resids'][0]}"
        if key in groups:
            raise ValueError(f"local_environment motif hits share the identity {key}; "
                             "give each chain a distinct segid")
        groups[key] = heavy(universe.residues[hit["resindices"]].atoms)
    return groups


def prepare_local_environment(universe, cfg):
    """Resolve topology selections once, before frame iteration."""
    settings = cfg.get("analyses", {}).get("local_environment", {})
    protein_selection = settings.get("protein_selection") or cfg["selections"]["protein"]
    protein = heavy(universe.select_atoms(protein_selection))
    lipids = heavy(universe.select_atoms(settings.get(
        "lipid_selection",
        "resname POPC POPE POPI POPS DOPC DPPC PSM CHL1 CER160 CER1 BGAL GM1a",
    )))
    if not len(protein) or not len(lipids):
        raise ValueError("No protein/lipid atoms matched local_environment selections")
    glycans = heavy(universe.select_atoms(settings.get(
        "glycan_selection", "resname AGLCNA AIDOA BGLCA BGAL BXYL"
    )))
    ions = heavy(universe.select_atoms(settings.get(
        "ion_selection", "resname SOD NA CLA CL POT K CAL CA"
    )))
    groups = motif_groups(universe, settings, cfg.get("selections", {}).get("motifs", {}),
                          protein_selection)
    from ..core.molecules import lipid_ownership
    owners, species = lipid_ownership(universe, lipids, settings.get("species_selections"))
    grouped = {str(name): lipids[species[lipids.indices] == name]
               for name in np.unique(species[lipids.indices])}
    if np.intersect1d(glycans.indices, lipids.indices).size:
        raise ValueError("local_environment glycan and lipid compartments overlap; configure the covalent glycan selection explicitly")
    metadata = [
        {"motif_id": key, "sequence": "",
         "resids": ",".join(map(str, group.residues.resids))}
        for key, group in groups.items()
    ]
    return {
        "prot": protein, "lip": lipids, "glycan": glycans, "ions": ions,
        "groups": groups, "grouped": grouped, "meta": metadata, "owners": owners, "species": species,
        "cutoff": float(settings.get("contact_cutoff_A", 5.)),
    }


def local_environment_frame(state, universe, time):
    """Calculate one frame without writing outputs or modifying the Universe.

    Returns (scalar row, residue-contact rows); absent species retain the
    established missing-column semantics, not manufactured zeros.
    """
    protein, lipids, cutoff = state["prot"], state["lip"], state["cutoff"]
    box = box_of(universe)
    row = {"time_ps": time}
    hits = atom_contacts(protein, lipids, cutoff, box)
    contacts = collapse_atom_pairs_to_residues(hits, protein.resindices, lipids.resindices)
    touched = np.unique(contacts[:, 0]) if len(contacts) else np.empty(0, int)
    row["local_protein_lipid_contact_residues_count"] = len(touched)
    owners = state["owners"]
    molecule_pairs = collapse_atom_pairs_to_residues(hits, protein.resindices, owners[lipids.indices])
    row["local_protein_lipid_contact_molecules_count"] = len(np.unique(molecule_pairs[:, 1])) if len(molecule_pairs) else 0
    row["local_protein_lipid_atom_contact_pairs_count"] = len(hits)
    per_residue = []
    for residue in np.unique(protein.resindices):
        residue_count = int(np.count_nonzero(contacts[:, 0] == residue))
        molecules = int(np.count_nonzero(molecule_pairs[:, 0] == residue))
        pairs = int(np.count_nonzero(protein.resindices[hits[:, 0]] == residue))
        per_residue.append((time, int(residue), residue_count, molecules, pairs, int(molecules > 0)))
    species_by_atom = state["species"]
    hit_species = species_by_atom[lipids.indices[hits[:, 1]]]
    for label in state["grouped"]:
        pairs = hits[hit_species == label]
        row["local_" + label + "_contact_residues_count"] = len(np.unique(protein.resindices[pairs[:, 0]])) if len(pairs) else 0
        row["local_" + label + "_contact_molecules_count"] = len(np.unique(owners[lipids.indices[pairs[:, 1]]])) if len(pairs) else 0
        row["local_" + label + "_atom_contact_pairs_count"] = len(pairs)
    for name, group in state["groups"].items():
        if not len(group):
            continue
        distances = distance_array(group.positions, lipids.positions, box=box)
        row[name + "_min_lipid_distance_A"] = float(distances.min())
        row[name + "_lipid_contact_fraction"] = float(
            np.mean(distances.min(axis=1) <= cutoff)
        )
        others = protein[~np.isin(protein.indices, group.indices)]
        if len(others):
            internal = distance_array(group.positions, others.positions, box=box)
            # Geometric occlusion, not solvent-accessible surface burial.
            row[name + "_protein_occlusion_fraction"] = float(
                np.mean(np.any(internal < cutoff, axis=1))
            )
    if len(state["glycan"]):
        row["local_hs_lipid_contact_pairs_count"] = len(
            residue_pairs(state["glycan"], lipids, cutoff, box)
        )
        if len(state["ions"]):
            row["local_hs_ion_contacts_count"] = len(
                residue_pairs(state["glycan"], state["ions"], 3.5, box)
            )
    return row, per_residue


def run_local_environment(rep, cfg, repout):
    """Standalone trajectory reader; reuses the same per-frame scientific kernel."""
    import MDAnalysis as mda

    universe = mda.Universe(str(rep.topology), str(rep.trajectory))
    state = prepare_local_environment(universe, cfg)
    rows, per_residue = [], []
    tr = cfg["trajectory"]
    for frame_index, ts in enumerate(universe.trajectory[
        slice(tr.get("start"), tr.get("stop"), int(tr.get("stride", 1)))
    ]):
        row, contacts = local_environment_frame(
            state, universe, time_ps(ts, frame_index, cfg)
        )
        rows.append(row)
        per_residue.extend(contacts)
    out = ensure_dir(Path(repout) / "extensions" / "local_environment")
    frame = pd.DataFrame(rows)
    atomic_parquet(out / "timeseries.parquet", frame)
    if per_residue:
        atomic_parquet(out / "residue_contacts.parquet", pd.DataFrame(
            per_residue, columns=LOCAL_RESIDUE_COLUMNS,
        ))
    if state["meta"]:
        atomic_parquet(out / "motifs.parquet", pd.DataFrame(state["meta"]))
    return {"frames": len(rows), "metrics": len(frame.columns) - 1}
