"""Source-frame motif_environment estimators; state and persistence belong to the fused owner."""
from __future__ import annotations

from pathlib import Path
import pandas as pd
from ..config import profile_dir
from ..core.persistence import atomic_parquet
from ..config.mechanisms import mechanism_settings, mechanism_names, legacy_mechanisms
from .geometry import _add_acidic_patch_sasa

import numpy as np
from MDAnalysis.lib.distances import calc_dihedrals, capped_distance
from .mechanistic_common import nearest, unit
from .geometry import (_center, _contacts, _proline_rama_region, _vector)

def measure(self, frame, row):
    box = frame.get("box")
    t = frame["time_ps"]
    midpoint = frame.get("midpoint")
    mid_z = frame.get("mid_z")
    upper_z = frame.get("upper_z")
    lower_z = frame.get("lower_z")
    motif_lipid_pairs = frame.setdefault("motif_lipid_pairs", {})
    for label, (phi_atoms, psi_atoms) in self.proline_torsions.items():
        for suffix, atom_group in (("phi_deg", phi_atoms), ("psi_deg", psi_atoms)):
            value = np.nan
            if all(atom is not None for atom in atom_group):
                points = [atom.position for atom in atom_group]
                value = float(np.degrees(calc_dihedrals(
                    points[0], points[1], points[2], points[3], box=box
                )))
            row[f"sdc4_proline_{label}_{suffix}"] = value
    for label in self.proline_torsions:
        row[f"sdc4_proline_{label}_rama_region"] = _proline_rama_region(
            row[f"sdc4_proline_{label}_phi_deg"],
            row[f"sdc4_proline_{label}_psi_deg"],
        )
    for name, info in self.motifs.items():
        ag = info["atoms"]
        protein_other = info["protein_other"]
        contacts = _contacts(ag, protein_other, self.contact_A, box)
        glycan_all = self.glycan_atoms
        gly_hits = _contacts(ag, glycan_all, self.contact_A, box)
        lip_hits, lip_distances = capped_distance(
            ag.positions, self.lipid_contact.positions,
            max_cutoff=self.contact_A, box=box, return_distances=True,
        )
        if self.motif_lipid_residence_enabled:
            motif_lipid_pairs[f"motif_{name}"] = (lip_hits, lip_distances)
        occluded = np.unique(np.concatenate([
            contacts[:, 0], gly_hits[:, 0], lip_hits[:, 0]
        ])) if (len(contacts) or len(gly_hits) or len(lip_hits)) else np.empty(0, int)
        prefix = f"sdc4_motif_{name}_"
        row[prefix + "steric_occlusion_fraction"] = float(len(occluded) / len(ag))
        row[prefix + "protein_neighbor_residues"] = (
            len(np.unique(protein_other.resindices[contacts[:, 1]])) if len(contacts) else 0
        )
        row[prefix + "glycan_contacts"] = len(gly_hits)
        contacted = glycan_all[np.unique(gly_hits[:, 1])] if len(gly_hits) else glycan_all[:0]
        contacted_hs_atoms = set(map(int, contacted.indices))
        row[prefix + "hs_contact_residues"] = len(np.unique(contacted.resindices))
        n_chains = 0
        for hs_name, hs_atoms in self.hs.items():
            contact = int(bool(contacted_hs_atoms.intersection(map(int, hs_atoms.indices))))
            row[prefix + f"hs_{hs_name}_contact_state"] = contact
            n_chains += contact
        row[prefix + "hs_contact_chains"] = n_chains
        row[prefix + "hs_any_contact_state"] = int(n_chains > 0)

        row[prefix + "lipid_contacts"] = len(lip_hits)
        # Separate distinct physical occluders so NxIP exposure
        # cannot be attributed entirely to protein self-packing.
        row[prefix + "protein_occluded_atom_fraction"] = (
            len(np.unique(contacts[:, 0])) / len(ag) if len(contacts) else 0.
        )
        row[prefix + "glycan_occluded_atom_fraction"] = (
            len(np.unique(gly_hits[:, 0])) / len(ag) if len(gly_hits) else 0.
        )
        row[prefix + "lipid_occluded_atom_fraction"] = (
            len(np.unique(lip_hits[:, 0])) / len(ag) if len(lip_hits) else 0.
        )
        water_hits = _contacts(ag, self.water, self.hydration_A, box)
        row[prefix + "hydration_water_count"] = (
            len(np.unique(self.water.indices[water_hits[:, 1]]))
            if len(water_hits) else 0
        )
        if name.startswith(self.motif_roles.get("proline_geometry", "") + "_"):
            # Signed distance from the local leaflet surface. Positive
            # means extracellular/aqueous; not a membrane insertion test.
            motif_center = _center(ag, box)
            dz = _vector(
                [midpoint[0], midpoint[1], mid_z], motif_center, box
            )[2]
            side = 1. if dz >= 0 else -1.
            leaflet_z = upper_z if side > 0 else lower_z
            row[prefix + "leaflet_relative_height_A"] = float(
                side * _vector(
                    [midpoint[0], midpoint[1], leaflet_z], motif_center, box
                )[2]
            )
            ca_motif = ag.select_atoms("name CA")
            if len(ca_motif) >= 2:
                direction = _vector(ca_motif[0].position, ca_motif[-1].position, box)
                row[prefix + "axis_normal_cos"] = float(
                    np.dot(unit(direction), [0., 0., side])
                )
            else:
                row[prefix + "axis_normal_cos"] = np.nan
            from ..core.sequence import sequence_chain_label
            chain = sequence_chain_label(ag[0])
            nxip = next((item["atoms"] for label, item in self.motifs.items()
                         if label.startswith(self.motif_roles.get("reference", "") + "_")
                         and sequence_chain_label(item["atoms"][0]) == chain), None)
            if nxip is not None:
                row[prefix + f"to_{self.motif_roles['reference']}_min_distance_A"] = nearest(ag, nxip, box)
            same_chain_hs = [group for label, group in self.hs.items()
                             if sequence_chain_label(self.attach[label][0]) == chain]
            row[prefix + "to_HS_min_distance_A"] = (
                min(nearest(ag, group, box) for group in same_chain_hs)
                if same_chain_hs else np.nan
            )
            # Heavy-atom hydrophobic C/SASA is a separate endpoint; this
            # frame-level water count remains proximity, not solvation energy.

        if self.motif_lipid_residence_enabled and len(lip_hits):
            molecules = {
                self.lipid_molecule_by_atom[int(self.lipid_contact.indices[j])]
                for j in lip_hits[:, 1]
                if int(self.lipid_contact.indices[j]) in self.lipid_molecule_by_atom
            }
            for molecule in sorted(molecules):
                self.rows["lipid_residence"].append({
                    "time_ps": t, "motif": name,
                    "molecule_id": molecule,
                    "species": self.lipid_molecule_species[molecule],
                })


def add_saved_sasa(df, repout, spec, motifs):
    """Join existing SASA products by exact sampled time and selected residue/atom IDs."""
    roles = spec.get("motif_roles", {"acidic_sasa": "acidic_patch", "proline_geometry": "proline_hydrophobic"})
    run = spec.get("sasa_run", "default")
    directory = (profile_dir(repout, "sasa", run) if run != "default" else repout / "profiles/sasa")
    path = directory / "residue_sasa.parquet"
    if path.is_file():
        sasa = pd.read_parquet(path)
        for name, info in motifs.items():
            sub = sasa[sasa.topology_residue_index.isin(info["resindices"])].copy()
            if sub.empty:
                continue
            if sub.duplicated(["time_ps", "topology_residue_index"]).any():
                raise ValueError(f"Duplicate residue/time SASA records for motif {name}")
            sub["sasa_nm2"] = sub.sasa_nm2.where(np.isfinite(sub.sasa_nm2))
            values = sub.groupby("time_ps", as_index=False).sasa_nm2.sum(min_count=len(info["resindices"]))
            df = df.merge(values.rename(columns={"sasa_nm2": f"sdc4_motif_{name}_sasa_nm2"}), on="time_ps", how="left", validate="one_to_one")
    environment = spec.get("environment_sasa_run")
    if environment:
        df = _add_acidic_patch_sasa(df, motifs, directory, profile_dir(repout, "sasa", environment), role_prefix=roles.get("acidic_sasa", ""))
    path = directory / "atom_sasa.parquet"
    if path.is_file():
        atoms = pd.read_parquet(path)
        for name, info in motifs.items():
            if not name.startswith(roles.get("proline_geometry", "") + "_"):
                continue
            sub = atoms.loc[atoms.topology_residue_index.isin(info["resindices"]) & atoms.atom_name.str.startswith("C") & ~atoms.atom_name.isin(["C", "CA"])]
            if not sub.empty:
                values = sub.groupby("time_ps", as_index=False).sasa_nm2.sum().rename(columns={"sasa_nm2": f"sdc4_motif_{name}_sidechain_carbon_sasa_nm2"})
                df = df.merge(values, on="time_ps", how="left", validate="one_to_one")
    return df



def refresh_saved_sasa(repout, cfg):
    """Complete optional motif SASA endpoints offline, without rerunning geometry."""
    if "motif_environment" not in mechanism_names(cfg):
        return False
    directory = Path(repout) / ("extensions/sdc4_mechanisms" if legacy_mechanisms(cfg) else "extensions/motif_environment")
    path, audit_path = directory / "timeseries.parquet", directory / "selection_audit.json"
    if not path.is_file() or not audit_path.is_file():
        return False
    import json
    audit = json.loads(audit_path.read_text())
    motifs = {name: {"resindices": np.asarray(indices, int)}
              for name, indices in audit.get("motif_resindices", {}).items()}
    frame = pd.read_parquet(path)
    derived = [column for column in frame if column.startswith("sdc4_motif_") and column.endswith("sasa_nm2")]
    updated = add_saved_sasa(frame.drop(columns=derived), Path(repout), mechanism_settings(cfg, "motif_environment"), motifs)
    changed = not updated.equals(frame)
    if changed:
        atomic_parquet(path, updated)
    canonical = Path(repout) / "extensions/motif_environment/timeseries.parquet"
    if legacy_mechanisms(cfg) and canonical.is_file() and canonical != path:
        own = pd.read_parquet(canonical)
        own_derived = [column for column in own if column.startswith("sdc4_motif_") and column.endswith("sasa_nm2")]
        new_derived = [column for column in updated if column.startswith("sdc4_motif_") and column.endswith("sasa_nm2")]
        own_updated = own.drop(columns=own_derived).merge(updated[["time_ps", *new_derived]],
                                                        on="time_ps", how="left", validate="one_to_one")
        if not own_updated.equals(own):
            atomic_parquet(canonical, own_updated)
            changed = True
    return changed
