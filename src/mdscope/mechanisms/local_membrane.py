"""Source-frame local_membrane estimators; state and persistence belong to the fused owner."""
from __future__ import annotations

import numpy as np
from MDAnalysis.lib.distances import distance_array, minimize_vectors
from .geometry import (_id, _leaflet_plane_height,
                       _local_surface, _order_by_residue, _vector)

def measure(self, frame, row):
    """Append local leaflet geometry and optional lipid-order summaries.

    Heights and thickness use comparable anchor populations (Å); curvature
    is a small-slope quadratic proxy (Å^-1). Insufficient anchors or invalid
    fits yield NaN. Order averages sites within each lipid before averaging
    lipids; unsupported near/far cohorts remain NaN.
    """
    box = frame.get("box")
    anchors = frame.get("anchors")
    leaf = frame.get("leaf")
    midpoint = frame.get("midpoint")
    mid_z = frame.get("mid_z")
    local = frame.get("local")
    dxy = frame.get("dxy")
    for name, (ca, atoms) in self.surface_sites.items():
        position = ca.positions[0]
        dz = _vector([position[0], position[1], mid_z], position, box)[2]
        side = 1.0 if dz >= 0 else -1.0
        leaflet = leaf if side > 0 else ~leaf
        prefix = f"sdc4_surface_site_{name}_"
        row[prefix + "leaflet_height_A"] = _leaflet_plane_height(
            position, anchors[leaflet & self.surface_mask], box, side, self.local_A, self.min_lipids
        )
        # A site contains only one residue, so the exact matrix is small
        # even for the full lipid selection. Resolve species by fragment.
        distances = distance_array(atoms.positions, self.lipid_contact.positions, box=box)
        nearest_atom = int(np.unravel_index(distances.argmin(), distances.shape)[1])
        atom_index = int(self.lipid_contact.indices[nearest_atom])
        molecule = self.lipid_molecule_by_atom.get(atom_index)
        row[prefix + "nearest_lipid_distance_A"] = float(distances.min())
        row[prefix + "nearest_lipid_atom_index"] = atom_index
        row[prefix + "nearest_lipid_molecule_id"] = molecule
        row[prefix + "nearest_lipid_species"] = self.lipid_molecule_species.get(molecule)
    upper_local = local & leaf & self.surface_mask
    lower_local = local & ~leaf & self.surface_mask
    for label, mask in (("upper", upper_local), ("lower", lower_local)):
        row[f"sdc4_local_{label}_n_lipids"] = int(mask.sum())
        if np.count_nonzero(mask) >= self.min_lipids:
            zz = minimize_vectors(
                anchors[mask] - np.array([midpoint[0], midpoint[1], mid_z]), box
            )[:, 2]
            row[f"sdc4_local_{label}_height_A"] = float(np.mean(zz))
            row[f"sdc4_local_{label}_curvature_Ainv"] = _local_surface(
                dxy[mask], zz, minimum=max(8, self.min_lipids)
            )
        else:
            row[f"sdc4_local_{label}_height_A"] = np.nan
            row[f"sdc4_local_{label}_curvature_Ainv"] = np.nan
    a, b = row["sdc4_local_upper_height_A"], row["sdc4_local_lower_height_A"]
    row["sdc4_local_thickness_A"] = float(a-b) if np.isfinite(a) and np.isfinite(b) else np.nan
    if self.local_order is not None:
        indices, values = _order_by_residue(self.local_order, box, self.axis)
        local_res = set(self.resindices[local].tolist())
        keep = np.isin(indices, list(local_res)) & np.isfinite(values)
        row["sdc4_local_minus_SCH"] = float(values[keep].mean()) if np.any(keep) else np.nan
        row["sdc4_bulk_minus_SCH"] = float(np.nanmean(values)) if np.any(np.isfinite(values)) else np.nan
        if self.spec.get("local_order", {}).get("by_species_leaflet", False):
            valid = np.isfinite(values)
            for leaflet, leaflet_mask in (("upper", leaf), ("lower", ~leaf)):
                for species in self.surface_species:
                    anchors_of_species = leaflet_mask & (self.species == species)
                    near = valid & np.isin(indices, self.resindices[anchors_of_species & local])
                    far = valid & np.isin(indices, self.resindices[anchors_of_species & ~local])
                    near_order = float(values[near].mean()) if near.any() else np.nan
                    far_order = float(values[far].mean()) if far.any() else np.nan
                    prefix = f"sdc4_order_{_id(species)}_{leaflet}_"
                    row[prefix + "near_n_lipids"] = int(near.sum())
                    row[prefix + "far_n_lipids"] = int(far.sum())
                    row[prefix + "near_minus_SCH"] = near_order
                    row[prefix + "far_minus_SCH"] = far_order
                    row[prefix + "near_minus_far_SCH"] = near_order - far_order
