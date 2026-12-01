"""Source-frame helix_geometry estimators; state and persistence belong to the fused owner."""
from __future__ import annotations

import numpy as np
from ..core.lipid_geometry import local_leaflet_normal
from .mechanistic_common import heavy, unit
from .geometry import (_angle, _backbone_axis, _center, _contacts, _vector)

def measure(self, frame, row):
    """Append domain heights (Å), orientation angles (degrees) and contacts.

    Uses unfitted periodic coordinates and sequence-oriented CA axes.
    TM tilt is acute; crossing angle is directed. Unsupported local normals
    or degenerate axes yield NaN. Contact counts are topology residues,
    not bonded lipid molecules. Mutates the supplied scalar row.
    """
    box = frame.get("box")
    anchors = frame.get("anchors")
    leaf = frame.get("leaf")
    tm_centers = frame.get("tm_centers")
    midpoint = frame.get("midpoint")
    upper_z = frame.get("upper_z")
    lower_z = frame.get("lower_z")
    mid_z = frame.get("mid_z")
    first, second = self.chain_names if len(self.chain_names) == 2 else (None, None)
    for chain, ag in self.ecto.items() if self.has_membrane else []:
        ecto_center = _center(ag, box)
        # Determine the extracellular side from the distal ectodomain's
        # signed distance to the bilayer midplane, not from z alone.
        sign = np.sign(_vector(
            [midpoint[0], midpoint[1], mid_z], ecto_center, box
        )[2]) or 1.
        leaflet_z = upper_z if sign > 0 else lower_z
        height = _vector(
            [midpoint[0], midpoint[1], leaflet_z], ecto_center, box
        )[2] * sign
        ca = ag.select_atoms("name CA")
        if len(ca) < 4:
            raise ValueError(f"Ectodomain {chain} needs at least 4 CA atoms")
        # N-terminal end is distal in mature SDC4; use end-to-end axis
        # with first/last 10% CA to reduce single-atom noise.
        nend = max(2, len(ca) // 10)
        distal = _center(ca[:nend], box)
        proximal = _center(ca[-nend:], box)
        direction = _vector(proximal, distal, box)
        tilt = _angle(direction, [0., 0., sign])
        hits = _contacts(heavy(ag), self.lipid_contact, self.contact_A, box)
        prefix = f"sdc4_ectodomain_{chain}_"
        row[prefix + "height_A"] = float(height)
        row[prefix + "tilt_deg"] = tilt
        row[prefix + "membrane_contact_state"] = int(len(hits) > 0)
        row[prefix + "lipid_contact_atom_fraction"] = (
            len(np.unique(hits[:, 0])) / len(heavy(ag)) if len(hits) else 0.
        )
        row[prefix + "lipid_contact_residue_count"] = (
            len(np.unique(self.lipid_contact.resindices[hits[:, 1]])) if len(hits) else 0
        )
    axes = {chain: _backbone_axis(atoms.select_atoms("name CA"), box)
            for chain, atoms in self.tm.items()}
    for chain, axis in axes.items():
        global_angle = _angle(axis, [0., 0., 1.])
        row[f"sdc4_tm_{chain}_tilt_global_deg"] = min(global_angle, 180.-global_angle) if np.isfinite(global_angle) else np.nan
    if len(axes) == 2:
        axisA, axisB = axes.values()
        row["sdc4_tm_crossing_angle_deg"] = _angle(axisA, axisB)
        cross = np.cross(axisA, axisB)
        separation = unit(_vector(tm_centers[first], tm_centers[second], box))
        row["sdc4_tm_crossing_handedness"] = float(np.sign(np.dot(cross, separation))) if np.all(np.isfinite(cross)) else np.nan
    if self.has_membrane and self.spec.get("tm_local_tilt", False):
        for chain, axis in axes.items():
            center = tm_centers[chain]
            normals = [
                local_leaflet_normal(
                    center, anchors[mask & self.surface_mask], box,
                    self.local_A, min_anchors=self.min_lipids,
                )
                for mask in (leaf, ~leaf)
            ]
            normal = unit(np.sum(normals, axis=0)) if all(
                np.isfinite(n).all() for n in normals
            ) else np.full(3, np.nan)
            prefix = f"sdc4_tm_{chain}_"
            global_angle = _angle(axis, [0., 0., 1.])
            local_angle = _angle(axis, normal)
            row[prefix + "tilt_global_deg"] = (
                min(global_angle, 180. - global_angle)
                if np.isfinite(global_angle) else np.nan
            )
            row[prefix + "tilt_local_deg"] = (
                min(local_angle, 180. - local_angle)
                if np.isfinite(local_angle) else np.nan
            )
            row[prefix + "local_normal_deviation_deg"] = _angle(
                normal, [0., 0., 1.]
            )
