"""Source-frame glycan_conformation estimators; state and persistence belong to the fused owner."""
from __future__ import annotations

import numpy as np
from MDAnalysis.lib.distances import minimize_vectors
from .mechanistic_common import unit
from .geometry import (_center, _contacts, _vector)

def measure(self, frame, row):
    """Append attachment-relative glycan shape, hydration and contact metrics.

    Shape uses equal heavy-atom weights in the attachment's periodic image;
    distances are Å. Water/ion counts deduplicate selected atom identities.
    Lipid atom pairs, topology residues and bonded molecules are distinct
    counts. A collapsed chain has undefined anisotropy/orientation.
    """
    box = frame.get("box")
    midpoint = frame.get("midpoint")
    mid_z = frame.get("mid_z")
    for name, ag in self.hs.items():
        attachment = _center(self.attach[name], box)
        distal = _center(self.hs_distal[name], box)
        vec = _vector(attachment, distal, box)
        sign = np.sign(_vector(
            [midpoint[0], midpoint[1], mid_z], attachment, box
        )[2]) or 1.
        lip_hits = _contacts(ag, self.lipid_contact, self.contact_A, box)
        site_hits = _contacts(self.attach[name], self.lipid_contact, self.contact_A, box)
        wat_hits = _contacts(ag, self.water, self.hydration_A, box)
        prefix = f"sdc4_hs_{name}_"
        row[prefix + "orientation_cos"] = float(np.dot(unit(vec), [0., 0., sign]))
        row[prefix + "extension_A"] = float(np.linalg.norm(vec))
        row[prefix + "vertical_extension_A"] = float(abs(vec[2]))
        # Shape in a common periodic image around the covalent attachment;
        # do not mistake arithmetic wrapped coordinates for chain bending.
        relative = minimize_vectors(ag.positions - attachment, box)
        centered = relative - relative.mean(axis=0)
        eigen = np.linalg.eigvalsh(centered.T @ centered / len(ag))
        total = float(eigen.sum())
        row[prefix + "radius_of_gyration_A"] = float(np.sqrt(max(0., total)))
        row[prefix + "shape_anisotropy"] = (
            float(1.5*np.sum((eigen-eigen.mean())**2)/total**2) if total > 0 else np.nan)
        row[prefix + "vertical_span_A"] = float(np.ptp(relative[:, 2]))
        for axis_i, label in enumerate('xyz'):
            row[prefix + f"attachment_relative_tm_{label}_A"] = float(
                _vector(midpoint, attachment, box)[axis_i])
        row[prefix + "lateral_extension_A"] = float(np.linalg.norm(vec[:2]))
        row[prefix + "lipid_contact_atom_pairs"] = len(lip_hits)
        row[prefix + "lipid_contact_residue_count"] = (
            len(np.unique(self.lipid_contact.resindices[lip_hits[:, 1]]))
            if len(lip_hits) else 0
        )
        row[prefix + "lipid_contact_molecules"] = len({self.lipid_molecule_by_atom[int(self.lipid_contact.indices[j])]
                                                            for j in lip_hits[:, 1]})
        # Retained public metric label, now explicitly the residue-count estimand.
        row[prefix + "lipid_contact_lipids"] = row[prefix + "lipid_contact_residue_count"]
        row[prefix + "attachment_lipid_contact_pairs"] = len(site_hits)
        row[prefix + "hydration_water_count"] = (
            len(np.unique(self.water.indices[wat_hits[:, 1]])) if len(wat_hits) else 0
        )
        row[prefix + "hydration_water_per_heavy_atom"] = (
            row[prefix + "hydration_water_count"] / len(ag)
        )
        row[prefix + "membrane_contact_state"] = int(len(lip_hits) > 0)
        for ion, atoms in self.ions.items():
            hits = _contacts(ag, atoms, self.ion_A, box)
            row[prefix + f"ion_{ion}_count"] = (
                len(np.unique(atoms.indices[hits[:, 1]])) if len(hits) else 0
            )
