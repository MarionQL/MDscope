"""Source-frame molecular_contacts estimators; state and persistence belong to the fused owner."""
from __future__ import annotations

import numpy as np
from MDAnalysis.lib.distances import capped_distance, minimize_vectors
from ..core.lipid_geometry import accessible_area_grid
from .geometry import (_center)

def measure(self, frame, row):
    """Accumulate region/species/leaflet/moiety molecular contacts.

    Deduplicate by bonded owner, assign leaflets by anchors and restrict
    matched-local numerators to the same disk as their denominators.
    Missing owners/anchors fail; absent denominators yield NaN fractions.
    Append sparse residue/molecule events and specificity rows; reuse
    compatible motif queries without repeating distance searches.
    """
    box = frame.get("box")
    t = frame["time_ps"]
    anchors = frame.get("anchors")
    leaf = frame.get("leaf")
    upper_z = frame.get("upper_z")
    lower_z = frame.get("lower_z")
    motif_lipid_pairs = frame.setdefault("motif_lipid_pairs", {})
    if self.motif_lipid_residence_enabled:
        # Species-specific molecule occupancy, with leaflet denominator
        # from the *same frame*. Absent species use NaN, never zero.
        regions = {
            **{f"TM_{chain}": atoms for chain, atoms in self.tm_heavy.items()},
            **{f"motif_{name}": item["atoms"] for name, item in self.motifs.items()},
        }
        availability = {}
        for species in sorted(set(self.lipid_molecule_species.values())):
            for leaflet, mask in (("upper", leaf), ("lower", ~leaf)):
                availability[(species, leaflet)] = int(np.count_nonzero(
                    (self.species == species) & mask
                ))
        for region, atoms in regions.items():
            if region in motif_lipid_pairs:
                # Identical atoms, coordinates and cutoff: reuse the
                # motif query for occupancy, chemistry and residence.
                hits, hit_distances = motif_lipid_pairs[region]
            else:
                hits, hit_distances = capped_distance(
                    atoms.positions, self.lipid_contact.positions,
                    max_cutoff=self.contact_A, box=box, return_distances=True
                )
            observed = {}
            minima = {}
            local_observed = {}
            residue_contacts = set()
            # Local composition is measured using available anchor molecules
            # in a fixed xy disk, rather than the whole membrane leaflet.
            # This is NOT an accessible-area correction.
            local_xy = minimize_vectors(
                anchors - _center(atoms, box), box
            )[:, :2]
            inside = np.einsum("ij,ij->i", local_xy, local_xy) <= self.local_A**2
            local_availability = {
                (species, leaflet): int(np.count_nonzero(
                    (self.species == species) & inside
                    & (leaf if leaflet == "upper" else ~leaf)
                ))
                for species, leaflet in availability
            }
            leaflet_areas = {}
            if self.accessible_area_enabled:
                region_center = _center(atoms, box)
                for leaflet, surface in (("upper", upper_z), ("lower", lower_z)):
                    leaflet_areas[leaflet] = accessible_area_grid(
                        region_center[:2], surface, self.protein.positions,
                        box, self.area_samples, self.area_grid_A,
                        self.area_exclusion_A, self.area_slab_A,
                    ) / 100.
            for (i, j), distance in zip(hits, hit_distances):
                lipid_atom = self.lipid_contact[int(j)]
                molecule = self.lipid_molecule_by_atom.get(int(lipid_atom.index))
                if molecule is None:
                    raise ValueError("Contact atom has no bonded molecular owner")
                anchor = self.lipid_anchor_index_by_molecule.get(molecule)
                if anchor is None:
                    raise ValueError("Contact molecule has no configured anchor")
                species = self.lipid_molecule_species[molecule]
                leaflet = "upper" if leaf[anchor] else "lower"
                observed.setdefault((species, leaflet, "any"), set()).add(molecule)
                if inside[anchor]:
                    local_observed.setdefault((species, leaflet, "any"), set()).add(molecule)
                key = (species, leaflet)
                minima[key] = min(minima.get(key, np.inf), float(distance))
                residue_contacts.add((
                    int(atoms.resindices[int(i)]), molecule, species, leaflet
                ))
                for label, member_indices in self.lipid_moiety_membership.items():
                    if int(lipid_atom.index) in member_indices:
                        observed.setdefault((species, leaflet, label), set()).add(molecule)
                        if inside[anchor]:
                            local_observed.setdefault((species, leaflet, label), set()).add(molecule)
            for residue_index, molecule, species, leaflet in sorted(residue_contacts):
                self.rows["lipid_residue_contacts"].append({
                    "time_ps": t, "region": region,
                    "topology_residue_index": residue_index,
                    "lipid_molecule_id": molecule, "species": species,
                    "leaflet": leaflet,
                })
            # Reuse the existing censored-episode reducer for TM/motif
            # molecule contacts, without building dense per-lipid arrays.
            residence_molecules = set().union(*(
                values for (sp, lf, moiety), values in observed.items()
                if moiety == "any"
            )) if observed else set()
            for molecule in sorted(residence_molecules):
                self.rows["lipid_residence"].append({
                    "time_ps": t, "motif": f"region_{region}",
                    "molecule_id": molecule,
                    "species": self.lipid_molecule_species[molecule],
                })
            if region.startswith("motif_") and "motif_environment" not in self.names:
                for molecule in sorted(residence_molecules):
                    self.rows["lipid_residence"].append({"time_ps": t, "motif": region.removeprefix("motif_"),
                        "molecule_id": molecule, "species": self.lipid_molecule_species[molecule]})
            for (species, leaflet), denominator in availability.items():
                moieties = ("any", *[label for label, species_set in self.moiety_species.items() if species in species_set])
                for moiety in moieties:
                    count = len(observed.get((species, leaflet, moiety), ()))
                    self.rows["lipid_specificity"].append({
                        "time_ps": t, "region": region, "species": species,
                        "leaflet": leaflet, "moiety": moiety,
                        "contacted_molecules": count,
                        "locally_contacted_molecules": len(local_observed.get((species, leaflet, moiety), ())),
                        "available_molecules": denominator,
                        "locally_available_molecules": local_availability[(species, leaflet)],
                        "local_accessible_area_nm2": leaflet_areas.get(leaflet, np.nan),
                        "local_number_density_per_nm2": (
                            local_availability[(species, leaflet)] / leaflet_areas[leaflet]
                            if leaflet_areas.get(leaflet, 0) > 0 else np.nan
                        ),
                        "min_contact_distance_A": minima.get((species, leaflet), np.nan),
                        "contact_fraction": (
                            count / denominator if denominator else np.nan
                        ),
                    })
