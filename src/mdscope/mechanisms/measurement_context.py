"""Topology-fixed shared inputs for compatible source-frame measurements."""
from __future__ import annotations

from collections import defaultdict
from pathlib import Path

import numpy as np

from ..core.glycans import discover_covalent_glycans
from ..core.lipid_geometry import (
    anchor_groups, anchor_topology,
)
from ..core.persistence import (
    ensure_dir,
)
from ..core.sequence import sequence_matches
from .mechanistic_common import heavy, nearest, selected
from .protomer_contacts import (
    InterprotomerContacts,
)
from .residue_occlusion import (
    ResidueOcclusion,
)
from ..config.mechanisms import mechanism_settings
from .geometry import (
    _id, _box, _normal_order_setup,
    validate_protein_domains, resolve_helix_motifs,
)


class MechanismMeasurements:
    """Prepare shared topology-fixed selections for compatible analysis owners.

    The requested owner set determines required geometry and chemistry.
    Frame traversal belongs to the fused runner; this context prepares
    selections, shared state and cache locations, not independent trajectories.
    """
    def __init__(self, universe, cfg, repout, *, names, cache_dir=None, topology_only=False):
        self.u, self.cfg, self.repout = universe, cfg, Path(repout)
        self.spec = mechanism_settings(cfg)
        self.names = set(names)
        from ..contracts.outputs import MECHANISM_OPTIONS
        used_options = set().union(*(MECHANISM_OPTIONS[name] for name in self.names))
        s = self.spec
        membrane = bool(self.names & {"helix_geometry", "glycan_conformation", "local_membrane",
                                      "molecular_contacts", "molecular_distributions", "motif_environment"}) and bool(s.get("lipid_anchors"))
        self.has_membrane = membrane
        self.needs_surface = bool(self.names & {"glycan_conformation", "local_membrane", "motif_environment"}
                                  or ("helix_geometry" in self.names and (s.get("ectodomains") or s.get("tm_local_tilt")))
                                  or ("molecular_contacts" in self.names and s.get("accessible_area_enabled")))
        needs_tm = bool(self.names - {"residue_environment"})
        needs_glycan = bool(self.names & {"glycan_conformation", "residue_environment", "motif_environment"})
        needs_motif = bool(self.names & {"motif_environment", "molecular_contacts"})

        self.axis = {"x": 0, "y": 1, "z": 2}[str(s.get("axis", "z")).lower()]
        if membrane and self.axis != 2:
            raise ValueError("Mechanism membrane references currently support a z-normal membrane only")
        self.box = None if topology_only else (
            _box(universe) if membrane else np.asarray(universe.dimensions, float))
        self.cache = Path(cache_dir) if cache_dir is not None else self.repout / "cache" / "mechanisms"
        if not topology_only:
            ensure_dir(self.cache)
        self.rows = defaultdict(list)
        self.frame_count = 0
        self.timings = defaultdict(float)
        self.tm = { _id(k): selected(universe, v, required=True)
                    for k, v in ((s.get("tm_chains") or {}).items() if needs_tm else []) }
        self.ecto = { _id(k): selected(universe, v, required=True)
                      for k, v in ((s.get("ectodomains") or {}).items() if "helix_geometry" in self.names else []) }
        interface = {k: selected(universe, v, required=True) for k, v in (s.get("protein_chains") or {}).items()} if "protein_interface" in self.names else {}
        if "protein_interface" in self.names and len(interface or self.tm) != 2:
            raise ValueError("protein_interface requires two protein domain selections in tm_chains")
        if "helix_geometry" in self.names and not self.tm:
            raise ValueError("helix_geometry requires tm_chains selections")
        self.chain_names = tuple(self.tm)
        self.tm_heavy = {
            k: heavy(universe.atoms[np.isin(universe.atoms.resindices,
                                            v.resindices)])
            for k, v in self.tm.items()
        }
        self.hs_auto_audit = {}
        if needs_glycan and (s.get("hs_auto") or {}).get("enabled", False):
            self.hs, self.attach, self.hs_auto_audit = discover_covalent_glycans(
                universe, s["hs_auto"]
            )
            self.hs = {k: heavy(v) for k, v in self.hs.items()}
        else:
            self.hs = { _id(k): heavy(selected(universe, v, required=True))
                        for k, v in ((s.get("hs_chains") or {}).items() if needs_glycan else []) }
            self.attach = { _id(k): selected(universe, v, required=True)
                           for k, v in ((s.get("hs_attachment_sites") or {}).items() if needs_glycan else []) }
        if set(self.hs) != set(self.attach):
            raise ValueError("Each HS chain requires a matching hs_attachment_sites selection")
        self.lipid_spec = {
            "axis": "z", "species_selections": s.get("lipid_anchors") or {},
            "allow_absent_species": bool(s.get("allow_absent_species", False)),
        }
        self.species, self.resindices = np.array([], str), np.array([], int)
        self.surface_species, self.surface_mask = (), np.array([], bool)
        self.tracker, self.initial_leaf = None, np.array([], bool)
        if membrane:
            if topology_only:
                self.species, self.resindices, self.tracker = anchor_topology(universe, self.lipid_spec)
            else:
                self.species, self.resindices, self.tracker, self.initial_leaf = anchor_groups(
                    universe, self.lipid_spec
                )
            # Thickness and curvature must use chemically comparable surface
            # anchors. Mixing phospholipid P, cholesterol O3 and ceramide NF
            # creates apparent height changes when species composition shifts.
            self.surface_species = tuple(s.get("surface_anchor_species") or (
                "POPC", "POPE", "POPI", "POPS", "DOPC", "DPPC", "PSM"
            ))
            self.surface_mask = np.isin(self.species, self.surface_species)
            if self.needs_surface:
                if np.count_nonzero(self.surface_mask) < 8:
                    raise ValueError("Need at least eight comparable surface anchors; check surface_anchor_species")
                if not topology_only and (np.count_nonzero(self.surface_mask & self.initial_leaf) < 4 or
                                          np.count_nonzero(self.surface_mask & ~self.initial_leaf) < 4):
                    raise ValueError("Need at least four comparable surface anchors per leaflet; check surface_anchor_species")
        self.lipid_contact = heavy(selected(
            universe, s.get("lipid_contact_selection") if self.names - {"protein_interface", "molecular_distributions"} else None, required=bool(self.names & {"molecular_contacts", "glycan_conformation"})
        ))
        self.surface_sites = {}
        for name, selection in ((s.get("residue_surface_sites") or {}).items() if "local_membrane" in self.names else []):
            ca = selected(universe, selection, required=True)
            if len(ca) != 1 or ca.names[0] != "CA":
                raise ValueError(f"Residue surface site {name!r} must select one C-alpha")
            label = _id(name)
            if label in self.surface_sites:
                raise ValueError(f"Duplicate normalized residue surface site {label!r}")
            self.surface_sites[label] = ca, heavy(ca.residues.atoms)
        self.motif_lipid_residence_enabled = "molecular_contacts" in self.names and bool(s.get("motif_lipid_residence", False))
        self.lipid_molecule_by_atom = {}
        self.lipid_molecule_species = {}
        self.unmapped_lipid_fragment_count = 0
        if self.motif_lipid_residence_enabled or self.surface_sites or "glycan_conformation" in self.names:
            from ..core.molecules import lipid_ownership
            owners, labels = lipid_ownership(universe, self.lipid_contact, s.get("lipid_anchors"))
            self.lipid_molecule_by_atom = {int(ix): int(owners[ix]) for ix in self.lipid_contact.indices}
            self.lipid_molecule_species = {int(owners[ix]): str(labels[ix]) for ix in self.lipid_contact.indices}
        # Chemically defined moieties are explicit MDAnalysis selections.
        # Atom names alone do not reliably distinguish ceramide polar heads
        # and hydrocarbon tails across different force fields.
        self.lipid_moiety_membership = {}
        for label, selection in ((s.get("lipid_moiety_selections") or {}).items() if self.motif_lipid_residence_enabled else []):
            if label == "any":
                raise ValueError("Lipid moiety name any is reserved for complete molecules")
            atoms = selected(universe, selection)
            indices = set(map(int, atoms.indices))
            if not indices:
                # The no-glycolipid condition has no glycan moiety.
                if s.get("allow_absent_species", False):
                    continue
                raise ValueError(f"Empty lipid moiety selection: {label}")
            if not indices.issubset(set(map(int, self.lipid_contact.indices))):
                raise ValueError(f"{label} contains atoms outside lipid contact selection")
            for previous_label, previous_indices in self.lipid_moiety_membership.items():
                if indices & previous_indices:
                    raise ValueError(
                        f"Lipid moiety selections overlap: {label} and {previous_label}"
                    )
            self.lipid_moiety_membership[label] = indices
        self.moiety_species = {label: {self.lipid_molecule_species[self.lipid_molecule_by_atom[ix]]
                                      for ix in indices if ix in self.lipid_molecule_by_atom}
                               for label, indices in self.lipid_moiety_membership.items()}
        for label, members in ((s.get("lipid_moiety_unions") or {}).items() if self.motif_lipid_residence_enabled else []):
            if label in self.lipid_moiety_membership or not members:
                raise ValueError(f"Invalid lipid moiety union {label}")
            indices = set().union(*(self.lipid_moiety_membership.get(member, set()) for member in members))
            self.lipid_moiety_membership[label] = indices
            self.moiety_species[label] = set().union(*(self.moiety_species.get(member, set()) for member in members))
        self.lipid_anchor_index_by_molecule = {}
        if self.motif_lipid_residence_enabled:
            from ..core.molecules import lipid_anchor_map
            anchor_indices = lipid_anchor_map(universe, self.lipid_contact, self.resindices)
            self.lipid_anchor_index_by_molecule = {
                molecule: int(anchor_indices[atom_index])
                for atom_index, molecule in self.lipid_molecule_by_atom.items()
            }
        self.protein = heavy(selected(
            universe, s.get("protein_selection") or cfg["selections"]["protein"],
            required=True,
        ))
        validate_protein_domains(self.protein, self.tm, self.ecto)
        validate_protein_domains(self.protein, interface, {})
        self.interprotomer = (
            InterprotomerContacts(self.protein, interface or self.tm, s.get("contact_cutoff_A", 5.), expand_chains=not bool(interface))
            if "protein_interface" in self.names and s.get("interprotomer_contacts", False) else None
        )
        self.water = selected(
            universe, s.get("water_oxygen_selection") if self.names & {"glycan_conformation", "residue_environment", "motif_environment"} else None,
            required=bool(self.hs) or ("residue_environment" in self.names and s.get("residue_water_cutoff_A") is not None),
        )
        if len(self.water) and len(np.unique(self.water.resindices)) != len(self.water):
            raise ValueError("Water oxygen selection must contain exactly one site per water molecule")
        self.residue_occlusion = None
        if "residue_environment" in self.names:
            hs_atoms = self.u.atoms[np.unique(np.concatenate([
                group.indices for group in self.hs.values()
            ]))] if self.hs else self.u.atoms[[]]
            self.residue_occlusion = ResidueOcclusion(
                self.protein, hs_atoms, self.lipid_contact, s.get("contact_cutoff_A", 5.),
                self.water, s.get("residue_water_cutoff_A"),
            )
        self.ions = { _id(k): selected(universe, v, required=True)
                      for k, v in ((s.get("ion_selections") or {}).items() if "glycan_conformation" in self.names else []) }
        self.motifs = {}
        if needs_motif:
            ca = selected(universe, s.get("motif_selection") or
                          (cfg["selections"]["protein"] + " and name CA"), required=True)
            for key, resindices in sequence_matches(
                ca, s.get("motifs", {})
            ).items():
                atoms = heavy(universe.atoms[np.isin(universe.atoms.resindices, resindices)])
                if len(atoms):
                    self.motifs[_id(key)] = {"atoms": atoms, "resindices": resindices}
        from ..core.sequence import residue_neighbor_mask
        for info in self.motifs.values():
            info["protein_other"] = self.protein[~residue_neighbor_mask(self.protein, info["resindices"])]
        self.glycan_atoms = self.u.atoms[np.unique(np.concatenate([g.indices for g in self.hs.values()]))] if self.hs else self.u.atoms[[]]
        # Prepare backbone torsions for the two prolines in each mapped
        # VVHPLVPL motif. Actual residue indices come from the topology, and
        # missing backbone atoms remain NaN rather than being invented.
        self.motif_roles = s.get("motif_roles", {})
        self.proline_torsions = {}
        for name, info in self.motifs.items():
            if not name.startswith(self.motif_roles.get("proline_geometry", "") + "_"):
                continue
            ids = [int(x) for x in info["resindices"]]
            for j in s.get("proline_positions", []):  # zero-based positions in the selected motif
                if j <= 0 or j >= len(ids)-1 or self.u.residues[ids[j]].resname != "PRO":
                    raise ValueError(f"Unexpected proline mapping for {name}")
                before, current, after = (
                    self.u.residues[ids[j-1]], self.u.residues[ids[j]],
                    self.u.residues[ids[j+1]],
                )
                def atom(residue, label):
                    matches = residue.atoms.select_atoms(f"name {label}")
                    return matches[0] if len(matches) == 1 else None
                self.proline_torsions[f"{name}_P{j+1}"] = (
                    (atom(before, "C"), atom(current, "N"),
                     atom(current, "CA"), atom(current, "C")),
                    (atom(current, "N"), atom(current, "CA"),
                     atom(current, "C"), atom(after, "N")),
                )
        # Fail explicitly if the functional endpoint was requested but the
        # topology's actual sequence does not contain the motif.
        if needs_motif and s.get("require_motifs", True) and not self.motifs:
            raise ValueError("No configured sequence motif matched; verify motif definitions and chain selections")
        self.gxxxg, self.gxxxg_sequences = resolve_helix_motifs(
            universe, self.tm if "protein_interface" in self.names else {},
            pattern=s.get("helix_motif_pattern"), required=s.get("require_gxxxg", False),
        )
        self.local_order = _normal_order_setup(universe, (s.get("local_order") or {}) if "local_membrane" in self.names else {},
                                               cfg["analyses"].get("membrane_order"))
        self.extent = float(s.get("map_extent_A", 40.)) if "molecular_distributions" in self.names else 40.
        self.bin_A = float(s.get("map_bin_A", 2.)) if "molecular_distributions" in self.names else 2.
        n = int(np.ceil(2 * self.extent / self.bin_A))
        if n < 2 or n > 400:
            raise ValueError("Invalid lipid map resolution (2 <= bins <= 400)")
        self.edges = np.linspace(-self.extent, self.extent, n + 1)
        self.map_names = [(species, leaf) for species in (sorted(set(self.species)) if "molecular_distributions" in self.names else [])
                          for leaf in ("upper", "lower")]
        self.map_counts = np.zeros((len(self.map_names), n, n), np.int64)
        self.map_baselines = np.zeros(len(self.map_names), float)
        self.map_frames = 0
        self.contact_A = float(s.get("contact_cutoff_A", 5.)) if "contact_cutoff_A" in used_options else 5.
        self.hydration_A = float(s.get("hydration_cutoff_A", 3.5)) if "hydration_cutoff_A" in used_options else 3.5
        self.ion_A = float(s.get("ion_cutoff_A", 4.)) if "ion_cutoff_A" in used_options else 4.
        self.local_A = float(s.get("local_radius_A", 20.)) if "local_radius_A" in used_options else 20.
        self.accessible_area_enabled = self.motif_lipid_residence_enabled and bool(s.get("accessible_area_enabled", False))
        self.area_grid_A = float(s.get("accessible_area_grid_A", 2.0)) if self.accessible_area_enabled else 2.0
        self.area_exclusion_A = float(s.get("protein_footprint_exclusion_A", 3.0)) if self.accessible_area_enabled else 3.0
        self.area_slab_A = float(s.get("protein_footprint_slab_A", 5.0)) if self.accessible_area_enabled else 5.0
        if self.accessible_area_enabled and self.motif_lipid_residence_enabled:
            if min(self.area_grid_A, self.area_exclusion_A, self.area_slab_A) <= 0:
                raise ValueError("Accessible-area grid/exclusion/slab parameters must be positive")
            coords = np.arange(-self.local_A, self.local_A + .5 * self.area_grid_A,
                               self.area_grid_A)
            xy = np.stack(np.meshgrid(coords, coords, indexing="ij"), -1).reshape(-1, 2)
            self.area_samples = xy[np.sum(xy * xy, axis=1) <= self.local_A ** 2]
        self.min_lipids = int(s.get("local_min_lipids", 8))
        if min(self.contact_A, self.hydration_A, self.ion_A, self.local_A) <= 0:
            raise ValueError("All SDC4 mechanism distance cutoffs must be positive")
        self.hs_distal = {}
        for key, ag in self.hs.items() if "glycan_conformation" in self.names else []:
            # Determine distal terminus by proximity of end residues to the
            # attachment selection on the initial frame, never by atom index.
            residues = list(ag.residues)
            if len(residues) < 2:
                raise ValueError(f"HS {key} must contain at least two glycan residues")
            if topology_only:
                continue
            first = heavy(residues[0].atoms)
            last = heavy(residues[-1].atoms)
            dfirst = nearest(first, self.attach[key], self.box)
            dlast = nearest(last, self.attach[key], self.box)
            self.hs_distal[key] = first if dfirst > dlast else last
        self.audit = {
            "tm_atom_counts": {k: len(v) for k, v in self.tm.items()},
            "ectodomain_atom_counts": {k: len(v) for k, v in self.ecto.items()},
            "hs_atom_counts": {k: len(v) for k, v in self.hs.items()},
            "hs_covalent_attachment_audit": self.hs_auto_audit,
            "hs_distal_resindices": {k: v.resindices.tolist()
                                     for k, v in self.hs_distal.items()},
            "motif_resindices": {k: v["resindices"].tolist()
                                 for k, v in self.motifs.items()},
            "gxxxg_resindices": {k: v.residues.ix.tolist()
                                 for k, v in self.gxxxg.items()},
            "gxxxg_tm_sequences": self.gxxxg_sequences,
            "gxxxg_status": {
                k: "valid" if len(v) else "unavailable_missing_motif"
                for k, v in self.gxxxg.items()
            },
            "motif_lipid_residence_unmapped_fragments": self.unmapped_lipid_fragment_count,
            "lipid_moiety_selection_atom_counts": {
                label: len(indices) for label, indices in self.lipid_moiety_membership.items()
            },
            "motif_lipid_residence_molecules_by_species": {
                species: sum(v == species for v in self.lipid_molecule_species.values())
                for species in sorted(set(self.lipid_molecule_species.values()))
            },
            "surface_anchor_species": list(self.surface_species),
            "lipid_counts": {str(k): int(np.count_nonzero(self.species == k))
                             for k in sorted(set(self.species))},
            "map_rotation": "x axis TM chain 1 -> TM chain 2; y is +90 degree rotation",
            "map_density_units": "lipids/nm^2; no protein excluded-area correction",
            "local_curvature_units": "A^-1, small-slope quadratic approximation",
            "accessible_area_grid_model": {
                "enabled": self.accessible_area_enabled,
                "grid_spacing_A": self.area_grid_A,
                "exclusion_radius_A": self.area_exclusion_A,
                "leaflet_slab_halfwidth_A": self.area_slab_A,
                "meaning": "projected accessible-area approximation; not exact lipid free area",
            },
        }
        if topology_only:
            self.audit["coordinate_validation"] = "deferred_to_trajectory"

