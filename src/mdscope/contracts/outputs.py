"""Dependency-free persisted artifact descriptors (issue #260).

Producer implementations, execution planning and YAML authoring consume these stable
paths and schemas. Config-dependent optional outputs are resolved by registry.
Numerical validation imports array tools only when called.
"""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from enum import IntEnum
import json
from typing import Protocol, TYPE_CHECKING


# One entry per output-producing analysis. Preserve historic path and ordering
# contracts; conditional extras are resolved by registry.required_artifacts.
@dataclass(frozen=True)
class AnalysisOutputDescriptor:
    """Static persisted-output contract for one analysis."""
    name: str
    primary_path: str | None = None
    named_run: tuple[str, str] | None = None
    companions: tuple[str, ...] = ()

    def schema(self, path: Path) -> dict:
        return artifact_schema(self, path)


OUTPUT_DESCRIPTORS = {
    "lipid_contacts": AnalysisOutputDescriptor(
        "lipid_contacts", "extensions/lipid_contacts/timeseries.parquet",
        companions=("matrix.parquet", "selection_audit.json")),
    "membrane_order": AnalysisOutputDescriptor(
        "membrane_order", "profiles/membrane_order/timeseries.parquet",
        companions=("site_mapping.parquet", "profile_index.parquet")),
    "bilayer_normal": AnalysisOutputDescriptor(
        "bilayer_normal", "extensions/bilayer_normal/timeseries.parquet"),
    "lipid_enrichment": AnalysisOutputDescriptor(
        "lipid_enrichment", "extensions/lipid_footprint/timeseries.parquet",
        companions=("counts.parquet", "selection_audit.parquet", "reference.json")),
    "hydrogen_bonds": AnalysisOutputDescriptor(
        "hydrogen_bonds", "interactions/hydrogen_bonds/events.parquet",
        companions=("count_timeseries.parquet", "residue_axis.parquet", "static_roles.parquet")),
    "lipid_hydrogen_bonds": AnalysisOutputDescriptor(
        "lipid_hydrogen_bonds", "interactions/lipid_hydrogen_bonds/events.parquet",
        companions=("count_timeseries.parquet", "molecule_audit.parquet")),
    "dssp": AnalysisOutputDescriptor(
        "dssp", "profiles/dssp/assignments.parquet"),
    "sasa": AnalysisOutputDescriptor(
        "sasa", "profiles/sasa/residue_sasa.parquet",
        named_run=("profiles/sasa", "residue_sasa.parquet")),
    "local_environment": AnalysisOutputDescriptor(
        "local_environment", "extensions/local_environment/timeseries.parquet"),
    "solvation": AnalysisOutputDescriptor(
        "solvation", "extensions/solvation/counts.parquet",
        companions=("rdf.parquet", "target_residues.parquet", "metadata.json",
                    "species_timeseries.parquet", "target_summary.parquet",
                    "shell_candidates.parquet")),
    "hydration": AnalysisOutputDescriptor(
        "hydration", "extensions/hydration/counts.parquet",
        companions=("aggregate_counts.parquet", "target_metadata.parquet")),
    "potassium_bridge_audit": AnalysisOutputDescriptor(
        "potassium_bridge_audit", "extensions/potassium_bridge_audit/topology_audit.json",
        companions=("chemical_sites.parquet", "bridge_frames.parquet",
                    "bridge_summary.parquet", "rdf.parquet", "rdf_peak_candidates.parquet")),
    "residue_membrane_distance": AnalysisOutputDescriptor(
        "residue_membrane_distance",
        named_run=("profiles/residue_membrane_distance", "distance_matrix_A.npy"),
        companions=("time_ps.npy", "residues.parquet", "median_profile.parquet",
                    "selection_audit.parquet", "membrane_atom_indices.npy")),
}

MECHANISM_ANALYSES = (
    "helix_geometry", "protein_interface", "glycan_conformation",
    "residue_environment", "motif_environment", "local_membrane",
    "molecular_contacts", "molecular_distributions",
)
MECHANISM_COMPANIONS = {
    "helix_geometry": (),
    "protein_interface": ("interprotomer_pair_frames.parquet", "interprotomer_residue_frames.parquet",
                          "interprotomer_pair_summary.parquet", "interprotomer_residue_summary.parquet"),
    "glycan_conformation": ("hs_conditioned_solvation.parquet",),
    "residue_environment": ("residue_occlusion.parquet",),
    "motif_environment": (),
    "local_membrane": (),
    "molecular_contacts": ("motif_lipid_contact_events.parquet", "motif_lipid_residence.parquet",
                           "motif_lipid_residence_intermittent.parquet", "lipid_region_specificity.parquet",
                           "lipid_residue_contacts.parquet"),
    "molecular_distributions": ("lipid_density_maps.npz",),
}
# Exact companion ownership also routes historical saved-data consumers.
MECHANISM_FILE_OWNER = {filename: name for name, files in MECHANISM_COMPANIONS.items()
                        for filename in files}
MECHANISM_FILE_OWNER.update({"ceramide_scaffold_pooled.parquet": "molecular_contacts",
                             "residue_surface_sites.parquet": "local_membrane"})

# Scientific options that can affect each numerical owner. Unrelated changes
# must not invalidate an already committed sibling product.
PROTEIN = {"protein_selection"}
MEMBRANE = {"axis", "lipid_anchors", "surface_anchor_species", "allow_absent_species"}
GLYCAN = {"hs_auto", "hs_chains", "hs_attachment_sites", "glycan_definition"}
MOTIF = {"motif_selection", "motifs", "require_motifs", "motif_roles", "proline_positions"}
DOMAIN = {"tm_chains", "ectodomains"}
CONTACT = {"lipid_contact_selection", "contact_cutoff_A"}
LOCAL = {"local_radius_A", "local_min_lipids"}
MECHANISM_OPTIONS = {
    "helix_geometry": PROTEIN | MEMBRANE | DOMAIN | CONTACT | LOCAL | {"tm_local_tilt"},
    "protein_interface": PROTEIN | DOMAIN | {"protein_chains","contact_cutoff_A", "helix_motif_pattern", "require_gxxxg"},
    "glycan_conformation": PROTEIN | MEMBRANE | DOMAIN | CONTACT | GLYCAN | {"water_oxygen_selection", "ion_selections", "hydration_cutoff_A", "ion_cutoff_A"},
    "residue_environment": PROTEIN | CONTACT | GLYCAN | {"water_oxygen_selection", "residue_water_cutoff_A"},
    "motif_environment": PROTEIN | MEMBRANE | DOMAIN | CONTACT | GLYCAN | MOTIF | {"water_oxygen_selection", "hydration_cutoff_A", "sasa_run", "environment_sasa_run"},
    "local_membrane": PROTEIN | MEMBRANE | DOMAIN | CONTACT | LOCAL | {"local_order", "residue_surface_sites"},
    "molecular_contacts": PROTEIN | MEMBRANE | DOMAIN | CONTACT | MOTIF | LOCAL | {"lipid_moiety_selections", "lipid_moiety_unions", "cohorts", "cohort_moieties", "accessible_area_enabled", "accessible_area_grid_A", "protein_footprint_exclusion_A", "protein_footprint_slab_A"},
    "molecular_distributions": PROTEIN | MEMBRANE | DOMAIN | {"map_extent_A", "map_bin_A", "map_reference_direction"},
}

MECHANISM_METRIC_OWNERS = (
    ("profiles", "residue_occlusion__", "residue_environment", "fraction"),
    ("profiles", "residue_water_coordination__", "residue_environment", "water molecules"),
    ("profiles", "interprotomer_", "protein_interface", "producer-defined; see metric"),
    ("time_series", "sdc4_tm_interface_", "protein_interface", "residue pairs"),
    ("time_series", "sdc4_gxxxg_", "protein_interface", "producer-defined; see metric"),
    ("time_series", "sdc4_ectodomain_", "helix_geometry", "producer-defined; see metric suffix"),
    ("time_series", "sdc4_tm_", "helix_geometry", "producer-defined; see metric suffix"),
    ("time_series", "sdc4_hs_", "glycan_conformation", "producer-defined; see metric suffix"),
    ("time_series", "sdc4_motif_", "motif_environment", "producer-defined; see metric suffix"),
    ("time_series", "sdc4_proline_", "motif_environment", "producer-defined; see metric suffix"),
    ("time_series", "sdc4_local_", "local_membrane", "producer-defined; see metric suffix"),
    ("time_series", "sdc4_bulk_", "local_membrane", "-S_CH"),
    ("time_series", "sdc4_order_", "local_membrane", "-S_CH or molecule counts; see suffix"),
    ("time_series", "sdc4_surface_site_", "local_membrane", "producer-defined; see metric suffix"),
    ("time_series", "sdc4_lipid_leaflet_", "molecular_distributions", "molecules"),
)


OUTPUT_DESCRIPTORS.update({name: AnalysisOutputDescriptor(
    name, f"extensions/{name}/timeseries.parquet",
    companions=("selection_audit.json", *MECHANISM_COMPANIONS[name]),
) for name in MECHANISM_ANALYSES})

# Legacy public tables are derived views: they are not separate registrations.
FUSED_OUTPUTS = {
    name: descriptor.primary_path
    for name, descriptor in OUTPUT_DESCRIPTORS.items()
    if descriptor.primary_path is not None
}
RUN_SCOPED_OUTPUTS = {
    name: descriptor.named_run
    for name, descriptor in OUTPUT_DESCRIPTORS.items()
    if descriptor.named_run is not None
}


SOLVATION_COUNT_COLUMNS = ["frame", "time_ps", "solvent", "target_id", "target_class",
                 "site_class", "n_solvent"]
SOLVATION_EPISODE_COLUMNS = ["solvent", "target_id", "solvent_id", "start_frame", "end_frame",
                   "duration_ps", "left_censored", "right_censored",
                   "sampled_duration_ps", "duration_convention"]
HYDRATION_COUNT_COLUMNS = [
        "frame", "time_ps", "compartment", "target_id", "water_count",
        "water_cutoff_A", "n_sites", "water_per_site",
    ]
HYDRATION_AGGREGATE_COLUMNS = [
        "frame", "time_ps", "compartment", "level", "group_id",
        "n_targets", "water_count", "water_cutoff_A", "n_sites", "water_per_site",
    ]
HYDRATION_TARGET_COLUMNS = [
        "compartment", "target_id", "chain", "sugar_position", "resname",
        "resid", "topology_residue_index", "n_sites", "water_cutoff_A",
    ]
HYDRATION_ATTACHMENT_COLUMNS = [
        "compartment", "chain", "protein_chain", "protein_resid", "protein_resname",
        "protein_atom", "protein_atom_index", "protein_topology_residue_index",
        "n_sugars", "sugar_types",
    ]
GLYCAN_ATTACHMENTS_FILE = "glycan_attachments.parquet"
RESIDUE_OCCLUSION_FILE = "residue_occlusion.parquet"

# Canonical persisted scalar source paths used by saved-data readers and schemas.
SAVED_SCALAR_SOURCE_FILES = {
    "summary": ("summary/timeseries.parquet", "summary/group_timeseries.parquet"),
    "solvation": ("extensions/solvation/species_timeseries.parquet",),
    "hydration": ("extensions/hydration/aggregate_counts.parquet",),
    "solvation_bridges": ("extensions/solvation/bridge_pair_timeseries.parquet",),
    "lipid_contacts": ("extensions/lipid_contacts/matrix.parquet",),
}

MEMBRANE_ANALYSES = ("membrane_order", "bilayer_normal", "lipid_enrichment", "lipid_contacts")
EXTENSION_ANALYSES = ("hydrogen_bonds", "lipid_hydrogen_bonds", "dssp", "sasa", "local_environment", "solvation")


def artifact_schema(entry, path: Path) -> dict:
    """Known persisted fields, shapes and units for a registered artifact."""
    name = Path(path).name
    analysis = entry.name
    fields = None
    shape = None
    units = None
    dtype = None
    row_grain = None
    array_keys = None
    if analysis == "sasa":
        if name == "residue_sasa.parquet":
            fields = ["time_ps", "topology_residue_index", "residue", "sasa_nm2"]
            units = {"time_ps": "ps", "sasa_nm2": "nm^2"}
        elif name == "atom_sasa.parquet":
            fields = ["time_ps", "atom_index", "topology_residue_index",
                      "atom_name", "sasa_nm2"]
            units = {"time_ps": "ps", "sasa_nm2": "nm^2"}
        elif name == "residue_burial_summary.parquet":
            fields = ["topology_residue_index", "residue", "mean_buried_sasa_nm2",
                      "std_buried_sasa_nm2", "mean_buried_fraction",
                      "mean_environment_sasa_nm2", "mean_isolated_sasa_nm2"]
            units = {"mean_buried_sasa_nm2": "nm^2",
                     "std_buried_sasa_nm2": "nm^2",
                     "mean_buried_fraction": "fraction"}
    elif analysis in {"hydrogen_bonds", "lipid_hydrogen_bonds"} and name == "events.parquet":
        fields = ["time_ps", "donor", "hydrogen", "acceptor"]
        fields += (["donor_chain", "acceptor_chain", "scope", "interaction_class"]
                   if analysis == "hydrogen_bonds" else
                   ["donor_molecule_id", "acceptor_molecule_id", "donor_species",
                    "acceptor_species", "species_pair", "scope", "interaction_class"])
        fields += ["distance_A", "angle_deg"]
        units = {"time_ps": "ps", "distance_A": "angstrom", "angle_deg": "degrees"}
        row_grain = "one detected donor-hydrogen-acceptor event per analyzed frame per replicate"
    elif analysis == "hydrogen_bonds" and name == "residue_axis.parquet":
        fields = ["topology_residue_index", "residue"]
        row_grain = "one selected protein residue; empty for unsupported search scopes"
    elif analysis == "hydrogen_bonds" and name == "static_roles.parquet":
        fields = ["role", "atom_index", "atom", "hydrogen_index", "hydrogen"]
        row_grain = "one static donor-hydrogen pair or acceptor; empty when not attested"
    elif analysis == "dssp" and name == "assignments.parquet":
        fields = ["time_ps", "topology_residue_index", "residue", "dssp"]
        units = {"time_ps": "ps", "dssp": "secondary-structure code"}
        row_grain = "one residue per analyzed frame per replicate"
    elif analysis == "residue_membrane_distance":
        if name == "distance_matrix_A.npy":
            shape, dtype, units = ["sampled_frames", "selected_residues"], "float32", "angstrom"
        elif name == "time_ps.npy":
            shape, units = ["sampled_frames"], "ps"
        elif name == "membrane_atom_indices.npy":
            shape, dtype = ["membrane_atoms"], "int64"
        elif name == "residues.parquet":
            fields = ["analysis_instance", "analysis_label", "residue_order",
                      "topology_residue_index", "segid", "resid", "resname",
                      "residue", "n_selected_atoms"]
        elif name == "median_profile.parquet":
            fields = ["analysis_instance", "analysis_label", "residue_order",
                      "topology_residue_index", "segid", "resid", "resname",
                      "residue", "n_selected_atoms", "n_frames",
                      "mean_min_distance_A", "sd_min_distance_A",
                      "median_min_distance_A", "q1_min_distance_A",
                      "q3_min_distance_A", "iqr_min_distance_A",
                      "min_distance_A", "max_distance_A"]
            units = {"distance_metrics_suffix_A": "angstrom"}
    elif analysis == "membrane_order":
        if name == "profile_index.parquet":
            fields = ["profile", "file"]
        elif name == "site_mapping.parquet":
            fields = ["resname", "tail", "carbon_position", "atom_name", "n_lipids"]
    elif analysis == "solvation":
        if name == "counts.parquet":
            fields = list(SOLVATION_COUNT_COLUMNS)
            units = {"time_ps": "ps", "n_solvent": "entities"}
        elif name == "rdf.parquet":
            fields = ["solvent", "target_class", "site_class",
                      "r_inner_A", "r_outer_A", "pair_count", "g_bulk"]
            units = {"r_inner_A": "angstrom", "r_outer_A": "angstrom",
                     "g_bulk": "dimensionless; full-cell density reference"}
        elif name == "target_residues.parquet":
            fields = ["target_id", "topology_residue_index"]
    elif analysis == "hydration":
        if name in {"counts.parquet", "aggregate_counts.parquet", "target_metadata.parquet"}:
            fields = list({
                "counts.parquet": HYDRATION_COUNT_COLUMNS,
                "aggregate_counts.parquet": HYDRATION_AGGREGATE_COLUMNS,
                "target_metadata.parquet": HYDRATION_TARGET_COLUMNS,
            }[name])
            units = {"time_ps": "ps", "water_cutoff_A": "angstrom",
                     "water_count": "unique water entities"}
        elif name == "glycan_attachments.parquet":
            fields = list(HYDRATION_ATTACHMENT_COLUMNS)
            row_grain = "one covalently attached glycan chain per replicate"
    # Wide observer tables have topology/configuration-dependent metric columns.
    # Their sampled-time column and row population are still exact contracts.
    wide_series = {"bilayer_normal", "membrane_order", "lipid_enrichment", "lipid_contacts", "local_environment", *MECHANISM_ANALYSES}
    dynamic_columns = False
    if name == "timeseries.parquet" and analysis in wide_series:
        fields = ["time_ps"]
        units = {"time_ps": "ps"}
        row_grain = "one analyzed frame per replicate; metric columns depend on configured targets/topology"
        dynamic_columns = True
        if analysis == "bilayer_normal":
            fields += ["bilayer_normal_valid_fraction", "bilayer_normal_leaflet_changes",
                       "bilayer_normal_upper_mean_deg", "bilayer_normal_upper_sd_deg",
                       "bilayer_normal_lower_mean_deg", "bilayer_normal_lower_sd_deg"]
        elif analysis == "lipid_contacts":
            fields += ["lipid_contact_pair_count", "lipid_contact_cross_leaflet_pair_count", "lipid_contact_leaflet_changes"]
            dynamic_columns = False
    if analysis == "lipid_enrichment" and name == "selection_audit.parquet":
        fields = ["species", "resindex", "leaflet"]
        row_grain = "one selected lipid anchor with initial leaflet per replicate"
    if analysis == "lipid_contacts" and name == "matrix.parquet":
        fields = ["time_ps", "leaflet", "species_a", "species_b", "molecules_a", "molecules_b",
                  "pair_count_undirected", "possible_pairs", "total_contact_pairs", "neighbors_per_molecule", "enrichment"]
        row_grain = "one species pair per leaflet per sampled frame per replicate"
        units = {"time_ps": "ps", "enrichment": "finite-population reference ratio", "neighbors_per_molecule": "neighbors/molecule"}
    if analysis == "lipid_enrichment" and name == "counts.parquet":
        fields = ["time_ps", "leaflet", "species", "lower_A", "upper_A", "count_local", "n_local", "count_bulk", "n_bulk", "count_contact", "mean_min_distance_A", "bulk_fraction", "enrichment_fold", "area_density_ratio", "shell_accessible_area_A2", "leaflet_accessible_area_A2"]
        row_grain = "one species per leaflet per spatial shell per frame per replicate"
    if analysis == "solvation":
        if name == "species_timeseries.parquet":
            fields = ["solvent", "target_class", "site_class", "time_ps", "target_count", "mean_n_solvent", "total_target_counts", "hydrated_fraction"]
            row_grain = "one solvent/target/site class per analyzed frame per replicate"
        elif name == "target_summary.parquet":
            fields = ["solvent", "target_id", "target_class", "site_class", "n_frames", "mean_n_solvent", "sd_n_solvent", "hydrated_fraction"]
            row_grain = "one solvent/target identity per replicate"
        elif name == "episodes.parquet":
            fields = list(SOLVATION_EPISODE_COLUMNS)
            row_grain = "one sampled solvent/target contact episode; censor flags retained"
        elif name == "survival.parquet":
            fields = ["solvent", "target_id", "duration_ps", "at_risk", "dissociations", "right_censored", "survival_probability"]
            row_grain = "one target/solvent per observed episode duration; not independent replicas"
        elif name == "shell_candidates.parquet":
            fields = ["solvent", "target_class", "site_class", "suggested_cutoff_A", "peak_r_A", "minimum_g_bulk", "status"]
            row_grain = "one chemical target/site class per solvent; diagnostic candidate, not binding inference"
        elif name == "rdf.parquet":
            row_grain = "one chemical target/site class per solvent per radial shell per replicate"
    if analysis in MECHANISM_ANALYSES:
        interface_fields = {
            "interprotomer_pair_frames.parquet": [
                "time_ps", "topology_residue_index_A", "residue_A",
                "topology_residue_index_B", "residue_B",
                "atom_contact_pairs", "min_distance_A", "cutoff_A",
            ],
            "interprotomer_residue_frames.parquet": [
                "time_ps", "chain", "topology_residue_index", "residue",
                "protein_heavy_atom_count", "contacting_heavy_atom_fraction",
                "opposite_partner_residues", "atom_contact_pairs",
                "any_contact", "cutoff_A",
            ],
            "interprotomer_pair_summary.parquet": [
                "topology_residue_index_A", "residue_A",
                "topology_residue_index_B", "residue_B",
                "frames_present", "contact_occupancy",
                "mean_atom_pairs_per_frame", "min_distance_observed_A",
            ],
            "interprotomer_residue_summary.parquet": [
                "chain", "topology_residue_index", "residue", "frames",
                "contact_occupancy", "mean_contacting_heavy_atom_fraction",
                "mean_opposite_partner_residues", "mean_atom_contact_pairs",
            ],
            "ceramide_scaffold_pooled.parquet": [
                "time_ps", "region", "leaflet", "moiety", "cohort",
                "available_molecules", "locally_available_molecules",
                "contacted_molecules", "locally_contacted_molecules",
                "contact_fraction", "matched_local_contact_fraction",
            ],
        }
        if name in interface_fields:
            fields = interface_fields[name]
            units = {"time_ps": "ps", "min_distance_A": "angstrom",
                     "min_distance_observed_A": "angstrom", "cutoff_A": "angstrom"}
            row_grain = ("one observed residue pair per sampled frame" if name ==
                         "interprotomer_pair_frames.parquet" else
                         "one protein residue per sampled frame" if name ==
                         "interprotomer_residue_frames.parquet" else
                         "raw per-replica summary or pooled scaffold molecule counts")
    if analysis in MECHANISM_ANALYSES and name == "lipid_density_maps.npz":
        array_keys = {key: ["species_leaflet", "x_bin", "y_bin"] for key in ("counts", "density_per_nm2", "enrichment_fold")}
        array_keys.update(bulk_density_per_nm2=["species_leaflet"], species=["species_leaflet"],
                          leaflet=["species_leaflet"], x_edges_A=["x_edge"], y_edges_A=["y_edge"], nframes=[])
        row_grain = "species/leaflet resolved spatial histogram; array dimensions depend on configured map grid"
        units = {"density_per_nm2": "lipids/nm^2", "enrichment_fold": "ratio", "x_edges_A": "angstrom", "y_edges_A": "angstrom"}
    if analysis == "sasa" and name == "atom_sasa.parquet":
        row_grain = "one selected atom per analyzed frame per replicate"
    if analysis in {"hydrogen_bonds", "lipid_hydrogen_bonds"} and name == "count_timeseries.parquet":
        prefix = "hydrogen_bond" if analysis == "hydrogen_bonds" else "lipid_hydrogen_bond"
        fields = ["time_ps", prefix + "_total_count"]
        units = {"time_ps": "ps", prefix + "_total_count": "unique events/frame"}
        row_grain = "one analyzed frame per replicate; additional interaction-class count columns depend on detected chemistry"
        dynamic_columns = True
    if analysis == "lipid_hydrogen_bonds" and name == "molecule_audit.parquet":
        fields = ["raw_hbond_events", "same_residue_events", "same_molecule_events", "cross_residue_same_molecule_events", "intermolecular_events", "selected_atoms", "selected_molecules"]
        row_grain = "one molecule-filtering audit per replicate"
    if analysis == "residue_membrane_distance" and name == "selection_audit.parquet":
        fields = ["analysis_instance", "analysis_label", "protein_selection", "membrane_selection", "protein_atom_count", "protein_residue_count", "membrane_atom_count", "membrane_residue_count", "protein_atom_index_hash", "membrane_atom_index_hash", "membrane_resnames"]
        row_grain = "one selection audit per configured run per replicate"
    if analysis in MECHANISM_ANALYSES and name == "hs_conditioned_solvation.parquet":
        fields = ["hs_chain", "membrane_contact_state", "frames", "hydration_water_per_heavy_atom_mean"]
        row_grain = "one HS chain per observed membrane-contact state per replicate; optional ion-count columns depend on configured species"
        dynamic_columns = True
    if analysis == "potassium_bridge_audit":
        fields = {
            "chemical_sites.parquet": ["owner", "kind", "resindex", "resid", "resname", "center_name", "atom_index", "atom_name", "charge_e"],
            "bridge_frames.parquet": ["frame", "time_ps", "acid_patch", "hs_chain", "hs_kind", "shift_x", "shift_y", "contact_cutoff_A", "steric_cutoff_A", "min_target_separation_A", "eligible_ions", "bridging_ions"],
            "bridge_summary.parquet": ["acid_patch", "hs_chain", "hs_kind", "contact_cutoff_A", "steric_cutoff_A", "reference", "occupancy", "eligible_ions", "bridging_ions", "bridge_fraction_of_eligible_ion_samples"],
            "rdf.parquet": ["kind", "r_inner_A", "r_outer_A", "pair_count", "g_box", "shared_water_pair_count"],
            "rdf_peak_candidates.parquet": ["kind", "frames", "smoothing_A", "first_peak_A", "intervening_minimum_A", "second_peak_A"],
        }.get(name)
        row_grain = {"chemical_sites.parquet": "one anionic oxygen site", "bridge_frames.parquet": "one target pair/cutoff/reference shift per frame", "bridge_summary.parquet": "one target pair/cutoff/reference aggregated over frames", "rdf.parquet": "one chemical site kind per radial bin", "rdf_peak_candidates.parquet": "one chemical site kind; diagnostic peaks"}.get(name)
    if name.endswith(".json"):
        row_grain = "one metadata/audit object per analysis run per replicate; keys may depend on topology"
    if row_grain is None and fields is not None:
        if "time_ps" in fields and "topology_residue_index" in fields:
            row_grain = "one selected target residue per analyzed frame per replicate"
        elif name.endswith("summary.parquet"):
            row_grain = "one configured target identity per replicate; summary over sampled frames"
        else:
            row_grain = "identity/coordinate fields shown; exact population depends on configured target and artifact role"
    dynamic_columns = dynamic_columns or (analysis == "solvation" and name == "rdf.parquet") or (
        analysis == "residue_membrane_distance" and name == "median_profile.parquet"
    )
    return {
        "row_grain": row_grain,
        "contract_status": ("tabular_base_plus_dynamic" if dynamic_columns else "tabular_fixed" if fields is not None else "array_axes" if shape is not None or array_keys is not None else "metadata_or_dynamic_unresolved"),
        "unresolved_reason": (None if fields is not None or shape is not None or array_keys is not None else "Metadata keys or topology-dependent fields are not fixed; no numerical values or dimensions inferred"),
        "columns": fields,
        "columns_status": ("verified_base_plus_optional" if dynamic_columns
                           else "verified_fixed" if fields is not None
                           else "not_registered"),
        "array_keys": array_keys,
        "shape_axes": shape,
        "dtype": dtype,
        "units": units,
    }


# Legacy products have intentionally smaller reuse requirements than the full
# writer schema. Keep this compatibility policy beside that schema.
MINIMUM_REUSE_COLUMNS = {
    "local_environment": ("time_ps", "local_protein_lipid_contact_molecules_count", "local_protein_lipid_atom_contact_pairs_count"),
    "solvation": ("frame", "time_ps", "target_id", "n_solvent"),
    "dssp": ("time_ps", "topology_residue_index", "residue", "dssp"),
    "sasa": ("time_ps", "topology_residue_index", "residue", "sasa_nm2"),
    "hydrogen_bonds": ("time_ps", "donor", "acceptor"),
    "lipid_hydrogen_bonds": ("time_ps", "donor", "acceptor"),
}


def reuse_columns(entry, path):
    """Required columns for an existing product, preserving legacy reuse."""
    if Path(path) == entry.path:
        return MINIMUM_REUSE_COLUMNS.get(entry.name, ("time_ps",))
    return artifact_schema(entry, path)["columns"]


# The temporal contract is independent of the legacy output-path descriptors.
# Imports used for numerical validation are local so schema-only CLI stays light.
if TYPE_CHECKING:
    from numpy.typing import NDArray

    from .measurements import EstimatorDefinition, MeasurementKey


ReplicaKey = tuple[str, str, str]
GroupKey = tuple[str, ...]
EvidenceRole = str


class ObservationState(IntEnum):
    """Logical status independent of numerical values and sparse presence."""

    OBSERVED = 0
    ABSENT_POPULATION = 1
    MISSING_OBSERVATION = 2
    INVALID_DENOMINATOR = 3


@dataclass(frozen=True)
class FrameRange:
    """Half-open interval of original sample ordinals."""

    start: int
    stop: int

    def __post_init__(self):
        if type(self.start) is not int or type(self.stop) is not int or not 0 <= self.start < self.stop:
            raise ValueError("Invalid sample ordinal range")


@dataclass(frozen=True)
class PhysicalWindow:
    """Inclusive physical-time interval in ps."""

    start_ps: float
    stop_ps: float

    def __post_init__(self):
        from math import isfinite

        if not all(map(isfinite, (self.start_ps, self.stop_ps))) or self.start_ps > self.stop_ps:
            raise ValueError("Invalid physical time window")


class EvidenceRequest(Protocol):
    """Read-only portion of a configured measurement needed by evidence I/O."""

    @property
    def key(self) -> MeasurementKey: ...

    @property
    def grouping(self) -> tuple[str, ...]: ...

    @property
    def dependencies(self) -> tuple[MeasurementKey, ...]: ...

    def scientific_fingerprint(self) -> str: ...


@dataclass(frozen=True)
class EvidenceBinding:
    """Exact configured request and topology-bound scientific membership receipt."""

    key: MeasurementKey
    topology_id: str
    grouping_id: str
    bound_scientific_id: str
    bonded_population_bound: bool
    grouping_axes: tuple[str, ...]
    marker_population: tuple[tuple[str, int], ...] = ()
    eligible_population: tuple[tuple[str, int], ...] = ()
    # Fitted measurements: the canonical, topology-independent identity of the
    # fit sites and their reference coordinates ("" when it is undefined).
    fit_correspondence: str = ""
    # Replica-local profile membership. Kept apart from system composition.
    profile_population: tuple[tuple[str, int, float], ...] = ()
    radial_population: tuple[int, int, int] = ()  # target, partner, overlap
    displacement_cohorts: tuple[tuple[GroupKey, tuple[int, ...]], ...] = ()
    displacement_source_id: str = ""

    @property
    def requires_bonded_population(self) -> bool:
        """APL and #353 membrane runs count physical lipids; SASA depends on the declared grouping."""
        return self.key.estimator_id in _MEMBRANE_POPULATIONS or (
            self.key.estimator_id in {"single_origin_msd", "multi_origin_msd", "diffusion_coefficient"}
        ) or (
            self.key.estimator_id in {"sasa", "sasa_burial", "density_1d", "density_2d", "density_3d"}
            and "molecular_type" in self.grouping_axes
        )

    @classmethod
    def from_resolved(cls, request, table, receipts):
        """Bind a #349 configured request to the matching preflight receipt."""
        receipt = receipts[request.key]
        if ((receipt.topology_id, receipt.grouping_id) != (table.topology_id, table.grouping_id)
                or tuple(selection.selection for selection in receipt.selections) != request.selections
                or any(selection.topology_id != table.topology_id for selection in receipt.selections)):
            raise ValueError("Incompatible resolved measurement receipt")
        from collections import Counter

        def census(indices):
            return tuple(sorted(Counter(str(table.molecule_type[i]) for i in indices).items()))

        # Every binding of a bonded population records the bound system
        # composition, so inference can hold replicas to their declared system.
        from .measurements import estimator_definition

        profile = estimator_definition(request.key.estimator_id).family == "distributions"
        if profile:
            return _profile_binding(cls, request, table, receipt, census)
        if request.key.estimator_id in _MEMBRANE_GEOMETRY and table.bonded_population_bound:
            _check_membrane_binding_budget(request, table, receipt.selections[0].atom_indices)
        membrane = request.key.estimator_id in _MEMBRANE_GEOMETRY or request.coordinate_role == "validated_msd_source"
        markers = table.anchor_indices if membrane else set(table.anchor_indices.tolist())
        eligible = ()
        if request.key.estimator_id in _ANCHORED_POPULATIONS and table.bonded_population_bound:
            # Comparable anchors: the configured one-per-lipid marker subset, by species.
            if membrane:
                import numpy as np

                eligible = census(np.intersect1d(markers, receipt.selections[0].atom_indices, assume_unique=True))
            else:
                eligible = census(markers.intersection(receipt.selections[0].atom_indices.tolist()))
        elif request.coordinate_role == "validated_msd_source":
            selected = dict(census(receipt.selections[0].atom_indices))
            if request.grouping == ("molecular_type", "leaflet"):
                declared = table.absent_species if selected else (*table.absent_species, *dict(census(markers)))
                for species in declared:
                    selected.setdefault(species, 0)
            eligible = tuple(sorted(selected.items()))
        elif request.key.estimator_id == "lipid_order":
            # The tail mapping: each species' per-molecule carbon-site names with their molecule counts.
            eligible = _surface_population(table, receipt.selections[0].atom_indices, ("molecular_type",))
        elif request.key.estimator_id in {"sasa", "sasa_burial"}:
            eligible = _surface_population(table, receipt.selections[0].atom_indices, request.grouping)
        return cls(request.key, table.topology_id, table.grouping_id, receipt.fingerprint,
                   table.bonded_population_bound, request.grouping,
                   census(markers) if table.bonded_population_bound else (), eligible)


# Estimators whose evidence counts bound one-per-lipid markers, and those whose
# first selection is the comparable anchor subset of those markers.
_ANCHORED_POPULATIONS = frozenset({"area_per_lipid", "thickness", "bilayer_normal", "signed_surface_distance"})
_MEMBRANE_POPULATIONS = _ANCHORED_POPULATIONS | {"lipid_order"}
_MEMBRANE_GEOMETRY = _MEMBRANE_POPULATIONS - {"area_per_lipid"}


def _profile_binding(cls, request, table, receipt, census):
    """Attest selected populations without making solvent counts a system-wide identity."""
    from collections import Counter
    from math import isfinite
    import numpy as np

    atoms = receipt.selections[0].atom_indices
    radial = request.key.estimator_id == "rdf"
    molecular = "molecular_type" in request.grouping
    partners = receipt.selections[1].atom_indices if radial else ()
    budget = json.loads(dict(request.resources)["budget_bytes"])
    species_bytes = sum(256 + 8 * len(name) for name in table.absent_species) if molecular else 0
    marker_bytes = (224 + 2 * table.molecule_type.dtype.itemsize) * len(table.anchor_indices)
    need = 4096 + species_bytes + marker_bytes + (64 if radial else 96) * (len(atoms) + len(partners))
    if need > budget * 3 // 4:
        raise ValueError(f"{request.key.run_id}: distribution binding exceeds construction budget. "
                         "Raise budget_bytes or narrow the selections")
    populations, counts = (), ()
    if radial:
        counts = (len(atoms), len(partners), len(np.intersect1d(atoms, partners, assume_unique=True)))
        if counts[0] * counts[1] > 2 ** 53:
            raise ValueError("RDF pair population exceeds the exact retained integer range. Narrow the selections")
    else:
        mass = dict(request.criterion_values)["weighting"] == '"mass"'
        if molecular and (not len(table.anchor_indices)
                          or np.setdiff1d(atoms, table.anchor_indices, assume_unique=True).size):
            raise ValueError("Molecular density requires selected sites to be bound one-per-lipid markers")
        sizes = Counter({name: 0 for name in table.absent_species}) if molecular else Counter({"population": 0})
        weights = Counter()
        for index in atoms:
            species = str(table.molecule_type[index]) if molecular else "population"
            sizes[species] += 1
            if mass:
                weight = float(table.atom_mass[index])
                if not isfinite(weight) or weight <= 0:
                    raise ValueError("Mass density requires positive finite topology masses for every selected site")
                weights[species] += weight
        populations = tuple((name, n, float(weights[name])) for name, n in sorted(sizes.items()))
    return cls(request.key, table.topology_id, table.grouping_id, receipt.fingerprint,
               table.bonded_population_bound, request.grouping,
               census(table.anchor_indices) if table.bonded_population_bound else (),
               profile_population=populations, radial_population=counts)


def _check_membrane_binding_budget(request, table, selected):
    """Charge the new binding census and tail-mapping scratch before building them."""
    species_width = table.molecule_type.dtype.itemsize
    marker_bytes = (64 + 2 * species_width) * len(table.anchor_indices)
    if request.key.estimator_id == "lipid_order":
        selected_bytes = (288 + 2 * species_width + 4 * table.atom_name.dtype.itemsize) * len(selected)
        absent_bytes = sum(256 + 4 * len(name) for name in table.absent_species)
    else:
        selected_bytes = 40 * len(selected)
        absent_bytes = 0
    budget = json.loads(dict(request.resources)["budget_bytes"])
    needed = 2048 + marker_bytes + selected_bytes + absent_bytes
    if needed > budget * 3 // 4:
        raise ValueError(f"{request.key.estimator_id}/{request.key.run_id}: membrane binding construction needs "
                         f"{needed} bytes; three quarters of budget_bytes ({budget}) is available. "
                         "Raise budget_bytes or narrow the selection")


def _surface_population(table, target, grouping):
    """Topology-independent target chemistry of each surface group and its eligible count.

    A residue entry is ``chain:RESNAME:resid=atom,...`` (its canonical
    residue key) with its target atom count; a bonded lipid entry is ``species=atom,...`` with the number
    of target molecules carrying that per-molecule atom set. Declared absent
    species have an empty atom set and zero molecules.
    """
    import numpy as np

    lipid = tuple(grouping) == ("molecular_type",)
    owners = (table.molecule_id if lipid else table.residue_index)[target]
    entries = {}
    for owner in np.unique(owners):
        atoms = target[owners == owner]
        names = ",".join(sorted(map(str, table.atom_name[atoms])))
        first = atoms[0]
        name = f"{(table.molecule_type if lipid else table.residue_key)[first]}={names}"
        entries[name] = entries.get(name, 0) + (1 if lipid else len(atoms))
    if lipid:
        entries.update((f"{species}=", 0) for species in table.absent_species)
    return tuple(sorted(entries.items()))


@dataclass(frozen=True, eq=False)
class FrameGrid:
    """Ordered source ordinals and physical times for one replica and phase."""

    replica: ReplicaKey
    ordinals: NDArray
    source_indices: NDArray
    time_ps: NDArray
    valid: NDArray
    source_id: str
    coordinate_role: str
    box_provenance: str
    fit_reference_id: str | None = None


@dataclass(frozen=True, eq=False)
class FrameContribution:
    """Transient role payload for a single sample on its owning frame grid."""

    binding: EvidenceBinding
    ordinal: int
    role: EvidenceRole
    groups: tuple[GroupKey, ...]
    values: NDArray
    state: NDArray
    eligible: NDArray


@dataclass(frozen=True, eq=False)
class EvidenceBatch:
    """Time-first typed role data with explicit support for every cell.

    Sparse rows address local coordinates. Omission means zero only with
    producer attestation and an observed, eligible cell on a valid frame.
    """

    binding: EvidenceBinding
    grid: FrameGrid
    role: EvidenceRole
    unit: str
    groups: tuple[GroupKey, ...]
    values: NDArray
    state: NDArray
    eligible: NDArray
    sparse_indices: NDArray | None = None
    omitted_zero: bool = False
    intrinsic_axes: tuple[tuple[float | str, ...], ...] = ()


@dataclass(frozen=True)
class EvidencePart:
    """Physical and logical receipts for one bounded grid or role stripe."""

    path: str
    encoding: str
    frames: FrameRange
    window: PhysicalWindow
    nbytes: int
    sha256: str
    logical_sha256: str
    decoded_bytes: int
    role: EvidenceRole | None = None
    group: GroupKey | None = None


@dataclass(frozen=True)
class EvidenceStream:
    """Exact role/group schema and layout-independent data digest."""

    role: EvidenceRole
    group: GroupKey
    unit: str
    dtype: str
    intrinsic_axes: tuple[tuple[float | str, ...], ...]
    sha256: str


@dataclass(frozen=True)
class EvidenceManifest:
    """Complete immutable generation; staging and checkpoints remain separate."""

    version: int
    complete: bool
    binding: EvidenceBinding
    replica: ReplicaKey
    frames: FrameRange
    window: PhysicalWindow
    source_id: str
    coordinate_role: str
    box_provenance: str
    fit_reference_id: str | None
    dependencies: tuple[tuple[MeasurementKey, str], ...]
    grid_sha256: str
    streams: tuple[EvidenceStream, ...]
    parts: tuple[EvidencePart, ...]
    scientific_id: str
    physical_id: str


DISPLACEMENT_COMPONENTS = ("lateral_first", "lateral_second", "period_first", "period_second")


def displacement_axes(atoms):
    return (tuple(map(str, atoms)) or ("absent",), DISPLACEMENT_COMPONENTS)


def displacement_groups(binding):
    """Validate the immutable atom identities and complete two-leaflet inventory."""
    cohorts = binding.displacement_cohorts
    groups = dict(cohorts)
    axes = binding.grouping_axes
    if (not groups or len(groups) != len(cohorts) or not isinstance(binding.displacement_source_id, str)
            or not binding.displacement_source_id.strip()
            or axes not in (("leaflet",), ("molecular_type", "leaflet"))):
        raise ValueError("Invalid fixed displacement cohort inventory")
    used = set()
    composition = dict(binding.marker_population)
    populations = {}
    for group, atoms in cohorts:
        if (len(group) != len(axes) or group[-1] not in ("lower", "upper")
                or any(type(label) is not str or not label for label in group)
                or any(type(atom) is not int or atom < 0 for atom in atoms)
                or any(a >= b for a, b in zip(atoms, atoms[1:])) or not used.isdisjoint(atoms)):
            raise ValueError("Invalid or repeated fixed displacement cohort members")
        used.update(atoms)
        populations[group[:-1]] = populations.get(group[:-1], 0) + len(atoms)
    selected = dict(binding.eligible_population)
    if (len(selected) != len(binding.eligible_population)
            or any(type(n) is not int or not 0 <= n <= composition.get(name, 0) for name, n in selected.items())):
        raise ValueError("Invalid bound displacement population")
    expected = {(name,): count for name, count in selected.items()} if len(axes) == 2 else {(): sum(selected.values())}
    if populations != expected:
        raise ValueError("Fixed displacement cohorts disagree with their bound population")
    for prefix in populations:
        if any((*prefix, side) not in groups for side in ("lower", "upper")):
            raise ValueError("Incomplete or oversized fixed displacement cohort")
    return groups


def validate_profile_streams(request, streams, *, budget_bytes=None):
    """Refuse a saved or staged profile with incompatible bins, units or identity."""
    from .measurements import estimator_definition, profile_axes, profile_criteria_bytes

    if estimator_definition(request.key.estimator_id).family != "distributions":
        return
    if budget_bytes is not None and profile_criteria_bytes(request.criterion_values) >= budget_bytes:
        raise ValueError("Distribution criterion metadata exceeds byte budget. Raise the budget or use fewer bins")
    options = {key: json.loads(value) for key, value in request.criterion_values}
    axes = profile_axes(options["edges_A"])
    if any(stream.intrinsic_axes != axes for stream in streams):
        raise ValueError("Evidence grid differs from the configured physical bin edges")
    if request.key.estimator_id == "rdf":
        if any(stream.group != (options["reference"], options["partner_name"]) for stream in streams):
            raise ValueError("RDF evidence reference or partner differs from the configured identity")
    else:
        area = len(axes) == 2
        units = {"bin_weight": "Da" if options["weighting"] == "mass" else "sites",
                 "bin_measure": "nm²" if area else "nm³", "bin_cross_section": "nm²"}
        if any(stream.unit != units[stream.role] for stream in streams):
            raise ValueError("Density evidence units differ from the configured weighting or dimension")
        if request.grouping == ("selection",) and any(stream.group != ("population",) for stream in streams):
            raise ValueError("Density evidence population differs from the configured selection")
        if "leaflet" in request.grouping and any(stream.group[-1] not in {"lower", "upper"} for stream in streams):
            raise ValueError("Density evidence has an unknown leaflet identity")


def density_profile_groups(binding):
    """The required Cartesian groups, including explicitly absent species."""
    if binding.grouping_axes == ("selection",):
        return {("population",)}
    suffixes = (("lower",), ("upper",)) if "leaflet" in binding.grouping_axes else ((),)
    return {(name, *suffix) for name, _, _ in binding.profile_population for suffix in suffixes}


def validate_profile_group(binding, group):
    """Resolve a known distribution group and its replica-local bound population."""
    from math import isfinite

    if binding.key.estimator_id == "rdf":
        counts = binding.radial_population
        if (len(counts) != 3 or any(type(n) is not int or n < 0 for n in counts)
                or not counts[0] or counts[2] > min(counts[:2]) or counts[0] * counts[1] > 2 ** 53
                or binding.profile_population or binding.grouping_axes != ("reference", "partner")
                or group[0] not in {"bulk", "aqueous"} or group[0] == "aqueous" and counts[2]):
            raise ValueError("Invalid bound RDF population or reference")
        return counts
    axes = binding.grouping_axes
    if (axes not in (("selection",), ("molecular_type",), ("molecular_type", "leaflet"))
            or axes == ("selection",) and group != ("population",)
            or "leaflet" in axes and (group[1] not in {"lower", "upper"}
                                     or binding.key.estimator_id == "density_3d")):
        raise ValueError("Invalid bound density grouping or leaflet identity")
    populations = binding.profile_population
    if (not populations or binding.radial_population
            or len({name for name, _, _ in populations}) != len(populations)
            or any(not isinstance(name, str) or not name or type(count) is not int or count < 0
                   or type(mass) is not float or not isfinite(mass) or mass < 0
                   or count == 0 and mass != 0 for name, count, mass in populations)):
        raise ValueError("Invalid bound density population")
    for name, count, mass in populations:
        if name == group[0]:
            return count, mass
    raise ValueError(f"Unknown density population {group[0]!r}")


def _validate_bin_axis(labels, *, radial):
    """Check the physical geometry metadata even when every bin is unavailable."""
    from math import isfinite

    previous = None
    for label in labels:
        try:
            first, last = map(float.fromhex, label.split(":"))
        except (ValueError, AttributeError, OverflowError) as exc:
            raise ValueError("Invalid physical bin edge metadata") from exc
        if (not isfinite(first) or not isfinite(last) or first >= last
                or radial and first < 0 or previous is not None and first != previous):
            raise ValueError("Physical evidence bins must have contiguous increasing finite edges")
        previous = last


def validate_evidence_batch(batch: EvidenceBatch, definition: EstimatorDefinition) -> None:
    """Reject inconsistent identity, time, shapes, masks or scientific payload.

    Role units, value types and domains come from the estimator's declared
    frame contract (``EstimatorDefinition.evidence_role``), never from the
    estimate's published units. Undeclared roles are rejected as unsupported.
    """
    import numpy as np

    grid = batch.grid
    if batch.binding.key.estimator_id != definition.id or grid.coordinate_role != definition.coordinate_role:
        raise ValueError("Incompatible evidence definition or coordinate role")
    if batch.binding.requires_bonded_population and not batch.binding.bonded_population_bound:
        raise ValueError("Evidence requires a bound bonded population")
    contract = definition.evidence_role(batch.role)
    if (not batch.groups or len(set(batch.groups)) != len(batch.groups)
            or any(len(group) != len(batch.binding.grouping_axes)
                   or any(not isinstance(x, str) or not x for x in group) for group in batch.groups)
            or any(axis not in definition.group_axes for axis in batch.binding.grouping_axes)):
        raise ValueError("Invalid evidence scientific grouping")
    if definition.id in _MEMBRANE_GEOMETRY:
        _validate_membrane_groups(batch, definition)
        if batch.sparse_indices is not None:
            raise ValueError("Membrane geometry and order require dense evidence stripes")
    if len(grid.replica) != 3 or any(not isinstance(part, str) or not part for part in grid.replica):
        raise ValueError("Invalid replica identity")
    n = grid.ordinals.size
    for array, dtype in ((grid.ordinals, "int64"), (grid.source_indices, "int64"),
                         (grid.time_ps, "float64"), (grid.valid, "bool")):
        if array.dtype != dtype or array.shape != (n,) or not n:
            raise ValueError("Invalid frame grid shape or dtype")
    if (grid.ordinals[0] < 0 or np.any(np.diff(grid.ordinals) != 1)
            or grid.source_indices[0] < 0 or np.any(grid.source_indices[1:] <= grid.source_indices[:-1])
            or not np.isfinite(grid.time_ps).all() or np.any(grid.time_ps[1:] <= grid.time_ps[:-1])):
        raise ValueError("Invalid ordinal, source index or time order")
    if not grid.source_id or not grid.box_provenance or (grid.coordinate_role == "fitted" and not grid.fit_reference_id):
        raise ValueError("Missing frame source, fit or box provenance")
    shape = (n, len(batch.groups), *(len(axis) for axis in batch.intrinsic_axes))
    if (batch.state.dtype != "uint8" or batch.eligible.dtype != "bool"
            or batch.state.shape != shape or batch.eligible.shape != shape
            or (len(batch.intrinsic_axes) > len(definition.intrinsic_axes) if contract.intrinsic_rank is None
                else len(batch.intrinsic_axes) != contract.intrinsic_rank)
            or any(not axis or len(set(axis)) != len(axis) for axis in batch.intrinsic_axes)):
        raise ValueError("Invalid evidence axis or mask shape")
    if definition.family == "distributions" and (
        len(batch.intrinsic_axes) != len(definition.intrinsic_axes) or batch.sparse_indices is not None
    ):
        raise ValueError("Distribution evidence requires dense ordered physical bin axes")
    if definition.family == "distributions":
        for axis in batch.intrinsic_axes:
            _validate_bin_axis(axis, radial=definition.id == "rdf")
    if batch.role == "aligned_positional_evidence" and batch.intrinsic_axes[1] != ("x", "y", "z"):
        raise ValueError("Aligned coordinates require ordered x, y, z axes")
    observed = batch.state == ObservationState.OBSERVED
    valid = grid.valid.reshape((n,) + (1,) * (len(shape) - 1))
    if (np.any(batch.state > max(ObservationState))
            or np.any(observed & (~batch.eligible | ~valid))
            or np.any(~valid & (batch.state != ObservationState.MISSING_OBSERVATION))
            or np.any((batch.state == ObservationState.ABSENT_POPULATION) & batch.eligible)):
        raise ValueError("Invalid validity, eligibility or observation state")
    if definition.family == "distributions":
        for column, group in enumerate(batch.groups):
            population = validate_profile_group(batch.binding, group)
            size = population[1] if definition.id == "rdf" else population[0]
            if size and np.any(batch.state[:, column] == ObservationState.ABSENT_POPULATION):
                raise ValueError(f"Nonempty distribution population {group!r} cannot be absent")
            if not size and np.any(observed[:, column]):
                raise ValueError(f"Observed bins for an absent distribution population {group!r}")
    if definition.family == "displacement":
        _validate_displacement_batch(batch, valid)
    kind = batch.values.dtype.kind
    units = (contract.unit,) if isinstance(contract.unit, str) else contract.unit
    if (batch.unit not in units or kind not in contract.kinds or batch.values.dtype.itemsize > 8
            or (kind == "f" and batch.values.dtype.itemsize < 4)):
        raise ValueError(f"Evidence role {batch.role!r} requires {contract.kinds!r} values "
                         f"in {contract.unit!r} units")
    if batch.sparse_indices is None:
        if batch.omitted_zero or batch.values.shape != shape:
            raise ValueError("Invalid dense evidence shape or zero attestation")
        values = batch.values[observed]
    else:
        index = batch.sparse_indices
        if (index.dtype != "int64" or index.shape != (batch.values.size, len(shape))
                or batch.values.ndim != 1 or np.any(index < 0) or np.any(index >= shape)):
            raise ValueError("Invalid sparse coordinate shape or bounds")
        coords = tuple(index.T)
        if len(np.unique(np.ravel_multi_index(coords, shape))) != len(index):
            raise ValueError("Duplicate sparse coordinates")
        if not observed[coords].all() or (not batch.omitted_zero and observed.sum() != len(index)):
            raise ValueError("Sparse rows require observed eligibility and attested omitted zeros")
        if batch.omitted_zero and not contract.omitted_zero:
            raise ValueError("Omitted zero is unsupported for this evidence role")
        values = batch.values
    if not values.size:
        return
    if np.ma.is_masked(values) or not np.isfinite(values).all():
        raise ValueError("Nonfinite observed evidence")
    domain = contract.domain
    if ((domain == "nonnegative" and np.any(values < 0)) or (domain == "positive" and np.any(values <= 0))
            or (domain == "binary" and np.any((values != 0) & (values != 1)))
            or (domain == "true" and not np.all(values))
            or (domain == "code" and np.any((values < 0) | (values >= len(contract.codes))))):
        raise ValueError(f"Evidence role {batch.role!r} requires {contract.domain} observed values")
    if contract.maximum is not None and np.any(
            values > contract.maximum * (1 + 1024 * np.finfo(np.float64).eps)):
        raise ValueError(f"Evidence role {batch.role!r} requires observed values at most {contract.maximum}")
    if batch.role == "bin_weight" and batch.unit == "sites" and np.any(values != np.floor(values)):
        raise ValueError("Number-density bin weights must count whole selected sites")
    if contract.population:
        _require_population(batch, contract.population, observed)


def _validate_displacement_batch(batch, valid):
    import numpy as np

    if len(batch.groups) != 1 or batch.sparse_indices is not None or batch.grid.box_provenance != "trajectory":
        raise ValueError("Displacement requires one dense source cohort with periodic provenance")
    group, = batch.groups
    atoms = dict(batch.binding.displacement_cohorts).get(group)
    if atoms is None or batch.intrinsic_axes != displacement_axes(atoms):
        raise ValueError("Displacement axes differ from the fixed cohort identities")
    if batch.values.shape != batch.state.shape:
        raise ValueError("Invalid displacement evidence shape")
    state = batch.state
    if np.any(state != state[:, :, :1, :1]):
        raise ValueError("Displacement requires uniform fixed-cohort support in each frame")
    supported = state[:, 0, 0, 0]
    if not atoms:
        if np.any(valid[:, 0, 0, 0] & (supported != ObservationState.ABSENT_POPULATION)):
            raise ValueError("Empty displacement cohorts must be absent on valid source frames")
        return
    if np.any(supported == ObservationState.ABSENT_POPULATION):
        raise ValueError("Nonempty displacement cohort cannot be absent")
    if np.any(supported == ObservationState.INVALID_DENOMINATOR):
        raise ValueError("Source positions have no denominator state")
    rows = batch.values[supported == ObservationState.OBSERVED, 0]
    periods = rows[..., 2:]
    if np.any(periods <= 0) or np.any(periods != periods[:, :1]) or np.any(rows[..., :2] >= periods):
        raise ValueError("Displacement positions and lateral periods disagree")


# Group labels of scientific axes with a closed vocabulary.
_AXIS_LABELS = {"leaflet": {"lower", "upper"}, "surface": {"lower", "upper", "midplane"}, "bilayer": {"bilayer"}}


def _validate_membrane_groups(batch, definition):
    """Membrane group identities apply to every stripe, regardless of its observation states."""
    axes = batch.binding.grouping_axes
    if axes != definition.group_axes and not (
        definition.id == "signed_surface_distance" and axes == ("surface",)
    ):
        raise ValueError("Invalid membrane evidence grouping axes")
    for group in batch.groups:
        for axis, label in zip(axes, group):
            if axis in _AXIS_LABELS and label not in _AXIS_LABELS[axis]:
                raise ValueError(f"Evidence group {group!r} has no {axis} {label!r}")
    if "molecular_type" in axes:
        column = axes.index("molecular_type")
        missing = sorted({group[column] for group in batch.groups} - _tail_population(batch.binding).keys())
        if missing:
            raise ValueError(f"Evidence groups of {missing} are not in the bound population")


def _tail_population(binding):
    """Count eligible molecules and carbon sites per species from the bound tail mapping."""
    species = {}
    for entry, count in binding.eligible_population:
        name, _, sites = entry.partition("=")
        molecules, total = species.get(name, (0, 0))
        species[name] = molecules + count, total + count * (len(sites.split(",")) if sites else 0)
    return species


def population_limits(binding, population, groups):
    """Per-group upper bounds for canonical membrane population roles."""
    if population == "anchors":
        return [sum(count for _, count in binding.eligible_population)] * len(groups)
    species = _tail_population(binding)
    column = binding.grouping_axes.index("molecular_type")
    chosen = int(population == "type_sites")
    return [species[group[column]][chosen] for group in groups]


def _require_population(batch, population, observed):
    """Bound each group's observed values by its eligible population in the binding."""
    import numpy as np

    bounds = population_limits(batch.binding, population, batch.groups)
    exceeds = sum(np.count_nonzero(batch.values[observed[:, i], i] > limit)
                  for i, limit in enumerate(bounds))
    if exceeds:
        raise ValueError(f"Contradictory evidence: {batch.role} exceeds its bound eligible population "
                         f"in {exceeds} observed cells")
