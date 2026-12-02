"""Generate coverage and legacy dispositions from the two live selection contracts."""

from ..registry import figure_descriptor
from .catalog import COMPOSITIONS

CONTROLS = {
    "alignment": "Execution control; fitting provenance stays in numerical exports and structural QC.",
    "lifetimes": "Cross-cutting duration control; saved duration metrics remain in interaction owner compositions.",
}


def analysis_coverage(cfg):
    """Require all supported analyses to have an implemented owner or explicit control role."""
    from ..config.defaults import DEFAULTS
    from ..config_schema import option_schema

    owners = {name.split(".", 1)[0] for name in COMPOSITIONS}
    return [{"analysis": analysis,
             "compositions": sorted(name for name in COMPOSITIONS if name.split(".", 1)[0] == analysis),
             "status": "implemented" if analysis in owners else "control" if analysis in CONTROLS else "missing",
             "reason": CONTROLS.get(analysis)}
            for analysis in sorted(option_schema(DEFAULTS)["analyses"])]


def legacy_dispositions(cfg, identifiers):
    """Assign every supplied exact old ID a concrete cutover disposition."""
    rows = []
    for identifier in sorted(set(identifiers)):
        descriptor = figure_descriptor(cfg, identifier)
        owner = descriptor["analysis"]
        # Legacy profile descriptors can report an unknown owner for named
        # density runs although the exact saved name has a density_1d prefix.
        # Resolve only this unambiguous producer identity; do not guess others.
        if owner == "unmapped" and identifier.startswith("profiles:density_1d__"):
            owner = "density_1d"
        if owner in {"ligand_residue", "ligand_atom_residue", "ligand_atom_atom"}:
            owner = "ligand_contacts"
        targets = sorted(name for name in COMPOSITIONS if name.split(".", 1)[0] == owner)
        variant = identifier.split(":")[-1]
        # Proven exact-product replacements only. Legacy name recognition is
        # not sufficient to claim that the underlying scientific estimand moved.
        overview_scalar = {
            "coupling_screen": ("coupling_screen.associations",),
            "glycan_conformation": ("glycan_conformation.shape_association",),
            "helix_geometry": ("helix_geometry.orientation",),
            "hydration": ("hydration.compartment_site_profiles",),
            "local_environment": ("local_environment.composition_fingerprint",),
            "local_membrane": ("local_membrane.local_bulk",),
            "motif_environment": ("motif_environment.fingerprint",),
            "protein_interface": ("protein_interface.geometry_effects",),
            "solvation": ("solvation.coordination", "solvation.bridges"),
            "salt_bridges": ("salt_bridges.interaction_atlas",),
            "lipid_hydrogen_bonds": ("lipid_hydrogen_bonds.interaction_atlas",),
        }
        direct = None
        if identifier.startswith("overview:") and variant in {"effects", "distributions"}:
            direct = overview_scalar.get(owner)
        elif identifier.startswith("lipid_contacts:lipid_contact_matrix_"):
            if variant.endswith("_enrichment"):
                direct = ("lipid_contacts.enrichment_atlas",)
            elif variant.endswith("_neighbors_per_molecule"):
                direct = ("lipid_contacts.neighbor_count_atlas",)
        elif identifier.startswith("sdc4:") and variant in {
                "lipid_density_maps", "lipid_enrichment_maps"}:
            direct = ("molecular_distributions.spatial_atlas",)
        elif identifier.startswith("profiles:interprotomer_") and variant in {
                "profile", "system_difference"}:
            direct = ("protein_interface.contact_atlas",)
        elif identifier.startswith("profiles:residue_membrane_distance__") and variant == "distance_heatmap":
            direct = ("residue_membrane_distance.temporal_matrix",)
        elif identifier.startswith("interactions:") and variant in {
                "occupancy_heatmap", "lifetime_distribution"} and owner in {
                "salt_bridges", "hydrogen_bonds", "lipid_hydrogen_bonds"}:
            direct = (f"{owner}.{variant}",)
        elif identifier.startswith("sdc4:") and variant == "nxip_height_occlusion_joint":
            direct = ("motif_environment.height_occlusion_joint",)
        elif identifier.startswith("sdc4:") and variant == "vvhplvpl_proline_ramachandran":
            direct = ("motif_environment.ramachandran",)
        elif identifier.startswith("sdc4:") and variant in {
                "lipid_region_mean_contact_fraction", "lipid_region_mean_local_enrichment",
                "lipid_region_mean_matched_local_contact_fraction",
                "lipid_region_mean_matched_local_enrichment",
                "lipid_region_moiety_contact_fraction"}:
            direct = ("molecular_contacts.region_summary",)
        elif identifier == "diffusion:diffusion_coefficients":
            direct = ("membrane.single_origin_diffusion",)
        elif identifier == "solvation:water_and_ions":
            direct = ("solvation.count_traces",)
        elif identifier == "solvation:contact_survival":
            direct = ("solvation.residence_survival",)
        elif identifier == "shared_states:state_populations":
            direct = ("shared_states.populations",)
        elif identifier == "shared_states:state_sampling_diagnostics":
            direct = ("shared_states.sampling",)

        if identifier.startswith("overview:") and variant in {"effects", "distributions"}:
            family = {
                ("hydrogen_bonds", "effects"): ("hydrogen_bonds.atomic_effects",),
                ("lipid_contacts", "effects"): ("lipid_contacts.scalar_effects",),
                ("lipid_contacts", "distributions"): ("lipid_contacts.temporal",),
                ("molecular_distributions", "effects"): ("molecular_distributions.scalar_effects",),
                ("molecular_distributions", "distributions"): ("molecular_distributions.temporal",),
            }
            direct = family.get((owner, variant), direct)
            if owner in {"molecular_contacts", "residue_environment"}:
                # No producer-owned time-series scalar estimator is registered
                # for these authorship candidates; do not invent one. Raw
                # regional/residue products are retained by their real owners.
                kept = (("molecular_contacts.region_summary",
                         "molecular_contacts.region_cohort_atlas")
                        if owner == "molecular_contacts"
                        else ("residue_environment.occlusion_hydration",))
                targets = list(kept)
                status, reason = "retired", (
                    "Candidate legacy overview has no canonical saved time-series "
                    "scalar owner. Native exact region/residue products remain available; "
                    "never project profile estimates into an invented scalar CI.")
                rows.append({"legacy_id": identifier, "analysis": owner, "disposition": status,
                             "replacement_candidates": targets, "reason": reason})
                continue

        if direct is not None and all(name in COMPOSITIONS for name in direct):
            targets = list(direct)
            status, reason = "consolidated", (
                "The accepted composition consumes the same saved measurement "
                "family and retains the named condition, replica or pair identity.")
        elif variant in {"bootstrap_table", "comparison_table"}:
            targets = []
            status, reason = "publication_pending", (
                "Full statistical rows must migrate into canonical #323 family tables; "
                "no existing table renderer is a permanent replacement.")
        elif identifier.startswith("profiles:dssp_") and variant == "distribution":
            targets = ["dssp.replica_distributions"]
            status, reason = "consolidated", (
                "Saved H/E/C per-replica occupancy values across residues are retained "
                "as descriptive positional distributions; incomplete frame coverage is omitted.")
        elif identifier.startswith("time_series:") and variant == "autocorrelation":
            targets = ["quality_control.autocorrelation"]
            status, reason = "consolidated", (
                "Persisted statistics/time_series/autocorrelation.parquet retains exact "
                "metric, group, replica and lag estimands; no ACF is recomputed.")
        elif identifier.startswith("time_series:") and variant in {"timeseries", "distribution"} and owner in {
                "rmsd", "radius_of_gyration", "membrane", "bilayer_normal", "dssp",
                "lipid_contacts"}:
            targets = [f"{owner}.temporal"]
            status, reason = "consolidated", (
                "Saved replica time traces and within-replica correlated-frame distributions "
                "share one composition; no statistical inference is rerun.")
        elif identifier.startswith("profiles:density_1d__") and variant == "distribution":
            targets = ["density_1d.profiles"]
            status, reason = "consolidated", (
                "Exact saved density replica profiles support descriptive per-replica "
                "physical-bin violins alongside the condition and contrast panels; "
                "absence of replica values remains explicitly unavailable.")
        elif identifier.startswith("profiles:") and variant == "distribution" and owner in {
                "rmsf", "sasa", "membrane_order", "residue_membrane_distance",
                "protein_interface", "residue_environment"}:
            profile_target = {
                "rmsf": "rmsf.residue_profile",
                "sasa": ("sasa.burial" if identifier.split(":")[1].startswith("sasa_buried")
                         else "sasa.residue_accessibility"),
                "membrane_order": "membrane_order.tail_profiles",
                "residue_membrane_distance": "residue_membrane_distance.sequence_profile",
                "protein_interface": "protein_interface.contact_atlas",
                "residue_environment": "residue_environment.occlusion_hydration",
            }[owner]
            targets = [profile_target]
            status, reason = "consolidated", (
                "Saved per-replica positional values are represented as descriptive violins "
                "alongside absolute profile and contrast panels; no inference is introduced.")
        elif variant in {"timeseries", "autocorrelation", "distance_heatmap", "lifetime_distribution",
                         "distribution"}:
            targets = []
            status, reason = "catalog_pending", (
                "Distinct temporal, episode, distribution or matrix estimand needs "
                "an accepted exact-ID composition or a justified retirement before #324.")
        elif variant in {"effects", "distributions", "profile", "system_difference"}:
            scientific = [target for target in targets if target.endswith((
                ".distribution_effects", ".geometry", ".residue_profile", ".state_profiles",
                ".residue_accessibility", ".tail_profiles", ".sequence_profile", ".angle_effects",
                ".profiles"))]
            if scientific:
                targets = scientific
                status, reason = "consolidated", (
                    "Saved scalar/profile estimands have an implemented composition; "
                    "confirm exact named identities and optional replica views at cutover.")
            else:
                targets = []
                status, reason = "catalog_pending", (
                    "No implemented composition has been accepted for this exact saved estimand.")
        else:
            targets = []
            status, reason = "catalog_pending", (
                "Specialist view needs explicit replacement or scientifically justified retirement "
                "before #324; legacy availability is not evidence of completed migration.")
        rows.append({"legacy_id": identifier, "analysis": owner, "disposition": status,
                     "replacement_candidates": targets, "reason": reason})
    return rows
