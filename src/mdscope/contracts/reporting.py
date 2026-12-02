"""Canonical scientific composition identities and renderer bindings.

This module stays independent of plotting imports so config and Studio can
describe the accepted catalog without reading numerical or topology files.
"""

from itertools import combinations


COMPOSITION_BINDINGS = {'density_1d.snapshot': ('mdscope.reporting.snapshot_review', 'publish_snapshot_review', {}),
 'quality_control.autocorrelation': ('mdscope.reporting.autocorrelation_review',
                                     'publish_autocorrelation_review',
                                     {}),
 'residue_membrane_distance.temporal_matrix': ('mdscope.reporting.distance_matrix_review',
                                               'publish_distance_matrix_review',
                                               {}),
 'motif_environment.ramachandran': ('mdscope.reporting.motif_joint_review',
                                    'publish_ramachandran_review',
                                    {}),
 'motif_environment.height_occlusion_joint': ('mdscope.reporting.motif_joint_review',
                                              'publish_height_occlusion_review',
                                              {}),
 'salt_bridges.occupancy_heatmap': ('mdscope.reporting.interaction_episode_review',
                                    'publish_episode_review',
                                    {'figure_id': 'salt_bridges.occupancy_heatmap'}),
 'salt_bridges.lifetime_distribution': ('mdscope.reporting.interaction_episode_review',
                                        'publish_episode_review',
                                        {'figure_id': 'salt_bridges.lifetime_distribution'}),
 'hydrogen_bonds.occupancy_heatmap': ('mdscope.reporting.interaction_episode_review',
                                      'publish_episode_review',
                                      {'figure_id': 'hydrogen_bonds.occupancy_heatmap'}),
 'hydrogen_bonds.lifetime_distribution': ('mdscope.reporting.interaction_episode_review',
                                          'publish_episode_review',
                                          {'figure_id': 'hydrogen_bonds.lifetime_distribution'}),
 'lipid_hydrogen_bonds.occupancy_heatmap': ('mdscope.reporting.interaction_episode_review',
                                            'publish_episode_review',
                                            {'figure_id': 'lipid_hydrogen_bonds.occupancy_heatmap'}),
 'lipid_hydrogen_bonds.lifetime_distribution': ('mdscope.reporting.interaction_episode_review',
                                                'publish_episode_review',
                                                {'figure_id': 'lipid_hydrogen_bonds.lifetime_distribution'}),
 'membrane.single_origin_diffusion': ('mdscope.reporting.single_origin_review',
                                      'publish_single_origin_review',
                                      {}),
 'rmsd.temporal': ('mdscope.reporting.temporal_review',
                   'publish_temporal_review',
                   {'figure_id': 'rmsd.temporal'}),
 'radius_of_gyration.temporal': ('mdscope.reporting.temporal_review',
                                 'publish_temporal_review',
                                 {'figure_id': 'radius_of_gyration.temporal'}),
 'membrane.temporal': ('mdscope.reporting.temporal_review',
                       'publish_temporal_review',
                       {'figure_id': 'membrane.temporal'}),
 'bilayer_normal.temporal': ('mdscope.reporting.temporal_review',
                             'publish_temporal_review',
                             {'figure_id': 'bilayer_normal.temporal'}),
 'dssp.temporal': ('mdscope.reporting.temporal_review',
                   'publish_temporal_review',
                   {'figure_id': 'dssp.temporal'}),
 'lipid_contacts.temporal': ('mdscope.reporting.temporal_review',
                             'publish_temporal_review',
                             {'figure_id': 'lipid_contacts.temporal'}),
 'molecular_distributions.temporal': ('mdscope.reporting.temporal_review',
                                      'publish_temporal_review',
                                      {'figure_id': 'molecular_distributions.temporal'}),
 'molecular_contacts.region_cohort_atlas': ('mdscope.reporting.contact_review', 'publish_contact_review', {}),
 'molecular_contacts.region_summary': ('mdscope.reporting.contact_review', 'publish_contact_summary', {}),
 'potassium_bridge_audit.coordination_rdf': ('mdscope.reporting.potassium_review',
                                             'publish_potassium_review',
                                             {}),
 'integrative.residue_response': ('mdscope.reporting.integrative_review', 'publish_response_review', {}),
 'quality_control.replica_sampling': ('mdscope.reporting.integrative_review', 'publish_qc_review', {}),
 'shared_states.populations': ('mdscope.reporting.state_review', 'publish_state_review', {}),
 'shared_states.sampling': ('mdscope.reporting.state_review',
                            'publish_state_review',
                            {'figure_id': 'shared_states.sampling'}),
 'molecular_distributions.spatial_atlas': ('mdscope.reporting.spatial_review', 'publish_spatial_review', {}),
 'solvation.residence_survival': ('mdscope.reporting.survival_review', 'publish_survival_review', {}),
 'solvation.count_traces': ('mdscope.reporting.survival_review', 'publish_solvation_traces', {}),
 'hydrogen_bonds.connectivity': ('mdscope.reporting.hbond_review',
                                 'publish_hbond_review',
                                 {'figure_id': 'hydrogen_bonds.connectivity'}),
 'hydrogen_bonds.participation': ('mdscope.reporting.hbond_review',
                                  'publish_hbond_review',
                                  {'figure_id': 'hydrogen_bonds.participation'}),
 'solvation.rdf_profiles': ('mdscope.reporting.saved_curves', 'publish_rdf_review', {}),
 'membrane.diffusion': ('mdscope.reporting.independent_review',
                        'publish_independent_review',
                        {'figure_id': 'membrane.diffusion'}),
 'coupling_screen.associations': ('mdscope.reporting.independent_review',
                                  'publish_independent_review',
                                  {'figure_id': 'coupling_screen.associations'}),
 'bilayer_normal.angle_effects': ('mdscope.reporting.prototype_review',
                                  'publish_reference',
                                  {'figure_id': 'bilayer_normal.angle_effects'}),
 'density_1d.profiles': ('mdscope.reporting.density_review', 'publish_density_review', {}),
 'dssp.state_profiles': ('mdscope.reporting.prototype_review',
                         'publish_reference',
                         {'figure_id': 'dssp.state_profiles'}),
 'dssp.diversity_regions': ('mdscope.reporting.dssp_diversity_review', 'publish_diversity_review', {}),
 'dssp.replica_distributions': ('mdscope.reporting.dssp_diversity_review', 'publish_dssp_replicas', {}),
 'lipid_contacts.enrichment_atlas': ('mdscope.reporting.prototype_review',
                                     'publish_lipid_review',
                                     {'figure_id': 'lipid_contacts.enrichment_atlas'}),
 'lipid_contacts.neighbor_count_atlas': ('mdscope.reporting.prototype_review',
                                         'publish_lipid_review',
                                         {'figure_id': 'lipid_contacts.neighbor_count_atlas'}),
 'lipid_contacts.scalar_effects': ('mdscope.reporting.scalar_review',
                                   'publish_scalar_review',
                                   {'figure_id': 'lipid_contacts.scalar_effects'}),
 'molecular_distributions.scalar_effects': ('mdscope.reporting.scalar_review',
                                            'publish_scalar_review',
                                            {'figure_id': 'molecular_distributions.scalar_effects'}),
 'rmsd.distribution_effects': ('mdscope.reporting.scalar_review',
                               'publish_scalar_review',
                               {'figure_id': 'rmsd.distribution_effects'}),
 'radius_of_gyration.distribution_effects': ('mdscope.reporting.scalar_review',
                                             'publish_scalar_review',
                                             {'figure_id': 'radius_of_gyration.distribution_effects'}),
 'membrane.geometry': ('mdscope.reporting.scalar_review',
                       'publish_scalar_review',
                       {'figure_id': 'membrane.geometry'}),
 'bilayer_normal.diagnostics': ('mdscope.reporting.scalar_review',
                                'publish_scalar_review',
                                {'figure_id': 'bilayer_normal.diagnostics'}),
 'helix_geometry.orientation': ('mdscope.reporting.scalar_review',
                                'publish_scalar_review',
                                {'figure_id': 'helix_geometry.orientation'}),
 'protein_interface.geometry_effects': ('mdscope.reporting.scalar_review',
                                        'publish_scalar_review',
                                        {'figure_id': 'protein_interface.geometry_effects'}),
 'glycan_conformation.shape_association': ('mdscope.reporting.scalar_review',
                                           'publish_scalar_review',
                                           {'figure_id': 'glycan_conformation.shape_association'}),
 'motif_environment.fingerprint': ('mdscope.reporting.scalar_review',
                                   'publish_scalar_review',
                                   {'figure_id': 'motif_environment.fingerprint'}),
 'local_membrane.local_bulk': ('mdscope.reporting.scalar_review',
                               'publish_scalar_review',
                               {'figure_id': 'local_membrane.local_bulk'}),
 'local_environment.composition_fingerprint': ('mdscope.reporting.scalar_review',
                                               'publish_scalar_review',
                                               {'figure_id': 'local_environment.composition_fingerprint'}),
 'lipid_enrichment.shell_atlas': ('mdscope.reporting.scalar_review',
                                  'publish_scalar_review',
                                  {'figure_id': 'lipid_enrichment.shell_atlas'}),
 'solvation.coordination': ('mdscope.reporting.scalar_review',
                            'publish_scalar_review',
                            {'figure_id': 'solvation.coordination'}),
 'solvation.bridges': ('mdscope.reporting.scalar_review',
                       'publish_scalar_review',
                       {'figure_id': 'solvation.bridges'}),
 'hydration.compartment_site_profiles': ('mdscope.reporting.scalar_review',
                                         'publish_scalar_review',
                                         {'figure_id': 'hydration.compartment_site_profiles'}),
 'rmsf.residue_profile': ('mdscope.reporting.sequence_review',
                          'publish_sequence_review',
                          {'figure_id': 'rmsf.residue_profile'}),
 'sasa.residue_accessibility': ('mdscope.reporting.sequence_review',
                                'publish_sequence_review',
                                {'figure_id': 'sasa.residue_accessibility'}),
 'sasa.burial': ('mdscope.reporting.sequence_review',
                 'publish_sequence_review',
                 {'figure_id': 'sasa.burial'}),
 'membrane_order.tail_profiles': ('mdscope.reporting.sequence_review',
                                  'publish_sequence_review',
                                  {'figure_id': 'membrane_order.tail_profiles'}),
 'residue_membrane_distance.sequence_profile': ('mdscope.reporting.sequence_review',
                                                'publish_sequence_review',
                                                {'figure_id': 'residue_membrane_distance.sequence_profile'}),
 'residue_environment.occlusion_hydration': ('mdscope.reporting.sequence_review',
                                             'publish_sequence_review',
                                             {'figure_id': 'residue_environment.occlusion_hydration'}),
 'protein_interface.contact_atlas': ('mdscope.reporting.sequence_review',
                                     'publish_sequence_review',
                                     {'figure_id': 'protein_interface.contact_atlas'}),
 'salt_bridges.interaction_atlas': ('mdscope.reporting.interaction_review',
                                    'publish_interaction_review',
                                    {'figure_id': 'salt_bridges.interaction_atlas'}),
 'lipid_hydrogen_bonds.interaction_atlas': ('mdscope.reporting.interaction_review',
                                            'publish_interaction_review',
                                            {'figure_id': 'lipid_hydrogen_bonds.interaction_atlas'}),
 'hydrogen_bonds.atomic_effects': ('mdscope.reporting.interaction_review',
                                   'publish_interaction_review',
                                   {'figure_id': 'hydrogen_bonds.atomic_effects'}),
 'ligand_contacts.residue_atlas': ('mdscope.reporting.interaction_review',
                                   'publish_interaction_review',
                                   {'figure_id': 'ligand_contacts.residue_atlas'}),
 'ligand_contacts.atom_atlas': ('mdscope.reporting.interaction_review',
                                'publish_interaction_review',
                                {'figure_id': 'ligand_contacts.atom_atlas'})}


def composition_subject(identifier):
    """Return the scientific owner encoded by an exact composition identity."""
    if identifier not in COMPOSITION_BINDINGS:
        raise ValueError(f"Unknown composition ID: {identifier}")
    return identifier.split(".", 1)[0]


def validate_composition_ids(identifiers):
    """Validate exact selection, preserving an explicitly empty list."""
    if identifiers is None:
        return
    if not isinstance(identifiers, list) or any(not isinstance(item, str) for item in identifiers):
        raise ValueError("plots.include must be null or a list of exact composition IDs")
    if len(set(identifiers)) != len(identifiers):
        raise ValueError("plots.include contains duplicate composition IDs")
    unknown = set(identifiers) - COMPOSITION_BINDINGS.keys()
    if unknown:
        raise ValueError(f"Unknown or obsolete composition IDs: {sorted(unknown)}; use mdscope plan to inspect current IDs")


def composition_descriptor(identifier):
    """Describe an accepted scientific composition without loading renderers."""
    subject = composition_subject(identifier)
    name = identifier.split(".", 1)[1]
    if "temporal" in name or name.endswith("traces"):
        kind, views = "temporal", ["replica", "temporal"]
    elif "snapshot" in name or "spatial" in name:
        kind, views = "spatial", ["replica", "absolute"]
    elif "atlas" in name or "heatmap" in name or "response" in name:
        kind, views = "matrix", ["absolute", "contrast", "evidence"]
    elif "profile" in name or "diversity" in name or "survival" in name:
        kind, views = "profile", ["absolute", "contrast", "replica"]
    elif "joint" in name or "ramachandran" in name or "distribution" in name:
        kind, views = "distribution", ["replica", "contrast"]
    else:
        kind, views = "interval", ["absolute", "contrast", "replica"]
    diagnostic = subject == "quality_control" or name in {"sampling", "diagnostics"}
    optional = diagnostic or kind in {"spatial", "temporal"} or name in {
        "ramachandran", "height_occlusion_joint", "lifetime_distribution",
        "occupancy_heatmap", "single_origin_diffusion", "replica_distributions",
    }
    return {"id": identifier, "subject": subject, "kind": kind, "views": views,
            "collection": "quality_control" if diagnostic else "details" if optional else "overview",
            "label": identifier.replace("_", " ").replace(".", " · ")}


def resolve_reporting_selection(plots):
    """Expand subjects and overview defaults while honoring exact empty choices."""
    include = plots.get("include")
    validate_composition_ids(include)
    subjects = plots.get("subjects")
    known = {identifier.split(".", 1)[0] for identifier in COMPOSITION_BINDINGS}
    if subjects is not None and (not isinstance(subjects, list)
            or any(subject not in known for subject in subjects) or len(set(subjects)) != len(subjects)):
        raise ValueError("plots.subjects must be null or a unique list of scientific catalog subjects")
    if not plots.get("enabled", False):
        return []
    if include is not None:
        return list(include)
    return [identifier for identifier in COMPOSITION_BINDINGS
            if composition_descriptor(identifier)["collection"] == "overview"
            and (subjects is None or identifier.split(".", 1)[0] in subjects)]


def saved_identity_stem(value):
    """Preserve the persisted table source-ID normalization used before cutover."""
    return "".join(ch if ch.isalnum() or ch in "-_." else "_"
                   for ch in str(value)).strip("_")


def publication_plan(cfg):
    """Resolve the same deterministic publication request for planning and execution."""
    plots = cfg.get("plots", {})
    ids = resolve_reporting_selection(plots)
    if plots.get("include") is None:
        ids = [identifier for identifier in ids
               if identifier.split(".", 1)[0] in {"quality_control", "integrative"}
               or cfg.get("analyses", {}).get(identifier.split(".", 1)[0], {}).get("enabled", False)]
    tables = plots.get("tables", [])
    if not isinstance(tables, list) or any(not isinstance(owner, str) for owner in tables):
        raise ValueError("plots.tables must be a list of analysis-owned statistical tables")
    if len(set(tables)) != len(tables):
        raise ValueError("plots.tables contains duplicate owners")
    owners = set(cfg.get("analyses", {})) | {"evidence", "integrative", "coupling_screen"}
    unknown = set(tables) - owners
    if unknown:
        raise ValueError(f"Unknown statistical table owners: {sorted(unknown)}")
    if not plots.get("enabled", False):
        tables = []
    return {"figure_ids": ids, "table_analyses": tables,
            "comparisons": [list(pair) for pair in combinations(cfg.get("systems", {}), 2)]}


