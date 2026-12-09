"""Canonical scientific composition identities and renderer bindings.

This module stays independent of plotting imports so config and YAML authoring can
describe the accepted catalog without reading numerical or topology files.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Literal, TYPE_CHECKING

if TYPE_CHECKING:
    from .measurements import MeasurementKey
    from .outputs import GroupKey




# Each entry owns renderer, arguments, scientific kind, views and collection.
COMPOSITION_BINDINGS = {
    'density_1d.snapshot': (
        'mdscope.reporting.snapshot_review', 'publish_snapshot_review', {},
        'spatial', ['replica','absolute'], 'details'),
    'quality_control.autocorrelation': (
        'mdscope.reporting.autocorrelation_review', 'publish_autocorrelation_review', {},
        'profile', ['replica'], 'quality_control'),
    'residue_membrane_distance.temporal_matrix': (
        'mdscope.reporting.distance_matrix_review', 'publish_distance_matrix_review', {},
        'matrix', ['replica','temporal'], 'details'),
    'motif_environment.ramachandran': (
        'mdscope.reporting.motif_joint_review', 'publish_ramachandran_review', {},
        'joint', ['replica'], 'details'),
    'motif_environment.height_occlusion_joint': (
        'mdscope.reporting.motif_joint_review', 'publish_height_occlusion_review', {},
        'joint', ['replica'], 'details'),
    'salt_bridges.occupancy_heatmap': (
        'mdscope.reporting.interaction_episode_review', 'publish_episode_review', {'figure_id': 'salt_bridges.occupancy_heatmap'},
        'matrix', ['absolute','contrast','evidence'], 'details'),
    'salt_bridges.lifetime_distribution': (
        'mdscope.reporting.interaction_episode_review', 'publish_episode_review', {'figure_id': 'salt_bridges.lifetime_distribution'},
        'distribution', ['replica','contrast'], 'details'),
    'hydrogen_bonds.occupancy_heatmap': (
        'mdscope.reporting.interaction_episode_review', 'publish_episode_review', {'figure_id': 'hydrogen_bonds.occupancy_heatmap'},
        'matrix', ['absolute','contrast','evidence'], 'details'),
    'hydrogen_bonds.lifetime_distribution': (
        'mdscope.reporting.interaction_episode_review', 'publish_episode_review', {'figure_id': 'hydrogen_bonds.lifetime_distribution'},
        'distribution', ['replica','contrast'], 'details'),
    'lipid_hydrogen_bonds.occupancy_heatmap': (
        'mdscope.reporting.interaction_episode_review', 'publish_episode_review', {'figure_id': 'lipid_hydrogen_bonds.occupancy_heatmap'},
        'matrix', ['absolute','contrast','evidence'], 'details'),
    'lipid_hydrogen_bonds.lifetime_distribution': (
        'mdscope.reporting.interaction_episode_review', 'publish_episode_review', {'figure_id': 'lipid_hydrogen_bonds.lifetime_distribution'},
        'distribution', ['replica','contrast'], 'details'),
    'membrane.single_origin_diffusion': (
        'mdscope.reporting.single_origin_review', 'publish_single_origin_review', {},
        'distribution', ['replica'], 'details'),
    'rmsd.temporal': (
        'mdscope.reporting.temporal_review', 'publish_temporal_review', {'figure_id': 'rmsd.temporal'},
        'temporal', ['replica','temporal'], 'details'),
    'radius_of_gyration.temporal': (
        'mdscope.reporting.temporal_review', 'publish_temporal_review', {'figure_id': 'radius_of_gyration.temporal'},
        'temporal', ['replica','temporal'], 'details'),
    'membrane.temporal': (
        'mdscope.reporting.temporal_review', 'publish_temporal_review', {'figure_id': 'membrane.temporal'},
        'temporal', ['replica','temporal'], 'details'),
    'bilayer_normal.temporal': (
        'mdscope.reporting.temporal_review', 'publish_temporal_review', {'figure_id': 'bilayer_normal.temporal'},
        'temporal', ['replica','temporal'], 'details'),
    'dssp.temporal': (
        'mdscope.reporting.temporal_review', 'publish_temporal_review', {'figure_id': 'dssp.temporal'},
        'temporal', ['replica','temporal'], 'details'),
    'lipid_contacts.temporal': (
        'mdscope.reporting.temporal_review', 'publish_temporal_review', {'figure_id': 'lipid_contacts.temporal'},
        'temporal', ['replica','temporal'], 'details'),
    'molecular_distributions.temporal': (
        'mdscope.reporting.temporal_review', 'publish_temporal_review', {'figure_id': 'molecular_distributions.temporal'},
        'temporal', ['replica','temporal'], 'details'),
    'molecular_contacts.region_cohort_atlas': (
        'mdscope.reporting.contact_review', 'publish_contact_review', {},
        'matrix', ['absolute','contrast','evidence'], 'overview'),
    'molecular_contacts.region_summary': (
        'mdscope.reporting.contact_review', 'publish_contact_summary', {},
        'interval', ['absolute','contrast','replica'], 'overview'),
    'potassium_bridge_audit.coordination_rdf': (
        'mdscope.reporting.potassium_review', 'publish_potassium_review', {},
        'profile', ['replica'], 'overview'),
    'integrative.residue_response': (
        'mdscope.reporting.integrative_review', 'publish_response_review', {},
        'matrix', ['absolute','contrast','evidence'], 'overview'),
    'quality_control.replica_sampling': (
        'mdscope.reporting.integrative_review', 'publish_qc_review', {},
        'diagnostic', ['replica'], 'quality_control'),
    'shared_states.populations': (
        'mdscope.reporting.state_review', 'publish_state_review', {},
        'interval', ['absolute','contrast','replica'], 'overview'),
    'shared_states.sampling': (
        'mdscope.reporting.state_review', 'publish_state_review', {'figure_id': 'shared_states.sampling'},
        'diagnostic', ['replica'], 'quality_control'),
    'molecular_distributions.spatial_atlas': (
        'mdscope.reporting.spatial_review', 'publish_spatial_review', {},
        'spatial', ['replica','absolute'], 'details'),
    'solvation.residence_survival': (
        'mdscope.reporting.survival_review', 'publish_survival_review', {},
        'profile', ['replica'], 'overview'),
    'solvation.count_traces': (
        'mdscope.reporting.survival_review', 'publish_solvation_traces', {},
        'temporal', ['replica','temporal'], 'details'),
    'hydrogen_bonds.connectivity': (
        'mdscope.reporting.hbond_review', 'publish_hbond_review', {'figure_id': 'hydrogen_bonds.connectivity'},
        'interval', ['absolute','contrast'], 'overview'),
    'hydrogen_bonds.participation': (
        'mdscope.reporting.hbond_review', 'publish_hbond_review', {'figure_id': 'hydrogen_bonds.participation'},
        'interval', ['absolute','contrast'], 'overview'),
    'solvation.rdf_profiles': (
        'mdscope.reporting.saved_curves', 'publish_rdf_review', {},
        'profile', ['absolute','contrast','replica'], 'overview'),
    'membrane.diffusion': (
        'mdscope.reporting.independent_review', 'publish_independent_review', {'figure_id': 'membrane.diffusion'},
        'interval', ['absolute','contrast','replica'], 'overview'),
    'coupling_screen.associations': (
        'mdscope.reporting.independent_review', 'publish_independent_review', {'figure_id': 'coupling_screen.associations'},
        'interval', ['absolute','contrast','replica'], 'overview'),
    'bilayer_normal.angle_effects': (
        'mdscope.reporting.prototype_review', 'publish_reference', {'figure_id': 'bilayer_normal.angle_effects'},
        'interval', ['absolute','contrast','replica'], 'overview'),
    'density_1d.profiles': (
        'mdscope.reporting.density_review', 'publish_density_review', {},
        'profile', ['absolute','contrast','replica'], 'overview'),
    'dssp.state_profiles': (
        'mdscope.reporting.prototype_review', 'publish_reference', {'figure_id': 'dssp.state_profiles'},
        'profile', ['absolute','contrast','replica'], 'overview'),
    'dssp.diversity_regions': (
        'mdscope.reporting.dssp_diversity_review', 'publish_diversity_review', {},
        'profile', ['absolute','contrast','replica'], 'overview'),
    'dssp.replica_distributions': (
        'mdscope.reporting.dssp_diversity_review', 'publish_dssp_replicas', {},
        'distribution', ['replica','contrast'], 'details'),
    'lipid_contacts.enrichment_atlas': (
        'mdscope.reporting.prototype_review', 'publish_lipid_review', {'figure_id': 'lipid_contacts.enrichment_atlas'},
        'matrix', ['absolute','contrast','evidence'], 'overview'),
    'lipid_contacts.neighbor_count_atlas': (
        'mdscope.reporting.prototype_review', 'publish_lipid_review', {'figure_id': 'lipid_contacts.neighbor_count_atlas'},
        'matrix', ['absolute','contrast','evidence'], 'overview'),
    'lipid_contacts.scalar_effects': (
        'mdscope.reporting.scalar_review', 'publish_scalar_review', {'figure_id': 'lipid_contacts.scalar_effects'},
        'interval', ['absolute','contrast','replica'], 'overview'),
    'molecular_distributions.scalar_effects': (
        'mdscope.reporting.scalar_review', 'publish_scalar_review', {'figure_id': 'molecular_distributions.scalar_effects'},
        'interval', ['absolute','contrast','replica'], 'overview'),
    'rmsd.distribution_effects': (
        'mdscope.reporting.scalar_review', 'publish_scalar_review', {'figure_id': 'rmsd.distribution_effects'},
        'interval', ['replica','contrast'], 'overview'),
    'radius_of_gyration.distribution_effects': (
        'mdscope.reporting.scalar_review', 'publish_scalar_review', {'figure_id': 'radius_of_gyration.distribution_effects'},
        'interval', ['replica','contrast'], 'overview'),
    'membrane.geometry': (
        'mdscope.reporting.scalar_review', 'publish_scalar_review', {'figure_id': 'membrane.geometry'},
        'interval', ['absolute','contrast','replica'], 'overview'),
    'bilayer_normal.diagnostics': (
        'mdscope.reporting.scalar_review', 'publish_scalar_review', {'figure_id': 'bilayer_normal.diagnostics'},
        'interval', ['absolute','contrast','replica'], 'quality_control'),
    'helix_geometry.orientation': (
        'mdscope.reporting.scalar_review', 'publish_scalar_review', {'figure_id': 'helix_geometry.orientation'},
        'interval', ['absolute','contrast','replica'], 'overview'),
    'protein_interface.geometry_effects': (
        'mdscope.reporting.scalar_review', 'publish_scalar_review', {'figure_id': 'protein_interface.geometry_effects'},
        'interval', ['absolute','contrast','replica'], 'overview'),
    'glycan_conformation.shape_association': (
        'mdscope.reporting.scalar_review', 'publish_scalar_review', {'figure_id': 'glycan_conformation.shape_association'},
        'interval', ['absolute','contrast','replica'], 'overview'),
    'motif_environment.fingerprint': (
        'mdscope.reporting.scalar_review', 'publish_scalar_review', {'figure_id': 'motif_environment.fingerprint'},
        'interval', ['absolute','contrast','replica'], 'overview'),
    'local_membrane.local_bulk': (
        'mdscope.reporting.scalar_review', 'publish_scalar_review', {'figure_id': 'local_membrane.local_bulk'},
        'interval', ['absolute','contrast','replica'], 'overview'),
    'local_environment.composition_fingerprint': (
        'mdscope.reporting.scalar_review', 'publish_scalar_review', {'figure_id': 'local_environment.composition_fingerprint'},
        'interval', ['absolute','contrast','replica'], 'overview'),
    'lipid_enrichment.shell_atlas': (
        'mdscope.reporting.scalar_review', 'publish_scalar_review', {'figure_id': 'lipid_enrichment.shell_atlas'},
        'interval', ['absolute','contrast','replica'], 'overview'),
    'solvation.coordination': (
        'mdscope.reporting.scalar_review', 'publish_scalar_review', {'figure_id': 'solvation.coordination'},
        'interval', ['absolute','contrast','replica'], 'overview'),
    'solvation.bridges': (
        'mdscope.reporting.scalar_review', 'publish_scalar_review', {'figure_id': 'solvation.bridges'},
        'interval', ['absolute','contrast','replica'], 'overview'),
    'hydration.compartment_site_profiles': (
        'mdscope.reporting.scalar_review', 'publish_scalar_review', {'figure_id': 'hydration.compartment_site_profiles'},
        'interval', ['absolute','contrast','replica'], 'overview'),
    'rmsf.residue_profile': (
        'mdscope.reporting.sequence_review', 'publish_sequence_review', {'figure_id': 'rmsf.residue_profile'},
        'profile', ['absolute','contrast','replica'], 'overview'),
    'sasa.residue_accessibility': (
        'mdscope.reporting.sequence_review', 'publish_sequence_review', {'figure_id': 'sasa.residue_accessibility'},
        'profile', ['absolute','contrast','replica'], 'overview'),
    'sasa.burial': (
        'mdscope.reporting.sequence_review', 'publish_sequence_review', {'figure_id': 'sasa.burial'},
        'profile', ['absolute','contrast','replica'], 'overview'),
    'membrane_order.tail_profiles': (
        'mdscope.reporting.sequence_review', 'publish_sequence_review', {'figure_id': 'membrane_order.tail_profiles'},
        'profile', ['absolute','contrast','replica'], 'overview'),
    'residue_membrane_distance.sequence_profile': (
        'mdscope.reporting.sequence_review', 'publish_sequence_review', {'figure_id': 'residue_membrane_distance.sequence_profile'},
        'profile', ['absolute','contrast','replica'], 'overview'),
    'residue_environment.occlusion_hydration': (
        'mdscope.reporting.sequence_review', 'publish_sequence_review', {'figure_id': 'residue_environment.occlusion_hydration'},
        'profile', ['absolute','contrast','replica'], 'overview'),
    'protein_interface.contact_atlas': (
        'mdscope.reporting.sequence_review', 'publish_sequence_review', {'figure_id': 'protein_interface.contact_atlas'},
        'profile', ['absolute','contrast','replica'], 'overview'),
    'salt_bridges.interaction_atlas': (
        'mdscope.reporting.interaction_review', 'publish_interaction_review', {'figure_id': 'salt_bridges.interaction_atlas'},
        'matrix', ['absolute','contrast','evidence'], 'overview'),
    'lipid_hydrogen_bonds.interaction_atlas': (
        'mdscope.reporting.interaction_review', 'publish_interaction_review', {'figure_id': 'lipid_hydrogen_bonds.interaction_atlas'},
        'matrix', ['absolute','contrast','evidence'], 'overview'),
    'hydrogen_bonds.atomic_effects': (
        'mdscope.reporting.interaction_review', 'publish_interaction_review', {'figure_id': 'hydrogen_bonds.atomic_effects'},
        'interval', ['absolute','contrast','replica'], 'overview'),
    'ligand_contacts.residue_atlas': (
        'mdscope.reporting.interaction_review', 'publish_interaction_review', {'figure_id': 'ligand_contacts.residue_atlas'},
        'matrix', ['absolute','contrast','evidence'], 'overview'),
    'ligand_contacts.atom_atlas': (
        'mdscope.reporting.interaction_review', 'publish_interaction_review', {'figure_id': 'ligand_contacts.atom_atlas'},
        'matrix', ['absolute','contrast','evidence'], 'overview'),
}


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
    _, _, _, kind, views, collection = COMPOSITION_BINDINGS[identifier]
    return {"id": identifier, "subject": subject, "kind": kind, "views": list(views),
            "collection": collection,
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


@dataclass(frozen=True)
class FigurePlan:
    """Exact saved record keys and publication choices, without inference settings."""

    id: str
    family: Literal["scalar", "categorical", "profile", "pairwise"]
    record_keys: tuple[tuple[MeasurementKey, GroupKey, tuple[float | str, ...]], ...]
    system_order: tuple[tuple[str, str], ...]
    axes: tuple[str, ...]
    eligible: bool
    eligibility_reason: str | None
    scalar_composition: str | None = None
    style: str | None = None
    optional_diagnostic: str | None = None


SCALAR_CONDITION_COLORS = {"with_glycolipids": "#006971", "without_glycolipids": "#AA4B26"}
NEUTRAL_INTERVAL_COLOR = "#9EAFB6"


@dataclass(frozen=True)
class ConnectivitySelection:
    """Exact ordered sequence tracks and descriptive connection settings."""

    tracks: tuple[tuple[str, tuple[tuple[str, int], ...]], ...]
    local_separation: int
    neutral_difference: float | None = None


@dataclass(frozen=True)
class SavedFigureRequest:
    """Presentation choices for one exact saved measurement."""

    measurement: MeasurementKey
    family: Literal["categorical", "profile", "pairwise"]
    slices: tuple[tuple[str, float], ...] = ()
    history: bool = False
    category_order: tuple[GroupKey, ...] = ()
    connectivity: ConnectivitySelection | None = None
    pair_order: tuple[tuple[str, ...], ...] = ()
    pair_sequence: tuple[tuple[tuple[str, str, int], ...], ...] = ()


@dataclass(frozen=True)
class SavedFigurePlan(FigurePlan):
    """Metadata-only plan for a saved non-scalar composition."""

    geometry: str = ""
    slice_at: tuple[int, float] | None = None
    category_order: tuple[GroupKey, ...] = ()
    connectivity: ConnectivitySelection | None = None
    pair_order: tuple[tuple[str, ...], ...] = ()
    pair_sequence: tuple[tuple[tuple[str, str, int], ...], ...] = ()
    measurement: MeasurementKey | None = None
