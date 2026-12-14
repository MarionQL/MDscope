"""Declarative scientific measurement identities, independent of execution."""
from dataclasses import dataclass
from math import isfinite
from typing import Literal


def diffusion_fit_window(window):
    """Validate the configured physical interval shared by authoring and the fitter."""
    if (not isinstance(window, (list, tuple)) or len(window) != 2
            or any(type(x) not in (int, float) or not isfinite(x) for x in window)
            or not 0 <= window[0] < window[1]):
        raise ValueError("Diffusion requires an explicit increasing finite fit_window_ps with a nonnegative start")
    return tuple(map(float, window))


CoordinateRole = Literal["source", "fitted", "validated_msd_source", "saved"]


@dataclass(frozen=True)
class EstimatorDefinition:
    """Approved estimator, evidence and publication capabilities."""

    id: str
    family: str
    group_axes: tuple[str, ...]
    intrinsic_axes: tuple[str, ...]
    units: str
    coordinate_role: CoordinateRole
    criterion: str
    reduction: str
    required_evidence_roles: tuple[str, ...]
    support_policy: str
    allowed_figure_families: tuple[str, ...]

    def evidence_role(self, role: str) -> 'EvidenceRoleContract':
        """Return the per-frame contract of one of this estimator's required roles.

        ``units`` above describe the published estimate. Frame evidence keeps
        its own role units and value types: a binary presence indicator becomes
        a fraction only after reduction, and an eligible lipid count is not an
        area. A required role without a declared frame contract is unsupported
        for committed evidence until its producer adds one to
        ``_EVIDENCE_ROLES`` below.

        Every estimator whose roles are all declared today has aligned roles:
        they share one frame grid, group keys, intrinsic axes, observation
        state and eligibility, and committed evidence must agree on that
        support (``core/evidence_io._require_aligned``). This is a property of
        the declared contracts, not of every estimator. A compound estimator
        whose roles legitimately differ in support must declare that when its
        contracts are added (#360/#361/#363), rather than inherit this rule.
        """
        if role not in self.required_evidence_roles:
            raise ValueError(f"Evidence role {role!r} is not required by {self.id}")
        if role == "vector_reduce" and self.units == "Å":
            return _DISTANCE_VECTOR
        try:
            return _EVIDENCE_ROLES[role]
        except KeyError as exc:
            raise ValueError(
                f"Evidence role {role!r} has no declared frame contract; committed {self.id} evidence "
                "is unsupported until its unit, value kinds and domain are added to "
                "contracts/measurements.py::_EVIDENCE_ROLES"
            ) from exc


@dataclass(frozen=True)
class EvidenceRoleContract:
    """Intermediate frame evidence semantics, distinct from estimator output units.

    ``kinds`` are accepted NumPy dtype kinds. ``domain`` constrains observed
    values: ``real`` (finite), ``nonnegative``, ``positive``, ``binary`` (0 or 1),
    ``true``, or ``code`` (an index into the canonical ``codes`` alphabet).
    ``omitted_zero`` allows attested sparse omission of observed eligible zero
    cells. ``at_most`` names another role of the same estimator that bounds
    this one cell by cell on their aligned observed support (a count of
    targets never exceeds the target population); ``bound_scale`` = (lo, hi)
    widens it to ``lo·bound ≤ value ≤ hi·bound``. Publication and admission
    refuse contradictory evidence (``core/evidence_io._Bounds``).
    ``maximum`` caps observed values. ``population`` bounds observed values
    of each group by the binding's eligible population: ``anchors`` by the
    comparable anchors, ``type_molecules`` and ``type_sites`` by the molecules
    and carbon sites of the group's molecular type in the bound tail mapping
    (``EvidenceBinding.eligible_population``). ``partition`` also bounds the
    combined counts of disjoint leaflets, either across the leaflet axis
    or against a named role of the same group.
    """

    unit: str | tuple[str, ...]
    kinds: str
    domain: Literal['real', 'nonnegative', 'positive', 'binary', 'true', 'code']
    omitted_zero: bool = False
    intrinsic_rank: int | None = None
    codes: str = ""
    at_most: str = ""
    bound_scale: tuple[float, float] | None = None
    maximum: float | None = None
    population: Literal['', 'anchors', 'type_molecules', 'type_sites'] = ''
    partition: str = ''


# Canonical saved DSSP state codes: the index of each letter. "C" encodes the
# blank (loop) column; mkdssp emits only the blank and the eight letters after it.
DSSP_STATES = "CHBEGITSP"


@dataclass(frozen=True)
class MeasurementKey:
    """A named scientific request, independent of display and execution settings."""

    estimator_id: str
    run_id: str
    scientific_id: str


# In approved scientific requirements row order. Definitions carry no implementation routes.
_DEFINITIONS = (
    EstimatorDefinition(
        'bilayer_normal', 'membrane', ('leaflet',), (),
        '°', 'source', 'configured',
        'Mean local angular deviation from global normal; comparable one-per-lipid anchors.',
        ('normal_deviation', 'fitted_anchor_count', 'leaflet_anchor_count'), 'valid_eligible_observations',
        ('scalar',),
    ),
    EstimatorDefinition(
        'orientation_relative_to_reference', 'geometry', ('selection',), (),
        '° or dimensionless', 'source', 'configured',
        'Mean angle to reference (default); explicit axial or directed convention; cosine selectable.',
        ('vector_reduce',), 'valid_eligible_observations', ('scalar',),
    ),
    EstimatorDefinition(
        'signed_axis_crossing_angle', 'geometry', ('selection_pair',), (),
        '°', 'source', 'configured',
        'Mean signed crossing angle using ordered axes and documented handedness.',
        ('circular_angle',), 'valid_eligible_observations', ('scalar',),
    ),
    EstimatorDefinition(
        'thickness', 'membrane', ('bilayer',), (),
        'Å', 'source', 'configured',
        'Mean upper–lower leaflet separation using comparable anchors.',
        ('separation', 'lower_anchor_count', 'upper_anchor_count'), 'valid_eligible_observations', ('scalar',),
    ),
    EstimatorDefinition(
        'area_per_lipid', 'membrane', ('leaflet',), (),
        'Å²', 'source', 'projected_leaflet',
        'Projected area / eligible lipid population per leaflet.',
        ('projected_area', 'eligible_lipid_count'), 'positive_eligible_count', ('scalar',),
    ),
    EstimatorDefinition(
        'lipid_order', 'membrane', ('molecular_type', 'leaflet'), (),
        'Dimensionless', 'source', 'configured',
        'Mean signed −S_CH; equal sites within molecule, then equal molecules within type.',
        ('molecule_order_sum', 'ordered_molecule_count', 'ordered_site_count'), 'valid_eligible_observations',
        ('categorical',),
    ),
    EstimatorDefinition(
        'diffusion_coefficient', 'displacement', ('molecular_type', 'leaflet'), (),
        'nm²/ns', 'validated_msd_source', 'configured',
        'Per-replica lateral MSD slope over configured fit interval, then system aggregation.',
        ('displacement_source',), 'valid_eligible_observations', ('scalar', 'categorical'),
    ),
    EstimatorDefinition(
        'single_origin_msd', 'displacement', ('molecular_type', 'leaflet'), ('lag_ps',),
        'Å²', 'validated_msd_source', 'configured',
        'Mean squared lateral displacement from fixed initial origin; trajectory diagnostic.',
        ('displacement_source',), 'valid_eligible_observations', ('profile',),
    ),
    EstimatorDefinition(
        'multi_origin_msd', 'displacement', ('molecular_type', 'leaflet'), ('lag_ps',),
        'Å²', 'validated_msd_source', 'configured',
        'Mean squared lateral displacement over valid origins within each replica.',
        ('displacement_source',), 'valid_eligible_observations', ('profile',),
    ),
    EstimatorDefinition(
        'density_1d', 'distributions', ('selection', 'molecular_type', 'leaflet'), ('position',),
        'nm⁻³ or mass/nm³', 'source', 'configured',
        'Mean number density per bin (default) or mass density with explicit weighting.',
        ('bin_weight', 'bin_measure', 'bin_cross_section'), 'valid_eligible_observations', ('profile',),
    ),
    EstimatorDefinition(
        'density_2d', 'distributions', ('selection', 'molecular_type', 'leaflet'), ('x', 'y'),
        'nm⁻² or mass/nm²', 'source', 'configured',
        'Mean projected number density (default) or mass density per area.',
        ('bin_weight', 'bin_measure'), 'valid_eligible_observations', ('profile',),
    ),
    EstimatorDefinition(
        'density_3d', 'distributions', ('selection', 'molecular_type'), ('x', 'y', 'z'),
        'nm⁻³ or mass/nm³', 'source', 'configured',
        'Mean number density (default) or mass density per volume.',
        ('bin_weight', 'bin_measure'), 'valid_eligible_observations', ('profile',),
    ),
    EstimatorDefinition(
        'rdf', 'distributions', ('reference', 'partner'), ('radius',),
        'Dimensionless', 'source', 'radial_exposure',
        'Radial pair density normalized by explicitly configured reference number density.',
        ('radial_pair_count', 'radial_expected_pairs', 'radial_target_count', 'radial_reference_density',
         'radial_reference_count', 'radial_reference_volume'), 'positive_exposure', ('profile',),
    ),
    EstimatorDefinition(
        'minimum_distance_proximity', 'geometry', ('residue', 'partner'), (),
        'Å', 'source', 'contact',
        'Mean nearest eligible partner distance per target entity, then aggregate.',
        ('complete_minimum',), 'valid_eligible_observations', ('scalar', 'categorical', 'profile'),
    ),
    EstimatorDefinition(
        'signed_surface_distance', 'membrane', ('residue', 'surface'), (),
        'Å', 'source', 'configured',
        'Mean signed distance to configured reference surface with consistently oriented normal.',
        ('signed_surface_distance', 'surface_anchor_count'), 'valid_eligible_observations', ('scalar', 'profile'),
    ),
    EstimatorDefinition(
        'composition_enrichment', 'contacts', ('molecular_type', 'region', 'leaflet'), (),
        'Fold', 'source', 'contact',
        'Local mole fraction / explicitly matched local or global reference mole fraction.',
        ('local_count', 'available_count', 'local_total', 'available_total'), 'matched_available_population', ('categorical',),
    ),
    EstimatorDefinition(
        'contact_count', 'contacts', ('reference', 'partner'), (),
        'Pairs', 'source', 'contact',
        'Mean distinct eligible physical entity pairs per frame; binary individual-pair mean equals occupancy.',
        ('physical_pair_count', 'pair_presence', 'pair_eligibility'), 'valid_eligible_observations', ('pairwise',),
    ),
    EstimatorDefinition(
        'atom_pair_contact_count', 'contacts', ('reference', 'partner'), (),
        'Atom pairs', 'source', 'contact',
        'Mean count of distinct qualifying atom pairs grouped by requested identity pair; not physical entity-pair count.',
        ('atom_pair_count', 'pair_presence', 'pair_eligibility'), 'valid_eligible_observations', ('pairwise',),
    ),
    EstimatorDefinition(
        'contact_neighbors_per_entity', 'contacts', ('reference_type', 'partner_type'), (),
        'Entities/entity', 'source', 'contact',
        'Mean per-frame contacting neighbors per eligible reference entity; C_AB / N_A for disjoint types, 2*C_AA / N_A for identical types.',
        ('incidence_count', 'incidence_population', 'pair_presence', 'pair_eligibility'), 'positive_reference_population', ('categorical', 'pairwise'),
    ),
    EstimatorDefinition(
        'contact_pair_enrichment', 'contacts', ('reference_type', 'partner_type'), (),
        'Fold', 'source', 'contact',
        'Observed contact share / possible-pair share.',
        ('physical_pair_count', 'observed_possible_pairs', 'contact_total', 'possible_total',
         'pair_presence', 'pair_eligibility'), 'matched_pair_population', ('pairwise',),
    ),
    EstimatorDefinition(
        'contact_occupancy', 'contacts', ('reference', 'partner'), (),
        'Fraction', 'source', 'contact',
        'Fraction of eligible sampled frames with any qualifying contact; individual-pair binary mean equals occupancy.',
        ('pair_presence', 'pair_eligibility'), 'eligible_pair_frames', ('pairwise',),
    ),
    EstimatorDefinition(
        'hydrogen_bond_occupancy', 'hydrogen_bonds', ('reference', 'partner'), (),
        'Fraction', 'source', 'hydrogen_bond',
        'Fraction of eligible frames with any qualifying H-bond.',
        ('pair_presence', 'pair_eligibility'), 'eligible_pair_frames', ('pairwise',),
    ),
    EstimatorDefinition(
        'hydrogen_bond_count', 'hydrogen_bonds', ('reference', 'partner'), (),
        'Bonds', 'source', 'hydrogen_bond',
        'Mean distinct qualifying triplets per frame for requested grouping; count each triplet once within a group or pair.',
        ('triplet_count', 'pair_presence', 'pair_eligibility'), 'valid_eligible_observations',
        ('scalar', 'categorical', 'profile', 'pairwise'),
    ),
    EstimatorDefinition(
        'unique_hbonded_partner_count', 'hydrogen_bonds', ('reference', 'partner'), (),
        'Entities', 'source', 'hydrogen_bond',
        'Mean unique H-bonded partner entities per target or union; explicit per-entity mean for population grouping.',
        ('unique_partner_count', 'target_population'), 'positive_target_population',
        ('scalar', 'categorical', 'profile', 'pairwise'),
    ),
    EstimatorDefinition(
        'hbonds_per_reference_entity', 'hydrogen_bonds', ('reference_type', 'partner_type'), (),
        'Bonds/entity', 'source', 'hydrogen_bond',
        'Mean per-frame H_AB / N_A for disjoint types; 2*H_AA / N_A for identical intermolecular types.',
        ('triplet_incidence', 'incidence_population', 'pair_presence', 'pair_eligibility'),
        'positive_reference_population', ('scalar', 'categorical', 'pairwise'),
    ),
    EstimatorDefinition(
        'hbonded_neighbors_per_entity', 'hydrogen_bonds', ('reference_type', 'partner_type'), (),
        'Entities/entity', 'source', 'hydrogen_bond',
        'Mean number of distinct H-bonded neighbors per reference entity.',
        ('incidence_count', 'incidence_population', 'pair_presence', 'pair_eligibility'),
        'positive_reference_population', ('scalar', 'categorical', 'pairwise'),
    ),
    EstimatorDefinition(
        'connected_partner_fraction', 'contacts', ('reference', 'partner'), (),
        'Fraction', 'source', 'contact',
        'Mean per-frame fraction of eligible partners connected by selected contact criterion.',
        ('unique_partner_count', 'partner_population', 'connected_fraction_sum', 'target_population'),
        'positive_partner_population', ('scalar', 'categorical', 'profile', 'pairwise'),
    ),
    EstimatorDefinition(
        'residue_occlusion', 'contacts', ('residue', 'partner'), (),
        'Fraction', 'source', 'contact',
        'Mean unique contacted target atoms / eligible selected target atoms.',
        ('touched_site_count', 'site_population'), 'positive_site_population', ('profile', 'pairwise'),
    ),
    EstimatorDefinition(
        'coordination_count', 'contacts', ('target', 'molecular_type'), (),
        'Entities', 'source', 'contact',
        'Mean distinct contacting partner entities within specified cutoff per target or union.',
        ('unique_partner_count',), 'valid_eligible_observations', ('scalar', 'categorical', 'profile', 'pairwise'),
    ),
    EstimatorDefinition(
        'normalized_coordination_count', 'contacts', ('target', 'molecular_type'), (),
        'Entities/site', 'source', 'contact',
        'Mean per-frame unique partner count / eligible selected target-site count.',
        ('unique_partner_count', 'site_population'), 'positive_site_population', ('scalar', 'categorical', 'profile'),
    ),
    EstimatorDefinition(
        'coordination_occupancy', 'contacts', ('target', 'molecular_type'), (),
        'Fraction', 'source', 'contact',
        'Fraction of eligible frames with any partner per target; explicit mean of target occupancies for population grouping.',
        ('occupied_target_count', 'target_population'), 'positive_target_population',
        ('scalar', 'categorical', 'profile'),
    ),
    EstimatorDefinition(
        'shared_entity_bridge_occupancy', 'contacts', ('reference', 'partner', 'bridge_type'), (),
        'Fraction', 'source', 'contact',
        'Fraction of eligible frames with same partner entity contacting both targets; optional chemical qualification.',
        ('shared_presence',), 'valid_eligible_observations', ('pairwise',),
    ),
    EstimatorDefinition(
        'radius_of_gyration', 'structure', ('selection',), (),
        'Å', 'source', 'configured',
        'Mean Rg; mass-weighted default, equal-site weighting selectable.',
        ('weighted_tensor_reduction',), 'valid_eligible_observations', ('scalar',),
    ),
    EstimatorDefinition(
        'rmsd', 'structure', ('selection',), (),
        'Å', 'fitted', 'configured',
        'Mean RMSD in the run\'s named fit (sites and reference) over the measured selection.',
        ('aligned_rmsd',), 'valid_eligible_observations', ('scalar',),
    ),
    EstimatorDefinition(
        'rmsf', 'structure', ('chain', 'residue'), (),
        'Å', 'fitted', 'configured',
        'Residue-level RMS fluctuation with explicit fit/reference; Cα for conventional protein backbone.',
        ('aligned_positional_evidence',), 'valid_aligned_membership', ('profile',),
    ),
    EstimatorDefinition(
        'dssp', 'structure', ('chain', 'residue', 'state'), (),
        'Fraction', 'source', 'configured',
        'Fraction of frames per assigned secondary structure state; configurable grouping of full states.',
        ('residue_state',), 'assigned_residue_frames', ('profile',),
    ),
    EstimatorDefinition(
        'sasa', 'structure', ('chain', 'residue', 'molecular_type'), (),
        'nm²', 'source', 'surface',
        'Mean solvent-accessible area with documented radii and configurable probe.',
        ('residue_or_lipid_area',), 'valid_eligible_observations', ('categorical', 'profile'),
    ),
    EstimatorDefinition(
        'sasa_burial', 'structure', ('chain', 'residue', 'molecular_type'), (),
        'nm²', 'source', 'matched_surface',
        'Mean matched isolated minus environment SASA.',
        ('isolated_sasa', 'environment_sasa'), 'exact_matched_frames', ('categorical', 'profile'),
    ),
    EstimatorDefinition(
        'endpoint_distance', 'geometry', ('endpoint_pair',), (),
        'Å', 'source', 'configured',
        'Mean distance between explicit atom, COM or COG endpoints.',
        ('vector_reduce',), 'valid_eligible_observations', ('scalar',),
    ),
    EstimatorDefinition(
        'projected_endpoint_displacement', 'geometry', ('endpoint_pair',), ('component',),
        'Å', 'source', 'configured',
        'Mean signed axial projection or planar displacement magnitude.',
        ('vector_reduce',), 'valid_eligible_observations', ('scalar',),
    ),
    EstimatorDefinition(
        'spatial_span', 'geometry', ('selection',), ('component',),
        'Å', 'source', 'configured',
        'Mean maximum minus minimum coordinate along selected axis after periodic reconstruction.',
        ('vector_reduce',), 'valid_eligible_observations', ('scalar',),
    ),
    EstimatorDefinition(
        'relative_position', 'geometry', ('selection', 'reference'), ('component',),
        'Å', 'source', 'configured',
        'Mean relative displacement component in explicit reference frame.',
        ('vector_reduce',), 'valid_eligible_observations', ('scalar',),
    ),
    EstimatorDefinition(
        'shape_anisotropy', 'structure', ('selection',), (),
        'Dimensionless', 'source', 'configured',
        'Mean relative shape anisotropy using same weighting conventions as Rg.',
        ('weighted_tensor_reduction',), 'valid_eligible_observations', ('scalar',),
    ),
    EstimatorDefinition(
        'dihedral_angle', 'geometry', ('selection',), (),
        '°', 'source', 'configured',
        'Circular mean angle when meaningful; circular uncertainty.',
        ('circular_angle',), 'valid_eligible_observations', ('scalar',),
    ),
    EstimatorDefinition(
        'conformational_categories', 'geometry', ('selection', 'state'), (),
        'Fraction', 'source', 'state_bins',
        'Fraction of eligible frames in each configured documented state bin.',
        ('eligible_state',), 'valid_eligible_observations', ('categorical',),
    ),
    EstimatorDefinition(
        'restricted_mean_episode_duration', 'derived', ('reference', 'partner'), (),
        'ps', 'saved', 'configured',
        'Integral of replica-averaged Kaplan–Meier survival to common supported horizon τ.',
        ('replica_risk_curve',), 'common_supported_horizon', ('scalar', 'categorical', 'profile', 'pairwise'),
    ),
    EstimatorDefinition(
        'event_survival_function', 'derived', ('reference', 'partner'), ('duration_ps',),
        'Fraction', 'saved', 'configured',
        'Equal-replica mean of supported Kaplan–Meier survival curves on common duration grid.',
        ('replica_risk_curve',), 'at_risk_replica_support', ('profile',),
    ),
    EstimatorDefinition(
        'state_conditioned_mean', 'derived', ('selection', 'state'), (),
        'Underlying units', 'saved', 'configured',
        'Equal-replica mean of supported within-replica conditional means; report state occupancy separately.',
        ('paired_state_outcome',), 'supported_state', ('scalar', 'categorical', 'profile', 'pairwise'),
    ),
    EstimatorDefinition(
        'correlations', 'derived', ('feature_pair',), (),
        'Dimensionless', 'saved', 'configured',
        'Equal-replica mean of within-replica Pearson (default) or Spearman coefficients.',
        ('paired_observables',), 'validated_sample_pairs', ('pairwise',),
    ),
)
_BY_ID = {definition.id: definition for definition in _DEFINITIONS}

# Frame contracts for roles with fixed single-array semantics. To support a new
# role, add one entry here; validation, writing and admission need no change.
# Compound roles (for example vector_reduce or bin_count_exposure) are declared
# by their producers; until then committed evidence for them is rejected.
_DISTANCE_VECTOR = EvidenceRoleContract("Å", "f", "real")
_EVIDENCE_ROLES = {
    'displacement_source': EvidenceRoleContract('Å', 'f', 'nonnegative', intrinsic_rank=2),
    'projected_area': EvidenceRoleContract('Å²', 'f', 'positive'),
    'eligible_lipid_count': EvidenceRoleContract('lipids', 'iu', 'positive'),
    'pair_presence': EvidenceRoleContract('indicator', 'biu', 'binary', omitted_zero=True),
    'pair_eligibility': EvidenceRoleContract('eligibility', 'b', 'true'),
    'incidence_count': EvidenceRoleContract('incidences', 'iu', 'nonnegative'),
    'incidence_population': EvidenceRoleContract('entities', 'iu', 'positive'),
    'observed_possible_pairs': EvidenceRoleContract('pairs', 'iu', 'positive'),
    'contact_total': EvidenceRoleContract('pairs', 'iu', 'nonnegative'),
    'possible_total': EvidenceRoleContract('pairs', 'iu', 'positive'),
    'physical_pair_count': EvidenceRoleContract('pairs', 'iu', 'nonnegative'),
    'atom_pair_count': EvidenceRoleContract('atom pairs', 'iu', 'nonnegative'),
    'triplet_count': EvidenceRoleContract('triplets', 'iu', 'nonnegative'),
    'triplet_incidence': EvidenceRoleContract('triplets', 'iu', 'nonnegative'),
    'partner_population': EvidenceRoleContract('entities', 'iu', 'positive'),
    'touched_site_count': EvidenceRoleContract('sites', 'iu', 'nonnegative'),
    'site_population': EvidenceRoleContract('sites', 'iu', 'positive'),
    # Eligible target units of a group (one for an eligible union or residue target, the
    # eligible entities of a population target), its occupied units and the sum of its
    # units' connected partner fractions.
    'target_population': EvidenceRoleContract('targets', 'iu', 'positive'),
    'occupied_target_count': EvidenceRoleContract('targets', 'iu', 'nonnegative', at_most='target_population'),
    'connected_fraction_sum': EvidenceRoleContract('targets', 'f', 'nonnegative', at_most='target_population'),
    'shared_presence': EvidenceRoleContract('indicator', 'biu', 'binary', omitted_zero=True),
    'local_count': EvidenceRoleContract('molecules', 'iu', 'nonnegative', at_most='local_total'),
    'available_count': EvidenceRoleContract('molecules', 'iu', 'nonnegative', at_most='available_total'),
    'local_total': EvidenceRoleContract('molecules', 'iu', 'nonnegative'),
    'available_total': EvidenceRoleContract('molecules', 'iu', 'nonnegative'),
    'unique_partner_count': EvidenceRoleContract('entities', 'iu', 'nonnegative'),
    'residue_or_lipid_area': EvidenceRoleContract('nm²', 'f', 'nonnegative'),
    'isolated_sasa': EvidenceRoleContract('nm²', 'f', 'nonnegative'),
    'environment_sasa': EvidenceRoleContract('nm²', 'f', 'nonnegative'),
    'complete_minimum': EvidenceRoleContract('Å', 'f', 'nonnegative'),
    'weighted_tensor_reduction': EvidenceRoleContract(('Å', 'dimensionless'), 'f', 'nonnegative'),
    'residue_state': EvidenceRoleContract('DSSP code', 'iu', 'code', codes=DSSP_STATES),
    'aligned_positional_evidence': EvidenceRoleContract('Å', 'f', 'real', intrinsic_rank=2),
    'aligned_rmsd': EvidenceRoleContract('Å', 'f', 'nonnegative'),
    'bin_weight': EvidenceRoleContract(('sites', 'Da'), 'f', 'nonnegative'),
    'bin_cross_section': EvidenceRoleContract('nm²', 'f', 'positive'),
    'bin_measure': EvidenceRoleContract(('nm²', 'nm³'), 'f', 'positive'),
    'radial_pair_count': EvidenceRoleContract('pairs', 'iu', 'nonnegative'),
    'radial_expected_pairs': EvidenceRoleContract('pairs', 'f', 'positive'),
    'radial_target_count': EvidenceRoleContract('sites', 'iu', 'positive'),
    'radial_reference_count': EvidenceRoleContract('sites', 'iu', 'positive'),
    'radial_reference_volume': EvidenceRoleContract('Å³', 'f', 'positive'),
    'radial_reference_density': EvidenceRoleContract('sites/Å³', 'f', 'positive'),
    'separation': EvidenceRoleContract('Å', 'f', 'nonnegative'),
    # Membrane support (#353): comparable anchors of each leaflet or surface, and local fits.
    'lower_anchor_count': EvidenceRoleContract('anchors', 'iu', 'positive', population='anchors',
                                               partition='upper_anchor_count'),
    'upper_anchor_count': EvidenceRoleContract('anchors', 'iu', 'positive', population='anchors'),
    # A fitted plane's tilt from the configured normal lies in [0°, 90°].
    'normal_deviation': EvidenceRoleContract('°', 'f', 'nonnegative', maximum=90.),
    'leaflet_anchor_count': EvidenceRoleContract('anchors', 'iu', 'positive', population='anchors',
                                                 partition='leaflet'),
    'fitted_anchor_count': EvidenceRoleContract('anchors', 'iu', 'positive', at_most='leaflet_anchor_count',
                                                population='anchors'),
    'surface_anchor_count': EvidenceRoleContract('anchors', 'iu', 'positive', population='anchors'),
    # Lipid order: the sum of per-molecule equal-site means, its molecules and their sites.
    # Each molecule's −S_CH lies in [−1, ½], so M molecules sum to [−M, M/2].
    'molecule_order_sum': EvidenceRoleContract('dimensionless', 'f', 'real', at_most='ordered_molecule_count',
                                               bound_scale=(-1., .5)),
    'ordered_site_count': EvidenceRoleContract('sites', 'iu', 'positive', population='type_sites',
                                                partition='leaflet'),
    'ordered_molecule_count': EvidenceRoleContract('molecules', 'iu', 'positive', at_most='ordered_site_count',
                                                   population='type_molecules', partition='leaflet'),
    'signed_surface_distance': EvidenceRoleContract('Å', 'f', 'real'),
    'circular_angle': EvidenceRoleContract('°', 'f', 'real'),
    'vector_reduce': EvidenceRoleContract(('°', 'dimensionless'), 'f', 'real'),
    'eligible_state': EvidenceRoleContract('indicator', 'f', 'binary'),
}


def estimator_definitions() -> tuple[EstimatorDefinition, ...]:
    """Return the approved definitions in inventory order."""
    return _DEFINITIONS


def family_estimators(family: str) -> tuple[str, ...]:
    """Return the estimator IDs of one catalog family in inventory order."""
    members = tuple(definition.id for definition in _DEFINITIONS if definition.family == family)
    if not members:
        raise ValueError(f"Unknown estimator family {family!r}")
    return members


def estimator_definition(estimator_id: str) -> EstimatorDefinition:
    """Resolve an exact estimator ID."""
    try:
        return _BY_ID[estimator_id]
    except KeyError as exc:
        raise ValueError(f"Unknown estimator {estimator_id!r}") from exc

def profile_axes(edges):
    """Canonical ordered bins, preserving both Å edges without rounding."""
    return tuple(tuple(f"{lo.hex()}:{hi.hex()}" for lo, hi in zip(axis, axis[1:])) for axis in edges)



def radial_shell_volumes(edges_A):
    """Physical Å³ shell measures shared by the producer and receipt validation."""
    import numpy as np

    return (4 * np.pi / 3) * np.diff(np.asarray(edges_A, float) ** 3)



def cartesian_bin_measure(edges):
    """Full edge-derived widths, areas or volumes, in powers of nm."""
    import numpy as np

    measure = np.diff(edges[0]) * .1
    for axis in edges[1:]:
        measure = np.multiply.outer(measure, np.diff(axis) * .1)
    return measure


# The origin of a selection-centered Cartesian density (``reference: selection``):
# the centroid of the center selection's minimum images about its circular mean,
# defined only while the selection spans less than half of every wrapped period
# (``analyses.distributions.density``). It translates the grid; it never rotates it.
SELECTION_CENTER = "compact-periodic-centroid/1"

# The spacing between a periodic face's lattice planes (``analyses.membrane.periodic_face``):
# the axis cell vector's component along the face's unit normal, so an aligned cell's spacing
# is exactly its length. The earlier, unnamed rule (cell volume / face area) could fall one ulp
# short, which left a bin ending exactly at half a cell unobserved. Requests whose observations
# use the spacing carry this policy as ``face_spacing`` (1D densities, membrane-referenced
# densities, bilayer thickness and signed surface distance), so evidence measured under the
# earlier rule is a different measurement and is refused rather than mixed. Requests that use
# only a face's normal, cell or leaflet membership keep their identities.
FACE_SPACING = "axis-vector-along-normal/1"


def profile_criteria_bytes(criteria):
    """Conservative charge for decoded physical edges, labels and coordinate arrays."""
    edges = dict(criteria)["edges_A"]
    return 4096 + 256 * (edges.count(",") + 3) + 4 * sum(len(value) for _, value in criteria)


# Derived reducers (#355, #368): the episode joining rule shared by authoring and
# `analyses.derived`, and the saved parents they accept.
DURATION_CONVENTION = "observed_span"


@dataclass(frozen=True)
class GapPolicy:
    """Validated episode joining rule.

    ``gap_ps`` is the largest physical time between the last detected sample
    before an interruption and the first detected sample after it for the two
    to stay one episode. The default zero keeps only uninterrupted sampled
    contact: consecutive detected samples always join, and any confirmed
    absence ends the episode. Only confirmed (observed, eligible) absences can
    be bridged; unknown coverage is never bridged. Distance hysteresis needs
    distance evidence that binary presence does not carry and is unsupported.
    """

    gap_ps: float = 0.
    convention: Literal["observed_span"] = DURATION_CONVENTION

    def __post_init__(self):
        if type(self.gap_ps) not in (int, float) or not isfinite(self.gap_ps) or self.gap_ps < 0:
            raise ValueError("An episode gap tolerance is a finite nonnegative physical time in ps")
        if self.convention != DURATION_CONVENTION:
            raise ValueError("Only the observed-span episode duration convention is supported")
        object.__setattr__(self, "gap_ps", float(self.gap_ps))



# Saved parent evidence the derived reducers accept; anything else is refused at
# authoring and again at saved admission. Additional producer pairings are
# audited at #373, not discovered.
#
# Episodes (pinned scientific requirements §4) need a persistent physical target–partner
# identity: the role whose observed value is that one pair's binary presence.
# Only a residue × residue contact or H-bond pair is one physical pair; every
# label of a residue axis is one chain-aware topology residue.
EVENT_ROLES = {"contact_occupancy": "pair_presence", "hydrogen_bond_occupancy": "pair_presence"}
RESIDENCE_AXES = ("residue", "residue")
# Grouped presence persists while any of several exchangeable partner entities
# is present, so its run length is not one partner's residence. Grouped contact
# or connectivity persistence is a distinct estimand awaiting an owner decision.
GROUPED_PERSISTENCE = {
    "coordination_occupancy": "coordination occupancy is the presence of any partner entity of a species",
    "shared_entity_bridge_occupancy": "the shared bridge partner entity may change between frames",
}


def residence_refusal(estimator: str, axis_kinds) -> str | None:
    """Why a saved event parent cannot identify one persistent physical target–partner pair, or None."""
    if estimator in GROUPED_PERSISTENCE:
        reason = GROUPED_PERSISTENCE[estimator]
    elif estimator not in EVENT_ROLES:
        return f"{estimator} does not publish a binary event identity"
    elif tuple(axis_kinds or ()) != RESIDENCE_AXES:
        reason = ("a molecular-type or union axis groups exchangeable partner entities; use residue × residue "
                  "axes")
    else:
        return None
    return (f"{estimator} cannot define physical episodes: {reason}. Grouped contact or connectivity "
            "persistence is a distinct estimand that is not approved")


# Explicit states: a configured bin of conformational categories, a set of
# DSSP codes at one residue, or presence/absence of an interaction identity. A
# grouped presence is a legitimate configured state, though not a residence.
STATE_ROLES = {"conformational_categories": "eligible_state", "dssp": "residue_state", **EVENT_ROLES,
               "shared_entity_bridge_occupancy": "shared_presence"}
# Linear framewise observables: contact-family frame quotients (their roles are
# the pair inference terms) and single-role geometric or structural values.
# Wrapped angles (dihedral, signed crossing) and ratio-of-sums estimators are refused.
CONTACT_OBSERVABLES = frozenset({
    "contact_occupancy", "hydrogen_bond_occupancy", "contact_count", "atom_pair_contact_count",
    "hydrogen_bond_count", "contact_neighbors_per_entity", "hbonded_neighbors_per_entity",
    "hbonds_per_reference_entity", "coordination_count", "normalized_coordination_count",
    "coordination_occupancy", "connected_partner_fraction", "residue_occlusion", "unique_hbonded_partner_count",
    "shared_entity_bridge_occupancy",
})
SINGLE_ROLE_OBSERVABLES = {"sasa": "residue_or_lipid_area", "minimum_distance_proximity": "complete_minimum",
                           "rmsd": "aligned_rmsd", "endpoint_distance": "vector_reduce"}
