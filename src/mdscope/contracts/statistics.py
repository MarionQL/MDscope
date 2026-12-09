"""Dependency-free statistics metric selection and eligible profile contracts."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Literal, TYPE_CHECKING

if TYPE_CHECKING:
    from pathlib import Path

    from .measurements import MeasurementKey
    from .outputs import EvidenceBinding, GroupKey, ObservationState, PhysicalWindow, ReplicaKey

import re

# Residue-resolved protein observables with comparable saved labels. Shared by
# YAML validation and the saved-data screen so eligibility has one definition.
RESIDUE_RESPONSE_PROFILE = re.compile(
    r"^(?:rmsf$|dssp_(?:helix|sheet|coil)_occupancy$|"
    r"sasa_mean(?:__|$)|sasa_buried_nm2__|"
    r"residue_occlusion__|residue_water_coordination__all$|"
    r"interprotomer_(?:contact_occupancy|partner_count|atom_contact_fraction)$|"
    r"residue_membrane_distance__(?!.*__group_))"
)


# Raw within-replica association variables; correlations are not an inference family.
RESIDUE_CORRELATION_METRICS = frozenset({
    "water_count", "protein_fraction", "hs_fraction", "lipid_fraction",
    "sasa_isolated", "sasa_environment", "helix_state",
    "interprotomer_fraction",
})

# Every statistics family and its directory under project_summary/statistics/.
# The one family list for YAML validation, the dispatcher and read-only planning.
STATISTICS_FAMILIES = {
    "time_series": "time_series",
    "profiles": "profiles",
    "interactions": "interactions",
    "solvation_rdfs": "solvation",
    "diffusion": "diffusion",
    "coupling": "coupling",
    "lipid_contacts": "lipid_contacts",
}


SIMPLE_FAMILY_KEYS = {
    "profiles": ("profile",),
    "solvation_rdfs": ("solvent", "target_class", "site_class"),
    "diffusion": ("metric",),
    "coupling": ("mechanism",),
    "lipid_contacts": ("level", "leaflet", "species_a", "species_b", "metric"),
}


# All families have descriptive point summaries. Whether to compute additional
# inferential products can be configured independently for each selected metric.
# The default remains True, so older selectors keep their original behavior.
# Capabilities reflect writer outputs, not GUI assumptions.
ESTIMATOR_FLAGS = {
    "time_series": frozenset({"ci", "hypothesis_tests"}),
    "profiles": frozenset({"ci", "hypothesis_tests"}),
    "interactions": frozenset({"ci", "hypothesis_tests"}),
    "solvation_rdfs": frozenset({"ci"}),
    "diffusion": frozenset({"ci"}),
    "coupling": frozenset({"ci"}),
    "lipid_contacts": frozenset({"ci"}),
}


def _valid_estimator_flags(family, entry):
    for key in ("inference", "ci", "hypothesis_tests"):
        if key in entry and not isinstance(entry[key], bool):
            return False
    if any(key in entry and key not in ESTIMATOR_FLAGS[family]
           for key in ("ci", "hypothesis_tests")):
        return False
    if entry.get("inference") is False and (
        entry.get("ci") is True or entry.get("hypothesis_tests") is True
    ):
        return False
    return True


INTERACTION_METRICS = frozenset({
    "occupancy", "event_rate_per_ns", "mean_lifetime_ps",
    "median_lifetime_ps", "total_lifetime_ps",
})


def validate_metric_selection(stats):
    selection = stats.get("metric_selection")
    if selection is None:
        return
    if not isinstance(selection, dict) or set(selection) - {"time_series", "interactions", *SIMPLE_FAMILY_KEYS}:
        raise ValueError("statistics.metric_selection contains unsupported family")
    for family, entries in selection.items():
        if not isinstance(entries, list):
            raise ValueError(f"statistics.metric_selection.{family} must be a list")
        seen = set()
        if family in SIMPLE_FAMILY_KEYS:
            keys = SIMPLE_FAMILY_KEYS[family]
            for entry in entries:
                if (not isinstance(entry, dict) or set(entry) - (set(keys) | {"inference", "ci", "hypothesis_tests"})
                        or any(key not in entry for key in keys)
                        or not _valid_estimator_flags(family, entry)
                        or any(not isinstance(entry.get(key), str) or not entry[key].strip()
                               for key in keys)):
                    raise ValueError(
                        f"statistics.metric_selection.{family} entries require "
                        f"nonempty {', '.join(keys)}"
                    )
                identity = tuple(entry[key] for key in keys)
                if identity in seen:
                    raise ValueError(f"Duplicate statistics.metric_selection.{family}: {identity!r}")
                seen.add(identity)
            continue
        if family == "interactions":
            for entry in entries:
                if (not isinstance(entry, dict) or set(entry) - {"kind", "interaction", "metric", "inference", "ci", "hypothesis_tests"}
                        or not _valid_estimator_flags(family, entry)
                        or not isinstance(entry.get("kind"), str) or not entry["kind"].strip()
                        or ("interaction" in entry and
                            (not isinstance(entry["interaction"], str) or not entry["interaction"].strip()))
                        or ("metric" in entry and
                            (not isinstance(entry["metric"], str)
                             or entry["metric"] not in INTERACTION_METRICS))):
                    raise ValueError(
                        "statistics.metric_selection.interactions entries require a "
                        "nonempty kind, optional exact interaction and a supported metric"
                    )
                key = (entry["kind"], entry.get("interaction"), entry.get("metric"))
                if key in seen:
                    raise ValueError(f"Duplicate statistics.metric_selection.interactions: {key!r}")
                seen.add(key)
            continue
        for entry in entries:
            if (not isinstance(entry, dict) or set(entry) - {"metric", "group", "inference", "ci", "hypothesis_tests"}
                    or not _valid_estimator_flags(family, entry)
                    or not isinstance(entry.get("metric"), str)
                    or not entry["metric"].strip()
                    or (entry.get("group") is not None
                        and (not isinstance(entry["group"], str) or not entry["group"].strip()))):
                raise ValueError(
                    "statistics.metric_selection.time_series entries require a nonempty "
                    "metric and optional nonempty group"
                )
            if str(entry.get('group') or '').startswith('lipid_contacts/'):
                raise ValueError('Lipid pair inference belongs to statistics.metric_selection.lipid_contacts; remove the duplicate time_series selector')
            key = (entry.get("group"), entry["metric"])
            if key in seen:
                raise ValueError(f"Duplicate statistics.metric_selection.time_series: {key!r}")
            seen.add(key)




# File names below come from the current statistics writers. They are possible
# products, not completeness requirements: some are only written with data.
# Minimal writer-verified statistical identity and supported estimator catalog.
# Figure selection is independently owned by contracts.reporting.
STATISTICS_METRIC_CONTRACTS = {'time_series': (['group', 'metric'],
                 'per-replica observable',
                 ['temporal_summary',
                  'block_bootstrap',
                  'hierarchical_ci',
                  'replicate_permutation',
                  'bh_fdr']),
 'profiles': (['profile'],
              'per-replica position within profile',
              ['position_summary',
               'temporal_block_bootstrap',
               'hierarchical_ci',
               'replicate_permutation',
               'bh_fdr']),
 'interactions': (['kind', 'interaction', 'metric'],
                  'per-replica interaction metric',
                  ['occupancy_and_event_summary',
                   'block_bootstrap',
                   'hierarchical_ci',
                   'replicate_permutation',
                   'bh_fdr']),
 'solvation_rdfs': (['solvent', 'target_class', 'site_class'],
                    'per-replica radial bin',
                    ['descriptive_mean_sd', 'shell_replicate_contrast']),
 'diffusion': (['metric'],
               'per-replica shared-lag slope',
               ['shared_lag_fit', 'replicate_contrast']),
 'coupling': (['mechanism'],
              'per-replica mechanism pair',
              ['block_correlation', 'replicate_contrast']),
 'lipid_contacts': (['level', 'leaflet', 'species_a', 'species_b', 'metric'],
                    'one molecular pair class per leaflet and independent replicate',
                    ['temporal_block_bootstrap', 'hierarchical_ci'])}

STATISTICS_CANDIDATES = {
    "time_series": ("replicate_statistics.parquet", "autocorrelation.parquet",
                    "system_statistics.parquet", "system_comparisons.parquet",
                    "hs_contact_episodes.parquet"),
    "profiles": ("replicate_profiles.parquet", "residue_regions.parquet",
                 "replicate_profile_statistics.parquet", "system_profiles.parquet",
                 "system_profile_statistics.parquet", "system_comparisons.parquet"),
    "interactions": ("replicate_interaction_metrics.parquet",
                     "system_interaction_metrics.parquet",
                     "system_interaction_comparisons.parquet"),
    "solvation_rdfs": ("replicate_rdf.parquet", "system_rdf.parquet",
                      "replicate_rdf_shells.parquet", "system_statistics.parquet", "rdf_shell_comparisons.parquet"),
    "diffusion": ("replicate_common_lag_slopes.parquet",
                  "system_statistics.parquet", "common_lag_comparisons.parquet"),
    "coupling": ("replicate_correlations.parquet", "system_statistics.parquet", "system_comparisons.parquet"),
    "lipid_contacts": ("replicate_statistics.parquet", "system_statistics.parquet",
                       "system_comparisons.parquet"),
}


BASE_COLUMNS = {
    "time_series": ("replicate_statistics.parquet", ["system", "replicate", "group", "metric", "mean", "median", "mean_ci_low", "mean_ci_high", "median_ci_low", "median_ci_high", "temporal_sampling_status", "bootstrap_draws", "ci_level"], "replicate / group / metric"),
    "profiles": ("system_profiles.parquet", ["system", "profile", "position", "position_label", "mean", "n_replicates", "mean_ci_low", "mean_ci_high", "bootstrap_draws", "ci_level"], "condition / profile / aligned position"),
    "interactions": ("replicate_interaction_metrics.parquet", ["system", "replicate", "interaction_type", "interaction", "metric", "value", "ci_low", "ci_high", "bootstrap_draws", "ci_level"], "replicate / interaction / metric"),
    "solvation_rdfs": ("replicate_rdf.parquet", ["system", "replicate", "solvent", "target_class", "site_class", "r_inner_A", "r_outer_A", "g_bulk"], "replicate / chemical identity / radial bin; descriptive g(r)"),
    "diffusion": ("replicate_common_lag_slopes.parquet", ["metric", "system", "replicate", "value"], "replicate / common-lag diffusion metric"),
    "coupling": ("replicate_correlations.parquet", ["system", "replicate", "mechanism", "x", "y", "pearson_block_r", "block_frames", "n_blocks", "interpretation"], "replicate / mechanism pair; exploratory association"),
    "lipid_contacts": ("replicate_statistics.parquet", ["system", "replicate", "level", "leaflet", "species_a", "species_b", "metric", "mean", "mean_ci_low", "mean_ci_high", "bootstrap_draws", "ci_level"], "replicate / lipid species or class / leaflet / pair / metric"),
}


def statistics_output_contract(family):
    """Return explicit base columns and limitations, without data or inference."""
    filename, columns, grain = BASE_COLUMNS[family]
    return {"filename": filename, "columns": list(columns),
            "columns_status": "verified_base_plus_conditional_provenance",
            "row_grain": grain, "independent_units": "simulation_replicates",
            "sample_rows": [{column: "illustrative placeholder" for column in columns} for _ in range(2)],
            "limitations": "Conditional file; unavailable CI/p/q remain nullable. No illustrative values are estimates. Full chemistry/provenance columns depend on configuration."}

# Dynamic writer namespaces missing from the pre-run concrete variable catalog.
# Ownership belongs here alongside saved statistical identities, not in a renderer.
DYNAMIC_VARIABLE_OWNERS = (
    ('profiles', 'sasa_mean', 'sasa', 'nm^2'),
    ('profiles', 'sasa_buried_nm2__', 'sasa', 'nm^2'),
    ('profiles', 'dssp_', 'dssp', 'fraction'),
    ('time_series', 'local_', 'local_environment', 'counts; see metric identity'),
    ('profiles', 'lipid_order__', 'membrane_order', '-S_CH'),
    ('profiles', 'residue_occlusion__', 'residue_environment', 'fraction'),
    ('profiles', 'residue_water_coordination__', 'residue_environment', 'water molecules'),
    ('time_series', 'lipid_order_', 'membrane_order', '-S_CH'),
    ('time_series', 'lipid_footprint_', 'lipid_enrichment', 'producer-defined; see metric suffix'),
    ('profiles', 'hydration_water_by_', 'hydration', 'water molecules'),
    ('time_series', 'total_sasa_nm2', 'sasa', 'nm^2'),
)
GROUP_VARIABLE_UNITS = {
    'mean_n_solvent': 'molecules', 'hydrated_fraction': 'fraction',
    'unique_water_count': 'molecules', 'unique_water_per_site': 'molecules/site',
    'bridge_entity_count': 'entities', 'bridge_present_fraction': 'fraction',
    'observed_minus_spatial_bridge_fraction': 'fraction',
    'neighbors_per_molecule': 'neighbors/molecule', 'enrichment': 'ratio',
}


CONTRAST_SOURCES = (
    ("time_series", "time_series", "replicate_statistics", "system_comparisons",
     ("group", "metric"), ("mean", "median")),
    ("matched_time_series", "matched_time_series", "replicate_statistics", "system_comparisons",
     ("group", "metric"), ("mean", "median")),
    ("profiles", "profiles", "replicate_profiles", "system_comparisons",
     ("profile", "position_label"), ("saved",)),
    ("interactions", "interactions", "replicate_interaction_metrics",
     "system_interaction_comparisons", ("interaction_type", "interaction", "metric"), ("saved",)),
    ("coupling", "coupling", "replicate_correlations", "system_comparisons",
     ("mechanism", "x", "y"), ("saved",)),
    ("diffusion", "diffusion", "replicate_common_lag_slopes", "common_lag_comparisons",
     ("metric",), ("saved",)),
    ("solvation_rdfs", "solvation", "replicate_rdf_shells", "rdf_shell_comparisons",
     ("solvent", "target_class", "site_class", "normalization", "shell_cutoff_A"), ("saved",)),
    ("lipid_contacts", "lipid_contacts", "replicate_statistics", "system_comparisons",
     ("level", "leaflet", "species_a", "species_b", "metric"), ("saved",)),
)

# Product-level presentation eligibility. Identities remain owned by CONTRAST_SOURCES;
# native positional/matrix uncertainty must not be duplicated as scalar forests.
SCALAR_CONTRAST_PRODUCTS = {
    "time_series": (None, "saved mean contrast"),
    "interactions": (None, "interaction summary contrast"),
    "diffusion": ("membrane", "common-lag diffusion coefficient contrast"),
    "solvation_rdfs": ("solvation", "shell-volume-weighted mean RDF contrast"),
    "coupling": ("coupling_screen", "block Pearson association contrast (exploratory)"),
}
SCALAR_CONTRAST_EXCLUSIONS = {
    "profiles": "Native position/residue CI plots; no independently saved scalar summary",
    "lipid_contacts": "Native species-pair/leaflet difference CI matrices; no independent aggregate",
    "matched_time_series": "Alternate matched-window estimand; not duplicated with primary full-window means",
    "shared_states": "Populations have no saved between-condition contrast CI product",
}
# QC remains accessible through saved tables and individual diagnostic plots.
SCALAR_CONTRAST_QC = frozenset({"bilayer_normal_valid_fraction", "bilayer_normal_leaflet_changes"})


def saved_metric_unit(metric, declared):
    """Resolve producer-declared suffix units without guessing chemical counts.

    Count suffixes distinguish atom pairs, residues, molecules and contact
    states. Unspecified definitions remain explicitly unverified.
    """
    if metric.endswith(('_fraction', '_occupancy', '_contact_state')):
        return 'fraction'
    if declared == 'unspecified' or 'see ' in declared or 'producer-defined' in declared:
        exact = {'interprotomer_contact_occupancy':'fraction',
                 'interprotomer_partner_count':'residue partners',
                 'interprotomer_atom_contact_fraction':'fraction',
                 # These local-environment producers collapse atom hits to
                 # topology-residue pairs, not unique ions or atom pairs.
                 'local_hs_ion_contacts_count':'residue pairs',
                 'local_hs_lipid_contact_pairs_count':'residue pairs'}
        if metric in exact:
            return exact[metric]
        for suffix, unit in (
            ('_water_per_heavy_atom','water molecules/heavy atom'),
            ('_water_count','water molecules'), ('_hydration_water_count','water molecules'),
            ('_residue_pairs','residue pairs'), ('_atom_pairs','atom pairs'),
            ('_contact_pairs','atom pairs'), ('_pairs_count','atom pairs'),
            ('_glycan_contacts','atom pairs'), ('_hs_contacts_during_contact','atom pairs'),
            ('_lipid_contacts','atom pairs'), ('_contact_chains','glycan chains'),
            ('_contact_residues','residues'), ('_neighbor_residues','residues'),
            ('_residue_count','residues'), ('_residues_count','residues'),
            ('_lipid_contact_lipids','lipid residues'), ('_lipid_contact_molecules','lipid molecules'),
            ('_n_lipids','lipid molecules'), ('_molecules_count','molecules'),
            ('_Ainv','1/angstrom'), ('_A2','angstrom^2'), ('_A','angstrom'),
            ('_nm2','nm^2'), ('_deg','degrees'), ('_cos','dimensionless'),
            ('_anisotropy','dimensionless'), ('_handedness','dimensionless'),
            ('_SCH','-S_CH'), ('_area_density_ratio','ratio'),
        ):
            if metric.endswith(suffix):
                return unit
        if '_ion_' in metric and metric.endswith('_count'):
            return 'ions'
    return declared


def verified_unit(unit):
    return isinstance(unit,str) and bool(unit) and unit != 'unspecified' and not any(
        marker in unit for marker in ('see ', 'producer-defined', 'endpoint-defined', ' or '))


# Recorded resampling recipes. Statistics manifest version 3 records the
# coordinate-keyed Philox draws (statistics.common.draw_key). Version 2
# receipts record none and were written both by the earlier identity-seeded
# sequential PCG64 recipe and by draft Philox generations, so their intervals
# are read only under an explicit per-generation attestation
# (reporting.saved_products), never relabelled, redrawn or rewritten.
RESAMPLING_ALGORITHM = "coordinate_keyed_philox_v1"
LEGACY_RESAMPLING_ALGORITHM = "identity_seeded_pcg64_sequential_v1"
STATISTICS_VERSION = 3


@dataclass(frozen=True)
class DiffusionFit:
    """Descriptive per-replica regression and its physical lag support."""

    interval_ps: tuple[float, float]
    status: str
    points: int
    first_lag_ps: float | None = None
    last_lag_ps: float | None = None
    min_origins: int | None = None
    coefficient: float | None = None
    slope_A2_ps: float | None = None
    intercept_A2: float | None = None
    r_squared: float | None = None


@dataclass(frozen=True)
class SurvivalStep:
    """One exact Kaplan–Meier step: at ``duration_ps`` the number at risk just
    before it, the episodes completed and censored exactly there, and the
    right-continuous survival that holds from it until the next step."""

    duration_ps: float
    at_risk: int
    completed: int
    censored: int
    survival: float


@dataclass(frozen=True)
class EpisodeSupport:
    """Episode extraction, risk-set and horizon support of one survival or RMST record.

    A replica's ``status`` is ``supported``, ``horizon_unsupported`` (the
    curve's support ends before the common horizon), ``empty_risk_set`` (no
    onset-observed episode), ``absent_population`` or
    ``no_observed_samples``. A system is ``supported`` only when every
    expected replica supports the horizon; ``incomplete_support`` keeps a
    descriptive mean of the supporting subset without a population interval.
    Counts are onset-observed episodes (completed or right-censored) and
    episodes excluded for an unobserved onset. ``supported_through_ps`` is
    the largest observed duration unless survival reaches zero, and
    ``sampling_interval_ps`` the canonical regular sampling interval Δ of the
    compared episode histories: every duration is the canonical k·Δ of its
    whole interval count k (``analyses.derived.canonical_durations``). A survival record adds the number at risk at
    its duration and the completed and censored episodes up to it; a system
    record sums its contributing replicas. An RMST record keeps the exact
    ``steps`` of its curve through the horizon (the equal-replica mean curve
    for a system), whose finite step sum is the RMST: survival is 1 before
    the first step and each step's value holds until the next or the horizon.
    """

    gap_ps: float
    convention: str
    horizon_ps: float
    status: str
    episodes: int = 0
    completed: int = 0
    censored: int = 0
    unobserved_onset: int = 0
    supported_through_ps: float | None = None
    reaches_zero: bool = False
    at_risk: int | None = None
    events_through: int | None = None
    censored_through: int | None = None
    sampling_interval_ps: float | None = None
    steps: tuple[SurvivalStep, ...] = ()


@dataclass(frozen=True)
class ConditionalSupport:
    """Sample support of one state-conditioned mean or occupancy record.

    ``valid_labels`` samples have a valid state label; ``state_assigned`` of
    them are in the state (the occupancy numerator); ``jointly_valid``
    samples have a valid label and a valid outcome; ``in_state_outcomes`` are
    jointly valid samples in the state (the conditional mean's observations).
    ``status`` says why a mean is unavailable: ``supported``,
    ``state_absent`` (valid labels never in the state),
    ``outcome_missing`` / ``outcome_invalid`` (the state occurs but no
    in-state outcome is valid), ``outcome_absent`` (no such outcome
    population), ``label_missing`` (no valid state label) or
    ``state_population_absent``; a system record sums its contributing
    replicas and is ``supported`` only when every expected replica is.
    """

    valid_labels: int
    state_assigned: int
    jointly_valid: int
    in_state_outcomes: int
    status: str


@dataclass(frozen=True)
class StatisticalRecord:
    """Exact saved numerical record exchanged with reporting, independent of layout."""

    measurement: MeasurementKey
    group: GroupKey
    metric_coordinate: tuple[float | str, ...]
    units: str
    window: PhysicalWindow
    record_kind: Literal["replica", "system", "contrast"]
    system: tuple[str, str]
    replica: ReplicaKey | None
    reference_system: tuple[str, str] | None
    value: float | None
    observation_status: ObservationState
    expected_replicas: tuple[ReplicaKey, ...]
    contributing_replicas: tuple[ReplicaKey, ...]
    eligible_count: int
    replica_sd: float | None
    confidence_interval: tuple[float, float] | None
    confidence_level: float | None
    interval_method: str | None
    uncertainty_status: str
    screening_status: str
    design: str | None
    seed: int | None
    block_lengths: tuple[int, ...]
    coverage_receipts: tuple[str, ...]
    scientific_evidence_receipts: tuple[str, ...]
    p_value: float | None = None
    q_value: float | None = None
    bootstrap_draws: int = 0
    effective_observations: tuple[float | None, ...] = ()
    dependence_method: str | None = None
    sample_windows_ps: tuple[tuple[float, float] | None, ...] = ()
    small_replica_warning: bool = False
    circular_period: float | None = None  # CI bounds are signed offsets from the point.
    # Draw recipe of a supported interval (RESAMPLING_ALGORITHM); None without draws.
    resampling_algorithm: str | None = None
    diffusion_fit: DiffusionFit | None = None
    episode_support: EpisodeSupport | None = None
    conditional_support: ConditionalSupport | None = None
    pair_features: tuple[tuple[MeasurementKey, GroupKey], tuple[MeasurementKey, GroupKey]] | None = None


@dataclass(frozen=True)
class SystemDefinition:
    """Configured scientific identity of one independent system.

    ``composition`` names each molecular species with its count. ``chemistry``
    and ``condition`` are explicit immutable identifiers of force field,
    chemistry and experimental conditions. Every replica of one system must
    carry an equal definition, and a bound molecular population must agree
    with the declared composition.
    """

    composition: tuple[tuple[str, int], ...]
    chemistry: str
    condition: str

    def __post_init__(self):
        composition = tuple(sorted(self.composition))
        if (not composition or len(dict(composition)) != len(composition)
                or any(type(name) is not str or not name or type(n) is not int or n <= 0
                       for name, n in composition)
                or any(type(text) is not str or not text.strip() for text in (self.chemistry, self.condition))):
            raise ValueError("A system definition needs positive species counts, chemistry and condition")
        object.__setattr__(self, "composition", composition)


@dataclass(frozen=True)
class ReplicaSource:
    """One replica's published evidence, its local binding receipt and its system.

    Correspondence across replicas uses the canonical group identities the
    producers publish (``chain:RESNAME:resid`` residues, molecular species), so
    no caller-supplied mapping between topology-local labels is accepted.
    """

    root: Path
    binding: EvidenceBinding
    system: SystemDefinition


@dataclass(frozen=True)
class InferencePolicy:
    """Scalar temporal inference policy in sample frames and physical ps."""

    seed: int = 0
    draws: int = 2000
    window_ps: tuple[float, float] | None = None
    block_frames: int | None = None
    min_effective: int = 20
    min_blocks: int = 10
