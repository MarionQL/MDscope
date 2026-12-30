"""Dependency-free saved-statistics records, sources, support receipts and inference policy."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Literal, TYPE_CHECKING

if TYPE_CHECKING:
    from pathlib import Path

    from .measurements import MeasurementKey
    from .outputs import EvidenceBinding, GroupKey, ObservationState, PhysicalWindow, ReplicaKey

# Recorded resampling recipe: coordinate-keyed Philox draws (statistics.common.draw_key).
# Version 2 of the recipe keys replicas by (system, replica) and systems by their
# topology-derived census (#406); the draw algorithm itself is unchanged. Statistics
# manifest version 4 records it. Earlier generations (versions 2 and 3, three-part
# replica keys) remain verifiable archives but are never read as current inputs.
# Version 3 keys a system's draws by its own replicas and window alone, so no other system changes them; a
# contrast's window is the one its two systems share. Statistics manifest version 5 records it, with the
# distinct physical windows of each range's records (``windows``) in place of one shared window.
RESAMPLING_ALGORITHM = "coordinate_keyed_philox_v3"
STATISTICS_VERSION = 5
# The screening statuses of records that carry no pair occupancy screen: all a scalar forest draws.
SCREEN_FREE = frozenset({"not_applicable", "unscreened"})
ADAPTIVE_DRAW_CAP = 10_000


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
class BootstrapPrecision:
    """Conditional Monte Carlo precision of an adaptively sampled interval."""

    algorithm: str
    status: Literal["converged", "cap_reached", "unsupported"]
    draws: int
    cap: int
    tolerance: float | None = None
    endpoint_errors: tuple[float, float] | None = None


@dataclass(frozen=True)
class StatisticalRecord:
    """Exact saved numerical record exchanged with reporting, independent of layout."""

    measurement: MeasurementKey
    group: GroupKey
    metric_coordinate: tuple[float | str, ...]
    units: str
    window: PhysicalWindow
    record_kind: Literal["replica", "system", "contrast"]
    system: str
    replica: ReplicaKey | None
    reference_system: str | None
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
    bootstrap_precision: BootstrapPrecision | None = None


@dataclass(frozen=True)
class SystemDefinition:
    """Topology-derived molecular identity shared by every replica of one system (#406).

    ``census`` holds ``(species, count, signature)`` for every configured
    population, zero counts included: the number of bonded molecules its
    anchors bind and the digest of that molecule type (``None`` when absent).
    ``attributes`` names the per-atom topology attributes the signatures
    record. Both come from topology binding (``core.census``), never from
    declared values. Every replica of one system must carry an equal
    definition; solvent and other unconfigured molecules may differ.
    """

    census: tuple[tuple[str, int | None, str | None], ...]
    attributes: tuple[str, ...]

    def __post_init__(self):
        census = tuple(sorted(tuple(entry) for entry in self.census))
        if (len({name for name, _, _ in census}) != len(census)
                or any(type(name) is not str or not name
                       or not (n is None or type(n) is int and n >= 0)
                       or (signature is None) != (n == 0)
                       or signature is not None and (type(signature) is not str or len(signature) != 64)
                       for name, n, signature in census)
                or any(type(name) is not str or not name for name in self.attributes)):
            raise ValueError("A system definition needs a molecular census of unique species with nonnegative "
                             "counts (or none, for a replica-specific population) and a signature for every "
                             "present species")
        object.__setattr__(self, "census", census)
        object.__setattr__(self, "attributes", tuple(sorted(self.attributes)))

    @classmethod
    def from_census(cls, census):
        """The definition of a ``core.census.system_census`` (or ``population_census``) result or saved receipt."""
        return cls(tuple((name, entry["count"], entry["signature"]) for name, entry in census["species"].items()),
                   tuple(census["attributes"]))

    def counts(self):
        """``{species: count}`` of every configured population; ``None`` for a replica-specific one."""
        return {name: n for name, n, _ in self.census}

    def replica_specific(self):
        """The populations whose count is each replica's own."""
        return frozenset(name for name, n, _ in self.census if n is None)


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
    # Content identity of the fit reference a fitted measurement was aligned to
    # (the evidence manifest's ``fit_reference_id``); None for unfitted evidence.
    fit_reference_id: str | None = None


@dataclass(frozen=True)
class InferencePolicy:
    """Scalar temporal inference policy in sample frames and physical ps."""

    seed: int = 0
    draws: int | None = 2000
    window_ps: tuple[float, float] | None = None
    block_frames: int | None = None
    min_effective: int = 20
    min_blocks: int = 10

    @property
    def draw_budget(self):
        return ADAPTIVE_DRAW_CAP if self.draws is None else self.draws
