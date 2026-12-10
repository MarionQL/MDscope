"""Derived reducers over saved framewise evidence: episodes, survival, RMST, conditional means, correlations.

These kernels never read a trajectory or saved files. ``statistics/derived``
projects committed evidence, validates its identity and matching, and calls
them once per replica and group (and again inside temporal or replica draws).

Episodes (estimators 46–47) follow pinned scientific requirements §4 "Sampled episodes and
survival" with the observed-span convention (a one-frame episode has zero
span); on a validated regular grid a span is the canonical duration of its
whole sampled-interval count. Kaplan–Meier adapts ``observables/solvation_postprocess.py::kaplan_meier``
and the span adapts ``core/residence.py::sampled_episode_durations`` at
reference revision 3d98d426. State-conditioned means (48) adapt the in-state
mean of ``mechanisms/state_outcomes.py::SDC4StateOutcomes.add`` and
correlations (49) ``statistics/residue_correlations.py::correlate_replica``.
"""

from dataclasses import dataclass, replace
from math import isfinite
from typing import Literal

import numpy as np
from numpy.typing import NDArray
from scipy.stats import rankdata

from ..contracts.measurements import GapPolicy
from ..contracts.outputs import EvidenceBatch, FrameGrid, GroupKey, ObservationState


@dataclass(frozen=True, eq=False)
class EpisodeTable:
    """Episodes of one persistent event identity within one replica.

    Indices address the supplied sample grid. ``duration_ps`` is the observed
    span ``t[last] − t[first]``; on a validated regular grid (``cadence_ps``)
    it is the canonical sampled duration of ``last − first`` intervals (see
    ``canonical_durations``), while ``onset_ps`` keeps the observed timestamps
    as provenance. ``onset_observed`` is true only when the
    sample before the first detection is a confirmed absence in the same
    window; ``censored`` marks onset episodes whose end was not confirmed (the
    end of coverage, or unknown coverage before a confirmed absence longer
    than the gap tolerance). Only onset-observed episodes enter a risk set.
    """

    group: GroupKey
    first: NDArray[np.int64]
    last: NDArray[np.int64]
    onset_ps: NDArray[np.float64]
    duration_ps: NDArray[np.float64]
    onset_observed: NDArray[np.bool_]
    censored: NDArray[np.bool_]
    gap_policy: GapPolicy
    evidence_receipt: str
    cadence_ps: float | None = None

    @property
    def at_risk(self):
        """Onset-observed durations and right-censor flags, the Kaplan–Meier input."""
        keep = self.onset_observed
        return self.duration_ps[keep], self.censored[keep]


# Relative tolerance of one regular physical sampling interval, per sample step and between
# compared histories. Canonical durations carry 12 significant digits, far below it.
REGULAR_RTOL = 1e-6


def canonical_durations(counts, cadence_ps: float) -> NDArray[np.float64]:
    """Canonical physical durations of whole sampled-interval counts on a regular grid.

    ``k`` intervals of the validated cadence last ``k·Δ`` written to 12
    significant digits: one value per count, whatever the time origin or the
    floating-point differences of the observed timestamps, so nominally equal
    spans tie and compare exactly with decimal tolerances and horizons.
    """
    counts = np.asarray(counts, dtype=np.int64)
    distinct, inverse = np.unique(counts, return_inverse=True)
    values = np.array([float(f"{k * cadence_ps:.12g}") for k in distinct.tolist()], dtype=float)
    return values[inverse].reshape(counts.shape)


def regular_cadence(time_ps, reference_ps: float | None = None) -> float | None:
    """The canonical regular sampling interval of strictly increasing sample times.

    Every step must match the mean step within ``REGULAR_RTOL``; the mean is
    written canonically. With ``reference_ps`` (the cadence of the compared
    histories) the cadence must match it and the reference is returned, so
    compared histories share one canonical duration identity. Fewer than two
    samples define no interval and return the reference. A missing interval
    or irregular sampling is refused, never bridged.
    """
    times = np.asarray(time_ps, dtype=float)
    if len(times) < 2:
        return reference_ps
    mean = (times[-1] - times[0]) / (len(times) - 1)
    if not np.allclose(np.diff(times), mean, rtol=REGULAR_RTOL, atol=1e-9):
        raise ValueError("Sample times are not sampled at one regular physical interval; missing or irregular "
                         "sampling intervals are neither bridged nor compared")
    cadence = float(canonical_durations(1, mean))
    if reference_ps is None:
        return cadence
    if not np.isclose(cadence, reference_ps, rtol=REGULAR_RTOL, atol=0):
        raise ValueError(f"Compared histories have different sampling intervals ({reference_ps} and {cadence} ps); "
                         "durations are not comparable")
    return reference_ps


def _event_codes(events: EvidenceBatch, grid: FrameGrid):
    """Per-sample code: 1 detected, 0 confirmed absence, -1 unknown coverage."""
    if (events.values.ndim < 1 or events.state.ndim != 2 or events.state.shape[1] != 1
            or len(events.groups) != 1 or events.sparse_indices is not None):
        raise ValueError("Episode extraction takes one dense event column of one identity")
    if (len(grid.ordinals) != len(events.state) or not np.array_equal(grid.ordinals, events.grid.ordinals)
            or not np.array_equal(grid.time_ps, events.grid.time_ps)):
        raise ValueError("Episode events and their sample grid differ")
    times = np.asarray(grid.time_ps, dtype=float)
    if not np.isfinite(times).all() or np.any(np.diff(times) <= 0):
        raise ValueError("Sampled episode times must be finite and increase strictly")
    observed = (events.state[:, 0] == ObservationState.OBSERVED) & np.asarray(grid.valid, bool)
    values = np.ma.getdata(events.values).reshape(len(times), -1)[:, 0]
    if np.any(observed & ~np.isin(values, (0, 1))):
        raise ValueError("Episode events need a binary presence on observed samples")
    return times, np.where(observed, (values == 1).astype(np.int8), np.int8(-1))


def extract_episodes(events: EvidenceBatch, grid: FrameGrid, *, gap_policy: GapPolicy,
                     cadence_ps: float | None = None) -> EpisodeTable:
    """Sampled episodes of one event identity, with explicit onset and censoring.

    ``events`` is one dense column (one group) of binary presence with its
    per-sample observation state; ``grid`` is its sample grid. Detected
    samples join when no unknown sample lies between them and either they
    are adjacent or ``t[next] − t[previous] ≤ gap_ps``. An episode ends as an
    event when a confirmed absence outlasts the tolerance (or the next
    detection lies beyond it); unknown coverage or the end of the window
    before that censors it at the last detection.

    With ``cadence_ps`` the grid must be regular at that cadence
    (``regular_cadence``) and every elapsed time (gaps, absences and spans)
    is the canonical duration of its interval count, so physically equal
    sampled interruptions and spans compare and tie identically. Without it
    the observed time differences are used as they are.
    """
    times, code = _event_codes(events, grid)
    n = len(code)
    if cadence_ps is None:
        def elapsed(start, stop):
            return times[stop] - times[start]
    else:
        cadence_ps = regular_cadence(times, cadence_ps)

        def elapsed(start, stop):
            return canonical_durations(np.asarray(stop) - np.asarray(start), cadence_ps)
    detected = np.flatnonzero(code == 1)
    unknown_before = np.cumsum(code == -1)
    if detected.size:
        joined = ((unknown_before[detected[1:]] == unknown_before[detected[:-1]])
                  & ((np.diff(detected) == 1) | (elapsed(detected[:-1], detected[1:]) <= gap_policy.gap_ps)))
        starts = np.r_[True, ~joined]
        first, last = detected[starts], detected[np.r_[~joined, True]]
    else:
        first = last = np.empty(0, dtype=np.int64)
    onset = (first > 0) & (code[np.maximum(first - 1, 0)] == 0)
    # Index of the first sample after each end that is not a confirmed absence (n at the end).
    other = np.flatnonzero(code != 0)
    following = other[np.minimum(np.searchsorted(other, last, side="right"), len(other) - 1)] if other.size else last
    following = np.where(following > last, following, n)
    absent = following > last + 1
    detected_next = (following < n) & (code[np.minimum(following, n - 1)] == 1)
    outlasted = absent & (elapsed(last, np.maximum(following - 1, 0)) > gap_policy.gap_ps)
    completed = absent & (detected_next | outlasted)
    return EpisodeTable(events.groups[0], first.astype(np.int64), last.astype(np.int64), times[first],
                        elapsed(first, last).astype(float), onset, ~completed, gap_policy,
                        events.binding.bound_scientific_id, cadence_ps)


@dataclass(frozen=True, eq=False)
class SurvivalCurve:
    """Kaplan–Meier step curve of one replica and its support.

    ``knots`` are the distinct onset-observed durations, with the number at
    risk immediately before each, completed episodes and censored episodes
    there. ``survival`` is right-continuous on the knots: these are the exact
    steps. The curve is supported through ``supported_through_ps``: the
    largest observed duration, or every duration once survival reaches zero.
    ``duration_ps`` is an evaluation grid with ``values`` (NaN beyond
    support), and the risk, cumulative event and cumulative censor counts at
    each grid duration; ``evaluate`` evaluates other durations exactly.
    """

    knots: NDArray[np.float64]
    at_risk: NDArray[np.int64]
    events: NDArray[np.int64]
    censored: NDArray[np.int64]
    survival: NDArray[np.float64]
    reaches_zero: bool
    duration_ps: NDArray[np.float64]
    values: NDArray[np.float64]
    risk_at: NDArray[np.int64]
    events_through: NDArray[np.int64]
    censored_through: NDArray[np.int64]

    @property
    def supported_through_ps(self) -> float:
        return np.inf if self.reaches_zero else float(self.knots[-1]) if self.knots.size else -np.inf

    def supports(self, horizon_ps: float) -> bool:
        return bool(self.knots.size) and horizon_ps <= self.supported_through_ps

    def evaluate(self, duration_ps: NDArray[np.float64]) -> "SurvivalCurve":
        """The same steps evaluated on another increasing grid of nonnegative durations."""
        grid = np.asarray(duration_ps, dtype=float)
        if grid.ndim != 1 or not np.isfinite(grid).all() or np.any(grid < 0) or np.any(np.diff(grid) <= 0):
            raise ValueError("Survival durations are an increasing grid of finite nonnegative ps")
        knots = self.knots
        # Index of the last knot at or below each grid duration (-1 before the first knot).
        position = np.searchsorted(knots, grid, side="right") - 1
        values = np.where(position >= 0, self.survival[np.maximum(position, 0)] if knots.size else 1., 1.)
        supported = grid <= self.supported_through_ps
        events_through = np.r_[0, np.cumsum(self.events)][position + 1]
        censored_through = np.r_[0, np.cumsum(self.censored)][position + 1]
        # Episodes at risk at d: those lasting at least d, the risk set of the first knot at or above d.
        risk_at = np.r_[self.at_risk, 0][np.searchsorted(knots, grid, side="left")]
        return replace(self, duration_ps=grid, values=np.where(supported, values, np.nan),
                       risk_at=risk_at.astype(np.int64), events_through=events_through.astype(np.int64),
                       censored_through=censored_through.astype(np.int64))

    def restricted(self, horizon_ps: float) -> "SurvivalCurve":
        """The same curve kept for [0, horizon]: every step through the horizon and the first step beyond it.

        Evaluations up to the horizon, its support and the restricted mean are
        unchanged; later knots are released.
        """
        keep = int(np.searchsorted(self.knots, horizon_ps, side="right")) + 1
        return replace(self, **{name: getattr(self, name)[:keep].copy()
                                for name in ("knots", "at_risk", "events", "censored", "survival")})


def survival_curve(episodes: EpisodeTable, duration_ps: NDArray[np.float64]) -> SurvivalCurve:
    """Onset-defined Kaplan–Meier survival with tied failures against the pre-time risk set.

    S(t) = Π_{u ≤ t} (1 − d_u/n_u): n_u counts every onset-observed episode
    whose duration is at least u, so episodes censored at u stay at risk for
    failures at u and leave afterwards. Completed zero-span (one-frame)
    episodes are failures at 0. No episode, interpolation or tail is invented.
    """
    durations, censored = episodes.at_risk
    knots, inverse = np.unique(durations, return_inverse=True)
    total = np.bincount(inverse, minlength=len(knots)).astype(np.int64)
    lost = np.bincount(inverse, weights=censored, minlength=len(knots)).astype(np.int64)
    events = total - lost
    at_risk = np.cumsum(total[::-1])[::-1]
    survival = np.cumprod(1. - events / at_risk) if knots.size else np.empty(0)
    reaches_zero = bool(survival.size and survival[-1] == 0)
    empty = np.empty(0)
    curve = SurvivalCurve(knots, at_risk, events, lost, survival, reaches_zero, empty, empty,
                          empty.astype(np.int64), empty.astype(np.int64), empty.astype(np.int64))
    return curve.evaluate(duration_ps)


def restricted_mean(curve: SurvivalCurve, horizon_ps: float) -> float | None:
    """Exact integral of the supported step curve from 0 to ``horizon_ps``; None when unsupported.

    The finite sum over intervals between consecutive knots uses the
    survival in force on each interval; nothing is extrapolated beyond the
    curve's support.
    """
    if type(horizon_ps) not in (int, float) or not isfinite(horizon_ps) or horizon_ps <= 0:
        raise ValueError("A restriction horizon is a positive finite physical time in ps")
    if not curve.supports(horizon_ps):
        return None
    inner = (curve.knots > 0) & (curve.knots < horizon_ps)
    # Survival in force on [edge_i, edge_{i+1}): right-continuous, so a knot at zero already applies.
    start = curve.survival[0] if curve.knots[0] == 0 else 1.
    edges = np.r_[0., curve.knots[inner], horizon_ps]
    return float(np.dot(np.r_[start, curve.survival[inner]], np.diff(edges)))


def _validity(valid, n):
    valid = np.asarray(valid)
    if valid.dtype != np.bool_ or valid.shape not in ((n,), (n, 2)):
        raise ValueError("Validity is a boolean mask per sample, or per sample for (label, outcome)")
    return (valid, valid) if valid.ndim == 1 else (valid[:, 0], valid[:, 1])


def state_conditioned_mean(states: NDArray[np.int64], values: NDArray[np.float64],
                           valid: NDArray[np.bool_], state: int) -> tuple[float | None, float | None]:
    """Mean outcome over jointly valid samples in ``state`` and the separate state occupancy.

    ``valid`` is one joint mask, or columns (label valid, outcome valid).
    Occupancy is the fraction of valid-label samples assigned to ``state``;
    the conditional mean averages the outcome over samples that are valid
    for both and in ``state``. Either is None without support: an absent
    state has no conditional mean, not zero.
    """
    states, values = np.asarray(states), np.asarray(values, dtype=float)
    if states.ndim != 1 or values.shape != states.shape or states.dtype.kind not in "iub":
        raise ValueError("State labels and outcomes need one aligned integer label and value per sample")
    labelled, measured = _validity(valid, len(states))
    if np.any(measured & ~np.isfinite(values)):
        raise ValueError("A valid outcome must be finite")
    inside = labelled & (states == state)
    joint = inside & measured
    occupancy = float(inside.sum() / labelled.sum()) if labelled.any() else None
    return (float(values[joint].mean()) if joint.any() else None), occupancy


def paired_correlation(x: NDArray[np.float64], y: NDArray[np.float64],
                       valid: NDArray[np.bool_], *, method: Literal["pearson", "spearman"]) -> float | None:
    """Raw Pearson or average-rank Spearman coefficient of jointly valid matched samples.

    Spearman ranks the selected samples themselves (ties take their average
    rank), so a resample is re-ranked. A constant variable or fewer than two
    pairs has no coefficient (None).
    """
    if method not in ("pearson", "spearman"):
        raise ValueError("Correlation method must be pearson or spearman")
    x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
    if x.ndim != 1 or x.shape != y.shape:
        raise ValueError("Correlated observables need one aligned value per matched sample")
    joint, both = _validity(valid, len(x))
    joint = joint & both
    if np.any(joint & ~(np.isfinite(x) & np.isfinite(y))):
        raise ValueError("Jointly valid correlated observables must be finite")
    a, b = x[joint], y[joint]
    if len(a) < 2:
        return None
    if method == "spearman":
        a, b = rankdata(a), rankdata(b)
    a, b = a - a.mean(), b - b.mean()
    scale = np.sqrt(np.dot(a, a) * np.dot(b, b))
    if scale == 0 or np.ptp(x[joint]) == 0 or np.ptp(y[joint]) == 0:
        return None
    return float(np.clip(np.dot(a, b) / scale, -1., 1.))
