"""Saved-only inference of derived reducers over their exact parents' committed evidence.

Episodes, survival and RMST (#355) and state-conditioned means and paired
correlations (#368) share one projection of a parent group's framewise role
column on its system's physical window, validated against the parent's
admitted manifest. No trajectory is opened and no derived evidence is
persisted: the parents' framewise evidence already retains event identity,
coverage and matched observations (pinned scientific requirements §6).

The uncertainty methods stay distinct. Survival curves and RMST resample
replica clusters of supported curves (never episodes) on a fixed membership
and duration grid. Conditional means, occupancy and correlations reuse
``infer_scalar``: within each replica they resample matched frame rows in
moving temporal blocks and recompute the nonlinear statistic per draw.
"""

from dataclasses import asdict, replace
import json

import numpy as np
from scipy.stats import rankdata

from ..errors import needs
from ..analyses.derived import (REGULAR_RTOL, extract_episodes, paired_correlation, regular_cadence,
                                restricted_mean, survival_curve)
from ..contracts.measurements import (CONTACT_OBSERVABLES, DSSP_STATES, EVENT_ROLES, SINGLE_ROLE_OBSERVABLES,
                                      STATE_ROLES, GapPolicy, estimator_definition,
                                      residence_refusal)
from ..contracts.outputs import EvidenceBatch, FrameGrid, ObservationState
from ..contracts.statistics import (RESAMPLING_ALGORITHM, ConditionalSupport, EpisodeSupport, InferencePolicy,
                                    StatisticalRecord, SurvivalStep)
from ..core.evidence_io import iter_evidence
from .common import (covered_contrasts, admit_manifest_metadata, admit_replicas, check_contrasts, compatible_contrasts,
                     contrast_record_bytes,
                     draw_key, draw_rng,
                     interval, ratio_linearization, ratio_of_sums, system_identity, system_windows,
                     validate_policy)
from .pairwise import (FRAME_TERMS, KEY_BYTES, RECORD_BYTES, frame_terms, group_inventory, pair_shaped,
                       presence_occupancy, screen_occupancies)
from .scalar import direct_contrasts, infer_scalar, pair_window
from .selection import SCREEN_THRESHOLD
from .surface import surface_group_chemistry

OBSERVED = ObservationState.OBSERVED
ABSENT = ObservationState.ABSENT_POPULATION
MISSING = ObservationState.MISSING_OBSERVATION
INVALID = ObservationState.INVALID_DENOMINATOR
EPISODE_ESTIMATORS = ("restricted_mean_episode_duration", "event_survival_function")
PAIRED_ESTIMATORS = ("state_conditioned_mean", "correlations")
# Bytes per sampled frame of one replica's projected column: grid ordinals,
# source indices, times and validity, state and values (34), and the
# matched-row scratch derived from it.
COLUMN_FRAME_BYTES = 96
# Bytes per sampled frame of one replica's episode history while its curve is built: the
# projected column, the extraction scratch (codes, coverage counts, detected positions,
# joins and ends), its episode table and the unrestricted Kaplan–Meier arrays (measured
# at 75–105 bytes, the most for alternating presence, one episode per two frames).
EPISODE_FRAME_BYTES = 160
# A retained horizon-restricted Kaplan–Meier knot (knot, risk, event, censor and survival
# arrays, and the union scratch), and one saved `SurvivalStep` (measured at 200 bytes).
KNOT_BYTES, STEP_BYTES = 48, 256


def _knot_bound(samples, horizon, cadence):
    """Most knots a replica's horizon-restricted curve keeps.

    Canonical regular-grid durations take one value per interval count: 0 to
    ⌊τ/Δ⌋ intervals and the first step beyond the horizon. A curve never has
    more knots than onset-observed episodes, each preceded by a confirmed
    absence (at most one per two samples).
    """
    bound = (samples + 1) // 2
    if cadence:
        bound = min(bound, int(horizon / cadence * (1 + 10 * REGULAR_RTOL)) + 2)
    return bound


def _manifest_knot_bound(manifest, horizon):
    """The pre-decode knot bound from a manifest's sample count and mean physical spacing."""
    samples = manifest.frames.stop - manifest.frames.start
    spacing = (manifest.window.stop_ps - manifest.window.start_ps) / (samples - 1) if samples > 1 else 0.
    return _knot_bound(samples, horizon, spacing)


def _episode_charge(manifests, metadata, systems, policy, grid_points, survival, knots, *, contrast_bytes=0):
    """Bytes beyond the decoder lease, from dimensions alone: no grid or array is built first.

    One identity is live at a time: its replica curves, their evaluation at
    every coordinate and its records. ``knots`` bounds each replica's
    retained horizon-restricted knots; ``contrast_bytes`` is the contrast
    records held at once (``common.contrast_record_bytes``).
    """
    replicas, total = len(manifests), sum(knots.values())
    largest = max(sum(1 for r in manifests if r[0] == system) for system in systems)
    coordinates = 2 + grid_points + total if survival else 1
    return (EPISODE_FRAME_BYTES * max(m.frames.stop - m.frames.start for m in manifests.values())
            + KNOT_BYTES * total                                   # retained horizon-restricted curves
            # Evaluated curves (values, risk, events and censors per replica), the coordinates,
            # the knot union, grid snapping and evaluation scratch.
            + 8 * coordinates * (4 * replicas + 8)
            + (0 if survival else (2 * STEP_BYTES + 32 * replicas) * total)  # RMST steps and mean-curve scratch
            # Cluster index tables, and one coordinate's resampled values, every system's means
            # (shared by all contrasts) and one contrast's draws.
            + 8 * policy.draws * (replicas + 2 * largest + 6 + len(systems))
            + RECORD_BYTES * (replicas + len(systems)) + contrast_bytes + metadata)


def _criterion(request):
    return {name: json.loads(value) for name, value in request.criterion_values}


def _criterion_text(request, name, default="null"):
    return dict(request.criterion_values).get(name, default)


def _exact(request, parents, estimators):
    if (request.key.estimator_id not in estimators
            or tuple(dict.fromkeys(parent.key for parent in parents)) != request.dependencies):
        raise ValueError(f"{request.key.estimator_id} inference requires its exact configured saved parents")
    if any(item.key.scientific_id != item.scientific_fingerprint() for item in (request, *parents)):
        raise ValueError("Stale derived or parent request identity")


def _column(manifest, root, window, group, roles, budget):
    """One group's role columns on the window-projected samples of one replica.

    Returns the sample grid, the shared per-sample state and each role's
    values (masked cells filled with zero), or ``None`` when the replica
    publishes no such group (an absent population). A replica without a
    sampled frame in the window is refused, as in pair inference.
    """
    if not any(stream.group == group for stream in manifest.streams):
        return None
    n = manifest.frames.stop - manifest.frames.start
    ordinals, sources = np.empty(n, np.int64), np.empty(n, np.int64)
    times, valid, state = np.empty(n), np.empty(n, bool), np.empty(n, np.uint8)
    values = {role: np.empty(n) for role in roles}
    used, stop = {}, 0
    for batch in iter_evidence(manifest, root, replica=manifest.replica, key=manifest.binding.key, window=window,
                               groups=(group,), roles=roles, budget_bytes=budget):
        start = used.get(batch.role, 0)
        stop = used[batch.role] = start + len(batch.grid.ordinals)
        ordinals[start:stop], sources[start:stop] = batch.grid.ordinals, batch.grid.source_indices
        times[start:stop], valid[start:stop] = batch.grid.time_ps, batch.grid.valid
        state[start:stop] = batch.state.reshape(len(batch.state), -1)[:, 0]
        values[batch.role][start:stop] = batch.values.reshape(len(batch.values), -1)[:, 0].filled(0)
        # Release this read lease before the next stripe is decoded.
        del batch
    if not stop:
        raise EmptyWindow(f"Replica {manifest.replica} has no sampled frame in the inference window "
                         f"[{window.start_ps}, {window.stop_ps}] ps")
    grid = FrameGrid(manifest.replica, ordinals[:stop], sources[:stop], times[:stop], valid[:stop],
                     manifest.source_id, manifest.coordinate_role, manifest.box_provenance, manifest.fit_reference_id)
    return grid, state[:stop], {role: column[:stop] for role, column in values.items()}


def _window(times):
    return (float(times[0]), float(times[-1])) if len(times) else None


def _record(request, group, coordinate, units, window, kind, system, replica, value, status, expected,
            contributing, support_count, coverage, receipts, screening, policy, replica_sd=None, **fields):
    return StatisticalRecord(
        request.key, group, coordinate, units, window, kind, system, replica, None, value, status, expected,
        contributing, support_count, replica_sd, None, None, None, "unsupported", screening, None, policy.seed, (),
        coverage, receipts, **fields)


def _with_interval(record, draws, policy, method):
    if record.value is None or not np.isfinite(draws).all():
        return record
    bounds = interval(draws)
    return replace(record, confidence_interval=bounds, confidence_level=.95, interval_method=method,
                   uncertainty_status="supported", bootstrap_draws=policy.draws,
                   resampling_algorithm=RESAMPLING_ALGORITHM)


# ---------------------------------------------------------------- episodes (#355)

def _sampling_interval(replica, times, reference):
    """The canonical regular sampling interval shared by compared episode histories (``regular_cadence``).

    A missing trajectory interval would join the detections around it, so an
    irregular history is refused rather than bridged.
    """
    try:
        return regular_cadence(times, reference)
    except ValueError as error:
        raise ValueError(f"The episode history of {replica}: {error}") from None


def _replica_curve(binding, column, role, gap, horizon, interval):
    """Episode counts, Kaplan–Meier curve and support of one replica."""
    base = {"gap_ps": gap.gap_ps, "convention": gap.convention, "horizon_ps": horizon,
            "sampling_interval_ps": interval}
    if column is None:
        return None, EpisodeSupport(**base, status="absent_population"), None
    samples, state, values = column
    if np.all(state == ABSENT):
        return None, EpisodeSupport(**base, status="absent_population"), None
    if not np.any((state == OBSERVED) & samples.valid):
        return None, EpisodeSupport(**base, status="no_observed_samples"), None
    events = EvidenceBatch(binding, samples, role, "indicator", ("event",), values[role][:, None], state[:, None],
                           (state == OBSERVED)[:, None])
    table = extract_episodes(events, samples, gap_policy=gap, cadence_ps=interval)
    curve = survival_curve(table, np.zeros(1))
    onset = table.onset_observed
    counts = dict(episodes=int(onset.sum()), completed=int((onset & ~table.censored).sum()),
                  censored=int((onset & table.censored).sum()), unobserved_onset=int((~onset).sum()))
    if not counts["episodes"]:
        return None, EpisodeSupport(**base, status="empty_risk_set", **counts), None
    through = None if curve.reaches_zero else float(curve.knots[-1])
    status = "supported" if curve.supports(horizon) else "horizon_unsupported"
    return curve, EpisodeSupport(**base, status=status, supported_through_ps=through,
                                 reaches_zero=curve.reaches_zero, **counts), counts["episodes"]


def _replica_status(support):
    """State of a replica value that is undefined at one coordinate.

    Beyond a replica's own support, or at an unsupported horizon, the value is
    unobserved (missing), never imputed. An observed identity without any
    onset-observed episode has an empty risk set (invalid denominator).
    """
    return {"absent_population": ABSENT, "empty_risk_set": INVALID}.get(support.status, MISSING)


def _durations(curves, horizon, step):
    """Survival coordinates: 0, every replica step inside (0, horizon), the horizon and an optional grid.

    These are the exact steps of every replica, system and contrast curve, so
    the records are the right-continuous step functions themselves. A grid
    point within rounding of a step takes the step's exact duration.
    """
    knots = np.unique(np.concatenate([np.zeros(1), *(c.knots[(c.knots > 0) & (c.knots < horizon)]
                                                     for c in curves if c is not None), [horizon]]))
    if step is None:
        return knots
    grid = np.arange(round(horizon / step) + 1) * step
    grid[-1] = horizon
    position = np.searchsorted(knots, grid)
    above, below = knots[np.minimum(position, len(knots) - 1)], knots[np.maximum(position - 1, 0)]
    tolerance = 1e-9 * max(horizon, 1.)
    snapped = np.where(np.abs(above - grid) <= tolerance, above,
                       np.where(np.abs(below - grid) <= tolerance, below, grid))
    return np.unique(np.r_[knots, snapped])


def _steps(curve, horizon):
    """A replica curve's exact steps through the horizon."""
    keep = curve.knots <= horizon
    return tuple(SurvivalStep(float(k), int(n), int(d), int(c), float(v)) for k, n, d, c, v in zip(
        curve.knots[keep], curve.at_risk[keep], curve.events[keep], curve.censored[keep], curve.survival[keep]))


def _mean_steps(curves, horizon):
    """Exact steps of the equal-replica mean of supported curves, with summed risk and counts."""
    knots = np.unique(np.concatenate([c.knots[c.knots <= horizon] for c in curves]))
    evaluated = [c.evaluate(knots) for c in curves]
    at_risk = np.sum([e.risk_at for e in evaluated], axis=0)
    completed = np.sum([np.diff(np.r_[0, e.events_through]) for e in evaluated], axis=0)
    censored = np.sum([np.diff(np.r_[0, e.censored_through]) for e in evaluated], axis=0)
    survival = np.mean([e.values for e in evaluated], axis=0)
    return tuple(SurvivalStep(float(k), int(n), int(d), int(c), float(v))
                 for k, n, d, c, v in zip(knots, at_risk, completed, censored, survival))


def infer_episodes(request, parent, sources, policy=InferencePolicy(), *, contrasts=(),
                   threshold=SCREEN_THRESHOLD, budget_bytes=64 << 20, incompatible=None):
    """Yield replica, equal-replica system and direct contrast RMST or survival records per event identity.

    ``parent`` is the exact configured event producer the request depends
    on and ``sources`` maps each replica to its ``ReplicaSource``. Episodes
    are extracted per replica and identity on its system's own window
    (``common.system_windows``); every history of a system shares one
    regular sampling interval. A contrast re-extracts both systems' episodes
    on the window they share and needs their intervals to agree; a pair
    without shared coverage or with different intervals is passed to
    ``incompatible(pair, reason)``, or refused without a reporter. Replicas
    whose Kaplan–Meier support reaches the configured horizon form one fixed
    membership for every duration; their curves (and RMSTs) are averaged
    equally. A system's survival records sit at the exact steps of its own
    curves, a contrast's at the steps of both systems' curves (with an
    optional regular grid); RMST records keep their exact steps. A system
    interval needs every expected replica to support the horizon: it
    resamples those replica curves with replacement, and a contrast subtracts
    the two systems' draws on the same ordinal. A pair-shaped parent applies
    the exact 20% occupancy union screen, over every compared system, to the
    draws only; every point is kept.
    """
    _exact(request, (parent,), EPISODE_ESTIMATORS)
    # The admitted parent's fingerprinted criterion must define one physical pair per group.
    refusal = residence_refusal(parent.key.estimator_id, json.loads(_criterion_text(parent, "axis_kinds")))
    if refusal:
        raise ValueError(refusal)
    validate_policy(policy)
    criterion = _criterion(request)
    gap = GapPolicy(criterion["gap_ps"], criterion["convention"])
    horizon = float(criterion["horizon_ps"])
    survival = request.key.estimator_id == "event_survival_function"
    step = criterion.get("duration_step_ps") if survival else None
    role = EVENT_ROLES[parent.key.estimator_id]
    read_budget, available, metadata = admit_manifest_metadata("Episode", sources.values(), budget_bytes)
    manifests, systems = admit_replicas(parent, sources, budget_bytes=read_budget)
    contrasts = check_contrasts(contrasts, systems)
    # The rest holds the parent manifests, one replica's history and episode scratch, one
    # identity's replica curves restricted to the horizon and evaluated at every coordinate, the
    # cluster index tables, one coordinate's draws, records and steps. The optional grid is counted
    # (not built), so an oversized grid is refused before any allocation.
    grid_points = int(horizon / step) + 2 if step else 0
    knots = {r: _manifest_knot_bound(m, horizon) for r, m in manifests.items()}

    windows = system_windows(manifests, policy)
    contrasts = covered_contrasts(contrasts, windows, incompatible)
    members = {system: tuple(r for r in manifests if r[0] == system) for system in systems}
    pairs = tuple(dict.fromkeys(tuple(sorted(pair)) for pair in contrasts))

    def pair_bytes():
        # Every contrast unit of one identity is live for its coordinate sweep: their curves on the
        # pair window, evaluations and redrawn cluster tables are charged before any decode.
        total = 0
        for low, high in pairs:
            window = pair_window(windows[low], windows[high])
            total += _pair_charge([r for system in (low, high) for r in members[system]], window, windows, knots,
                                  [members[s] for s in (low, high) if window != windows[s]], policy, grid_points,
                                  survival)
        return total

    def admit():
        charge = _episode_charge(manifests, metadata, systems, policy, grid_points, survival, knots,
                                 contrast_bytes=contrast_record_bytes(contrasts)) + pair_bytes()
        if charge > available:
            raise ValueError(needs("Episode inference", charge, available) + "; run with more memory, lower the draw "
                             "count, shorten horizon_ps or coarsen duration_step_ps")

    admit()
    identity = (asdict(request.key), asdict(policy),
                [(r, m.scientific_id, asdict(systems[r[0]])) for r, m in manifests.items()])
    screened = pair_shaped(parent)
    units = estimator_definition(request.key.estimator_id).units

    def identity_records(group):
        """One identity's records. Its curves, evaluations and draws are this call's own and are
        released when it is exhausted, before the next identity is decoded."""
        built, cadences, occupancy, tables = {}, {}, {}, {}

        def build(replica, window):
            """One replica's horizon-restricted curve, support, count and span on ``window``."""
            if (replica, window) not in built:
                column = _column(manifests[replica], sources[replica].root, window, group, (role,), read_budget)
                if window == windows[replica[0]]:
                    occupancy[replica] = presence_occupancy(
                        (None, ABSENT, None) if column is None else (None, column[1], column[2]), role)
                span = _window(column[0].time_ps) if column is not None else None
                interval = None
                if column is not None:
                    # Every history of one system shares its sampling interval; other systems never
                    # constrain it, and a contrast needs its two systems' intervals to agree.
                    interval = cadences[replica[0]] = _sampling_interval(replica, column[0].time_ps,
                                                                         cadences.get(replica[0]))
                    # Its validated cadence bounds this history's knots exactly; charge it before the curve is built.
                    bound = _knot_bound(len(column[0].time_ps), horizon, interval)
                    if bound > knots[replica]:
                        knots[replica] = bound
                        admit()
                curve, support, count = _replica_curve(manifests[replica].binding, column, role, gap, horizon,
                                                       interval)
                del column
                if curve is not None:
                    curve = curve.restricted(horizon)
                    if len(curve.knots) > knots[replica]:
                        raise RuntimeError(f"{replica} kept more knots than its admitted bound")
                built[replica, window] = curve, support, count, span
            return built[replica, window]

        def durations_of(curves):
            return _durations(curves, horizon, step) if survival else np.array([horizon])

        def unit(system, window, durations):
            return _EpisodeUnit(system, members[system], window, durations, {r: build(r, window) for r in
                                                                              members[system]},
                                survival, horizon, policy, identity, group, draws_allowed, cadences.get(system),
                                tables)

        for replica in manifests:
            build(replica, windows[replica[0]])
        # The pair-shaped union screen is the one documented cross-system rule: a pair is retained
        # when any compared system reaches the occupancy threshold (docs/science/statistics.md).
        screen = screen_occupancies(manifests, occupancy, threshold) if screened else None
        screening = "not_applicable" if screen is None else screen.status
        draws_allowed = screen is None or screen.status == "qualified"
        own = {system: unit(system, windows[system],
                            durations_of(built[r, windows[system]][0] for r in members[system]))
               for system in systems}
        compared, refused = {}, {}
        for low, high in pairs:
            if low in cadences and high in cadences and not np.isclose(cadences[low], cadences[high],
                                                                       rtol=REGULAR_RTOL, atol=0):
                refused[low, high] = EPISODE_CADENCE
                continue
            window = pair_window(windows[low], windows[high])  # its unit is charged by admit()
            try:
                for system in (low, high):
                    for replica in members[system]:
                        build(replica, window)
            except EmptyWindow:
                # Overlapping windows on offset sample grids can leave a replica no sample in common.
                refused[low, high] = EPISODE_EMPTY
                continue
            durations = durations_of(built[r, window][0] for system in (low, high) for r in members[system])
            compared[low, high] = tuple(unit(system, window, durations) for system in (low, high))
        # Each unsupported comparison is reported as requested: in its order, once per requested order.
        for pair in contrasts:
            reason = refused.get(tuple(sorted(pair)))
            if reason is not None:
                if incompatible is None:
                    raise ValueError(f"{reason}: {pair[0]} and {pair[1]}")
                incompatible(pair, reason)
        kept = [pair for pair in contrasts if tuple(sorted(pair)) in compared]
        coordinates = np.unique(np.concatenate([item.durations for item in
                                                (*own.values(), *(u for both in compared.values() for u in both))]))
        for duration in coordinates:
            coordinate = (float(duration),) if survival else ()
            present = {system: item.index.get(float(duration)) for system, item in own.items()}
            for replica in manifests:
                index = present[replica[0]]
                if index is not None:
                    yield own[replica[0]].replica_record(request, replica, index, coordinate, units, manifests,
                                                         screening)
            for system, item in own.items():
                if present[system] is not None:
                    yield item.system_record(request, present[system], coordinate, units, manifests, screening)[0]

            def canonical(low, high, duration=float(duration), coordinate=coordinate):
                left_unit, right_unit = compared[low, high]
                index = left_unit.index[duration]
                (left, left_draws), (right, right_draws) = (
                    item.system_record(request, index, coordinate, units, manifests, screening)
                    for item in (left_unit, right_unit))
                return _episode_contrast(left, right, left_draws, right_draws, policy)

            yield from direct_contrasts([pair for pair in kept if float(duration) in
                                         compared[tuple(sorted(pair))][0].index], canonical)

    # Every replica of one system publishes the same identities; a system without one is an absent population.
    for group in sorted(set().union(*group_inventory(manifests).values())):
        yield from identity_records(group)


EPISODE_CADENCE = "Episode contrasts need both systems sampled at one regular interval"
EPISODE_EMPTY = "A replica has no sample in the window the two contrasted systems share"


class EmptyWindow(ValueError):
    """A replica has no sampled frame in the requested inference window."""


def _pair_charge(replicas, window, windows, knots, redrawn, policy, grid_points, survival):
    """Bytes a contrast unit adds while its identity is live, from dimensions alone.

    Curves on a system's own window are reused; each system whose curves and
    cluster tables are redrawn on the shorter pair window adds them.
    """
    total = sum(knots[r] for r in replicas)
    coordinates = 2 + grid_points + total if survival else 1
    return (KNOT_BYTES * sum(knots[r] for r in replicas if windows[r[0]] != window)
            + 8 * coordinates * (4 * len(replicas) + 8)
            + 8 * policy.draws * sum(len(members) for members in redrawn) + 2 * RECORD_BYTES)


class _EpisodeUnit:
    """One system's replica curves on one window, evaluated at its durations, with its cluster draws.

    A system's own unit uses its own window and the steps of its own curves;
    a contrast evaluates both systems on the window they share, at the steps
    of both, so no third system enters either.
    """

    def __init__(self, system, members, window, durations, built, survival, horizon, policy, identity, group,
                 draws_allowed, interval, tables):
        self.system, self.members, self.window, self.durations = system, members, window, durations
        self.group, self.interval = group, interval
        self.index = {float(duration): i for i, duration in enumerate(durations)}
        self.survival, self.horizon = survival, horizon
        self.supports = {r: built[r][1] for r in members}
        self.counts = {r: built[r][2] for r in members}
        self.spans = {r: built[r][3] for r in members}
        self.curves = {r: built[r][0].evaluate(durations) if built[r][0] is not None else None for r in members}
        curves = self.curves
        self.values = {r: (curves[r].values if survival else np.array(
            [restricted_mean(curves[r], horizon) if curves[r].supports(horizon) else np.nan]))
            for r in members if curves[r] is not None}
        self.included = [r for r in members if self.supports[r].status == "supported"]
        # A population interval needs every expected replica to support the horizon (pinned scientific
        # requirements §5); a supporting subset stays a descriptive mean.
        self.complete = len(self.included) == len(members) >= 2
        self.resamples = None
        if draws_allowed and self.complete:
            # Replica-cluster resamples per ordinal (never episodes); every coordinate reuses them.
            # One table per system, window and supporting membership: a contrast on a system's own
            # window reuses that system's table, and contrasts sharing a pair window share theirs.
            cached = (system, window, tuple(self.included))
            if cached not in tables:
                key = draw_key(policy.seed, system_identity(identity, system), asdict(window), group, system,
                               "replica_clusters")
                tables[cached] = np.stack([draw_rng(key, ordinal).integers(len(self.included),
                                                                           size=len(self.included))
                                           for ordinal in range(policy.draws)])
            self.resamples = tables[cached]
        self.policy = policy

    def _replica_support(self, replica, index):
        support, curve = self.supports[replica], self.curves[replica]
        if self.survival and curve is not None:
            return replace(support, at_risk=int(curve.risk_at[index]), events_through=int(curve.events_through[index]),
                           censored_through=int(curve.censored_through[index]))
        if curve is not None:
            return replace(support, steps=_steps(curve, self.horizon))
        return support

    def replica_record(self, request, replica, index, coordinate, units, manifests, screening):
        value = self.values[replica][index] if replica in self.values else np.nan
        support = self._replica_support(replica, index)
        status = OBSERVED if np.isfinite(value) else _replica_status(support)
        manifest = manifests[replica]
        return _record(request, self.group, coordinate, units, self.window, "replica", replica[0], replica,
                       float(value) if np.isfinite(value) else None, status, (replica,),
                       (replica,) if np.isfinite(value) else (), self.counts[replica] or 0,
                       (manifest.grid_sha256,), (manifest.scientific_id,), screening, self.policy,
                       sample_windows_ps=(self.spans[replica],), episode_support=support)

    def system_record(self, request, index, coordinate, units, manifests, screening):
        """The system record at one coordinate and its draws (``None`` without an interval)."""
        members, contributing = self.members, self.included
        points = [self.values[r][index] for r in contributing]
        value = float(np.mean(points)) if points else None
        states = set()
        for replica in members:
            replica_value = self.values[replica][index] if replica in self.values else np.nan
            states.add(OBSERVED if np.isfinite(replica_value)
                       else _replica_status(self._replica_support(replica, index)))
        status = OBSERVED if value is not None else states.pop() if len(states) == 1 else MISSING
        supports, curves = self.supports, self.curves
        totals = {name: sum(getattr(supports[r], name) for r in contributing)
                  for name in ("episodes", "completed", "censored", "unobserved_onset")}
        if self.survival and contributing:
            totals.update({name: sum(int(getattr(curves[r], array)[index]) for r in contributing)
                           for name, array in (("at_risk", "risk_at"), ("events_through", "events_through"),
                                               ("censored_through", "censored_through"))})
        elif contributing:
            totals["steps"] = _mean_steps([curves[r] for r in contributing], self.horizon)
        member_status = {supports[r].status for r in members}
        label = ("supported" if self.complete else "incomplete_support" if contributing
                 else member_status.pop() if len(member_status) == 1 else "horizon_unsupported")
        first = supports[members[0]]
        support = EpisodeSupport(first.gap_ps, first.convention, self.horizon, label,
                                  sampling_interval_ps=self.interval, **totals)
        record = _record(request, self.group, coordinate, units, self.window, "system", self.system, None,
                         value, status, tuple(members), tuple(contributing),
                         sum(self.counts[r] or 0 for r in contributing),
                         tuple(manifests[r].grid_sha256 for r in members),
                         tuple(manifests[r].scientific_id for r in members), screening, self.policy,
                         replica_sd=float(np.std(points, ddof=1)) if len(points) > 1 else None,
                         small_replica_warning=len(contributing) < 5,
                         sample_windows_ps=tuple(self.spans[r] for r in members), episode_support=support)
        if self.resamples is None:
            return record, None
        draws = np.array([self.values[r][index] for r in contributing])[self.resamples].mean(axis=1)
        return _with_interval(record, draws, self.policy, "replica_cluster_percentile"), draws


def _episode_contrast(left, right, left_draws, right_draws, policy):
    """The direct ``right - left`` contrast of two system records on the window they share."""
    value = right.value - left.value if left.value is not None and right.value is not None else None
    record = replace(
        right, record_kind="contrast", reference_system=left.system, value=value, replica_sd=None,
        observation_status=OBSERVED if value is not None else ABSENT if ABSENT in (
            left.observation_status, right.observation_status) else MISSING,
        expected_replicas=left.expected_replicas + right.expected_replicas,
        contributing_replicas=left.contributing_replicas + right.contributing_replicas,
        eligible_count=left.eligible_count + right.eligible_count,
        coverage_receipts=left.coverage_receipts + right.coverage_receipts,
        scientific_evidence_receipts=left.scientific_evidence_receipts + right.scientific_evidence_receipts,
        sample_windows_ps=left.sample_windows_ps + right.sample_windows_ps,
        small_replica_warning=left.small_replica_warning or right.small_replica_warning,
        confidence_interval=None, confidence_level=None, interval_method=None,
        uncertainty_status="unsupported", bootstrap_draws=0, resampling_algorithm=None,
        design="independent", episode_support=None)
    if left_draws is not None and right_draws is not None:
        record = _with_interval(record, right_draws - left_draws, policy, "direct_replica_cluster_percentile")
    return record


# ------------------------------------------------- state-conditioned means and correlations (#368)

def _observable_roles(parent):
    estimator = parent.key.estimator_id
    if estimator in SINGLE_ROLE_OBSERVABLES:
        return (SINGLE_ROLE_OBSERVABLES[estimator],), ()
    if estimator in CONTACT_OBSERVABLES:
        return FRAME_TERMS[estimator]
    raise ValueError(f"{estimator} is not a supported linear framewise observable; wrapped angles and other "
                     "producer pairings are unsupported until audited (#373)")


def _sample_state(samples, state, defined=True):
    """Per-sample observation state of one feature: an observed sample on an invalid
    grid frame is missing, and an observed sample without a positive denominator is invalid."""
    observed = (state == OBSERVED) & samples.valid
    return np.where(observed, np.where(defined, OBSERVED, INVALID),
                    np.where(state == OBSERVED, MISSING, state)).astype(np.uint8)


def _observable(column, terms):
    """Per-sample observable value (the frame quotient) and its observation state."""
    samples, state, values = column
    numerator, denominator = frame_terms(values, terms)
    status = _sample_state(samples, state, denominator > 0)
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(status == OBSERVED, numerator / denominator, np.nan), status


def _state_indicator(column, parent, spec):
    """Per-sample membership of the configured state and the label's observation state."""
    samples, state, values = column
    estimator = parent.key.estimator_id
    value = values[STATE_ROLES[estimator]]
    if estimator == "dssp":
        inside = np.isin(value, [DSSP_STATES.index(code) for code in spec["codes"]])
    elif estimator == "conformational_categories":
        inside = value == 1
    else:
        inside = (value == 1) == spec["present"]
    status = _sample_state(samples, state)
    return inside & (status == OBSERVED), status


def _joint(*states):
    """Observed only where every feature is observed; otherwise the highest failure code
    (invalid denominator over missing observation over absent population)."""
    return np.max(states, axis=0).astype(np.uint8)


def _feature(parent, group):
    return f"{parent.key.estimator_id}/{parent.key.run_id}[{','.join(group)}]"


def _correspondence(manifests):
    """Exact parent manifest correspondence of every replica, whether or not a selected group exists.

    Both parents of a replica must come from one topology, coordinate source,
    frame range, window and shared sample grid (its digest covers ordinals,
    source indices, times and validity).
    """
    for replica in manifests[0]:
        identities = {(m[replica].binding.topology_id, m[replica].source_id, m[replica].frames, m[replica].window,
                       m[replica].grid_sha256) for m in manifests}
        if len(identities) != 1:
            raise ValueError(f"Paired evidence of {replica} does not share one exact topology and sample grid")


def _matched_columns(features, manifests, sources, windows, read_budget):
    """Each replica's feature columns, decoded one replica at a time, with equal projected samples."""
    for replica in manifests[0]:
        columns = []
        for (parent, group, roles), admitted in zip(features, manifests):
            columns.append(_column(admitted[replica], sources[parent.key][replica].root, windows[replica[0]], group,
                                   roles,
                                   read_budget))
        grids = [column[0] for column in columns if column is not None]
        if any(not (np.array_equal(grid.ordinals, grids[0].ordinals) and np.array_equal(grid.time_ps, grids[0].time_ps)
                    and np.array_equal(grid.source_indices, grids[0].source_indices)) for grid in grids[1:]):
            raise ValueError(f"Paired evidence of {replica} does not share one exact topology and sample grid")
        yield replica, columns
        del columns, grids


def infer_paired(request, parents, sources, policy=InferencePolicy(), *, contrasts=(), budget_bytes=64 << 20,
                 incompatible=None):
    """Yield state-conditioned mean and occupancy, or paired correlation, records from matched saved evidence.

    ``parents`` are the request's exact dependencies in order and
    ``sources`` maps each parent key to its replicas' ``ReplicaSource``. Both
    features of every replica must come from one topology and one sampled
    grid; samples pair only at the same ordinal and physical time. Each
    replica's statistic uses its jointly valid samples, systems average
    replica estimates equally, and draws resample matched rows in moving
    temporal blocks and recompute the statistic within each replica. A SASA
    feature's group has one site chemistry within each system; a contrast of
    systems with different chemistry is passed to ``incompatible(pair,
    reason)`` or, with no reporter, refused.
    """
    _exact(request, parents, PAIRED_ESTIMATORS)
    validate_policy(policy)
    criterion = _criterion(request)
    conditional = request.key.estimator_id == "state_conditioned_mean"
    first, second = parents[0], parents[-1]
    if conditional:
        state_spec = criterion["state"]
        if first.key.estimator_id not in STATE_ROLES:
            raise ValueError(f"{first.key.estimator_id} does not publish an explicit state")
        features = ((first, tuple(state_spec["group"]), (STATE_ROLES[first.key.estimator_id],)),
                    (second, tuple(criterion["outcome_group"]), tuple(dict.fromkeys(sum(_observable_roles(second),
                                                                                      ())))))
    else:
        features = tuple((parent, tuple(criterion[name]), tuple(dict.fromkeys(sum(_observable_roles(parent), ()))))
                         for parent, name in ((first, "x_group"), (second, "y_group")))
    read_budget, available, metadata = admit_manifest_metadata(
        "Paired", [source for parent in parents for source in sources[parent.key].values()], budget_bytes)
    admitted = {parent.key: admit_replicas(parent, sources[parent.key], budget_bytes=read_budget)
                for parent in parents}
    manifests = tuple(admitted[parent.key][0] for parent, _, _ in features)
    systems = admitted[first.key][1]
    if any(set(m) != set(manifests[0]) or admitted[p.key][1] != systems
           for (p, _, _), m in zip(features, manifests)):
        raise ValueError("Paired parents must cover the same replicas of the same configured systems")
    contrasts = check_contrasts(contrasts, systems)
    _correspondence(manifests)
    for (parent, group, _), admitted_ in zip(features, manifests):
        # Within a system every replica publishes one canonical inventory; a whole system may lack the group.
        if not any(group in identities for identities in group_inventory(admitted_).values()):
            raise ValueError("A configured paired group is not a canonical group of its saved parent")
        if parent.key.estimator_id == "sasa":
            chemistry = {system: set() for system in systems}
            for replica, m in admitted_.items():
                if any(stream.group == group for stream in m.streams):
                    chemistry[replica[0]].update(sites for sites, count in surface_group_chemistry(m.binding, group)
                                                 if count)
            if any(len(sites) > 1 for sites in chemistry.values()):
                raise ValueError("Surface groups need exact compatible residue or site chemistry within a system")
            contrasts = compatible_contrasts(contrasts, {system: frozenset(sites) for system, sites in
                                                         chemistry.items()},
                                             "Surface groups need exact compatible residue or site chemistry",
                                             incompatible)
    frames = sum(m.frames.stop - m.frames.start for m in manifests[0].values())
    rows = len(manifests[0]) + len(systems) + 1
    largest = max(sum(1 for r in manifests[0] if r[0] == system) for system in systems)
    # The rest retains each replica's matched rows (and occupancy) for the temporal
    # draws, two projected columns and their scratch, draw distributions and records.
    charge = (2 * COLUMN_FRAME_BYTES * max(m.frames.stop - m.frames.start for m in manifests[0].values())
              + 48 * frames + 32 * policy.draws * rows * 2 + RECORD_BYTES * rows * 2 + contrast_record_bytes(contrasts)
              + KEY_BYTES * largest * largest + metadata)
    if charge > available:
        raise ValueError(needs("Paired inference", charge, available) + "; run with more memory, lower the draw count "
                         "or narrow the inference window")
    # Each system's window is the coverage both parents of all its replicas share.
    windows = system_windows({(*r, i): m for i, admitted_ in enumerate(manifests) for r, m in admitted_.items()},
                             policy)
    # A pair without shared coverage is reported before any record; each system keeps its own estimates.
    contrasts = covered_contrasts(contrasts, windows, incompatible)
    identity = (asdict(request.key), asdict(policy),
                [(r, *(m[r].scientific_id for m in manifests), asdict(systems[r[0]])) for r in manifests[0]])
    if conditional:
        group = (_feature(second, features[1][1]), state_spec["label"])
        yield from _conditional(request, second, group, state_spec, features, manifests, sources, windows,
                                read_budget, policy, identity, contrasts)
    else:
        group = (f"{_feature(first, features[0][1])}~{_feature(second, features[1][1])}",)
        yield from _correlation(request, criterion["method"], group, features, manifests, sources, windows,
                                read_budget, policy, identity, contrasts)


def _receipts(manifests, replica):
    return "+".join(m[replica].grid_sha256 for m in manifests), "+".join(m[replica].scientific_id for m in manifests)


def _absent(replica, window, width, receipts):
    """A replica without one of the paired groups: an absent population on no samples."""
    return (replica, np.array([window.start_ps]), np.full((1, width) if width else 1, np.nan),
            np.array([ABSENT], np.uint8), *receipts)


def _conditional_support(inside, labelled, outcome_state):
    """Sample counts of one replica and why its conditional mean is unavailable, if it is."""
    valid_labels = labelled == OBSERVED
    in_state = inside & valid_labels
    measured = in_state & (outcome_state == OBSERVED)
    counts = dict(valid_labels=int(valid_labels.sum()), state_assigned=int(in_state.sum()),
                  jointly_valid=int((valid_labels & (outcome_state == OBSERVED)).sum()),
                  in_state_outcomes=int(measured.sum()))
    if not counts["valid_labels"]:
        # A published label group whose every sample is an absent population is no label population
        # at all, as a group that is not published; any unobserved coverage is missing labels.
        status = "state_population_absent" if labelled.size and np.all(labelled == ABSENT) else "label_missing"
    elif not counts["state_assigned"]:
        status = "state_absent"
    elif counts["in_state_outcomes"]:
        status = "supported"
    elif np.all(outcome_state[in_state] == ABSENT):
        status = "outcome_absent"
    elif np.any(outcome_state[in_state] == INVALID):
        status = "outcome_invalid"
    else:
        status = "outcome_missing"
    return ConditionalSupport(**counts, status=status)


# The state of an unavailable conditional mean: a state never visited is an absent population,
# a visited state without any valid in-state outcome is missing (or invalid), not absent.
_UNAVAILABLE = {"state_absent": ABSENT, "state_population_absent": ABSENT, "outcome_absent": ABSENT,
                "outcome_invalid": INVALID, "outcome_missing": MISSING, "label_missing": MISSING}


def _system_support(records, supports):
    """Conditional support of a system or contrast record: its contributing replicas' counts."""
    members = [supports[r] for r in records.expected_replicas]
    contributing = [supports[r] for r in records.contributing_replicas]
    totals = {name: sum(getattr(item, name) for item in contributing)
              for name in ("valid_labels", "state_assigned", "jointly_valid", "in_state_outcomes")}
    statuses = {item.status for item in members}
    status = ("supported" if statuses == {"supported"} else "incomplete_support" if contributing
              else statuses.pop() if len(statuses) == 1 else "unavailable")
    return ConditionalSupport(**totals, status=status)


def _conditional(request, outcome, group, state_spec, features, manifests, sources, windows, read_budget, policy,
                 identity, contrasts):
    """Conditional mean as the ratio of in-state outcome sums, and state occupancy, per replica.

    A sample with a valid label contributes (outcome, 1) in the state and
    (0, 0) outside it, whatever its outcome; an in-state sample needs a valid
    outcome. The ratio of the row sums is the in-state mean, recomputed in
    every paired draw. Its dependence diagnostics are the ratio
    linearization and the in-state indicator, and its effective support is
    the in-state outcome count over their largest statistical inefficiency,
    so it never exceeds the in-state observations. Occupancy uses every
    sample with a valid label, outcome or not.
    """
    state_parent = features[0][0]
    terms = _observable_roles(outcome)
    means, occupancies, supports, samples = [], [], {}, {}
    for replica, columns in _matched_columns(features, manifests, sources, windows, read_budget):
        labels, measured = columns
        # Only the derived rows and times are retained: no column outlives its replica's iteration.
        del columns
        receipts = _receipts(manifests, replica)
        if labels is None:
            supports[replica] = ConditionalSupport(0, 0, 0, 0, "state_population_absent")
            means.append(_absent(replica, windows[replica[0]], 2, receipts))
            occupancies.append(_absent(replica, windows[replica[0]], 0, receipts))
            del labels, measured
            continue
        inside, labelled = _state_indicator(labels, state_parent, state_spec)
        times = labels[0].time_ps.copy()
        occupancies.append((replica, times, np.where(labelled == OBSERVED, inside.astype(float), np.nan), labelled,
                            *receipts))
        if measured is None:
            value, valid = np.zeros(len(times)), np.full(len(times), ABSENT, np.uint8)
        else:
            value, valid = _observable(measured, terms)
        del labels, measured
        supports[replica] = _conditional_support(inside, labelled, valid)
        if contrasts:
            # Kept to count a contrast's support on the shorter window its two systems share.
            samples[replica] = times, inside, labelled, valid
        state = np.where(labelled != OBSERVED, labelled, np.where(inside, valid, OBSERVED)).astype(np.uint8)
        rows = np.where((state == OBSERVED)[:, None],
                        np.column_stack([np.where(inside, value, 0.), inside.astype(float)]), np.nan)
        means.append((replica, times, rows, state, *receipts))
        del inside, labelled, value, valid
    units = estimator_definition(outcome.key.estimator_id).units

    def diagnostics(rows):
        return (*ratio_linearization(rows), rows[:, 1])

    def support_on(replica, rows):
        """The replica's conditional support on ``rows`` (a slice) of its series."""
        if rows == slice(None) or replica not in samples:
            return supports[replica]
        _, inside, labelled, valid = samples[replica]
        return _conditional_support(inside[rows], labelled[rows], valid[rows])

    def on_window(window):
        """Every replica's support on a contrast window shorter than its system's own."""
        counted = {}
        for replica, support in supports.items():
            if replica not in samples or window == windows[replica[0]]:
                counted[replica] = support
            else:
                times = samples[replica][0]
                counted[replica] = support_on(replica, slice(np.searchsorted(times, window.start_ps),
                                                             np.searchsorted(times, window.stop_ps, side="right")))
        return counted

    def attach(records):
        for record in records:
            if record.record_kind == "replica":
                support = supports[record.replica]
            elif record.record_kind == "contrast":
                support = _system_support(record, on_window(record.window))
            else:
                support = _system_support(record, supports)
            yield replace(record, conditional_support=support)

    def undefined(replica, rows):
        # Observed frames without an in-state outcome: why, on the frames this estimate keeps.
        return _UNAVAILABLE.get(support_on(replica, rows).status, INVALID)

    yield from attach(infer_scalar(
        request.key, group, units, windows, iter(means), policy, identity, contrasts, nonlinear=ratio_of_sums,
        diagnostics=diagnostics, observations=lambda rows: rows[:, 1].sum(), undefined=undefined))
    yield from attach(infer_scalar(request.key, group, "Fraction", windows, iter(occupancies), policy, identity,
                                   contrasts, coordinate=("state_occupancy",)))


def _correlation(request, method, group, features, manifests, sources, windows, read_budget, policy, identity,
                 contrasts):
    """Within-replica Pearson or Spearman coefficient of matched jointly valid samples."""
    terms = tuple(_observable_roles(parent) for parent, _, _ in features)

    def series():
        for replica, columns in _matched_columns(features, manifests, sources, windows, read_budget):
            receipts = _receipts(manifests, replica)
            if any(column is None for column in columns):
                del columns
                yield _absent(replica, windows[replica[0]], 2, receipts)
                continue
            (x, x_state), (y, y_state) = (_observable(column, term) for column, term in zip(columns, terms))
            times = columns[0][0].time_ps.copy()
            # Release the decoded columns before the next replica is decoded; only matched rows remain.
            del columns
            joint = _joint(x_state, y_state)
            rows = np.where((joint == OBSERVED)[:, None], np.column_stack([x, y]), np.nan)
            del x, x_state, y, y_state
            yield (replica, times, rows, joint, *receipts)

    def coefficient(rows):
        value = paired_correlation(rows[:, 0], rows[:, 1], np.ones(len(rows), bool), method=method)
        return np.nan if value is None else value

    def diagnostics(rows):
        # Joint dependence of the coefficient: both standardized (ranked for Spearman) series and their product.
        x, y = rows[:, 0], rows[:, 1]
        if method == "spearman" and np.isfinite(rows).all():
            x, y = rankdata(x), rankdata(y)
        x, y = ((column - column.mean()) / (column.std() or 1.) for column in (x, y))
        return x, y, x * y

    endpoints = tuple((parent.key, groups) for parent, groups, _ in features)
    for record in infer_scalar(request.key, group, "Dimensionless", windows, series(), policy, identity, contrasts,
                               nonlinear=coefficient, diagnostics=diagnostics):
        yield replace(record, pair_features=endpoints)
