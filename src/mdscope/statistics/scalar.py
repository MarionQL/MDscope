"""Scalar summaries and direct independent contrasts over reduced frame series."""

from collections import Counter, defaultdict
from dataclasses import asdict, replace

import numpy as np

from ..contracts.outputs import ObservationState, PhysicalWindow
from ..contracts.statistics import RESAMPLING_ALGORITHM, StatisticalRecord
from .bootstrap import adaptive_interval, cached_batches, draw_batch
from .circular import circular_mean, circular_offsets, wrap_degrees
from .common import (DrawStream, draw_key, interval, moving_blocks, ratio_of_sums, system_identity, temporal_support)

# Blocks, or rows of a nonlinear estimate, gathered at once: a few hundred KiB of scratch.
_GATHER = 1 << 13


def ordered_contrast(canonical, *, reference, target):
    """Project one canonical direct contrast into the requested order."""
    if (reference, target) == (canonical.reference_system, canonical.system):
        return canonical
    if (reference, target) != (canonical.system, canonical.reference_system):
        raise ValueError("Unknown contrast ordering")
    bounds = canonical.confidence_interval
    precision = canonical.bootstrap_precision
    if precision is not None and precision.endpoint_errors is not None:
        precision = replace(precision, endpoint_errors=precision.endpoint_errors[::-1])
    value = None if canonical.value is None else -canonical.value
    if value is not None and canonical.circular_period is not None:
        value = float(wrap_degrees(value))
    return replace(canonical, reference_system=reference, system=target,
                   value=value,
                   confidence_interval=None if bounds is None else (-bounds[1], -bounds[0]),
                   bootstrap_precision=precision)


def direct_contrasts(contrasts, canonical):
    """Yield every requested ordered contrast from one canonical record per unordered system pair.

    ``canonical(low, high)`` builds the direct ``high - low`` record of two
    systems in sorted order. A pair requested in both orders is computed once
    and its reversal is the exact projection of the same record, which is
    held only until that reversal is yielded (``common.contrast_record_bytes``).
    """
    pending = Counter(tuple(sorted(pair)) for pair in contrasts)
    held = {}
    for reference, target in contrasts:
        pair = tuple(sorted((reference, target)))
        record = held.pop(pair) if pair in held else canonical(*pair)
        pending[pair] -= 1
        if pending[pair]:
            held[pair] = record
        yield ordered_contrast(record, reference=reference, target=target)


def pair_window(first, second):
    """The inclusive physical coverage two systems share: the window of their direct contrast."""
    start, stop = max(first.start_ps, second.start_ps), min(first.stop_ps, second.stop_ps)
    if start > stop:
        raise ValueError("Two contrasted systems share no physical coverage")
    return PhysicalWindow(start, stop)


def infer_scalar(measurement, group, units, windows, series, policy, identity, contrasts=(), *, circular=False,
                 nonlinear=None, diagnostics=None, coordinate=(), screen=None, undefined=None, observations=None,
                 joint_support=None, draw_group=None):
    """Infer records from ordered replica tuples of times, values, states and receipts.

    ``windows`` maps each system to its own inclusive physical window (one
    ``PhysicalWindow`` serves every system): the coverage its replicas share
    with the policy window (``common.system_windows``). Adapters project each
    replica's series onto its system's window. Replica and system records use
    their system's window and draws keyed by that system's replicas alone
    (``common.system_identity``), so no other system changes them. A direct
    contrast uses the window its two systems share; when that is shorter than
    either system's own, both systems are re-estimated on it, with draws keyed
    by that window, so only the two contrasted systems determine it.
    Missing values or irregular retained timestamps disable temporal draws.
    A ``screen`` (``selection.ScreenState``) that is not ``qualified`` keeps
    every point and skips all draws; its status labels every record.
    ``undefined(replica, rows)`` names the state of a replica whose observed
    frames in ``rows`` (a slice of its series: all of it, or the part a
    contrast window keeps) define no estimate (default ``INVALID_DENOMINATOR``).
    ``observations(values)`` counts the retained frames that observe the
    estimand itself (a conditional mean's in-state outcomes): effective
    support is then that count over the largest statistical inefficiency of
    the diagnostics, so it never exceeds the observations available.
    Joint projections such as occupancy categories share the admitted support
    and draw group of their underlying frames: ``joint_support(replica, rows)``
    gives a replica's block length and effective support on ``rows`` of its
    series.
    """
    screening = "not_applicable" if screen is None else screen.status
    draws_allowed = screen is None or screen.status == "qualified"
    if nonlinear is not None and (circular or diagnostics is None):
        raise ValueError("A nonlinear scalar needs dependence diagnostics and no circular convention")
    if isinstance(windows, PhysicalWindow):
        windows = defaultdict(lambda shared=windows: shared)
    resampling_group = group if draw_group is None else draw_group
    aggregate = circular_mean if circular else np.mean
    estimate = nonlinear if nonlinear is not None else aggregate

    def replica_estimate(replica, times, values, states, receipts, window, rows, *, infer_interval=True):
        """One replica's record, and its draws and resampling prefix when it supports them."""
        times, values, states = times[rows], values[rows], states[rows]
        valid = states == ObservationState.OBSERVED if nonlinear is not None else np.isfinite(values)
        n = int(valid.sum())
        if circular or nonlinear is not None:
            if circular:
                phasors = np.exp(1j * np.deg2rad(values))
                components = (phasors.real, phasors.imag)
            else:
                components = diagnostics(values)
            support = [temporal_support(times, component, policy) for component in components]
            block = max(item[0] for item in support)
            effective = (min(item[1] for item in support)
                         if all(item[1] is not None for item in support) else None)
            if effective is not None and observations is not None:
                # min(N/g) · n/N = n / max(g): the estimand's own observations over their inefficiency.
                effective = effective * observations(values) / len(values)
        elif joint_support is not None:
            block, effective = joint_support(replica, rows)
        else:
            block, effective = temporal_support(times, values, policy)
        prefix = None
        if (draws_allowed and effective is not None and effective >= policy.min_effective
                and len(values) // block >= policy.min_blocks):
            prefix = (values if nonlinear is not None else
                      np.r_[0., np.cumsum(np.exp(1j * np.deg2rad(values)) if circular else values)])
        point = float(estimate(values[valid])) if n else np.nan
        # A uniform unobserved state (absent, invalid or missing) is kept; observed
        # frames without a defined estimate have an invalid denominator.
        state = (ObservationState.OBSERVED if np.isfinite(point)
                 else ObservationState(states[0]) if states.size and np.all(states == states[0])
                 and states[0] != ObservationState.OBSERVED
                 else (undefined(replica, rows) if undefined is not None
                       else ObservationState.INVALID_DENOMINATOR)
                 if n else ObservationState.MISSING_OBSERVATION)
        record = StatisticalRecord(
            measurement, group, coordinate, units, window, "replica", replica[0], replica, None,
            point if np.isfinite(point) else None, state, (replica,), (replica,) if np.isfinite(point) else (), n, None,
            None, None, None, "unsupported", screening, None, policy.seed, (block,),
            (receipts[0],), (receipts[1],), effective_observations=(effective,),
            dependence_method="initial positive autocorrelation; twice g or configured override",
            circular_period=360. if circular else None,
            sample_windows_ps=((float(times[0]), float(times[-1])) if times.size else None,),
        )
        if prefix is not None and infer_interval:
            key = draw_key(policy.seed, system_identity(identity, replica[0]), asdict(window), resampling_group,
                           replica, "temporal")

            def sample(start, stop):
                return draw_batch(lambda ordinals: _draw_means(prefix, block, key, ordinals, circular, nonlinear),
                                  start, stop)

            record = with_interval(record, sample, policy, "moving_block")
        return record, prefix

    def system_estimate(system, records, prefixes, window):
        """A system record over its replica records, and its hierarchical draws when every replica supports them."""
        record = replace(_aggregate(records, "system"), small_replica_warning=len(records) < 5)
        if len(records) < 2 or not all(r.replica in prefixes for r in records):
            return record, None
        # Draw coordinate (ordinal, occurrence, system, replica, temporal role): the occurrence
        # choice and each occurrence's blocks are seekable per ordinal, never a shared sequence.
        own, period = system_identity(identity, system), asdict(window)
        choice = draw_key(policy.seed, own, period, resampling_group, system, "occurrences")
        temporal = {(occurrence, index): draw_key(policy.seed, own, period, resampling_group, system, occurrence,
                                                  records[index].replica, "temporal")
                    for occurrence in range(len(records)) for index in range(len(records))}

        resampled = [(prefixes[r.replica], r.block_lengths[0]) for r in records]

        def draw(ordinals):
            return _system_draws(resampled, choice, temporal, ordinals, circular, nonlinear)

        sample = cached_batches(lambda start, stop: draw_batch(draw, start, stop), policy.draw_budget)
        return record, sample

    by_system, held = defaultdict(list), {}
    prefixes = {}
    for replica, times, values, states, grid_receipt, evidence_receipt in series:
        record, prefix = replica_estimate(replica, times, values, states, (grid_receipt, evidence_receipt),
                                          windows[replica[0]], slice(None))
        if prefix is not None:
            prefixes[replica] = prefix
        if contrasts:
            # Kept to re-estimate this system on a shorter window shared with a contrasted system.
            held[replica] = (times, values, states, (grid_receipt, evidence_receipt))
        by_system[replica[0]].append(record)
        yield record

    systems, distributions = {}, {}
    for system, records in by_system.items():
        record, draws = system_estimate(system, records, prefixes, windows[system])
        if draws is not None:
            distributions[system] = draws
            record = with_interval(record, draws, policy, "hierarchical_moving_block")
        systems[system] = record
        yield record

    def on_window(system, window):
        """``system`` re-estimated on the shorter ``window`` it shares with a contrasted system."""
        records, own = [], {}
        for record in by_system[system]:
            times, values, states, receipts = held[record.replica]
            rows = slice(np.searchsorted(times, window.start_ps), np.searchsorted(times, window.stop_ps, side="right"))
            if rows.start >= rows.stop and states.size and np.all(states == states[0]) \
                    and states[0] != ObservationState.OBSERVED:
                rows = slice(None)  # A uniformly unobserved replica (an absent population) keeps its state.
            estimate_, prefix = replica_estimate(record.replica, times, values, states, receipts, window, rows,
                                                  infer_interval=False)
            if prefix is not None:
                own[record.replica] = prefix
            records.append(estimate_)
        return system_estimate(system, records, own, window)

    def canonical(low, high):
        window = pair_window(windows[low], windows[high])
        if window == windows[low] == windows[high]:
            (left, left_draws), (right, right_draws) = ((systems[name], distributions.get(name))
                                                        for name in (low, high))
        else:
            (left, left_draws), (right, right_draws) = (on_window(name, window) for name in (low, high))
        record = _aggregate((left, right), "contrast")
        value = right.value - left.value if left.value is not None and right.value is not None else None
        if value is not None and circular:
            value = float(wrap_degrees(value))
        record = replace(record, window=window, system=high, reference_system=low, value=value, replica_sd=None,
                         small_replica_warning=left.small_replica_warning or right.small_replica_warning,
                         observation_status=ObservationState.OBSERVED if value is not None
                         else ObservationState.ABSENT_POPULATION if ObservationState.ABSENT_POPULATION in (
                             left.observation_status, right.observation_status)
                         else ObservationState.MISSING_OBSERVATION, design="independent")
        if left_draws is not None and right_draws is not None:
            record = contrast_interval(record, left_draws, right_draws, policy, "direct_hierarchical_moving_block")
        return record

    yield from direct_contrasts(contrasts, canonical)


def _aggregate(records, kind):
    values = [r.value for r in records if r.value is not None]
    circular = records[0].circular_period is not None
    point = float(circular_mean(values) if circular else np.mean(values)) if values else np.nan
    return replace(
        records[0], record_kind=kind, replica=None, value=point if np.isfinite(point) else None,
        observation_status=(ObservationState.OBSERVED if np.isfinite(point) else records[0].observation_status
                            if not values and all(r.observation_status == records[0].observation_status for r in records)
                            else ObservationState.MISSING_OBSERVATION),
        expected_replicas=tuple(replica for r in records for replica in r.expected_replicas),
        contributing_replicas=tuple(replica for r in records for replica in r.contributing_replicas),
        eligible_count=sum(r.eligible_count for r in records),
        replica_sd=float(np.std(values, ddof=1)) if len(values) > 1 and not circular else None,
        confidence_interval=None, confidence_level=None, interval_method=None, uncertainty_status="unsupported",
        resampling_algorithm=None, bootstrap_precision=None,
        coverage_receipts=tuple(x for r in records for x in r.coverage_receipts),
        scientific_evidence_receipts=tuple(x for r in records for x in r.scientific_evidence_receipts),
        block_lengths=tuple(x for r in records for x in r.block_lengths), bootstrap_draws=0,
        effective_observations=tuple(x for r in records for x in r.effective_observations),
        sample_windows_ps=tuple(x for r in records for x in r.sample_windows_ps),
    )


def _system_draws(resampled, choice, temporal, ordinals, circular, nonlinear):
    """The hierarchical draw of each ordinal: replica occurrences are resampled, then each one temporally.

    ``resampled`` holds each replica's ``(prefix, block)``; ``temporal`` the
    stream key of each ``(occurrence, replica index)``.
    """
    size, stream = len(resampled), DrawStream(choice)
    chosen = np.stack([stream.at(ordinal).integers(size, size=size) for ordinal in ordinals])
    means = np.empty(chosen.shape)
    for (occurrence, index), key in temporal.items():
        rows = np.flatnonzero(chosen[:, occurrence] == index)
        means[rows, occurrence] = _draw_means(*resampled[index], key, ordinals[rows], circular, nonlinear)
    return np.array([circular_mean(row) for row in means]) if circular else means.mean(axis=1)


def _draw_means(prefix, block, key, ordinals, circular, nonlinear):
    """The moving-block estimate of each ordinal's resample of one replica.

    ``prefix`` holds the cumulative sums of the series (of its phasors when
    ``circular``), or the rows themselves for a ``nonlinear`` estimate. Every
    ordinal reads its own stream, so batching never changes a draw.
    """
    n = len(prefix) - (nonlinear is None)
    stream, out = DrawStream(key), np.empty(len(ordinals))
    step = max(1, _GATHER // (n if nonlinear is not None else -(-n // block)))
    for first in range(0, len(ordinals), step):
        blocks = [moving_blocks(n, block, stream.at(ordinal)) for ordinal in ordinals[first:first + step]]
        starts, stops = (np.array(bounds) for bounds in zip(*blocks))
        out[first:first + step] = (_block_means(prefix, starts, stops, n, circular) if nonlinear is None else
                                   _block_estimates(prefix, starts, stops[0] - starts[0], nonlinear))
    return out


def _block_means(prefix, starts, stops, n, circular):
    """Mean (or mean direction in degrees) of each row of blocks, from cumulative sums."""
    means = np.sum(prefix[stops] - prefix[starts], axis=1) / n
    if not circular:
        return means
    return [wrap_degrees(np.angle(z, deg=True)) if abs(z) > 1e-12 else np.nan for z in means]


def _block_estimates(values, starts, lengths, nonlinear):
    """``nonlinear`` of each row of blocks; every row has the same block ``lengths``."""
    within = np.arange(lengths.sum()) - np.repeat(np.cumsum(lengths) - lengths, lengths)
    rows = np.repeat(starts, lengths, axis=1) + within
    if nonlinear is not ratio_of_sums:
        return [nonlinear(values[row]) for row in rows]
    # The ratio of sums (RDF bins, conditional means) of all rows at once.
    above, below = (values[:, column][rows].sum(axis=1) for column in (0, 1))
    return np.divide(above, below, out=np.full(len(rows), np.nan), where=below > 0)


def contrast_interval(record, left, right, policy, method):
    return with_interval(record, lambda start, stop: right(start, stop) - left(start, stop), policy, method)


def with_interval(record, sample, policy, method):
    """Attach a percentile interval from seekable batches when every sampled draw is defined.

    A draw without a defined estimate (a resample whose ratio denominator sums
    to zero, or a circular mean without direction) has no value to rank.
    Dropping it would condition the interval on defined resamples, so any such
    draw leaves the record's uncertainty unsupported.
    """
    if record.value is None:
        return record

    def offsets(draws):
        if record.circular_period is not None:
            return circular_offsets(record.value, draws)
        return draws if np.isfinite(draws).all() else None

    count, precision = policy.draws, None
    if count is None:
        bounds, precision = adaptive_interval(sample, offsets)
        count = precision.draws
    else:
        draws = offsets(sample(0, count))
        bounds = interval(draws) if draws is not None else None
    if bounds is None or not np.isfinite(bounds).all():
        return replace(record, bootstrap_precision=precision)
    return replace(record, confidence_interval=bounds, confidence_level=.95, interval_method=method,
                   uncertainty_status="supported", bootstrap_draws=count,
                   resampling_algorithm=RESAMPLING_ALGORITHM, bootstrap_precision=precision)
