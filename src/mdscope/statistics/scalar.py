"""Scalar summaries and direct independent contrasts over reduced frame series."""

from collections import Counter, defaultdict
from dataclasses import replace

import numpy as np

from ..contracts.outputs import ObservationState
from ..contracts.statistics import RESAMPLING_ALGORITHM, StatisticalRecord
from .circular import circular_mean, circular_offsets, wrap_degrees
from .common import (draw_key, draw_rng, hierarchical_mean, interval, moving_block_mean, moving_blocks,
                     temporal_support)


def ordered_contrast(canonical, *, reference, target):
    """Project one canonical direct contrast into the requested order."""
    if (reference, target) == (canonical.reference_system, canonical.system):
        return canonical
    if (reference, target) != (canonical.system, canonical.reference_system):
        raise ValueError("Unknown contrast ordering")
    bounds = canonical.confidence_interval
    value = None if canonical.value is None else -canonical.value
    if value is not None and canonical.circular_period is not None:
        value = float(wrap_degrees(value))
    return replace(canonical, reference_system=reference, system=target,
                   value=value,
                   confidence_interval=None if bounds is None else (-bounds[1], -bounds[0]))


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


def infer_scalar(measurement, group, units, window, series, policy, identity, contrasts=(), *, circular=False,
                 nonlinear=None, diagnostics=None, coordinate=(), screen=None, undefined=None, observations=None,
                 joint_support=None, draw_group=None):
    """Infer records from ordered replica tuples of times, values, states and receipts.

    Adapters own evidence validation and the inclusive window projection.
    Missing values or irregular retained timestamps disable temporal draws.
    A ``screen`` (``selection.ScreenState``) that is not ``qualified`` keeps
    every point and skips all draws; its status labels every record.
    ``undefined(replica, observed_values)`` names the state of a replica whose
    observed frames define no estimate (default ``INVALID_DENOMINATOR``).
    ``observations(values)`` counts the retained frames that observe the
    estimand itself (a conditional mean's in-state outcomes): effective
    support is then that count over the largest statistical inefficiency of
    the diagnostics, so it never exceeds the observations available.
    Joint projections such as occupancy categories share the admitted support
    and draw group of their underlying frames.
    """
    screening = "not_applicable" if screen is None else screen.status
    draws_allowed = screen is None or screen.status == "qualified"
    if nonlinear is not None and (circular or diagnostics is None):
        raise ValueError("A nonlinear scalar needs dependence diagnostics and no circular convention")
    resampling_group = group if draw_group is None else draw_group
    aggregate = circular_mean if circular else np.mean
    estimate = nonlinear if nonlinear is not None else aggregate
    by_system = defaultdict(list)
    prefixes, distributions = {}, {}
    for replica, times, values, states, grid_receipt, evidence_receipt in series:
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
            block, effective = joint_support[replica]
        else:
            block, effective = temporal_support(times, values, policy)
        if (draws_allowed and effective is not None and effective >= policy.min_effective
                and len(values) // block >= policy.min_blocks):
            prefixes[replica] = (values if nonlinear is not None else
                                 np.r_[0., np.cumsum(phasors if circular else values)])
            key = draw_key(policy.seed, identity, resampling_group, replica, "temporal")
            distributions[replica] = [_draw_mean(prefixes[replica], block, draw_rng(key, ordinal), circular, nonlinear)
                                      for ordinal in range(policy.draws)]
        point = float(estimate(values[valid])) if n else np.nan
        # A uniform unobserved state (absent, invalid or missing) is kept; observed
        # frames without a defined estimate have an invalid denominator.
        state = (ObservationState.OBSERVED if np.isfinite(point)
                 else ObservationState(states[0]) if states.size and np.all(states == states[0])
                 and states[0] != ObservationState.OBSERVED
                 else (undefined(replica, values[valid]) if undefined is not None
                       else ObservationState.INVALID_DENOMINATOR)
                 if n else ObservationState.MISSING_OBSERVATION)
        record = StatisticalRecord(
            measurement, group, coordinate, units, window, "replica", replica[0], replica, None,
            point if np.isfinite(point) else None, state, (replica,), (replica,) if np.isfinite(point) else (), n, None,
            None, None, None, "unsupported", screening, None, policy.seed, (block,),
            (grid_receipt,), (evidence_receipt,), effective_observations=(effective,),
            dependence_method="initial positive autocorrelation; twice g or configured override",
            circular_period=360. if circular else None,
            sample_windows_ps=((float(times[0]), float(times[-1])) if times.size else None,),
        )
        if replica in distributions:
            record = _with_interval(record, distributions.pop(replica), policy, "moving_block")
        by_system[replica[0]].append(record)
        yield record

    systems = {}
    for system, records in by_system.items():
        record = replace(_aggregate(records, "system"), small_replica_warning=len(records) < 5)
        if len(records) >= 2 and all(r.replica in prefixes for r in records):
            # Draw coordinate (ordinal, occurrence, system, replica, temporal role): the occurrence
            # choice and each occurrence's blocks are seekable per ordinal, never a shared sequence.
            choice = draw_key(policy.seed, identity, resampling_group, system, "occurrences")
            temporal = {(occurrence, index): draw_key(policy.seed, identity, resampling_group, system, occurrence,
                                                      records[index].replica, "temporal")
                        for occurrence in range(len(records)) for index in range(len(records))}

            def system_draw(ordinal):
                def sample_replica(occurrence, index):
                    replica = records[index]
                    return _draw_mean(prefixes[replica.replica], replica.block_lengths[0],
                                      draw_rng(temporal[occurrence, index], ordinal), circular, nonlinear)

                return hierarchical_mean(len(records), draw_rng(choice, ordinal), sample_replica, reducer=aggregate)

            draws = np.fromiter((system_draw(ordinal) for ordinal in range(policy.draws)), dtype=float,
                                count=policy.draws)
            distributions[system] = draws
            record = _with_interval(record, draws, policy, "hierarchical_moving_block")
        systems[system] = record
        yield record

    def canonical(low, high):
        left, right = systems[low], systems[high]
        record = _aggregate((left, right), "contrast")
        value = right.value - left.value if left.value is not None and right.value is not None else None
        if value is not None and circular:
            value = float(wrap_degrees(value))
        record = replace(record, system=high, reference_system=low, value=value, replica_sd=None,
                         small_replica_warning=left.small_replica_warning or right.small_replica_warning,
                         observation_status=ObservationState.OBSERVED if value is not None
                         else ObservationState.ABSENT_POPULATION if ObservationState.ABSENT_POPULATION in (
                             left.observation_status, right.observation_status)
                         else ObservationState.MISSING_OBSERVATION, design="independent")
        if low in distributions and high in distributions:
            record = _with_interval(record, distributions[high] - distributions[low], policy,
                                    "direct_hierarchical_moving_block")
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
        resampling_algorithm=None,
        coverage_receipts=tuple(x for r in records for x in r.coverage_receipts),
        scientific_evidence_receipts=tuple(x for r in records for x in r.scientific_evidence_receipts),
        block_lengths=tuple(x for r in records for x in r.block_lengths), bootstrap_draws=0,
        effective_observations=tuple(x for r in records for x in r.effective_observations),
        sample_windows_ps=tuple(x for r in records for x in r.sample_windows_ps),
    )


def _draw_mean(prefix, block, rng, circular, nonlinear):
    if nonlinear is not None:
        starts, stops = moving_blocks(len(prefix), block, rng)
        return float(nonlinear(np.concatenate([prefix[start:stop] for start, stop in zip(starts, stops)])))
    if not circular:
        return moving_block_mean(prefix, block, rng)
    n = len(prefix) - 1
    starts, stops = moving_blocks(n, block, rng)
    z = np.sum(prefix[stops] - prefix[starts]) / n
    return float(wrap_degrees(np.angle(z, deg=True))) if abs(z) > 1e-12 else np.nan


def _with_interval(record, draws, policy, method):
    """Attach a percentile interval only when every draw and both bounds are finite.

    A draw without a defined estimate (a resample whose ratio denominator sums
    to zero, or a circular mean without direction) has no value to rank.
    Dropping it would condition the interval on defined resamples, so any such
    draw leaves the record's uncertainty unsupported.
    """
    if record.value is None:
        return record
    draws = np.asarray(draws, dtype=float)
    if not np.isfinite(draws).all():
        return record
    if record.circular_period is not None:
        draws = circular_offsets(record.value, draws)
        if draws is None:
            return record
    bounds = interval(draws)
    if not np.isfinite(bounds).all():
        return record
    return replace(record, confidence_interval=bounds, confidence_level=.95, interval_method=method,
                   uncertainty_status="supported", bootstrap_draws=policy.draws,
                   resampling_algorithm=RESAMPLING_ALGORITHM)
