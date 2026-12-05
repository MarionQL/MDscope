"""Scalar summaries and direct independent contrasts over reduced frame series."""

from collections import defaultdict
from dataclasses import replace

import numpy as np

from ..contracts.outputs import ObservationState
from ..contracts.statistics import StatisticalRecord
from .common import hierarchical_mean, interval, moving_block_mean, selected_rng, temporal_support


def ordered_contrast(canonical, *, reference, target):
    """Project one canonical direct contrast into the requested order."""
    if (reference, target) == (canonical.reference_system, canonical.system):
        return canonical
    if (reference, target) != (canonical.system, canonical.reference_system):
        raise ValueError("Unknown contrast ordering")
    bounds = canonical.confidence_interval
    return replace(canonical, reference_system=reference, system=target,
                   value=None if canonical.value is None else -canonical.value,
                   confidence_interval=None if bounds is None else (-bounds[1], -bounds[0]))


def infer_scalar(measurement, group, units, window, series, policy, identity, contrast=None):
    """Infer records from ordered replica tuples of times, values, states and receipts.

    Adapters own evidence validation and the inclusive window projection.
    Missing values or irregular retained timestamps disable temporal draws.
    """
    by_system = defaultdict(list)
    prefixes, distributions = {}, {}
    for replica, times, values, states, grid_receipt, evidence_receipt in series:
        valid = np.isfinite(values)
        n = int(valid.sum())
        block, effective = temporal_support(times, values, policy)
        if effective is not None and effective >= policy.min_effective and len(values) // block >= policy.min_blocks:
            prefixes[replica] = np.r_[0., np.cumsum(values)]
            rng = selected_rng(policy.seed, identity, group, replica, "temporal")
            distributions[replica] = [moving_block_mean(prefixes[replica], block, rng)
                                      for _ in range(policy.draws)]
        state = (ObservationState.OBSERVED if n else ObservationState.INVALID_DENOMINATOR
                 if states.size and np.all(states == ObservationState.INVALID_DENOMINATOR)
                 else ObservationState.MISSING_OBSERVATION)
        record = StatisticalRecord(
            measurement, group, (), units, window, "replica", replica[:2], replica, None,
            float(values[valid].mean()) if n else None, state, (replica,), (replica,) if n else (), n, None,
            None, None, None, "unsupported", "not_applicable", None, policy.seed, (block,),
            (grid_receipt,), (evidence_receipt,), effective_observations=(effective,),
            dependence_method="initial positive autocorrelation; twice g or configured override",
            sample_windows_ps=((float(times[0]), float(times[-1])) if times.size else None,),
        )
        if replica in distributions:
            record = _with_interval(record, distributions.pop(replica), policy, "moving_block")
        by_system[replica[:2]].append(record)
        yield record

    systems = {}
    for system, records in by_system.items():
        record = replace(_aggregate(records, "system"), small_replica_warning=len(records) < 5)
        if len(records) >= 2 and all(r.replica in prefixes for r in records):
            rng = selected_rng(policy.seed, identity, group, system, "hierarchical")
            def sample_replica(index):
                replica = records[index]
                return moving_block_mean(prefixes[replica.replica], replica.block_lengths[0], rng)

            draws = np.fromiter((hierarchical_mean(len(records), rng, sample_replica)
                                 for _ in range(policy.draws)), dtype=float, count=policy.draws)
            distributions[system] = draws
            record = _with_interval(record, draws, policy, "hierarchical_moving_block")
        systems[system] = record
        yield record
    if contrast is not None:
        low, high = sorted(contrast)
        left, right = systems[low], systems[high]
        record = _aggregate((left, right), "contrast")
        value = right.value - left.value if left.value is not None and right.value is not None else None
        record = replace(record, system=high, reference_system=low, value=value, replica_sd=None,
                         small_replica_warning=left.small_replica_warning or right.small_replica_warning,
                         observation_status=ObservationState.OBSERVED if value is not None
                         else ObservationState.MISSING_OBSERVATION, design="independent")
        if low in distributions and high in distributions:
            record = _with_interval(record, distributions[high] - distributions[low], policy,
                                    "direct_hierarchical_moving_block")
        yield ordered_contrast(record, reference=contrast[0], target=contrast[1])


def _aggregate(records, kind):
    values = [r.value for r in records if r.value is not None]
    return replace(
        records[0], record_kind=kind, replica=None, value=float(np.mean(values)) if values else None,
        observation_status=(ObservationState.OBSERVED if values else records[0].observation_status
                            if all(r.observation_status == records[0].observation_status for r in records)
                            else ObservationState.MISSING_OBSERVATION),
        expected_replicas=tuple(replica for r in records for replica in r.expected_replicas),
        contributing_replicas=tuple(replica for r in records for replica in r.contributing_replicas),
        eligible_count=sum(r.eligible_count for r in records),
        replica_sd=float(np.std(values, ddof=1)) if len(values) > 1 else None,
        confidence_interval=None, confidence_level=None, interval_method=None, uncertainty_status="unsupported",
        coverage_receipts=tuple(x for r in records for x in r.coverage_receipts),
        scientific_evidence_receipts=tuple(x for r in records for x in r.scientific_evidence_receipts),
        block_lengths=tuple(x for r in records for x in r.block_lengths), bootstrap_draws=0,
        effective_observations=tuple(x for r in records for x in r.effective_observations),
        sample_windows_ps=tuple(x for r in records for x in r.sample_windows_ps),
    )


def _with_interval(record, draws, policy, method):
    return replace(record, confidence_interval=interval(draws), confidence_level=.95, interval_method=method,
                   uncertainty_status="supported", bootstrap_draws=policy.draws)
