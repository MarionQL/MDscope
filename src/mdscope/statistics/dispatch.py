"""Saved-only scalar inference from topology-attested APL evidence."""

from collections import defaultdict
from dataclasses import asdict, dataclass, replace
from pathlib import Path

import numpy as np

from ..contracts.outputs import EvidenceBinding, ObservationState, PhysicalWindow
from ..contracts.statistics import InferencePolicy, StatisticalRecord
from ..core.evidence_io import iter_evidence, load_evidence_manifest, verify_evidence
from .common import interval, moving_block_mean, selected_rng, temporal_support


@dataclass(frozen=True)
class ReplicaEvidence:
    """Configured scientific identity bound to this replica's exact evidence.

    Composition and selected_population identify molecular species with counts.
    Chemistry and condition are explicit immutable configuration identifiers.
    The caller supplies declarations from the configured system and attaches
    each to its independently checked topology binding.
    """

    root: Path
    binding: EvidenceBinding
    composition: tuple[tuple[str, int], ...]
    selected_population: tuple[tuple[str, int], ...]
    chemistry: str
    condition: str


def _admit(request, saved, budget_bytes):
    manifests, definitions = {}, {}
    for replica, evidence in sorted(saved.items()):
        manifest = load_evidence_manifest(evidence.root)
        signature = (tuple(sorted(evidence.composition)), tuple(sorted(evidence.selected_population)),
                     evidence.chemistry, evidence.condition)
        for population in signature[:2]:
            if (not population or len(dict(population)) != len(population)
                    or any(not name or type(n) is not int or n <= 0 for name, n in population)):
                raise ValueError("Invalid configured composition or selected APL population")
        if (not all(signature[2:]) or any(n > dict(signature[0]).get(name, 0)
                                         for name, n in signature[1])):
            raise ValueError("Invalid configured chemistry, condition or selected population")
        if definitions.setdefault(replica[:2], signature) != signature:
            raise ValueError(f"Incompatible scientific replica definitions for {replica[:2]}")
        if (manifest.binding != evidence.binding or manifest.binding.key != request.key
                or manifest.replica != replica or manifest.binding.grouping_axes != ("leaflet",)
                or manifest.coordinate_role != "source" or manifest.dependencies
                or {stream.group for stream in manifest.streams} != {("lower",), ("upper",)}):
            raise ValueError(f"Incompatible saved APL identity for {replica}")
        verify_evidence(manifest, evidence.root, budget_bytes=budget_bytes)
        manifests[replica] = manifest
    return manifests, definitions


def _replica_series(replica, manifest, root, window, group, budget_bytes):
    n = manifest.frames.stop - manifest.frames.start
    times, ratios = np.empty(n), np.empty(n)
    states = np.empty(n, dtype=np.uint8)
    used = 0
    area = None
    for batch in iter_evidence(manifest, root, replica=replica, key=manifest.binding.key,
                               window=window, groups=(group,),
                               roles=("projected_area", "eligible_lipid_count"), budget_bytes=budget_bytes):
        if batch.role == "projected_area":
            area = batch.values[:, 0].filled(0)
            continue
        counts = batch.values[:, 0].filled(0)
        observed = batch.state[:, 0] == ObservationState.OBSERVED
        stop = used + len(counts)
        times[used:stop] = batch.grid.time_ps
        states[used:stop] = batch.state[:, 0]
        ratios[used:stop] = np.divide(area, counts, where=observed, out=np.full(len(counts), np.nan))
        used = stop
    return times[:used], ratios[:used], states[:used]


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


def infer_measurement(request, saved, policy=InferencePolicy(), *, budget_bytes=64 << 20, contrast=None):
    """Yield exact replica, equal-system and optional direct contrast records.

    The inputs are independently configured evidence roots and local binding
    receipts. A comparison uses the inclusive intersection of physical
    coverage. Each replica keeps its original sample times and ordering.
    """
    if (request.key.estimator_id != "area_per_lipid" or request.key.scientific_id != request.scientific_fingerprint()
            or not saved):
        raise ValueError("Saved inference requires an exact APL request and evidence")
    settings = (policy.draws, policy.min_effective, policy.min_blocks)
    if (any(type(value) is not int or value < 1 for value in settings)
            or (policy.block_frames is not None
                and (type(policy.block_frames) is not int or policy.block_frames < 1))
            or type(policy.seed) is not int or policy.seed < 0 or type(budget_bytes) is not int):
        raise ValueError("Invalid inference policy or byte budget")
    # Keep the projected reader and all scalar scratch within separate halves.
    read_budget = budget_bytes // 2
    manifests, definitions = _admit(request, saved, read_budget)
    n_frames = sum(m.frames.stop - m.frames.start for m in manifests.values())
    if 192 * n_frames + 32 * policy.draws * (len(saved) + len(definitions) + 1) > read_budget:
        raise ValueError("Scalar inference exceeds byte budget")
    if contrast is not None and (len(contrast) != 2 or len(set(contrast)) != 2
                                 or set(contrast) != set(definitions)):
        raise ValueError("Choose two explicitly configured independent systems")
    bounds = PhysicalWindow(*policy.window_ps) if policy.window_ps is not None else None
    starts = [m.window.start_ps for m in manifests.values()]
    stops = [m.window.stop_ps for m in manifests.values()]
    if bounds is not None:
        starts.append(bounds.start_ps)
        stops.append(bounds.stop_ps)
    window = PhysicalWindow(max(starts), min(stops))
    identity = (asdict(request.key), asdict(window), asdict(policy),
                [(r, m.scientific_id, definitions[r[:2]]) for r, m in manifests.items()])
    for group in (("lower",), ("upper",)):
        yield from _infer_group(request, saved, manifests, window, group, policy, read_budget, identity, contrast)


def _infer_group(request, saved, manifests, window, group, policy, budget, identity, contrast):
    by_system = defaultdict(list)
    prefixes, distributions = {}, {}
    for replica, manifest in manifests.items():
        times, values, states = _replica_series(replica, manifest, saved[replica].root, window, group, budget)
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
            request.key, group, (), "Å²/lipid", window, "replica", replica[:2], replica, None,
            float(values[valid].mean()) if n else None, state, (replica,), (replica,) if n else (), n, None,
            None, None, None, "unsupported", "not_applicable", None, policy.seed, (block,),
            (manifest.grid_sha256,), (manifest.scientific_id,), effective_observations=(effective,),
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
            draws = np.empty(policy.draws)
            for index in range(policy.draws):
                chosen = rng.integers(len(records), size=len(records))
                draws[index] = np.mean([moving_block_mean(prefixes[records[i].replica],
                                                          records[i].block_lengths[0], rng) for i in chosen])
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
