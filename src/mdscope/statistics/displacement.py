"""Saved-only, descriptive displacement estimates over original source blocks."""

from collections import defaultdict
from dataclasses import replace
import json

import numpy as np

from ..analyses.displacement import SOURCE_ROLE, continuous_step, displacement_evidence, fit_diffusion, multi_origin_msd
from ..contracts.outputs import ObservationState, PhysicalWindow, displacement_groups
from ..contracts.statistics import InferencePolicy, StatisticalRecord
from ..core.evidence_io import iter_evidence, profile_manifest_read_bytes
from .common import admit_replicas, common_window, validate_policy
from .scalar import _aggregate, ordered_contrast

OBSERVED = ObservationState.OBSERVED
ABSENT = ObservationState.ABSENT_POPULATION
MISSING = ObservationState.MISSING_OBSERVATION
INVALID = ObservationState.INVALID_DENOMINATOR


def _project(manifest, root, window, group, budget):
    return iter_evidence(manifest, root, replica=manifest.replica, key=manifest.binding.key, window=window,
                         groups=(group,), roles=(SOURCE_ROLE,), budget_bytes=budget)


def _support(manifest, root, window, group, read_budget, scratch):
    n = manifest.frames.stop - manifest.frames.start
    atoms = dict(manifest.binding.displacement_cohorts)[group]
    if 4096 + 192 * n + 160 * len(atoms) > scratch:
        raise ValueError("Displacement support exceeds byte budget. Raise budget_bytes or narrow the source window")
    times, state = np.empty(n), np.empty(n, dtype=np.uint8)
    periods = np.empty((n, 2))
    blocks, count, start, previous = [], 0, None, None
    for batch in _project(manifest, root, window, group, read_budget):
        for t, status, row in zip(batch.grid.time_ps, batch.state[:, 0, 0, 0], batch.values.data[:, 0], strict=True):
            times[count], state[count] = t, status
            if status != OBSERVED or (previous is not None and not continuous_step(previous, row)):
                if start is not None:
                    blocks.append((start, count))
                start = None
            if status == OBSERVED:
                if start is None:
                    start = count
                periods[count] = row[0, 2:]
                previous = row.copy()
            else:
                previous = None
            count += 1
        del batch
    if start is not None:
        blocks.append((start, count))
    return times[:count], state[:count], periods[:count], blocks


def _replica_curve(manifest, root, window, group, read_budget, scratch, *, single):
    atoms = dict(manifest.binding.displacement_cohorts).get(group)
    if atoms is None:
        return np.empty(0), np.empty(0, dtype=int), None, ABSENT
    times, state, periods, blocks = _support(manifest, root, window, group, read_budget, scratch)
    n = len(times)
    dt = None
    if not single and n > 1:
        steps = np.diff(times)
        dt = float(steps[0])
        if not np.allclose(steps, dt, rtol=1e-8, atol=1e-8):
            raise ValueError(f"{manifest.replica}: multi-origin displacement requires regularly sampled source times")
    if single:
        blocks = blocks[:1] if blocks and blocks[0][0] == 0 else []
    counts = np.zeros(n, dtype=np.int64)
    sums = np.zeros(n)
    for start, stop in blocks:
        size = stop - start
        counts[:size] += 1 if single else np.arange(size, 0, -1)
    if blocks:
        fixed = 4096 + 256 * n
        tile = min(128, (scratch - fixed) // (1024 * n))
        if tile < 1:
            raise ValueError("Displacement FFT exceeds byte budget for one particle. Raise budget_bytes or narrow the window")
        for first in range(0, len(atoms), tile):
            width = min(tile, len(atoms) - first)
            wrapped = np.empty((n, width, 2))
            row = 0
            for batch in _project(manifest, root, window, group, read_budget):
                stop = row + len(batch.grid.time_ps)
                wrapped[row:stop] = batch.values.data[:, 0, first:first + width, :2]
                row = stop
                del batch
            for start, stop in blocks:
                xyz = displacement_evidence(wrapped[start:stop], periods[start], budget_bytes=scratch - fixed)
                size = len(xyz)
                if single:
                    sums[:size] += np.einsum("ijk,ijk->i", xyz, xyz)
                elif size >= 3:
                    lags, msd = multi_origin_msd(xyz, particle_batch=width)
                    sums[:size] += msd * width * (size - lags)
                elif size == 2:
                    sums[1] += np.sum(xyz[1] ** 2)
                del xyz
            del wrapped
    if not np.isfinite(sums).all():
        raise ValueError("Displacement lag sums are not finite")
    np.divide(sums, counts * len(atoms), out=sums, where=counts > 0)
    unavailable = ABSENT if not atoms and np.any(state == ABSENT) else MISSING
    return sums, counts, times - times[0] if single and n else dt, unavailable


def _record(request, manifest, group, coordinate, window, units, value, state, count, *, fit=None):
    replica = manifest.replica
    return StatisticalRecord(
        request.key, group, coordinate, units, window, "replica", replica[:2], replica, None,
        value, state, (replica,), (replica,) if value is not None else (), count, None, None,
        None, None, "unsupported", "not_applicable", None, None, (), (manifest.grid_sha256,),
        (manifest.scientific_id,), sample_windows_ps=((max(window.start_ps, manifest.window.start_ps),
                                                       min(window.stop_ps, manifest.window.stop_ps)),),
        diffusion_fit=fit,
    )


def _descriptive(records, contrast):
    by_system = defaultdict(list)
    for record in records:
        by_system[record.system].append(record)
        yield record
    systems = {}
    for system, members in by_system.items():
        summary = replace(_aggregate(members, "system"), diffusion_fit=None, small_replica_warning=len(members) < 5)
        systems[system] = summary
        yield summary
    if contrast is not None:
        low, high = sorted(contrast)
        left, right = systems[low], systems[high]
        value = right.value - left.value if left.value is not None and right.value is not None else None
        state = OBSERVED if value is not None else ABSENT if ABSENT in (
            left.observation_status, right.observation_status) else MISSING
        direct = replace(_aggregate((left, right), "contrast"), system=high, reference_system=low,
                         value=value, observation_status=state, replica_sd=None, design="independent",
                         small_replica_warning=left.small_replica_warning or right.small_replica_warning)
        yield ordered_contrast(direct, reference=contrast[0], target=contrast[1])


def infer_displacement(request, sources, policy=InferencePolicy(), *, contrast=None, budget_bytes=None):
    """Reduce canonical saved source evidence without any temporal resampling."""
    estimator = request.key.estimator_id
    single, diffusion = estimator == "single_origin_msd", estimator == "diffusion_coefficient"
    if not (single or diffusion or estimator == "multi_origin_msd"):
        raise ValueError("Expected a canonical displacement request")
    validate_policy(policy)
    if single and (contrast is not None or policy.window_ps is not None):
        raise ValueError("Single-origin MSD is a per-replica diagnostic from the original initial sample")
    if budget_bytes is None:
        budget_bytes = json.loads(dict(request.resources)["budget_bytes"])
    if type(budget_bytes) is not int or budget_bytes < 4096:
        raise ValueError("Invalid displacement inference byte budget")
    metadata = 4096
    for source in sources.values():
        metadata += profile_manifest_read_bytes(source.root)
        if metadata >= budget_bytes:
            raise ValueError("Displacement manifest metadata exceeds byte budget before decoding")
    remaining = budget_bytes - metadata
    read_budget = remaining // 2
    manifests, systems = admit_replicas(request, sources, budget_bytes=read_budget)
    if contrast is not None and (len(contrast) != 2 or len(set(contrast)) != 2 or set(contrast) != set(systems)):
        raise ValueError("Choose two explicitly configured independent systems")
    scratch = remaining - read_budget - 256 * sum(m.frames.stop - m.frames.start for m in manifests.values())
    window = common_window(manifests, policy) if not single else None
    cohorts = [displacement_groups(m.binding) for m in manifests.values()]
    groups = sorted(set().union(*(cohort.keys() for cohort in cohorts)))
    for group in groups:
        curves = {r: _replica_curve(m, sources[r].root, m.window if single else window, group, read_budget, scratch,
                                   single=single) for r, m in manifests.items()}
        if single:
            yield from _histories(request, manifests, curves, group)
            continue
        cadence = [dt for _, _, dt, _ in curves.values() if dt is not None]
        dt = cadence[0] if cadence else None
        if dt is not None and not np.allclose(cadence, dt, rtol=1e-8, atol=1e-8):
            raise ValueError("Displacement comparison requires common physical lag sampling")
        if diffusion:
            interval = json.loads(dict(request.criterion_values)["fit_window_ps"])
            yield from _diffusion_records(request, manifests, curves, group, window, contrast, dt, interval)
        else:
            size = max((len(values) for values, _, _, _ in curves.values()), default=0)
            for i in range(size if dt is not None else min(size, 1)):
                records = []
                for r, (values, counts, _, unavailable) in curves.items():
                    count = int(counts[i]) if i < len(counts) else 0
                    records.append(_record(request, manifests[r], group, (float(i * dt) if i else 0.,),
                                           window, "Å²", float(values[i]) if count else None,
                                           OBSERVED if count else unavailable, count))
                yield from _descriptive(records, contrast)


def _histories(request, manifests, curves, group):
    # The numerical writer requires contiguous ranges by metric coordinate.
    samples = defaultdict(list)
    for replica, (_, _, times, _) in curves.items():
        if times is not None:
            for i, time in enumerate(times):
                samples[float(time)].append((replica, i))
    envelope = PhysicalWindow(min(m.window.start_ps for m in manifests.values()),
                              max(m.window.stop_ps for m in manifests.values()))
    for time, occurrences in sorted(samples.items()):
        for replica, i in occurrences:
            values, counts, _, unavailable = curves[replica]
            count = int(counts[i])
            yield _record(request, manifests[replica], group, (time,), envelope, "Å²",
                          float(values[i]) if count else None, OBSERVED if count else unavailable, count)


def _diffusion_records(request, manifests, curves, group, window, contrast, dt, interval):
    # Each replica contributes a contiguous supported positive-lag prefix. A
    # replica that cannot span the fit interval has no coefficient and does
    # not shorten the interval for other independent replicas.
    supported = {r: int(np.count_nonzero(counts)) for r, (_, counts, _, _) in curves.items()}
    common = min((n for n in supported.values() if dt is not None and n > 1
                  and ((n - 1) * dt >= interval[1]
                       or np.isclose((n - 1) * dt, interval[1], rtol=1e-10, atol=1e-10))), default=0)
    records = []
    for r, (values, counts, _, unavailable) in curves.items():
        size = min(common or supported[r], supported[r])
        coords = np.arange(size) * dt if dt is not None else np.empty(0)
        fit = fit_diffusion(coords, values[:size], counts[:size], fit_window_ps=interval)
        state = OBSERVED if fit.coefficient is not None else ABSENT if unavailable == ABSENT else INVALID
        records.append(_record(request, manifests[r], group, (), window, "nm²/ns", fit.coefficient, state,
                               fit.points, fit=fit))
    yield from _descriptive(records, contrast)
