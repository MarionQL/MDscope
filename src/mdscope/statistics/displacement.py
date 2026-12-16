"""Saved-only, descriptive displacement estimates over original source blocks."""

from collections import defaultdict
from dataclasses import asdict, replace
from heapq import merge
import json

import numpy as np

from ..analyses.displacement import (
    SOURCE_ROLE, continuous_step, displacement_evidence, fit_diffusion, multi_origin_msd,
    positive_fit_lags, spans_fit_interval,
)
from ..contracts.outputs import ObservationState, PhysicalWindow, displacement_groups
from ..contracts.statistics import InferencePolicy, StatisticalRecord
from ..core.evidence_io import iter_evidence, profile_manifest_read_bytes
from .common import (admit_replicas, check_contrasts, common_window, compatible_contrasts, contrast_record_bytes,
                     system_windows, validate_policy)
from .scalar import _aggregate, direct_contrasts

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
    # Reserve the time/state/period vectors and the worst case of one
    # Python block tuple per frame, plus two adjacent rows and image scratch.
    if 4096 + 192 * n + 224 * len(atoms) > scratch:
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
    dt = None if single else _cadence(times, manifest.replica)
    if single:
        blocks = blocks[:1] if blocks and blocks[0][0] == 0 else []
    counts = np.zeros(n, dtype=np.int64)
    sums = np.zeros(n)
    for start, stop in blocks:
        size = stop - start
        counts[:size] += 1 if single else np.arange(size, 0, -1)
    if blocks:
        # The projected Cartesian tile spans the history. Unwrapping and
        # FFT work only span the largest original continuity block.
        fixed = 4096 + 256 * n
        longest = max(stop - start for start, stop in blocks)
        bytes_per_particle = 16 * n + 1024 * longest
        tile = min(128, (scratch - fixed) // bytes_per_particle)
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
                xyz = displacement_evidence(wrapped[start:stop], periods[start:stop], budget_bytes=scratch - fixed)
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


def _record(request, manifest, group, coordinate, window, units, value, state, count, *, fit=None, sampled=True):
    replica = manifest.replica
    start = max(window.start_ps, manifest.window.start_ps)
    stop = min(window.stop_ps, manifest.window.stop_ps)
    return StatisticalRecord(
        request.key, group, coordinate, units, window, "replica", replica[0], replica, None,
        value, state, (replica,), (replica,) if value is not None else (), count, None, None,
        None, None, "unsupported", "not_applicable", None, None, (), (manifest.grid_sha256,),
        (manifest.scientific_id,), sample_windows_ps=((start, stop) if sampled and start <= stop else None,),
        diffusion_fit=fit,
    )


def _descriptive(records, contrasts):
    by_system = defaultdict(list)
    for record in records:
        by_system[record.system].append(record)
        yield record
    systems = {}
    for system, members in by_system.items():
        summary = replace(_aggregate(members, "system"), diffusion_fit=None, small_replica_warning=len(members) < 5)
        systems[system] = summary
        yield summary

    def canonical(low, high):
        left, right = systems[low], systems[high]
        value = right.value - left.value if left.value is not None and right.value is not None else None
        state = OBSERVED if value is not None else ABSENT if ABSENT in (
            left.observation_status, right.observation_status) else MISSING
        return replace(_aggregate((left, right), "contrast"), system=high, reference_system=low,
                       value=value, observation_status=state, replica_sd=None, design="independent",
                       small_replica_warning=left.small_replica_warning or right.small_replica_warning)

    yield from direct_contrasts(contrasts, canonical)


def infer_displacement(request, sources, policy=InferencePolicy(), *, contrasts=(), budget_bytes=None,
                       incompatible=None):
    """Reduce canonical saved source evidence without any temporal resampling.

    Each system is reduced on its own window (``common.system_windows``; for
    a diffusion fit, the window its fit-capable replicas share), so no other
    system changes its records. A contrast needs both systems on one window:
    lag curves are not recomputed on a shorter shared window, so a contrast
    of systems with different windows is passed to ``incompatible(pair,
    reason)``, or refused without a reporter.
    """
    estimator = request.key.estimator_id
    single, diffusion = estimator == "single_origin_msd", estimator == "diffusion_coefficient"
    if not (single or diffusion or estimator == "multi_origin_msd"):
        raise ValueError("Expected a canonical displacement request")
    validate_policy(policy)
    if single and (contrasts or policy.window_ps is not None):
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
    contrasts = check_contrasts(contrasts, systems)
    # All replicas' lag values and counts (plus elapsed times for histories)
    # coexist for a group, with the contrast records held at once. Leave a
    # separate half for the projected reader.
    scratch = (remaining - read_budget - 256 * sum(m.frames.stop - m.frames.start for m in manifests.values())
               - contrast_record_bytes(contrasts))
    interval = json.loads(dict(request.criterion_values)["fit_window_ps"]) if diffusion else None
    windows = system_windows(manifests, policy) if not (single or diffusion) else None
    paired = _same_window(contrasts, windows, incompatible) if windows is not None else contrasts
    cohorts = [displacement_groups(m.binding) for m in manifests.values()]
    groups = sorted(set().union(*(cohort.keys() for cohort in cohorts)))
    for group in groups:
        if diffusion:
            by_system = defaultdict(dict)
            for replica, manifest in manifests.items():
                by_system[replica[0]][replica] = manifest
            windows = {system: _diffusion_window(members, sources, policy, group, interval, read_budget, scratch)
                       for system, members in by_system.items()}
            paired = _same_window(contrasts, windows, incompatible)
        curves = {r: _replica_curve(m, sources[r].root, m.window if single else windows[r[0]], group, read_budget,
                                   scratch, single=single) for r, m in manifests.items()}
        if single:
            yield from _histories(request, manifests, curves, group)
            continue
        if diffusion:
            yield from _diffusion_records(request, manifests, curves, group, windows, paired, interval)
        else:
            dt = _common_cadence(dt for _, _, dt, _ in curves.values() if dt is not None)
            size = max((len(values) for values, _, _, _ in curves.values()), default=0)
            for i in range(size if dt is not None else min(size, 1)):
                records = []
                for r, (values, counts, _, unavailable) in curves.items():
                    count = int(counts[i]) if i < len(counts) else 0
                    records.append(_record(request, manifests[r], group, (float(i * dt) if i else 0.,),
                                           windows[r[0]], "Å²", float(values[i]) if count else None,
                                           OBSERVED if count else unavailable, count))
                yield from _descriptive(records, paired)


def _same_window(contrasts, windows, incompatible):
    """The contrasts whose two systems cover one window; another is reported, or refused without a reporter."""
    return compatible_contrasts(contrasts, {system: (asdict(window),) for system, window in windows.items()},
                                "Displacement contrasts need both systems to cover one physical window", incompatible)


def _cadence(times, replica):
    if len(times) < 2:
        return None
    steps = np.diff(times)
    dt = float(steps[0])
    if not np.allclose(steps, dt, rtol=1e-8, atol=1e-8):
        raise ValueError(f"{replica}: multi-origin displacement requires regularly sampled source times")
    return dt


def _common_cadence(steps):
    cadence = list(steps)
    if not cadence:
        return None
    dt = cadence[0]
    if not np.allclose(cadence, dt, rtol=1e-8, atol=1e-8):
        raise ValueError("Displacement comparison requires common physical lag sampling")
    return dt


def _can_fit(n, dt, interval):
    if dt is None or n < 5 or not spans_fit_interval((n - 1) * dt, interval):
        return False
    return np.count_nonzero(positive_fit_lags(np.arange(n) * dt, interval)) >= 4


def _diffusion_window(manifests, sources, policy, group, interval, read_budget, scratch):
    # Equal coverage needs no extra admission pass. With unequal coverage,
    # a replica incapable of supporting the fit must not truncate others.
    if len({manifest.window for manifest in manifests.values()}) == 1:
        return common_window(manifests, policy)
    eligible = {}
    requested = PhysicalWindow(*policy.window_ps) if policy.window_ps is not None else None
    for replica, manifest in manifests.items():
        if not dict(manifest.binding.displacement_cohorts).get(group):
            continue
        start, stop = manifest.window.start_ps, manifest.window.stop_ps
        if requested is not None:
            start = max(start, requested.start_ps)
            stop = min(stop, requested.stop_ps)
        if not spans_fit_interval(stop - start, interval):
            continue
        times, states, periods, blocks = _support(manifest, sources[replica].root, PhysicalWindow(start, stop),
                                                   group, read_budget, scratch)
        size = max((end - begin for begin, end in blocks), default=0)
        if _can_fit(size, _cadence(times, replica), interval):
            eligible[replica] = manifest
        del times, states, periods, blocks
    return common_window(eligible or manifests, policy)


def _elapsed_samples(replica, times):
    return ((float(time), replica, i) for i, time in enumerate(times))


def _histories(request, manifests, curves, group):
    # Merge the already ordered elapsed-time axes with one entry per replica.
    samples = merge(*(_elapsed_samples(replica, times) for replica, (_, _, times, _) in curves.items()
                      if times is not None))
    envelope = PhysicalWindow(min(m.window.start_ps for m in manifests.values()),
                              max(m.window.stop_ps for m in manifests.values()))
    for time, replica, i in samples:
        values, counts, _, unavailable = curves[replica]
        count = int(counts[i])
        yield _record(request, manifests[replica], group, (time,), envelope, "Å²",
                      float(values[i]) if count else None, OBSERVED if count else unavailable, count)


def _diffusion_records(request, manifests, curves, group, windows, contrasts, interval):
    supported = {r: int(np.count_nonzero(counts)) for r, (_, counts, _, _) in curves.items()}
    admissible = {r: dt for r, (_, _, dt, _) in curves.items() if _can_fit(supported[r], dt, interval)}
    # Each system fits its fit-capable replicas on the lags they all support; another system never shortens it.
    common = defaultdict(lambda: 0)
    for r in admissible:
        common[r[0]] = min(common[r[0]], supported[r]) if r[0] in common else supported[r]
    common_dt = _common_cadence(admissible.values())
    records = []
    for r, (values, counts, dt, unavailable) in curves.items():
        size = common[r[0]] if r in admissible else supported[r]
        cadence = common_dt if r in admissible else dt
        coords = np.arange(size, dtype=float)
        if cadence is not None:
            coords *= cadence
        fit = fit_diffusion(coords, values[:size], counts[:size], fit_window_ps=interval)
        state = OBSERVED if fit.coefficient is not None else INVALID if size else unavailable
        records.append(_record(request, manifests[r], group, (), windows[r[0]], "nm²/ns", fit.coefficient, state,
                               fit.points, fit=fit, sampled=bool(len(values))))
    yield from _descriptive(records, contrasts)
