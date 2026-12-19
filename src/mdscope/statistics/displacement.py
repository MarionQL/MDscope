"""Saved-only, descriptive displacement estimates over original source blocks."""

from collections import defaultdict
from dataclasses import replace
from heapq import merge
import json

import numpy as np

from ..core.resources import available_bytes
from ..errors import needs
from ..analyses.displacement import (
    SOURCE_ROLE, continuous_positions, fit_diffusion, multi_origin_msd, positive_fit_lags, spans_fit_interval,
)
from ..contracts.outputs import ObservationState, PhysicalWindow, displacement_groups
from ..contracts.statistics import InferencePolicy, StatisticalRecord
from ..core.evidence_io import iter_evidence, profile_manifest_read_bytes
from .common import (admit_input, check_contrasts, common_window, contrast_record_bytes, covered_contrasts,
                     system_windows, validate_policy)
from .scalar import _aggregate, direct_contrasts, pair_window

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
    # Reserve the time/state vectors and the worst case of one Python block tuple per frame.
    if 4096 + 176 * n + 224 * len(atoms) > scratch:
        raise ValueError(needs("Displacement support", 4096 + 176 * n + 224 * len(atoms), scratch)
                         + "; run with more memory or narrow the source window")
    times, state = np.empty(n), np.empty(n, dtype=np.uint8)
    blocks, count, start = [], 0, None
    for batch in _project(manifest, root, window, group, read_budget):
        for t, status, linked in zip(batch.grid.time_ps, batch.state[:, 0, 0, 0], batch.values.data[:, 0, 0, 2],
                                     strict=True):
            times[count], state[count] = t, status
            # A row starts a block unless its recorded native-frame interval links it to an observed predecessor;
            # the window's first row always starts one.
            if (status != OBSERVED or not linked) and start is not None:
                blocks.append((start, count))
                start = None
            if status == OBSERVED and start is None:
                start = count
            count += 1
        del batch
    if start is not None:
        blocks.append((start, count))
    return times[:count], state[:count], blocks


def _increment_tile(manifest, root, window, group, read_budget, n, first, width):
    """The lateral increments of anchors ``first`` to ``first + width`` over the whole projected history."""
    increments = np.empty((n, width, 2))
    row = 0
    for batch in _project(manifest, root, window, group, read_budget):
        stop = row + len(batch.grid.time_ps)
        increments[row:stop] = batch.values.data[:, 0, first:first + width, :2]
        row = stop
        del batch
    return increments


def _add_block_sums(sums, increments, blocks, budget_bytes, single):
    """Add one anchor tile's summed squared displacements, by lag, over each continuity block.

    ``single`` keeps the first origin only; otherwise every origin of each
    block contributes (``multi_origin_msd``).
    """
    width = increments.shape[1]
    for start, stop in blocks:
        xyz = continuous_positions(increments[start:stop], budget_bytes=budget_bytes)
        size = len(xyz)
        if single:
            sums[:size] += np.einsum("ijk,ijk->i", xyz, xyz)
        elif size >= 3:
            lags, msd = multi_origin_msd(xyz, particle_batch=width)
            sums[:size] += msd * width * (size - lags)
        elif size == 2:
            sums[1] += np.sum(xyz[1] ** 2)
        del xyz


def _replica_curve(manifest, root, window, group, read_budget, scratch, *, single):
    atoms = dict(manifest.binding.displacement_cohorts).get(group)
    if atoms is None:
        return np.empty(0), np.empty(0, dtype=int), None, ABSENT
    times, state, blocks = _support(manifest, root, window, group, read_budget, scratch)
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
        # The projected increment tile spans the history. Summation and
        # FFT work only span the largest original continuity block.
        fixed = 4096 + 256 * n
        longest = max(stop - start for start, stop in blocks)
        bytes_per_particle = 16 * n + 1024 * longest
        tile = min(128, (scratch - fixed) // bytes_per_particle)
        if tile < 1:
            raise ValueError(needs("One particle's displacement FFT", fixed + bytes_per_particle, scratch)
                             + "; run with more memory or narrow the window")
        for first in range(0, len(atoms), tile):
            width = min(tile, len(atoms) - first)
            increments = _increment_tile(manifest, root, window, group, read_budget, n, first, width)
            _add_block_sums(sums, increments, blocks, scratch - fixed, single)
            del increments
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


def _summary(members):
    """The descriptive equal-replica system record of one system's replica records."""
    return replace(_aggregate(members, "system"), diffusion_fit=None, small_replica_warning=len(members) < 5)


def _contrast(left, right):
    """The direct ``right - left`` contrast of two system summaries on the window they share."""
    value = right.value - left.value if left.value is not None and right.value is not None else None
    state = OBSERVED if value is not None else ABSENT if ABSENT in (
        left.observation_status, right.observation_status) else MISSING
    return replace(_aggregate((left, right), "contrast"), system=right.system, reference_system=left.system,
                   value=value, observation_status=state, replica_sd=None, design="independent",
                   small_replica_warning=left.small_replica_warning or right.small_replica_warning)


def infer_displacement(request, sources, policy=InferencePolicy(), *, contrasts=(), budget_bytes=None,
                       incompatible=None):
    """Reduce canonical saved source evidence without any temporal resampling.

    Each system is reduced on its own window (``common.system_windows``; for
    a diffusion fit, the window its fit-capable replicas share), at its own
    cadence and lags, so no other system changes its records. A contrast
    recomputes both systems on the window they share. A pair with no shared
    coverage, or an MSD pair sampled at different lag intervals, is passed
    to ``incompatible(pair, reason)``, or refused without a reporter.
    """
    budget_bytes = available_bytes(budget_bytes)
    estimator = request.key.estimator_id
    single, diffusion = estimator == "single_origin_msd", estimator == "diffusion_coefficient"
    if not (single or diffusion or estimator == "multi_origin_msd"):
        raise ValueError("Expected a canonical displacement request")
    validate_policy(policy)
    if single and (contrasts or policy.window_ps is not None):
        raise ValueError("Single-origin MSD is a per-replica diagnostic from the original initial sample")
    if type(budget_bytes) is not int or budget_bytes < 4096:
        raise ValueError("Invalid displacement inference byte budget")
    metadata = 4096
    for source in sources.values():
        metadata += profile_manifest_read_bytes(source.root)
        if metadata >= budget_bytes:
            raise ValueError(needs("Displacement manifest metadata", metadata, budget_bytes) + "; run with more memory")
    remaining = budget_bytes - metadata
    manifests, systems, read_budget, available = admit_input(request, sources, remaining, manifests_reserved=True)
    contrasts = check_contrasts(contrasts, systems)
    # All replicas' lag values and counts (plus elapsed times for histories)
    # coexist for a group, with the contrast records held at once. The reader is already reserved.
    scratch = (available - 256 * sum(m.frames.stop - m.frames.start for m in manifests.values())
               - contrast_record_bytes(contrasts))
    interval = json.loads(dict(request.criterion_values)["fit_window_ps"]) if diffusion else None
    members = defaultdict(dict)
    for replica, manifest in manifests.items():
        members[replica[0]][replica] = manifest
    windows = system_windows(manifests, policy) if not (single or diffusion) else None
    if windows is not None:
        contrasts = covered_contrasts(contrasts, windows, incompatible)
    cohorts = [displacement_groups(m.binding) for m in manifests.values()]
    groups = sorted(set().union(*(cohort.keys() for cohort in cohorts)))
    for group in groups:
        built = {}

        def curve(replica, window):
            # One replica's lag curve on one window: its system's own, or a contrast's shared window.
            if (replica, window) not in built:
                manifest = manifests[replica]
                built[replica, window] = _replica_curve(manifest, sources[replica].root, window, group,
                                                        read_budget, scratch, single=single)
            return built[replica, window]

        if single:
            yield from _histories(request, manifests, {r: curve(r, m.window) for r, m in manifests.items()}, group)
            continue
        if diffusion:
            windows = {system: _diffusion_window(own, sources, policy, group, interval, read_budget, scratch)
                       for system, own in members.items()}
            kept = covered_contrasts(contrasts, windows, incompatible)
            yield from _diffusion_records(request, members, curve, group, windows, kept, interval)
        else:
            yield from _lag_records(request, members, curve, group, windows, contrasts, incompatible)


def _lag_records(request, members, curve, group, windows, contrasts, incompatible):
    """Multi-origin MSD records by physical lag: each system at its own lags, each contrast at its pair's.

    A system's lags are its own cadence times its own longest curve, on its
    own window. A contrast recomputes both systems on the window they share
    and needs them sampled at one cadence; otherwise it is passed to
    ``incompatible(pair, reason)``, or refused without a reporter.
    """
    def unit(systems, window_of, dt=None):
        curves = {r: curve(r, window_of(system)) for system in systems for r in members[system]}
        if dt is None:
            dt = _common_cadence(dt for _, _, dt, _ in curves.values() if dt is not None)
        size = max((len(values) for values, _, _, _ in curves.values()), default=0)
        lags = {(float(i * dt) if i else 0.): i for i in range(size if dt is not None else min(size, 1))}
        return curves, dt, lags

    own = {system: unit((system,), lambda _, system=system: windows[system]) for system in members}
    compared, refused = {}, set()
    for low, high in dict.fromkeys(tuple(sorted(pair)) for pair in contrasts):
        left, right = own[low][1], own[high][1]
        if left is not None and right is not None and not np.isclose(left, right, rtol=1e-8, atol=1e-8):
            refused.add((low, high))
            continue
        window = pair_window(windows[low], windows[high])
        compared[low, high] = unit((low, high), lambda _, window=window: window, left if left is not None else right)
    # Each unsupported comparison is reported as requested: in its order, once per requested order.
    for pair in contrasts:
        if tuple(sorted(pair)) in refused:
            if incompatible is None:
                raise ValueError(f"{LAG_CADENCE}: {pair[0]} and {pair[1]}")
            incompatible(pair, LAG_CADENCE)
    kept = [pair for pair in contrasts if tuple(sorted(pair)) in compared]

    def records(system, curves, lags, coordinate, window):
        i = lags[coordinate]
        for r, manifest in members[system].items():
            values, counts, _, unavailable = curves[r]
            count = int(counts[i]) if i < len(counts) else 0
            yield _record(request, manifest, group, (coordinate,), window, "Å²", float(values[i]) if count else None,
                          OBSERVED if count else unavailable, count)

    coordinates = sorted({lag for _, _, lags in (*own.values(), *compared.values()) for lag in lags})
    for coordinate in coordinates:
        summaries = {}
        for system, (curves, _, lags) in own.items():
            if coordinate in lags:
                replicas = list(records(system, curves, lags, coordinate, windows[system]))
                yield from replicas
                summaries[system] = _summary(replicas)
        yield from summaries.values()

        def canonical(low, high, coordinate=coordinate):
            curves, _, lags = compared[low, high]
            window = pair_window(windows[low], windows[high])
            left, right = (_summary(list(records(system, curves, lags, coordinate, window))) for system in (low, high))
            return _contrast(left, right)

        yield from direct_contrasts([pair for pair in kept if coordinate in compared[tuple(sorted(pair))][2]],
                                    canonical)


LAG_CADENCE = "Displacement contrasts need both systems sampled at one lag interval"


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
        times, states, blocks = _support(manifest, sources[replica].root, PhysicalWindow(start, stop),
                                         group, read_budget, scratch)
        size = max((end - begin for begin, end in blocks), default=0)
        if _can_fit(size, _cadence(times, replica), interval):
            eligible[replica] = manifest
        del times, states, blocks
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


def _diffusion_records(request, members, curve, group, windows, contrasts, interval):
    """Each system's diffusion fit on its own window; a contrast refits both systems on the window they share."""
    def fitted(system, window):
        curves = {r: curve(r, window) for r in members[system]}
        supported = {r: int(np.count_nonzero(counts)) for r, (_, counts, _, _) in curves.items()}
        admissible = {r: dt for r, (_, _, dt, _) in curves.items() if _can_fit(supported[r], dt, interval)}
        # The system fits its fit-capable replicas on the lags and cadence they all share; another
        # system never shortens or resamples it.
        common = min((supported[r] for r in admissible), default=0)
        common_dt = _common_cadence(admissible.values())
        records = []
        for r, (values, counts, dt, unavailable) in curves.items():
            size = common if r in admissible else supported[r]
            cadence = common_dt if r in admissible else dt
            coords = np.arange(size, dtype=float)
            if cadence is not None:
                coords *= cadence
            fit = fit_diffusion(coords, values[:size], counts[:size], fit_window_ps=interval)
            state = OBSERVED if fit.coefficient is not None else INVALID if size else unavailable
            records.append(_record(request, members[system][r], group, (), window, "nm²/ns", fit.coefficient, state,
                                   fit.points, fit=fit, sampled=bool(len(values))))
        return records

    summaries = {}
    for system in members:
        records = fitted(system, windows[system])
        yield from records
        summaries[system] = _summary(records)
    yield from summaries.values()

    def canonical(low, high):
        window = pair_window(windows[low], windows[high])
        if window == windows[low] == windows[high]:
            return _contrast(summaries[low], summaries[high])
        return _contrast(*(_summary(fitted(system, window)) for system in (low, high)))

    yield from direct_contrasts(contrasts, canonical)
