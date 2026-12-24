"""Saved-only categorical composition-enrichment inference from matched local and reference counts.

A replica's fold for type ``s`` is the approved matched composition fold of
its pooled frame counts, ``(ΣC_s/ΣΣC)/(ΣA_s/ΣΣA)``: the local mole fraction
of the contact region over the matched reference mole fraction, each pooled
over the replica's observed frames. Frame counts stay paired: temporal
draws resample whole frames (all four counts together) in moving blocks
and recompute the fold within each draw. An entirely empty local
composition (``ΣΣC = 0``) or a reference without that type (``ΣA_s = 0``)
leaves the fold undefined, never zero; a type absent from a nonempty local
composition has fold zero. A draw whose resampled fold is undefined makes
the interval unsupported rather than being dropped. Equal-replica system
means and direct contrasts are the shared scalar engine's. No occupancy
screen applies: the groups are categorical types, not interaction
identities.
"""

from dataclasses import asdict

import numpy as np

from ..core.resources import available_bytes
from ..errors import needs
from ..contracts.outputs import ObservationState
from ..contracts.statistics import InferencePolicy
from ..core.evidence_io import iter_evidence
from .common import covered_contrasts, admit_input, check_contrasts, system_windows, contrast_record_bytes, validate_policy
from .scalar import infer_scalar

ROLES = ("local_count", "local_total", "available_count", "available_total")


def composition_fold(counts):
    """Matched fold of pooled ``(C_s, ΣC, A_s, ΣA)`` frame rows; NaN when undefined."""
    local, local_total, available, available_total = np.sum(counts, axis=0)
    if local_total <= 0 or available <= 0 or available_total <= 0:
        return np.nan
    return float(local * available_total / (local_total * available))


def fold_influence(counts):
    """Per-frame linearization of the pooled fold, the dependence diagnostic for its draws.

    With frame totals ``T_t = ΣC`` and ``D_t = ΣA``, ``x = ΣC_s/ΣT`` and
    ``y = ΣA_s/ΣD``, the fold is ``x/y`` and frame ``t`` contributes
    ``(C_t − x T_t)/(y T̄) − x (A_t − y D_t)/(y² D̄)``, with ``T̄`` and ``D̄``
    the per-frame mean totals. Undefined folds or missing frames give NaN, which
    leaves the replica without temporal draws.
    """
    counts = np.asarray(counts, dtype=float)
    if not np.isfinite(counts).all() or not np.isfinite(composition_fold(counts)):
        return (np.full(len(counts), np.nan),)
    n = len(counts)
    local, local_total, available, available_total = counts.T
    x = local.sum() / local_total.sum()
    y = available.sum() / available_total.sum()
    return ((local - x * local_total) / (y * local_total.sum() / n)
            - x * (available - y * available_total) / (y * y * available_total.sum() / n),)


def _replica_series(manifest, root, replica, key, window, group, budget):
    """Window-projected times, states and paired count rows of one type in one replica."""
    size = manifest.frames.stop - manifest.frames.start
    times, state = np.empty(size), np.empty(size, np.uint8)
    counts = np.full((size, len(ROLES)), np.nan)
    present = any(stream.group == group for stream in manifest.streams)
    probe = group if present else manifest.streams[0].group
    used = {}
    stop = 0
    for batch in iter_evidence(manifest, root, replica=replica, key=key, window=window, groups=(probe,),
                               roles=ROLES if present else ROLES[:1], budget_bytes=budget):
        start = used.get(batch.role, 0)
        stop = used[batch.role] = start + len(batch.grid.time_ps)
        times[start:stop] = batch.grid.time_ps
        state[start:stop] = batch.state[:, 0] if present else ObservationState.ABSENT_POPULATION
        if present:
            observed = batch.state[:, 0] == ObservationState.OBSERVED
            counts[start:stop, ROLES.index(batch.role)] = np.where(observed, batch.values[:, 0].filled(0), np.nan)
        del batch
    if not stop:
        raise ValueError(f"Replica {replica} has no sampled frame in the inference window "
                         f"[{window.start_ps}, {window.stop_ps}] ps")
    return replica, times[:stop], counts[:stop], state[:stop], manifest.grid_sha256, manifest.scientific_id


def infer_composition(request, sources, policy=InferencePolicy(), *, contrasts=(), budget_bytes=None,
                      incompatible=None):
    """Yield every type's replica, equal-replica system and optional direct contrast fold records.

    ``sources`` maps each replica to its ``contracts.statistics.ReplicaSource``
    and passes the shared admission. Types are the union over every replica's
    published ``(type, region)`` groups; a replica without a type has an
    absent population there. ``contrasts`` holds ordered pairs of configured systems.
    """
    budget_bytes = available_bytes(budget_bytes)
    if request.key.estimator_id != "composition_enrichment":
        raise ValueError("Composition inference requires an exact composition-enrichment request")
    validate_policy(policy)
    manifests, systems, read_budget, available = admit_input(request, sources, budget_bytes)
    contrasts = check_contrasts(contrasts, systems)
    frames = sum(m.frames.stop - m.frames.start for m in manifests.values())
    # Paired counts, times and states of every replica for one type, plus the draw distributions.
    charge = (frames * (8 * len(ROLES) + 9) * 3 + 32 * policy.draw_budget * (len(manifests) + len(systems) + 1)
              + contrast_record_bytes(contrasts))
    if charge > available:
        raise ValueError(needs("Composition counts and draws", charge, available) + "; run with more memory")
    windows = system_windows(manifests, policy)
    contrasts = covered_contrasts(contrasts, windows, incompatible)
    identity = (asdict(request.key), asdict(policy),
                [(r, m.scientific_id, asdict(systems[r[0]])) for r, m in manifests.items()])
    groups = sorted({stream.group for m in manifests.values() for stream in m.streams})
    for group in groups:
        series = (_replica_series(manifest, sources[replica].root, replica, request.key, windows[replica[0]], group,
                                  read_budget) for replica, manifest in manifests.items())
        yield from infer_scalar(request.key, group, "Fold", windows, series, policy, identity, contrasts,
                                nonlinear=composition_fold, diagnostics=fold_influence)
