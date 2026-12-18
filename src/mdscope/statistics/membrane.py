"""Saved-only inference of #353 membrane geometry and lipid order.

Thickness, bilayer-normal deviation and signed surface distance are framewise
scalars: a replica averages its observed frames, and the shared scalar engine
supplies moving-block draws, equal-replica system means and direct contrasts.
Lipid order keeps its weights. A frame carries the sum of per-molecule
equal-site means and the number of contributing molecules. A replica's
estimate is ``Σ sum / Σ molecules`` over its observed frames, so every
(molecule, frame) observation weighs equally and sites are never pooled
across molecules. Temporal draws resample whole frames (sum and count
together) in moving blocks and recompute the quotient. Whole-leaflet APL
inference stays in ``statistics.dispatch``.
"""

from dataclasses import asdict

import numpy as np

from ..core.resources import available_bytes
from ..errors import needs
from ..contracts.outputs import ObservationState
from ..contracts.statistics import InferencePolicy
from ..core.evidence_io import iter_evidence
from ..core.molecules import residue_number
from .common import covered_contrasts, admit_input, check_contrasts, system_windows, contrast_record_bytes, validate_policy
from .scalar import infer_scalar

# The framewise value role and the record units of each scalar estimator.
_SCALARS = {"thickness": ("separation", "Å"), "bilayer_normal": ("normal_deviation", "°"),
            "signed_surface_distance": ("signed_surface_distance", "Å")}
_ORDER_ROLES = ("molecule_order_sum", "ordered_molecule_count")


def order_quotient(rows):
    """Equal-molecule mean of ``[frame, (sum, molecules)]`` rows; NaN without a contributing molecule."""
    total, molecules = np.sum(rows, axis=0)
    return float(total / molecules) if molecules > 0 else np.nan


def order_influence(rows):
    """Per-frame linearization ``(S_t − r M_t)/M̄`` of the pooled quotient, its dependence diagnostic."""
    rows = np.asarray(rows, dtype=float)
    ratio = order_quotient(rows) if np.isfinite(rows).all() else np.nan
    if not np.isfinite(ratio):
        return (np.full(len(rows), np.nan),)
    return ((rows[:, 0] - ratio * rows[:, 1]) / rows[:, 1].mean(),)


def _series(manifest, root, replica, key, window, group, roles, budget):
    """Window-projected times, states and role columns of one group; an unpublished group is absent."""
    size = manifest.frames.stop - manifest.frames.start
    times, state = np.empty(size), np.empty(size, np.uint8)
    columns = np.full((size, len(roles)), np.nan)
    present = any(stream.group == group for stream in manifest.streams)
    used, stop = {}, 0
    for batch in iter_evidence(manifest, root, replica=replica, key=key, window=window,
                               groups=(group if present else manifest.streams[0].group,),
                               roles=roles if present else roles[:1], budget_bytes=budget):
        start = used.get(batch.role, 0)
        stop = used[batch.role] = start + len(batch.grid.time_ps)
        times[start:stop] = batch.grid.time_ps
        state[start:stop] = batch.state[:, 0] if present else ObservationState.ABSENT_POPULATION
        if present:
            observed = batch.state[:, 0] == ObservationState.OBSERVED
            columns[start:stop, roles.index(batch.role)] = np.where(observed, batch.values[:, 0].filled(0), np.nan)
        del batch
    if not stop:
        raise ValueError(f"Replica {replica} has no sampled frame in the inference window "
                         f"[{window.start_ps}, {window.stop_ps}] ps")
    return times[:stop], columns[:stop], state[:stop]


def infer_membrane(request, sources, policy=InferencePolicy(), *, contrasts=(), budget_bytes=None,
                   incompatible=None):
    """Yield every group's replica, equal-replica system and optional direct contrast records.

    ``sources`` maps each replica to its ``contracts.statistics.ReplicaSource``
    and passes the shared admission. Groups are the union of the replicas'
    published groups (residues by canonical key); a replica without a group
    has an absent population there. ``contrasts`` holds ordered pairs of configured systems.
    """
    budget_bytes = available_bytes(budget_bytes)
    estimator = request.key.estimator_id
    if estimator not in _SCALARS and estimator != "lipid_order":
        raise ValueError("Membrane inference requires an exact thickness, bilayer-normal, "
                         "signed-surface-distance or lipid-order request")
    validate_policy(policy)
    manifests, systems, read_budget, available = admit_input(request, sources, budget_bytes)
    contrasts = check_contrasts(contrasts, systems)
    frames = sum(m.frames.stop - m.frames.start for m in manifests.values())
    # One group's times, states, role columns and frame values in every replica, plus the draw distributions.
    charge = (frames * 64 * 3 + 32 * policy.draws * (len(manifests) + len(systems) + 1)
              + contrast_record_bytes(contrasts))
    if charge > available:
        raise ValueError(needs("Membrane inference series and draws", charge, available) + "; run with more memory")
    windows = system_windows(manifests, policy)
    contrasts = covered_contrasts(contrasts, windows, incompatible)
    identity = (asdict(request.key), asdict(policy),
                [(r, m.scientific_id, asdict(systems[r[0]])) for r, m in manifests.items()])
    order = estimator == "lipid_order"
    roles = _ORDER_ROLES if order else (_SCALARS[estimator][0],)
    units = "dimensionless" if order else _SCALARS[estimator][1]
    residues = request.grouping == ("residue", "surface")
    for group in sorted({stream.group for m in manifests.values() for stream in m.streams}):
        def series(group=group):
            for replica, manifest in manifests.items():
                times, columns, state = _series(manifest, sources[replica].root, replica, request.key, windows[replica[0]],
                                                group, roles, read_budget)
                yield (replica, times, columns if order else columns[:, 0], state, manifest.grid_sha256,
                       manifest.scientific_id)

        yield from infer_scalar(request.key, group, units, windows, series(), policy, identity, contrasts,
                                coordinate=(residue_number(group[0]),) if residues else (),
                                **({"nonlinear": order_quotient, "diagnostics": order_influence} if order else {}))
