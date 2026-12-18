"""Saved inference for estimators which persist one reduced observation per frame."""

from dataclasses import asdict
import json

import numpy as np

from ..errors import needs
from ..contracts.measurements import DSSP_STATES, estimator_definition
from ..contracts.outputs import ObservationState, RMSD_CORRESPONDENCE_PREFIX
from ..core.evidence_io import iter_evidence
from ..core.molecules import residue_number
from .common import (covered_contrasts, KEY_BYTES, admit_manifest_metadata, admit_replicas, check_contrasts, system_windows,
                     compatible_contrasts, contrast_record_bytes, temporal_support, validate_policy)
from .scalar import infer_scalar


def _column(replica, manifest, root, window, role, group, budget_bytes):
    """Copy one projected scalar column while retaining its observed-frame mask and original times."""
    count = manifest.frames.stop - manifest.frames.start
    times, values, state = np.empty(count), np.empty(count), np.empty(count, dtype=np.uint8)
    used = 0
    for batch in iter_evidence(manifest, root, replica=replica, key=manifest.binding.key,
                               window=window, groups=(group,), roles=(role,), budget_bytes=budget_bytes):
        stop = used + len(batch.grid.time_ps)
        times[used:stop] = batch.grid.time_ps
        state[used:stop] = batch.state[:, 0]
        values[used:stop] = np.where(batch.state[:, 0] == ObservationState.OBSERVED,
                                     batch.values.data[:, 0], np.nan)
        used = stop
    if not used:
        raise ValueError(f"{replica} has no observations sampled inside its system's physical window")
    return times[:used], values[:used], state[:used]


def _infer_occupancies(request, manifests, matrices, groups, coordinate, cohort, windows, policy, identity,
                       contrasts):
    """Project joint indicator frames onto pointwise occupancies with the same bootstrap indices."""
    support = {}

    def joint_support(replica, rows):
        """Block and effective support of every category's indicator on the same frames."""
        if (replica, rows.start, rows.stop) not in support:
            times, _, indicators = matrices[replica]
            diagnostics = [temporal_support(times[rows], column, policy) for column in indicators[rows].T]
            effective = [count for _, count in diagnostics]
            support[replica, rows.start, rows.stop] = (
                max(block for block, _ in diagnostics),
                min(effective) if all(count is not None for count in effective) else None)
        return support[replica, rows.start, rows.stop]

    for index, group in enumerate(groups):
        series = ((replica, times, indicators[:, index], state, manifests[replica].grid_sha256,
                   manifests[replica].scientific_id) for replica, (times, state, indicators) in matrices.items())
        yield from infer_scalar(request.key, group, "Fraction", windows, series, policy, identity, contrasts,
                                coordinate=coordinate, joint_support=joint_support, draw_group=cohort)


def _conformational_categories(request, sources, manifests, windows, inventory, read_budget):
    """Join each configured bin's indicator on one replica-local frame grid before inference."""
    bins = json.loads(dict(request.criterion_values)["bins"])
    groups = tuple((request.key.run_id, item[0]) for item in bins)
    if inventory != dict.fromkeys(groups, "indicator"):
        raise ValueError("Conformational evidence must contain every exact configured state bin")
    matrices = {}
    for replica, manifest in manifests.items():
        times, values, states = _column(replica, manifest, sources[replica].root, windows[replica[0]],
                                        "eligible_state", groups[0], read_budget)
        indicators = np.empty((len(values), len(groups)))
        indicators[:, 0] = values
        for index, group in enumerate(groups[1:], start=1):
            phase, values, state = _column(replica, manifest, sources[replica].root, windows[replica[0]],
                                            "eligible_state", group, read_budget)
            if not np.array_equal(phase, times) or not np.array_equal(state, states):
                raise ValueError("Conformational states must share exact observed-frame coverage")
            indicators[:, index] = values
        if not np.all(indicators[states == ObservationState.OBSERVED].sum(axis=1) == 1):
            raise ValueError("An observed conformation must belong to exactly one configured state bin")
        matrices[replica] = (times, states, indicators)
    return matrices, groups


def _dssp_occupancies(request, sources, windows, units, inventories, resolve, categories, read_budget, policy,
                      identity):
    """Read full residue assignments and reduce named states on their shared assigned-frame denominator.

    Each residue's states are drawn jointly over the systems that publish
    it; ``resolve`` gives those replicas and contrasts when it is inferred.
    """
    for group, unit in units.items():
        if (len(group) != 2 or unit != "DSSP code" or group[1].rsplit(":", 2)[0] != group[0]):
            raise ValueError("DSSP inference requires exact canonical chain and residue identities")
    # Different residues may hold one position in different systems; they are different groups.
    for held in inventories.values():
        if len({(group[0], residue_number(group[1])) for group in held}) != len(held):
            raise ValueError("DSSP sequence profiles require unique numeric positions within each chain")
    codes = tuple(tuple(DSSP_STATES.index(code) for code in states) for states in categories.values())
    for group in sorted(units):
        published, pairs = resolve(group)
        matrices = {}
        for replica, manifest in published.items():
            times, values, state = _column(replica, manifest, sources[replica].root, windows[replica[0]],
                                           "residue_state", group, read_budget)
            assigned = state == ObservationState.OBSERVED
            indicators = np.full((len(values), len(codes)), np.nan)
            for index, assigned_codes in enumerate(codes):
                indicators[assigned, index] = np.isin(values[assigned], assigned_codes)
            matrices[replica] = times, state, indicators
        state_groups = tuple((*group, name) for name in categories)
        yield from _infer_occupancies(request, published, matrices, state_groups, (residue_number(group[1]),), group,
                                      windows, policy, identity, pairs)
        del published, pairs, matrices


def infer_framewise(request, sources, policy, *, budget_bytes, contrasts=(), incompatible=None):
    """Yield scalar inference from one framewise role on exact comparable groups.

    Every replica of one system must publish the same groups and units and,
    for RMSD, bind one canonical fit and measurement correspondence. Systems
    may differ (oligomers of different size): each group is inferred over the
    systems that publish it, and a contrast needs its two systems to publish
    the group with the same unit and correspondence; another is passed to
    ``incompatible(pair, reason)`` or, with no reporter, refused. A group's
    replicas and contrasts are resolved when it is inferred and released
    after it. Each system's own window and draw identity serve all its groups, so a
    system's estimates do not depend on which groups the other systems
    publish. Configured conformational bins are one joint category set that
    every replica must publish whole.
    """
    validate_policy(policy)
    definition = estimator_definition(request.key.estimator_id)
    role, = definition.required_evidence_roles
    read_budget, available, retained = admit_manifest_metadata(definition.id, sources.values(), budget_bytes)
    manifests, systems = admit_replicas(request, sources, budget_bytes=read_budget)
    n_replicas = len(manifests)
    frames = sum(m.frames.stop - m.frames.start for m in manifests.values())
    streams = max(len(m.streams) for m in manifests.values())
    # Retain one group, FFT and moving-block scratch, per-replica/group
    # records, system draws and occurrence-by-replica counter keys; the
    # group inventories of every system and their union; and one group's
    # replicas, systems and contrasts while it is inferred.
    scratch = (512 * frames + 128 * policy.draws * (len(systems) + 2) + 512 * n_replicas ** 2
               + contrast_record_bytes(contrasts)
               + KEY_BYTES * (streams * (len(systems) + 2) + n_replicas + len(systems) + len(contrasts)))
    dssp_states = None
    if role == "residue_state":
        dssp_states = json.loads(dict(request.criterion_values).get("state_groups", "null"))
        dssp_states = dssp_states or {code: code for code in DSSP_STATES}
        scratch += 64 * frames * len(dssp_states)
    elif role == "eligible_state":
        scratch += 64 * frames * streams
    if scratch > available - retained:
        raise ValueError(needs(f"{definition.id} framewise inference", scratch, available - retained) + "; run with more memory")
    contrasts = check_contrasts(contrasts, systems)
    units, inventories, references = {}, {}, {}
    for replica, manifest in manifests.items():
        if definition.id == "rmsd":
            correspondence = manifest.binding.fit_correspondence
            if (not manifest.fit_reference_id or not (correspondence or "").startswith(RMSD_CORRESPONDENCE_PREFIX)
                    or references.setdefault(replica[0], correspondence) != correspondence):
                raise ValueError("RMSD inference requires matching canonical fit and measurement reference sites "
                                 f"within {replica[0]}")
        published = {stream.group: stream.unit for stream in manifest.streams}
        if (any(stream.role != role or stream.intrinsic_axes for stream in manifest.streams)
                or inventories.setdefault(replica[0], published) != published):
            raise ValueError(f"Incompatible exact {definition.id} group or unit inventory for {replica}")
        for group, unit in published.items():
            if units.setdefault(group, unit) != unit:
                raise ValueError(f"Systems publish {definition.id} group {group} in different units")
    reason = ("RMSD needs both systems to publish one canonical fit and measurement correspondence"
              if definition.id == "rmsd" else f"A compared system does not publish the exact {definition.id} group")

    def resolve(group):
        """The replicas of the systems publishing ``group`` and its compatible contrasts."""
        signatures = {system: (references.get(system),) for system, held in inventories.items() if group in held}
        return ({replica: manifest for replica, manifest in manifests.items() if replica[0] in signatures},
                compatible_contrasts(contrasts, signatures, reason, incompatible))

    windows = system_windows(manifests, policy)
    contrasts = covered_contrasts(contrasts, windows, incompatible)
    identity = (asdict(request.key), asdict(policy),
                [(r, m.scientific_id, asdict(systems[r[0]])) for r, m in manifests.items()])
    if dssp_states is not None:
        yield from _dssp_occupancies(request, sources, windows, units, inventories, resolve, dssp_states,
                                     read_budget, policy, identity)
        return
    if role == "eligible_state":
        if any(held != units for held in inventories.values()):
            raise ValueError("Conformational evidence must contain every exact configured state bin")
        matrices, state_groups = _conformational_categories(request, sources, manifests, windows, units, read_budget)
        yield from _infer_occupancies(request, manifests, matrices, state_groups, (), (request.key.run_id,),
                                      windows, policy, identity, contrasts)
        return
    for group in sorted(units):
        published, pairs = resolve(group)
        series = ((replica, *_column(replica, manifest, sources[replica].root, windows[replica[0]], role, group,
                                     read_budget),
                   manifest.grid_sha256, manifest.scientific_id) for replica, manifest in published.items())
        sequence = definition.id == "minimum_distance_proximity" and group[0] != "unavailable"
        yield from infer_scalar(request.key, group, units[group], windows, series, policy, identity, pairs,
                                coordinate=(residue_number(group[0]),) if sequence else (),
                                circular=role == "circular_angle")
        del published, pairs, series
