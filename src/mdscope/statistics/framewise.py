"""Saved inference for estimators which persist one reduced observation per frame."""

from dataclasses import asdict

import numpy as np

from ..contracts.measurements import estimator_definition
from ..contracts.outputs import ObservationState
from ..core.evidence_io import iter_evidence
from ..core.molecules import residue_number
from .common import admit_manifest_metadata, admit_replicas, common_window, validate_policy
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
        raise ValueError(f"{replica} has no observations sampled inside the common physical window")
    return times[:used], values[:used], state[:used]


def infer_framewise(request, sources, policy, *, budget_bytes, contrast=None):
    """Yield scalar inference from one framewise role on exact comparable groups."""
    validate_policy(policy)
    definition = estimator_definition(request.key.estimator_id)
    role, = definition.required_evidence_roles
    read_budget, available, retained = admit_manifest_metadata(definition.id, sources.values(), budget_bytes)
    manifests, systems = admit_replicas(request, sources, budget_bytes=read_budget)
    n_replicas = len(manifests)
    frames = sum(m.frames.stop - m.frames.start for m in manifests.values())
    # Retain one group, FFT and moving-block scratch, per-replica/group
    # records, system draws and occurrence-by-replica counter keys.
    scratch = 512 * frames + 128 * policy.draws * (len(systems) + 2) + 512 * n_replicas ** 2
    if scratch > available - retained:
        raise ValueError(f"{definition.id} framewise inference exceeds the byte budget")
    if contrast is not None and (len(contrast) != 2 or set(contrast) != set(systems)):
        raise ValueError("Choose two explicitly configured independent systems")
    if definition.id == "rmsd":
        # The existing receipt includes the ordered measured reference and its
        # topology. Matching just the fit-site hash would admit different RMSD references.
        references = {m.fit_reference_id for m in manifests.values()}
        if len(references) != 1 or not next(iter(references)):
            raise ValueError("RMSD inference requires the same exact topology and fit/measurement reference")
    first = next(iter(manifests.values()))
    groups = {stream.group: stream.unit for stream in first.streams}
    for replica, manifest in manifests.items():
        if (any(stream.role != role or stream.intrinsic_axes for stream in manifest.streams)
                or {stream.group: stream.unit for stream in manifest.streams} != groups):
            raise ValueError(f"Incompatible exact {definition.id} group or unit inventory for {replica}")

    window = common_window(manifests, policy)
    identity = (asdict(request.key), asdict(window), asdict(policy),
                [(r, m.scientific_id, asdict(systems[r[:2]])) for r, m in manifests.items()])
    for group, units in sorted(groups.items()):
        series = ((replica, *_column(replica, manifest, sources[replica].root, window, role, group, read_budget),
                   manifest.grid_sha256, manifest.scientific_id) for replica, manifest in manifests.items())
        sequence = definition.id == "minimum_distance_proximity" and group[0] != "unavailable"
        yield from infer_scalar(request.key, group, units, window, series, policy, identity, contrast,
                                coordinate=(residue_number(group[0]),) if sequence else (),
                                circular=role == "circular_angle")
