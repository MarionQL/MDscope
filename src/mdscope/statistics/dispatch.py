"""Saved-only scalar inference from topology-attested APL evidence."""

from dataclasses import asdict

import numpy as np

from ..contracts.outputs import ObservationState
from ..contracts.statistics import InferencePolicy
from ..core.evidence_io import iter_evidence
from ..core.membrane import leaflet_apl
from .common import admit_replicas, common_window, validate_policy
from .scalar import infer_scalar


def _admit(request, saved, budget_bytes):
    manifests, systems = admit_replicas(request, saved, budget_bytes=budget_bytes)
    for replica, manifest in manifests.items():
        binding = manifest.binding
        if (binding.grouping_axes != ("leaflet",)
                or {stream.group for stream in manifest.streams} != {("lower",), ("upper",)}):
            raise ValueError(f"Incompatible saved APL identity for {replica}")
        if not binding.marker_population or not binding.eligible_population:
            raise ValueError(f"APL inference requires bound molecular populations for {replica}")
    return manifests, systems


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
        reduced, _ = leaflet_apl(area, counts)
        ratios[used:stop] = np.where(observed, reduced, np.nan)
        used = stop
    return replica, times[:used], ratios[:used], states[:used], manifest.grid_sha256, manifest.scientific_id


def infer_measurement(request, saved, policy=InferencePolicy(), *, budget_bytes=64 << 20, contrast=None):
    """Yield exact replica, equal-system and optional direct contrast records.

    ``saved`` maps each replica to its ``ReplicaSource``: evidence root, local
    binding receipt and configured system. A comparison uses the inclusive
    intersection of physical coverage. Each replica keeps its original sample
    times and ordering.
    """
    if request.key.estimator_id in {"diffusion_coefficient", "single_origin_msd", "multi_origin_msd"}:
        from .displacement import infer_displacement

        yield from infer_displacement(request, saved, policy, budget_bytes=budget_bytes, contrast=contrast)
        return
    if request.key.estimator_id != "area_per_lipid" or not saved:
        raise ValueError("Saved inference requires an exact APL request and evidence")
    validate_policy(policy)
    if type(budget_bytes) is not int:
        raise ValueError("Invalid inference byte budget")
    # Keep the projected reader and all scalar scratch within separate halves.
    read_budget = budget_bytes // 2
    manifests, definitions = _admit(request, saved, read_budget)
    n_frames = sum(m.frames.stop - m.frames.start for m in manifests.values())
    if 192 * n_frames + 32 * policy.draws * (len(saved) + len(definitions) + 1) > read_budget:
        raise ValueError("Scalar inference exceeds byte budget")
    if contrast is not None and (len(contrast) != 2 or len(set(contrast)) != 2
                                 or set(contrast) != set(definitions)):
        raise ValueError("Choose two explicitly configured independent systems")
    window = common_window(manifests, policy)
    identity = (asdict(request.key), asdict(window), asdict(policy),
                [(r, m.scientific_id, asdict(definitions[r[:2]]), m.binding.eligible_population)
                 for r, m in manifests.items()])
    for group in (("lower",), ("upper",)):
        series = (_replica_series(replica, manifest, saved[replica].root, window, group, read_budget)
                  for replica, manifest in manifests.items())
        yield from infer_scalar(request.key, group, "Å²/lipid", window, series, policy, identity, contrast)
