"""Saved-only scalar inference from topology-attested APL evidence."""

from dataclasses import asdict, dataclass
from pathlib import Path

import numpy as np

from ..contracts.outputs import EvidenceBinding, ObservationState, PhysicalWindow
from ..contracts.statistics import InferencePolicy
from ..core.evidence_io import iter_evidence, load_evidence_manifest, verify_evidence
from ..core.membrane import leaflet_apl
from .scalar import infer_scalar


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
        if (not manifest.binding.marker_population or not manifest.binding.eligible_population
                or signature[1] != manifest.binding.eligible_population
                or any(n != dict(signature[0]).get(name) for name, n in manifest.binding.marker_population)):
            raise ValueError(f"Declared APL populations differ from bound molecular populations for {replica}")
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
        reduced, _ = leaflet_apl(area, counts)
        ratios[used:stop] = np.where(observed, reduced, np.nan)
        used = stop
    return replica, times[:used], ratios[:used], states[:used], manifest.grid_sha256, manifest.scientific_id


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
        series = (_replica_series(replica, manifest, saved[replica].root, window, group, read_budget)
                  for replica, manifest in manifests.items())
        yield from infer_scalar(request.key, group, "Å²/lipid", window, series, policy, identity, contrast)
