"""Saved SASA and matched burial reduction on one exact structural group."""

from dataclasses import asdict, dataclass
from pathlib import Path

import numpy as np

from ..analyses.structure.burial import burial_difference
from ..contracts.outputs import EvidenceBinding, PhysicalWindow
from ..contracts.statistics import InferencePolicy
from ..core.evidence_io import iter_evidence, load_evidence_manifest, verify_evidence
from .scalar import infer_scalar


@dataclass(frozen=True)
class SurfaceSource:
    """A bound surface group and its explicitly configured scientific correspondence."""

    root: Path
    binding: EvidenceBinding
    local_group: tuple[str, ...]
    system_definition: str
    target_definition: str


def infer_surface(request, sources, group, *, sequence_position=None, policy=InferencePolicy(),
                  contrast=None, budget_bytes=64 << 20):
    """Yield common-group records from immutable SASA or matched burial roles."""
    burial = request.key.estimator_id == "sasa_burial"
    if (not sources or request.key.estimator_id not in {"sasa", "sasa_burial"}
            or request.key.scientific_id != request.scientific_fingerprint()):
        raise ValueError("Surface inference requires an exact SASA or burial request")
    if ((len(group) == 2 and (type(sequence_position) is not int or sequence_position < 1))
            or (len(group) == 1 and sequence_position is not None) or len(group) not in (1, 2)):
        raise ValueError("Surface inference needs an explicit sequence/category axis")
    if (any(type(n) is not int or n < 1 for n in (policy.draws, policy.min_effective, policy.min_blocks))
            or (policy.block_frames is not None and (type(policy.block_frames) is not int or policy.block_frames < 1))
            or type(policy.seed) is not int or policy.seed < 0):
        raise ValueError("Invalid surface resampling policy")
    roles = ("isolated_sasa", "environment_sasa") if burial else ("residue_or_lipid_area",)
    manifests, definitions, chemistry, populations = {}, {}, set(), {}
    read_budget = budget_bytes // 2
    for replica, source in sorted(sources.items()):
        manifest = load_evidence_manifest(source.root)
        if (manifest.binding != source.binding or manifest.replica != replica or manifest.binding.key != request.key
                or tuple(key for key, _ in manifest.dependencies) != request.dependencies
                or not all(any(stream.group == source.local_group and stream.role == role
                               for stream in manifest.streams) for role in roles)):
            raise ValueError("Incompatible bound surface identity")
        definition = (source.system_definition, source.target_definition)
        if not all(definition) or definitions.setdefault(replica[:2], definition) != definition:
            raise ValueError("Each system needs equivalent surface populations and settings")
        bound = _group_population(manifest.binding, source.local_group)
        if populations.setdefault(replica[:2], bound) != bound:
            raise ValueError("Replicas of one system need the same eligible surface population")
        chemistry.update(sites for sites, count in bound if count)
        if len(chemistry) > 1:
            raise ValueError("Surface groups need exact compatible residue or site chemistry")
        verify_evidence(manifest, source.root, budget_bytes=read_budget)
        manifests[replica] = manifest
    if (contrast is not None and (len(contrast) != 2 or len(set(contrast)) != 2
                                  or set(contrast) != set(definitions))):
        raise ValueError("Choose two independent systems for a surface contrast")
    if (sum(m.frames.stop - m.frames.start for m in manifests.values()) * 192
            + 32 * policy.draws * (len(definitions) + 1) > read_budget):
        raise ValueError("Structural inference exceeds its record and scratch budget")
    lo = max(m.window.start_ps for m in manifests.values())
    hi = min(m.window.stop_ps for m in manifests.values())
    if policy.window_ps is not None:
        physical = PhysicalWindow(*policy.window_ps)
        lo, hi = max(lo, physical.start_ps), min(hi, physical.stop_ps)
    window = PhysicalWindow(lo, hi)
    identity = (asdict(request.key), group, sequence_position, asdict(window), asdict(policy),
                [(r, m.scientific_id, definitions[r[:2]]) for r, m in manifests.items()])

    def series():
        for replica, manifest in manifests.items():
            source = sources[replica]
            parts, values, states, times = {}, [], [], []
            for batch in iter_evidence(manifest, source.root, replica=replica, key=request.key,
                                       window=window, groups=(source.local_group,), roles=roles,
                                       budget_bytes=read_budget):
                parts[batch.role] = batch.values[:, 0].filled(np.nan)
                if len(parts) == len(roles):
                    values.append(burial_difference(*(parts[role] for role in roles)) if burial else parts[roles[0]])
                    states.append(batch.state[:, 0])
                    times.append(batch.grid.time_ps)
                    parts.clear()
            yield (replica, *(np.concatenate(items) if items else np.array([]) for items in (times, values, states)),
                   manifest.grid_sha256, manifest.scientific_id)

    coordinate = () if sequence_position is None else (sequence_position,)
    yield from infer_scalar(request.key, group, "nm²", window, series(), policy, identity, contrast,
                           coordinate=coordinate)


def _group_population(binding, local_group):
    """The bound chemistry and eligible count of one local surface group."""
    prefix = (f"{local_group[0]}/{local_group[1]}=" if len(local_group) == 2 else f"{local_group[0]}=")
    entries = tuple((name[len(prefix):], count) for name, count in binding.eligible_population
                    if name.startswith(prefix))
    if not entries or len(entries) > 1:
        raise ValueError("A surface group needs one bound population with uniform site chemistry")
    return entries
