"""Projected nonlinear RMSF inference from aligned site evidence."""

from dataclasses import asdict, dataclass
import json
from pathlib import Path

import numpy as np

from ..analyses.structure.rmsf import residue_rmsf
from ..contracts.outputs import EvidenceBinding, ObservationState, PhysicalWindow
from ..contracts.statistics import InferencePolicy
from ..core.evidence_io import iter_evidence, load_evidence_manifest, verify_evidence
from .scalar import infer_scalar


@dataclass(frozen=True)
class RMSFSource:
    """Topology-local residue mapped to the common output identity by the caller."""

    root: Path
    binding: EvidenceBinding
    local_group: tuple[str, str]
    system_definition: str
    fit_definition: str


def infer_rmsf(request, sources, group, policy=InferencePolicy(), *, contrast=None, sequence_position=None, budget_bytes=64 << 20):
    """Infer one common chain/residue profile position with bounded site scratch.

    The caller maps local residue keys to the requested common residue and
    attests system and cross-topology fit equivalence. Admission verifies the
    bound identity, the required site population of the configured site mode,
    exact site chemistry/name correspondence and, within one topology, one
    exact fit reference.

    A frame supports the residue only when every required site is observed.
    A frame missing any site is a missing observation: the point estimate
    uses the supported frames and the replica has no temporal interval.
    """
    if (request.key.estimator_id != "rmsf" or request.scientific_fingerprint() != request.key.scientific_id
            or not sources or len(group) != 2):
        raise ValueError("RMSF requires an exact request and common chain/residue identity")
    if sequence_position is not None and (type(sequence_position) is not int or sequence_position < 1):
        raise ValueError("RMSF sequence positions must be positive integers")
    manifests, definitions, fits = {}, {}, {}
    read_budget = budget_bytes // 2
    site_axis, fit = None, None
    mode = json.loads(dict(request.criterion_values)["sites"])
    for replica, source in sorted(sources.items()):
        manifest = load_evidence_manifest(source.root)
        if (manifest.binding != source.binding or manifest.replica != replica
                or source.binding.key != request.key or manifest.coordinate_role != "fitted"
                or not manifest.fit_reference_id or manifest.dependencies):
            raise ValueError("Incompatible fitted RMSF evidence")
        if (not source.system_definition or not source.fit_definition
                or definitions.setdefault(replica[:2], source.system_definition) != source.system_definition):
            raise ValueError("RMSF requires equivalent scientific definitions within each system")
        if (fit is not None and fit != source.fit_definition
                or fits.setdefault(manifest.binding.topology_id, manifest.fit_reference_id)
                != manifest.fit_reference_id):
            raise ValueError("Incompatible scientific RMSF fit correspondence")
        fit = source.fit_definition
        stream = next((s for s in manifest.streams if s.group == source.local_group), None)
        sites = stream.intrinsic_axes[0] if stream is not None and len(stream.intrinsic_axes) == 2 else ()
        if (stream is None or stream.intrinsic_axes[1:] != (("x", "y", "z"),) or not sites
                or len(set(sites)) != len(sites) or (mode == "ca" and (len(sites) != 1 or not sites[0].endswith(":CA")))
                or (site_axis is not None and site_axis != sites)):
            raise ValueError("Incompatible selected site population for the mapped RMSF residue")
        site_axis = stream.intrinsic_axes[0]
        verify_evidence(manifest, source.root, budget_bytes=read_budget)
        manifests[replica] = manifest
    if contrast is not None and (len(contrast) != 2 or len(set(contrast)) != 2 or set(contrast) != set(definitions)):
        raise ValueError("Choose two explicitly configured independent systems")
    if (any(type(n) is not int or n < 1 for n in (policy.draws, policy.min_effective, policy.min_blocks))
            or (policy.block_frames is not None and (type(policy.block_frames) is not int or policy.block_frames < 1))
            or type(policy.seed) is not int or policy.seed < 0):
        raise ValueError("Invalid RMSF resampling policy")
    frames = sum(m.frames.stop - m.frames.start for m in manifests.values())
    if frames * (64 + 256 * len(site_axis)) + 32 * policy.draws * (len(definitions) + 1) > read_budget:
        raise ValueError("RMSF aligned residue evidence exceeds the scalar scratch budget")
    starts, stops = [m.window.start_ps for m in manifests.values()], [m.window.stop_ps for m in manifests.values()]
    if policy.window_ps is not None:
        requested = PhysicalWindow(*policy.window_ps)
        starts.append(requested.start_ps)
        stops.append(requested.stop_ps)
    window = PhysicalWindow(max(starts), min(stops))
    identity = (asdict(request.key), group, asdict(window), asdict(policy), fit,
                [(r, m.scientific_id, sources[r].local_group, definitions[r[:2]]) for r, m in manifests.items()])

    def series():
        for replica, manifest in manifests.items():
            source = sources[replica]
            size = manifest.frames.stop - manifest.frames.start
            coords, times = np.empty((size, len(site_axis), 3)), np.empty(size)
            used = 0
            for batch in iter_evidence(manifest, source.root, replica=replica, key=request.key, window=window,
                                       groups=(source.local_group,), roles=("aligned_positional_evidence",),
                                       budget_bytes=read_budget):
                stop = used + len(batch.grid.ordinals)
                coords[used:stop] = batch.values[:, 0].filled(np.nan)
                times[used:stop] = batch.grid.time_ps
                used = stop
            coords = coords[:used]
            state = np.where(np.isfinite(coords).all(axis=(1, 2)), ObservationState.OBSERVED,
                             ObservationState.MISSING_OBSERVATION)
            yield replica, times[:used], coords, state, manifest.grid_sha256, manifest.scientific_id

    residues = np.zeros(len(site_axis), dtype=int)

    def estimate(coords):
        return residue_rmsf(coords, residues)[0]

    def diagnostics(coords):
        # Preserve gaps and use the slowest of Cartesian and fluctuation-power
        # traces. Incomplete temporal support remains point-only.
        center = coords.mean(axis=0) if len(coords) else np.zeros(coords.shape[1:])
        power = np.sum((coords - center) ** 2, axis=2)
        return (*coords.reshape(len(coords), 3 * len(site_axis)).T, *power.T)

    yield from infer_scalar(request.key, group, "Å", window, series(), policy, identity, contrast,
                           nonlinear=estimate, diagnostics=diagnostics,
                           coordinate=() if sequence_position is None else (sequence_position,))
