"""Projected nonlinear RMSF inference from aligned site evidence."""

from dataclasses import asdict
import json

import numpy as np

from ..analyses.structure.rmsf import residue_rmsf
from ..contracts.outputs import ObservationState
from ..contracts.statistics import InferencePolicy
from ..core.evidence_io import iter_evidence
from ..core.molecules import residue_number
from .common import admit_replicas, common_window, validate_policy
from .scalar import infer_scalar


def infer_rmsf(request, sources, group, policy=InferencePolicy(), *, fit_definition, contrast=None,
               budget_bytes=64 << 20):
    """Infer one canonical chain/residue profile position with bounded site scratch.

    ``sources`` map replicas to ``ReplicaSource`` and pass the shared
    admission. ``group`` is the canonical (chain, ``chain:RESNAME:resid``)
    identity that every replica must publish; ``fit_definition`` names the
    configured fit. Within one topology every replica must use one exact fit
    reference, and across topologies every replica must bind the same
    canonical fit correspondence: the same canonical fit sites with the same
    reference coordinates. Every replica must publish the same named site
    population.

    A frame supports the residue only when every required site is observed.
    A frame missing any site is a missing observation: the point estimate
    uses the supported frames and the replica has no temporal interval.
    """
    if request.key.estimator_id != "rmsf" or len(group) != 2:
        raise ValueError("RMSF requires an exact request and canonical chain/residue identity")
    if type(fit_definition) is not str or not fit_definition.strip():
        raise ValueError("RMSF requires the configured fit definition")
    validate_policy(policy)
    read_budget = budget_bytes // 2
    manifests, definitions = admit_replicas(request, sources, budget_bytes=read_budget)
    mode = json.loads(dict(request.criterion_values)["sites"])
    fits, site_axis = {}, None
    correspondence = {m.binding.fit_correspondence for m in manifests.values()}
    for replica, manifest in manifests.items():
        if (not manifest.fit_reference_id or len(correspondence) != 1 or not manifest.binding.fit_correspondence
                or fits.setdefault(manifest.binding.topology_id, manifest.fit_reference_id)
                != manifest.fit_reference_id):
            raise ValueError("Incompatible scientific RMSF fit correspondence")
        stream = next((s for s in manifest.streams if s.group == group), None)
        if stream is None:
            raise ValueError(f"Replica {replica} publishes no RMSF evidence for canonical residue {group}")
        sites = stream.intrinsic_axes[0] if len(stream.intrinsic_axes) == 2 else ()
        if (stream.intrinsic_axes[1:] != (("x", "y", "z"),) or not sites
                or len(set(sites)) != len(sites) or (mode == "ca" and (len(sites) != 1 or not sites[0].endswith(":CA")))
                or (site_axis is not None and site_axis != sites)):
            raise ValueError("Incompatible selected site population for the canonical RMSF residue")
        site_axis = sites
    if contrast is not None and (len(contrast) != 2 or len(set(contrast)) != 2 or set(contrast) != set(definitions)):
        raise ValueError("Choose two explicitly configured independent systems")
    frames = sum(m.frames.stop - m.frames.start for m in manifests.values())
    if frames * (64 + 256 * len(site_axis)) + 32 * policy.draws * (len(definitions) + 1) > read_budget:
        raise ValueError("RMSF aligned residue evidence exceeds the scalar scratch budget")
    window = common_window(manifests, policy)
    identity = (asdict(request.key), group, asdict(window), asdict(policy), fit_definition,
                [(r, m.scientific_id, asdict(definitions[r[:2]])) for r, m in manifests.items()])

    def series():
        for replica, manifest in manifests.items():
            source = sources[replica]
            size = manifest.frames.stop - manifest.frames.start
            coords, times = np.empty((size, len(site_axis), 3)), np.empty(size)
            used = 0
            for batch in iter_evidence(manifest, source.root, replica=replica, key=request.key, window=window,
                                       groups=(group,), roles=("aligned_positional_evidence",),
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
                           coordinate=(residue_number(group[1]),))
