"""Projected nonlinear RMSF inference from aligned site evidence."""

from dataclasses import asdict
import json

import numpy as np

from ..core.resources import available_bytes
from ..errors import needs
from ..analyses.structure.rmsf import residue_rmsf
from ..contracts.outputs import ObservationState
from ..contracts.statistics import InferencePolicy
from ..core.evidence_io import iter_evidence
from ..core.molecules import residue_number
from .common import covered_contrasts, admit_input, check_contrasts, compatible_contrasts, system_windows, contrast_record_bytes, validate_policy
from .scalar import infer_scalar


def infer_rmsf(request, sources, group, policy=InferencePolicy(), *, fit_definition, contrasts=(),
               budget_bytes=None, incompatible=None):
    """Infer one canonical chain/residue profile position with bounded site scratch.

    ``sources`` map replicas to ``ReplicaSource`` and pass the shared
    admission. ``group`` is the canonical (chain, ``chain:RESNAME:resid``)
    identity that every replica must publish; ``fit_definition`` names the
    configured fit. Within one system every replica of one topology must use
    one exact fit reference, and the replicas of one system must bind the same canonical
    fit correspondence (the same canonical fit sites with the same reference
    coordinates) and publish the same named site population. A contrast
    needs its two systems to share both; another is passed to
    ``incompatible(pair, reason)`` or, with no reporter, refused.

    A frame supports the residue only when every required site is observed.
    A frame missing any site is a missing observation: the point estimate
    uses the supported frames and the replica has no temporal interval.
    """
    budget_bytes = available_bytes(budget_bytes)
    if request.key.estimator_id != "rmsf" or len(group) != 2:
        raise ValueError("RMSF requires an exact request and canonical chain/residue identity")
    if type(fit_definition) is not str or not fit_definition.strip():
        raise ValueError("RMSF requires the configured fit definition")
    validate_policy(policy)
    manifests, definitions, read_budget, available = admit_input(request, sources, budget_bytes)
    mode = json.loads(dict(request.criterion_values)["sites"])
    fits, signatures = {}, {}
    for replica, manifest in manifests.items():
        correspondence = manifest.binding.fit_correspondence
        if (not manifest.fit_reference_id or not correspondence
                or fits.setdefault((replica[0], manifest.binding.topology_id), manifest.fit_reference_id)
                != manifest.fit_reference_id
                or signatures.setdefault(replica[0], (correspondence,))[0] != correspondence):
            raise ValueError("Incompatible scientific RMSF fit correspondence")
        stream = next((s for s in manifest.streams if s.group == group), None)
        if stream is None:
            raise ValueError(f"Replica {replica} publishes no RMSF evidence for canonical residue {group}")
        sites = stream.intrinsic_axes[0] if len(stream.intrinsic_axes) == 2 else ()
        if (stream.intrinsic_axes[1:] != (("x", "y", "z"),) or not sites
                or len(set(sites)) != len(sites) or (mode == "ca" and (len(sites) != 1 or not sites[0].endswith(":CA")))
                or signatures[replica[0]][1:] not in ((), (sites,))):
            raise ValueError("Incompatible selected site population for the canonical RMSF residue")
        signatures[replica[0]] = (correspondence, sites)
    largest = max(len(sites) for _, sites in signatures.values())
    contrasts = compatible_contrasts(check_contrasts(contrasts, definitions), signatures,
                                     "Incompatible scientific RMSF fit correspondence or site population", incompatible)
    frames = sum(m.frames.stop - m.frames.start for m in manifests.values())
    charge = (frames * (64 + 256 * largest) + 32 * policy.draw_budget * (len(definitions) + 1)
              + contrast_record_bytes(contrasts))
    if charge > available:
        raise ValueError(needs("RMSF aligned residue evidence and draws", charge, available) + "; run with more memory")
    windows = system_windows(manifests, policy)
    contrasts = covered_contrasts(contrasts, windows, incompatible)
    identity = (asdict(request.key), group, asdict(policy), fit_definition,
                [(r, m.scientific_id, asdict(definitions[r[0]])) for r, m in manifests.items()])

    def series():
        for replica, manifest in manifests.items():
            source = sources[replica]
            size = manifest.frames.stop - manifest.frames.start
            coords, times = np.empty((size, len(signatures[replica[0]][1]), 3)), np.empty(size)
            used = 0
            for batch in iter_evidence(manifest, source.root, replica=replica, key=request.key,
                                       window=windows[replica[0]],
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

    def estimate(coords):
        return residue_rmsf(coords, np.zeros(coords.shape[1], dtype=int))[0]

    def diagnostics(coords):
        # Preserve gaps and use the slowest of Cartesian and fluctuation-power
        # traces. Incomplete temporal support remains point-only.
        center = coords.mean(axis=0) if len(coords) else np.zeros(coords.shape[1:])
        power = np.sum((coords - center) ** 2, axis=2)
        return (*coords.reshape(len(coords), 3 * coords.shape[1]).T, *power.T)

    yield from infer_scalar(request.key, group, "Å", windows, series(), policy, identity, contrasts,
                           nonlinear=estimate, diagnostics=diagnostics,
                           coordinate=(residue_number(group[1]),))
