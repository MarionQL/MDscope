"""Saved SASA and matched burial reduction on one exact structural group."""

from dataclasses import asdict

import numpy as np

from ..core.resources import available_bytes
from ..errors import needs
from ..analyses.structure.burial import burial_difference
from ..contracts.statistics import InferencePolicy
from ..core.evidence_io import iter_evidence
from ..core.molecules import residue_number
from .common import covered_contrasts, admit_input, check_contrasts, compatible_contrasts, system_windows, contrast_record_bytes, validate_policy
from .scalar import infer_scalar


def _surface_rows(batches, roles, burial):
    """One replica's times, values and states; each value is read once every role of its stripe is decoded.

    Burial is the difference of the two roles' areas; any other surface
    value is its one role.
    """
    parts, values, states, times = {}, [], [], []
    for batch in batches:
        parts[batch.role] = batch.values[:, 0].filled(np.nan)
        if len(parts) == len(roles):
            values.append(burial_difference(*(parts[role] for role in roles)) if burial else parts[roles[0]])
            states.append(batch.state[:, 0])
            times.append(batch.grid.time_ps)
            parts.clear()
    return tuple(np.concatenate(items) if items else np.array([]) for items in (times, values, states))


def infer_surface(request, sources, group, *, policy=InferencePolicy(), contrasts=(), budget_bytes=None,
                  incompatible=None):
    """Yield canonical-group records from immutable SASA or matched burial roles.

    ``sources`` map replicas to ``ReplicaSource`` and pass the shared
    admission, which holds the replicas of one system to equal bound surface
    populations. ``group`` is a canonical (chain, ``chain:RESNAME:resid``)
    residue or a (species,) lipid type; residues are placed at their resid.
    Every replica must publish the group, and the replicas of one system
    with one site chemistry. A contrast needs its two systems to share that
    chemistry; another is passed to ``incompatible(pair, reason)`` or, with
    no reporter, refused (``common.compatible_contrasts``).
    """
    budget_bytes = available_bytes(budget_bytes)
    burial = request.key.estimator_id == "sasa_burial"
    if request.key.estimator_id not in {"sasa", "sasa_burial"} or len(group) not in (1, 2):
        raise ValueError("Surface inference requires an exact SASA or burial request and canonical group")
    validate_policy(policy)
    roles = ("isolated_sasa", "environment_sasa") if burial else ("residue_or_lipid_area",)
    manifests, definitions, read_budget, available = admit_input(request, sources, budget_bytes)
    chemistry = {}
    for replica, manifest in manifests.items():
        if not all(any(stream.group == group and stream.role == role for stream in manifest.streams)
                   for role in roles):
            raise ValueError(f"Replica {replica} publishes no surface evidence for canonical group {group}")
        chemistry.setdefault(replica[0], set()).update(
            sites for sites, count in surface_group_chemistry(manifest.binding, group) if count)
        if len(chemistry[replica[0]]) > 1:
            raise ValueError(f"Surface groups need exact compatible residue or site chemistry within {replica[0]}")
    # A system whose replicas bind none of the group (an absent population) compares with any chemistry.
    contrasts = compatible_contrasts(
        check_contrasts(contrasts, definitions), {system: frozenset(sites) for system, sites in chemistry.items()},
        "Surface groups need exact compatible residue or site chemistry", incompatible)
    charge = (sum(m.frames.stop - m.frames.start for m in manifests.values()) * 192
              + 32 * policy.draw_budget * (len(definitions) + 1) + contrast_record_bytes(contrasts))
    if charge > available:
        raise ValueError(needs("Structural inference records and scratch", charge, available) + "; run with more memory")
    windows = system_windows(manifests, policy)
    contrasts = covered_contrasts(contrasts, windows, incompatible)
    coordinate = (residue_number(group[1]),) if len(group) == 2 else ()
    identity = (asdict(request.key), group, asdict(policy),
                [(r, m.scientific_id, asdict(definitions[r[0]])) for r, m in manifests.items()])

    def series():
        for replica, manifest in manifests.items():
            batches = iter_evidence(manifest, sources[replica].root, replica=replica, key=request.key,
                                    window=windows[replica[0]], groups=(group,), roles=roles, budget_bytes=read_budget)
            yield (replica, *_surface_rows(batches, roles, burial), manifest.grid_sha256, manifest.scientific_id)

    yield from infer_scalar(request.key, group, "nm²", windows, series(), policy, identity, contrasts,
                           coordinate=coordinate)


def surface_group_chemistry(binding, group):
    """The bound chemistry and eligible count of one canonical surface group."""
    prefix = f"{group[-1]}="
    entries = tuple((name[len(prefix):], count) for name, count in binding.eligible_population
                    if name.startswith(prefix))
    if not entries or len(entries) > 1:
        raise ValueError("A surface group needs one bound population with uniform site chemistry")
    return entries
