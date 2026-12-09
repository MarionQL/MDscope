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


# Saved inference of every configurable estimator: the adapter that reads its
# evidence, or why none exists. One explicit table, so `mdscope catalog`,
# `mdscope plan`, `mdscope statistics` and `mdscope publish` report the same
# availability. MEASUREMENTS.md (section 3) approves per-selection, per-pair
# or per-target uncertainty for every unavailable estimator below, so none is
# descriptive-only: each is a required baseline product whose saved evidence
# exists and whose inference adapter is not yet implemented. Comparable DSSP
# occupancy and the twelve geometry and structural routes are mandatory
# #373 deliverables (docs/ARCHITECTURE.md, "Saved inference coverage").
_REQUIRED = ("required baseline product (MEASUREMENTS.md approves its uncertainty); evidence is saved, but no saved "
             "inference adapter exists yet (mandatory #373 deliverable)")
UNAVAILABLE = {
    "conformational_categories": _REQUIRED,
    "dssp": ("full per-frame state assignments are saved and usable as derived states; comparable per-residue "
             "occupancy, intervals and contrasts are a mandatory #373 deliverable"),
}
ADAPTERS = {
    **dict.fromkeys(("endpoint_distance", "projected_endpoint_displacement", "relative_position",
                     "orientation_relative_to_reference", "spatial_span", "minimum_distance_proximity",
                     "rmsd", "radius_of_gyration", "shape_anisotropy", "signed_axis_crossing_angle",
                     "dihedral_angle"), "framewise"),
    "area_per_lipid": "scalar", "single_origin_msd": "displacement", "multi_origin_msd": "displacement",
    "diffusion_coefficient": "displacement",
    **dict.fromkeys(("thickness", "bilayer_normal", "lipid_order", "signed_surface_distance"), "membrane"),
    "composition_enrichment": "composition",
    **dict.fromkeys(("density_1d", "density_2d", "density_3d", "rdf"), "distributions"),
    "sasa": "surface", "sasa_burial": "surface", "rmsf": "rmsf",
    "restricted_mean_episode_duration": "episodes", "event_survival_function": "episodes",
    "state_conditioned_mean": "paired", "correlations": "paired",
}


def inference_availability(estimator):
    """``(adapter, None)`` for a supported estimator, else ``(None, reason)``."""
    from .pairwise import FRAME_TERMS

    if estimator in FRAME_TERMS:
        return "pairwise", None
    if estimator in ADAPTERS:
        return ADAPTERS[estimator], None
    return None, UNAVAILABLE.get(estimator, "no saved inference adapter exists")


def infer_configured(request, sources, policy=InferencePolicy(), *, parents=(), contrast=None,
                     budget_bytes=64 << 20, fit_definition=None):
    """Route one configured request to its saved inference adapter.

    ``sources`` maps each measurement key (the request's own, or for a derived
    run its parents') to ``{replica: ReplicaSource}``. Residue-resolved
    surface and RMSF records are inferred for the complete canonical group
    inventory, which every replica must publish (see ``group_inventory``).
    No trajectory is opened.
    """
    adapter, reason = inference_availability(request.key.estimator_id)
    if adapter is None:
        raise ValueError(f"{request.key.estimator_id}/{request.key.run_id}: {reason}")
    from .composition import infer_composition
    from .derived import infer_episodes, infer_paired
    from .distributions import infer_distributions
    from .framewise import infer_framewise
    from .membrane import infer_membrane
    from .pairwise import infer_pairwise
    from .rmsf import infer_rmsf
    from .surface import infer_surface

    options = {"contrast": contrast, "budget_bytes": budget_bytes}
    if adapter == "episodes":
        parent, = parents
        yield from infer_episodes(request, parent, sources[parent.key], policy, **options)
        return
    if adapter == "paired":
        yield from infer_paired(request, parents, {parent.key: sources[parent.key] for parent in parents},
                                policy, **options)
        return
    own = sources[request.key]
    if adapter in ("surface", "rmsf"):
        groups, remaining = group_inventory(request, own, budget_bytes=budget_bytes)
        options["budget_bytes"] = remaining
        for group in groups:
            if adapter == "surface":
                yield from infer_surface(request, own, group, policy=policy, **options)
            else:
                yield from infer_rmsf(request, own, group, policy, fit_definition=fit_definition, **options)
        return
    infer = {"scalar": infer_measurement, "displacement": infer_measurement, "membrane": infer_membrane,
             "composition": infer_composition, "distributions": infer_distributions,
             "pairwise": infer_pairwise, "framewise": infer_framewise}[adapter]
    yield from infer(request, own, policy, **options)


def group_inventory(request, sources, *, budget_bytes):
    """The complete canonical group inventory every replica must publish.

    Groups are never intersected away. Replicas of one configured request
    must publish the same residues or molecular populations; a declared
    species absent from a replica is still published, as a group whose
    observations are ``ABSENT_POPULATION``, so a valid absence stays in the
    inventory and a measured zero stays a measurement. A replica missing
    any group is refused, naming the groups, before inference reads it.
    Admit the retained group projections and one transient manifest decode
    before opening any manifest. Return groups with the remaining allowance.
    """
    from ..core.evidence_io import load_evidence_manifest, manifest_decode_bytes, manifest_retained_bytes

    retained = sum(manifest_retained_bytes(source.root) for source in sources.values())
    reload = max((manifest_decode_bytes(source.root, request.key) for source in sources.values()), default=0)
    remaining = budget_bytes - retained
    if reload > remaining:
        raise ValueError(f"Group inventory of {request.key.estimator_id}/{request.key.run_id} exceeds the "
                         f"byte budget before manifests are read: needs {retained + reload} bytes, "
                         f"budget {budget_bytes}; raise statistics.budget_bytes or select fewer replicas")
    inventories = {}
    for replica, source in sorted(sources.items()):
        manifest = load_evidence_manifest(source.root, key=request.key, budget_bytes=remaining)
        inventories[replica] = tuple(dict.fromkeys(stream.group for stream in manifest.streams))
        del manifest
    union = tuple(dict.fromkeys(group for groups in inventories.values() for group in groups))
    for replica, groups in inventories.items():
        present = set(groups)
        missing = [group for group in union if group not in present]
        if missing:
            shown = ", ".join("/".join(map(str, group)) for group in missing[:5])
            more = f" and {len(missing) - 5} more" if len(missing) > 5 else ""
            raise ValueError(f"{replica} does not publish canonical groups {shown}{more} of "
                             f"{request.key.estimator_id}/{request.key.run_id}; configure target selections "
                             "and populations that bind the same residues or species in every replica")
    return union, remaining
