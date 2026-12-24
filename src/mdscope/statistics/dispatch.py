"""Saved-only scalar inference from topology-attested APL evidence."""

from dataclasses import asdict

import numpy as np

from ..core.resources import available_bytes
from ..errors import needs
from ..contracts.outputs import ObservationState
from ..contracts.statistics import InferencePolicy
from ..core.evidence_io import iter_evidence
from ..core.membrane import leaflet_apl
from .common import (covered_contrasts, admit_input, check_contrasts, system_windows, compatible_contrasts,
                     contrast_record_bytes, validate_policy)
from .scalar import infer_scalar


def _admit(request, saved, budget_bytes):
    manifests, systems, read_budget, available = admit_input(request, saved, budget_bytes)
    for replica, manifest in manifests.items():
        binding = manifest.binding
        if (binding.grouping_axes != ("leaflet",)
                or {stream.group for stream in manifest.streams} != {("lower",), ("upper",)}):
            raise ValueError(f"Incompatible saved APL identity for {replica}")
        if not binding.marker_population or not binding.eligible_population:
            raise ValueError(f"APL inference requires bound molecular populations for {replica}")
    return manifests, systems, read_budget, available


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


def infer_measurement(request, saved, policy=InferencePolicy(), *, budget_bytes=None, contrasts=(),
                      incompatible=None):
    """Yield exact replica, equal-system and optional direct contrast records.

    ``saved`` maps each replica to its ``ReplicaSource``: evidence root, local
    binding receipt and configured system. A comparison uses the inclusive
    intersection of physical coverage. Each replica keeps its original sample
    times and ordering.
    """
    budget_bytes = available_bytes(budget_bytes)
    if request.key.estimator_id in {"diffusion_coefficient", "single_origin_msd", "multi_origin_msd"}:
        from .displacement import infer_displacement

        yield from infer_displacement(request, saved, policy, budget_bytes=budget_bytes, contrasts=contrasts,
                                      incompatible=incompatible)
        return
    if request.key.estimator_id != "area_per_lipid" or not saved:
        raise ValueError("Saved inference requires an exact APL request and evidence")
    validate_policy(policy)
    if type(budget_bytes) is not int:
        raise ValueError("Invalid inference byte budget")
    manifests, definitions, read_budget, available = _admit(request, saved, budget_bytes)
    n_frames = sum(m.frames.stop - m.frames.start for m in manifests.values())
    charge = (192 * n_frames + 32 * policy.draw_budget * (len(saved) + len(definitions) + 1)
              + contrast_record_bytes(contrasts))
    if charge > available:
        raise ValueError(needs("Scalar inference series and draws", charge, available)
                         + "; run with more memory, lower the draw count or narrow the inference window")
    contrasts = check_contrasts(contrasts, definitions)
    windows = system_windows(manifests, policy)
    contrasts = covered_contrasts(contrasts, windows, incompatible)
    identity = (asdict(request.key), asdict(policy),
                [(r, m.scientific_id, asdict(definitions[r[0]]), m.binding.eligible_population)
                 for r, m in manifests.items()])
    for group in (("lower",), ("upper",)):
        series = (_replica_series(replica, manifest, saved[replica].root, windows[replica[0]], group, read_budget)
                  for replica, manifest in manifests.items())
        yield from infer_scalar(request.key, group, "Å²/lipid", windows, series, policy, identity, contrasts)


# One availability table serves CLI inference, planning and publication.
ADAPTERS = {
    **dict.fromkeys(("endpoint_distance", "projected_endpoint_displacement", "relative_position",
                     "orientation_relative_to_reference", "spatial_span", "minimum_distance_proximity",
                     "rmsd", "radius_of_gyration", "shape_anisotropy", "signed_axis_crossing_angle",
                     "dihedral_angle", "conformational_categories", "dssp"), "framewise"),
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
    return None, "no saved inference adapter exists"


def infer_configured(request, sources, policy=InferencePolicy(), *, parents=(), contrasts=(),
                     budget_bytes=None, fit_definition=None, incompatible=None):
    """Route one configured request to its saved inference adapter.

    ``sources`` maps each measurement key (the request's own, or for a derived
    run its parents') to ``{replica: ReplicaSource}``. Residue-resolved
    surface and RMSF records are inferred for the canonical group inventory:
    every replica of a system publishes the same groups, and each group is
    inferred over the systems that publish it (see ``group_inventory``).
    Structural and state-conditioned surface contrasts are checked for each
    system pair; ``incompatible(pair, reason)`` receives each unsupported
    one, which is otherwise refused. No trajectory is opened.
    """
    budget_bytes = available_bytes(budget_bytes)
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

    options = {"contrasts": contrasts, "budget_bytes": budget_bytes}
    if adapter == "episodes":
        parent, = parents
        yield from infer_episodes(request, parent, sources[parent.key], policy, incompatible=incompatible, **options)
        return
    if adapter == "paired":
        yield from infer_paired(request, parents, {parent.key: sources[parent.key] for parent in parents},
                                policy, incompatible=incompatible, **options)
        return
    own = sources[request.key]
    if adapter in ("surface", "rmsf"):
        groups, remaining = group_inventory(request, own, budget_bytes=budget_bytes)
        options["budget_bytes"] = remaining
        for group, systems in groups.items():
            # A system that does not publish the group has no estimate of it, and no contrast reads it.
            published = dict.fromkeys(systems, "published")
            pairs = compatible_contrasts(contrasts, published, "A compared system does not publish the canonical "
                                         "group", incompatible)
            subset = {replica: source for replica, source in own.items() if replica[0] in published}
            options.update(contrasts=pairs, incompatible=incompatible)
            if adapter == "surface":
                yield from infer_surface(request, subset, group, policy=policy, **options)
            else:
                yield from infer_rmsf(request, subset, group, policy, fit_definition=fit_definition, **options)
        return
    infer = {"scalar": infer_measurement, "displacement": infer_measurement, "membrane": infer_membrane,
             "composition": infer_composition, "distributions": infer_distributions,
             "pairwise": infer_pairwise, "framewise": infer_framewise}[adapter]
    yield from infer(request, own, policy, incompatible=incompatible, **options)


def group_inventory(request, sources, *, budget_bytes):
    """The canonical group inventory of each system, which every replica of the system must publish.

    Groups are never intersected away. The replicas of one system must
    publish the same residues or molecular populations; a declared species
    absent from a replica is still published, as a group whose observations
    are ``ABSENT_POPULATION``, so a valid absence stays in the inventory and
    a measured zero stays a measurement. A replica missing any group of its
    system is refused, naming the groups, before inference reads it.
    Systems may publish different groups (oligomers of different size): a
    group is inferred over the systems that publish it. Admit the retained
    group projections and one transient manifest decode before opening any
    manifest. Return ``{group: systems}`` in canonical order, with the
    remaining allowance.
    """
    from ..core.evidence_io import load_evidence_manifest, manifest_decode_bytes, manifest_retained_bytes

    retained = sum(manifest_retained_bytes(source.root) for source in sources.values())
    reload = max((manifest_decode_bytes(source.root, request.key) for source in sources.values()), default=0)
    remaining = budget_bytes - retained
    if reload > remaining:
        raise ValueError(f"Group inventory of {request.key.estimator_id}/{request.key.run_id} exceeds the "
                         f"byte budget before manifests are read: needs {retained + reload} bytes, "
                         f"budget {budget_bytes}; run with more memory or select fewer replicas")
    inventories = {}
    for replica, source in sorted(sources.items()):
        manifest = load_evidence_manifest(source.root, key=request.key, budget_bytes=remaining)
        inventories[replica] = tuple(dict.fromkeys(stream.group for stream in manifest.streams))
        del manifest
    union = tuple(dict.fromkeys(group for groups in inventories.values() for group in groups))
    systems = {}
    for replica, groups in inventories.items():
        for group in groups:
            systems.setdefault(group, {})[replica[0]] = True
    for replica, groups in inventories.items():
        present = set(groups)
        missing = [group for group in union if group not in present and replica[0] in systems[group]]
        if missing:
            shown = ", ".join("/".join(map(str, group)) for group in missing[:5])
            more = f" and {len(missing) - 5} more" if len(missing) > 5 else ""
            raise ValueError(f"{replica} does not publish canonical groups {shown}{more} of "
                             f"{request.key.estimator_id}/{request.key.run_id}; configure target selections "
                             "and populations that bind the same residues or species in every replica of "
                             f"{replica[0]}")
    return {group: tuple(systems[group]) for group in union}, remaining
