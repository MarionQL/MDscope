"""Run a configured study's replicas: bind, plan, produce missing evidence, publish burial.

Each replica of ``systems`` is planned with ``plan_replica`` on its own
topology. Ready evidence (complete for the exact request, binding, frames
and fit) is kept; only pending measurements are produced, so running again
after an interruption or after adding runs replays nothing that exists.
Evidence lives under ``<project.output>/replicas/<system>/<replica>``.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from ..config.options import setting
from .observers import FitReference, build_observers, evidence_root, plan_replica
from .streaming import run_replica


def output_root(cfg, base):
    """``project.output`` resolved against the configuration's directory."""
    output = Path(setting(cfg, "project", "output"))
    return output if output.is_absolute() else Path(base) / output


def replica_root(cfg, base, system, replica):
    """Evidence directory of one configured replica."""
    return output_root(cfg, base) / "replicas" / system / replica


def replicas(cfg, base, selected_systems=None):
    """``(replica key, topology, trajectory, msd trajectory or None)`` in configured order."""
    project = cfg["project"]["name"]
    for system, spec in cfg["systems"].items():
        if selected_systems and system not in selected_systems:
            continue
        for replica, item in spec["replicas"].items():
            msd = item.get("msd_trajectory")
            yield ((project, system, replica), Path(base) / spec["topology"], Path(base) / item["trajectory"],
                   Path(base) / msd if msd else None)


def _universe(*paths):
    import MDAnalysis as mda

    return mda.Universe(*map(str, paths))


def species_anchors(cfg, topology):
    """Bound anchor atoms of each configured population on one topology."""
    return {species: topology.select_atoms(expression).indices
            for species, expression in (cfg.get("populations") or {}).items()} or None


def fit_reference(cfg, base, topology):
    """Fit sites and reference coordinates (topology coordinates unless fit.reference names a file)."""
    if "fit" not in cfg:
        raise ValueError("Fitted measurements (rmsd, rmsf) need fit.selection")
    reference = cfg["fit"].get("reference")
    coordinates = _universe(Path(base) / reference) if reference else topology
    if coordinates.atoms.n_atoms != topology.atoms.n_atoms:
        raise ValueError("fit.reference must hold coordinates for every topology atom in topology order")
    sites = np.unique(topology.select_atoms(cfg["fit"]["selection"]).indices)
    positions = np.asarray(coordinates.atoms.positions, dtype=np.float64)
    return FitReference(sites, positions[sites], positions)


def _fixed(request):
    return json.loads(dict(request.criterion_values).get("leaflets", '""')) == "fixed"


def leaflet_cohort(cfg, open_trajectory, anchors):
    """Fixed leaflet membership of every bound anchor at leaflet_cohort.frame."""
    from MDAnalysis.lib.mdamath import triclinic_vectors

    from ..analyses.membrane import fixed_leaflet_cohort

    if not anchors:
        raise ValueError("Fixed-leaflet runs need populations: species → anchor selections")
    universe = open_trajectory()
    frame = universe.trajectory[setting(cfg, "leaflet_cohort", "frame")]
    markers = np.unique(np.concatenate(list(anchors.values())))
    axis = "xyz".index(setting(cfg, "leaflet_cohort", "axis"))
    return fixed_leaflet_cohort(universe.atoms.positions, triclinic_vectors(frame.dimensions), markers, axis)


def frame_requests(requests):
    """Requests the frame stream produces: neither saved-only nor derived from other evidence."""
    return tuple(request for request in requests if request.coordinate_role != "saved" and not request.dependencies)


def plan_study_replica(cfg, base, requests, replica, topology_path, trajectory_path, msd_path):
    """Plan one replica; returns ``(plan, topology, open_trajectory, open_msd_trajectory, root)``."""
    topology = _universe(topology_path)
    measured = frame_requests(requests)
    anchors = species_anchors(cfg, topology)

    def open_trajectory():
        return _universe(topology_path, trajectory_path)

    open_msd = (lambda: _universe(topology_path, msd_path)) if msd_path else None
    fitted = any(request.coordinate_role == "fitted" for request in measured)
    cohort = leaflet_cohort(cfg, open_trajectory, anchors) if any(map(_fixed, measured)) else None
    root = replica_root(cfg, base, *replica[1:])
    start, stop, stride = (setting(cfg, "frames", key) for key in ("start", "stop", "stride"))
    plan = plan_replica(
        measured, topology, root, replica=replica, trajectory_id=_source_identity(base, trajectory_path),
        frames=slice(start, stop, stride), fit=fit_reference(cfg, base, topology) if fitted else None,
        species_anchors=anchors, leaflet_cohort=cohort,
        msd_trajectory_id=_source_identity(base, msd_path) if msd_path else None)
    return plan, topology, open_trajectory, open_msd, root


def _source_identity(base, path):
    """A trajectory's identity: its path as configured and its exact byte size."""
    path = Path(path)
    return f"{path.relative_to(base) if path.is_relative_to(base) else path}:{path.stat().st_size}"


def execute(cfg, base, requests, *, systems=None, log=print):
    """Produce every missing frame measurement and burial of the selected systems' replicas."""
    from ..analyses.structure.burial import publish_burial
    from ..config.runs import bind_measurement_selections
    from ..core.evidence_io import load_evidence_manifest

    by_key = {request.key: request for request in requests}
    burials = tuple(request for request in requests if request.key.estimator_id == "sasa_burial")
    chunk, encoding = setting(cfg, "execution", "chunk_frames"), setting(cfg, "execution", "encoding")
    summary = []
    for replica, topology_path, trajectory_path, msd_path in replicas(cfg, base, systems):
        plan, topology, open_trajectory, open_msd, root = plan_study_replica(
            cfg, base, requests, replica, topology_path, trajectory_path, msd_path)
        log(f"{'/'.join(replica)}: {len(plan.ready)} ready, {len(plan.pending)} to produce")
        produced = run_replica(plan, build_observers(plan), open_trajectory, root, chunk_frames=chunk,
                               encoding=encoding, open_msd_trajectory=open_msd) if plan.pending else {}
        published = 0
        if burials:
            table, bound = bind_measurement_selections(topology, frame_requests(requests) + burials,
                                                       species_anchors=species_anchors(cfg, topology))
            for burial in burials:
                destination = evidence_root(root, burial.key)
                if destination.exists():
                    load_evidence_manifest(destination, key=burial.key)
                    continue
                parents = tuple(by_key[key] for key in burial.dependencies)
                publish_burial(destination, burial, parents, tuple(evidence_root(root, key) for key in
                                                                   burial.dependencies),
                               table, bound, encoding=encoding)
                published += 1
        summary.append((replica, len(plan.ready), len(produced) + published))
    return summary


def saved_sources(cfg, base, requests):
    """``{key: {replica: ReplicaSource}}`` of every published frame and burial measurement."""
    from ..contracts.statistics import ReplicaSource, SystemDefinition
    from ..core.evidence_io import load_evidence_manifest

    sources = {}
    for replica, *_ in replicas(cfg, base):
        spec = cfg["systems"][replica[1]]
        system = SystemDefinition(tuple(spec["composition"].items()), spec["chemistry"], spec["condition"])
        for request in requests:
            if request.coordinate_role == "saved":
                continue
            root = evidence_root(replica_root(cfg, base, *replica[1:]), request.key)
            if not root.exists():
                raise ValueError(f"{'/'.join(replica)} has no evidence for {request.key.estimator_id}/"
                                 f"{request.key.run_id}; run mdscope execute first")
            binding = load_evidence_manifest(root, key=request.key).binding
            sources.setdefault(request.key, {})[replica] = ReplicaSource(root, binding, system)
    return sources
