"""Run a configured study's replicas: attest inputs, bind, plan, produce missing evidence, publish burial.

Each replica of ``systems`` is planned with ``plan_replica`` on its own
topology (the replica's ``topology``, else its system's). Ready evidence
(complete for the exact request, binding, frames and fit) is kept; only
pending measurements are produced, so running again after an interruption
or after adding runs replays nothing that exists. Evidence lives under
``<project.output>/replicas/<system>/<replica>``.

Input identity. A trajectory (and an MSD trajectory) is identified by the
SHA-256 of its bytes, not by its name or size, so different content can
never reuse evidence: the sampled-frame identity of every manifest changes
and planning refuses the existing evidence, leaving it in place. Each replica
directory keeps ``inputs.json``, the receipt of what its evidence was made
from: every input's digest with the filesystem receipt it was computed
under (resolved path, size, modification and status-change times, inode,
device), the configured frames, the fit and the fixed leaflet cohort. A
digest is reused while that filesystem receipt is unchanged, so replaying a
study hashes nothing and opens no trajectory; any write, replacement, copy or
move of the file changes the receipt and the file is hashed again (one
sequential read). The receipt is written only after planning has validated
every existing measurement of the replica against it.

Saved-only work (``saved_sources``: statistics, then publication) reads these
receipts and the evidence manifests, never the inputs: it admits evidence only
when its sampled frames, fit, MSD source, topology and dependency receipts are
those the configuration and the receipt attest.
"""
from __future__ import annotations

from dataclasses import dataclass
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ..config.options import setting
from .observers import FitReference, build_observers, evidence_root, plan_replica, source_identity
from .streaming import run_replica

RECEIPT = "inputs.json"
RECEIPT_VERSION = 1
# A receipt holds digests, frame settings and at most two cohort marker lists.
RECEIPT_BYTES_PER_FILE_BYTE = 8


def output_root(cfg, base):
    """``project.output`` resolved against the configuration's directory."""
    output = Path(setting(cfg, "project", "output"))
    return output if output.is_absolute() else Path(base) / output


def replica_root(cfg, base, system, replica):
    """Evidence directory of one configured replica."""
    return output_root(cfg, base) / "replicas" / system / replica


@dataclass(frozen=True)
class ReplicaInputs:
    """Configured input files of one replica, resolved against the configuration's directory.

    ``fit_reference`` is the replica's own reference, else ``fit.reference``;
    ``None`` fits onto the topology's coordinates.
    """

    key: tuple[str, str, str]
    topology: Path
    trajectory: Path
    msd_trajectory: Path | None
    fit_reference: Path | None


def selected_systems(cfg, systems=None):
    """Configured system names, refusing unknown names."""
    configured = list(cfg["systems"])
    unknown = [name for name in systems or () if name not in configured]
    if unknown:
        raise ValueError(f"Unknown system {', '.join(map(repr, unknown))}; configured systems are "
                         f"{', '.join(configured)}")
    return [name for name in configured if not systems or name in systems]


def replicas(cfg, base, systems=None):
    """``ReplicaInputs`` of every replica of the selected systems, in configured order."""
    project = cfg["project"]["name"]
    reference = (cfg.get("fit") or {}).get("reference")

    def path(value):
        return None if value is None else Path(base) / value

    for system in selected_systems(cfg, systems):
        spec = cfg["systems"][system]
        for replica, item in spec["replicas"].items():
            yield ReplicaInputs((project, system, replica), path(item.get("topology", spec.get("topology"))),
                                path(item["trajectory"]), path(item.get("msd_trajectory")),
                                path(item.get("fit_reference", reference)))


def _universe(*paths):
    import MDAnalysis as mda

    return mda.Universe(*map(str, paths))


def configured_frames(cfg):
    """The configured ``(start, stop, stride)`` sample of every replica."""
    return tuple(setting(cfg, "frames", key) for key in ("start", "stop", "stride"))


def _filesystem_receipt(path):
    status = path.stat()
    return [str(path), status.st_size, status.st_mtime_ns, status.st_ctime_ns, status.st_ino, status.st_dev]


def attest_input(path, previous=None):
    """``{"identity": "sha256:<hex>", "receipt": filesystem receipt}`` of one input file.

    The full-file digest is reused from ``previous`` while the filesystem
    receipt it was computed under is unchanged; otherwise the file is read
    once. A file that changes while it is read is refused.
    """
    from ..core.provenance import file_digest

    path = Path(path).resolve()
    receipt = _filesystem_receipt(path)
    if previous is not None and previous.get("receipt") == receipt:
        return previous
    digest = file_digest(path)
    if _filesystem_receipt(path) != receipt:
        raise ValueError(f"{path} changed while its content was attested; run again once it is complete")
    return {"identity": f"sha256:{digest}", "receipt": receipt}


def read_receipt(root, *, budget_bytes=1 << 20):
    """A replica's input receipt, or ``None`` before its first execution; admitted from its file size."""
    path = Path(root) / RECEIPT
    if not path.is_file():
        return None
    if RECEIPT_BYTES_PER_FILE_BYTE * path.stat().st_size > budget_bytes:
        raise ValueError(f"{path} exceeds the metadata budget; raise budget_bytes")
    receipt = json.loads(path.read_text())
    if not isinstance(receipt, dict) or receipt.get("version") != RECEIPT_VERSION:
        raise ValueError(f"{path} is not a version {RECEIPT_VERSION} input receipt")
    return receipt


def species_anchors(cfg, topology):
    """Bound anchor atoms of each configured population on one topology."""
    return {species: topology.select_atoms(expression).indices
            for species, expression in (cfg.get("populations") or {}).items()} or None


def check_populations(cfg, system, anchors, where):
    """Every configured population must bind exactly its declared count of anchors.

    A species missing from the system's composition must bind none (a valid
    absent population); a declared positive count that binds no anchor, or a
    different number, is refused before anything is measured.
    """
    composition = cfg["systems"][system]["composition"]
    for species, atoms in (anchors or {}).items():
        if len(atoms) != composition.get(species, 0):
            raise ValueError(f"{where}: populations.{species} selects {len(atoms)} anchors, but "
                             f"systems.{system}.composition declares {composition.get(species, 0)}")


def fit_reference(cfg, topology, reference_path):
    """Fit sites and reference coordinates on one topology.

    The coordinates are the topology's own, or a reference file that must
    hold every topology atom in topology order: its atom count and every
    atom's residue name, residue number and atom name must equal the
    topology's (``core.molecules.atom_labels``), so a reordered reference is
    refused before any frame is fitted.
    """
    from ..core.molecules import atom_labels

    if "fit" not in cfg:
        raise ValueError("Fitted measurements (rmsd, rmsf) need fit.selection")
    coordinates = topology
    if reference_path is not None:
        coordinates = _universe(reference_path)
        expected, found = atom_labels(topology), atom_labels(coordinates)
        if len(found) != len(expected):
            raise ValueError(f"Fit reference {reference_path} holds {len(found)} atoms; the topology has "
                             f"{len(expected)}. Give coordinates for every topology atom in topology order")
        differ = np.flatnonzero(found != expected)
        if differ.size:
            first = int(differ[0])
            raise ValueError(f"Fit reference {reference_path} does not follow the topology's atom order: atom "
                             f"{first} is {found[first]}, the topology has {expected[first]} "
                             f"({differ.size} atoms differ)")
    sites = np.unique(topology.select_atoms(cfg["fit"]["selection"]).indices)
    positions = np.asarray(coordinates.atoms.positions, dtype=np.float64)
    return FitReference(sites, positions[sites], positions)


def fit_definition(cfg, replica):
    """The configured fit of one replica, as its receipt records it: selection and reference (null: topology)."""
    fit = cfg.get("fit")
    if not fit:
        return None
    item = cfg["systems"][replica[1]]["replicas"][replica[2]]
    return {"selection": fit["selection"], "reference": item.get("fit_reference", fit.get("reference"))}


def _fixed(request):
    return json.loads(dict(request.criterion_values).get("leaflets", '""')) == "fixed"


def leaflet_cohort(cfg, open_trajectory, anchors, basis, previous=None):
    """Fixed leaflet membership of every bound anchor at leaflet_cohort.frame, and its receipt.

    ``basis`` names the attested trajectory and topology. A receipt with the
    same basis, frame, axis and anchors is reused without opening the
    trajectory; otherwise the cohort frame is read once.
    """
    from MDAnalysis.lib.mdamath import triclinic_vectors

    from ..analyses.membrane import fixed_leaflet_cohort

    if not anchors:
        raise ValueError("Fixed-leaflet runs need populations: species → anchor selections")
    markers = np.unique(np.concatenate(list(anchors.values())))
    frame, axis = setting(cfg, "leaflet_cohort", "frame"), setting(cfg, "leaflet_cohort", "axis")
    basis = {**basis, "frame": frame, "axis": axis,
             "markers": sha256(np.ascontiguousarray(markers, dtype="<i8").tobytes()).hexdigest()}
    if previous is not None and previous.get("basis") == basis:
        return {"axis": axis, "lower": np.asarray(previous["lower"], dtype=np.int64),
                "upper": np.asarray(previous["upper"], dtype=np.int64)}, previous
    universe = open_trajectory()
    if not 0 <= frame < len(universe.trajectory):
        raise ValueError(f"leaflet_cohort.frame {frame} is outside the trajectory's {len(universe.trajectory)} "
                         "frames")
    box = universe.trajectory[frame].dimensions
    cohort = fixed_leaflet_cohort(universe.atoms.positions, triclinic_vectors(box), markers, "xyz".index(axis))
    return cohort, {"basis": basis, "lower": cohort["lower"].tolist(), "upper": cohort["upper"].tolist()}


def frame_requests(requests):
    """Requests the frame stream produces: neither saved-only nor derived from other evidence."""
    return tuple(request for request in requests if request.coordinate_role != "saved" and not request.dependencies)


def burial_requests(requests):
    """Matched burials, published per replica from their two saved SASA parents."""
    return tuple(request for request in requests if request.key.estimator_id == "sasa_burial")


def plan_study_replica(cfg, base, requests, inputs):
    """Attest, bind and plan one replica; returns ``(plan, topology, open_trajectory, open_msd, root, receipt)``.

    Nothing is written. Every existing measurement of the replica must be
    valid for the attested inputs, or planning stops naming it.
    """
    topology = _universe(inputs.topology)
    measured = frame_requests(requests)
    anchors = species_anchors(cfg, topology)
    label = "/".join(inputs.key)
    check_populations(cfg, inputs.key[1], anchors, label)
    root = replica_root(cfg, base, *inputs.key[1:])
    previous = read_receipt(root) or {}
    sources = previous.get("sources", {})
    attested = {"topology": attest_input(inputs.topology, sources.get("topology")),
                "trajectory": attest_input(inputs.trajectory, sources.get("trajectory")),
                "msd_trajectory": (attest_input(inputs.msd_trajectory, sources.get("msd_trajectory"))
                                   if inputs.msd_trajectory else None)}

    def open_trajectory():
        return _universe(inputs.topology, inputs.trajectory)

    open_msd = (lambda: _universe(inputs.topology, inputs.msd_trajectory)) if inputs.msd_trajectory else None
    fitted = any(request.coordinate_role == "fitted" for request in measured)
    cohort = cohort_receipt = None
    if any(map(_fixed, measured)):
        basis = {name: attested[name]["identity"] for name in ("topology", "trajectory")}
        cohort, cohort_receipt = leaflet_cohort(cfg, open_trajectory, anchors, basis, previous.get("leaflet_cohort"))
    frames = configured_frames(cfg)
    plan = plan_replica(
        measured, topology, root, replica=inputs.key, trajectory_id=attested["trajectory"]["identity"],
        frames=slice(*frames), fit=fit_reference(cfg, topology, inputs.fit_reference) if fitted else None,
        species_anchors=anchors, leaflet_cohort=cohort,
        msd_trajectory_id=attested["msd_trajectory"]["identity"] if attested["msd_trajectory"] else None)
    receipt = {
        "version": RECEIPT_VERSION, "replica": list(inputs.key), "topology_id": plan.table.topology_id,
        "sources": attested, "frames": list(plan.frames), "source_id": plan.source_id,
        "msd_source_id": attested["msd_trajectory"]["identity"] if attested["msd_trajectory"] else plan.source_id,
        "fit": ({**fit_definition(cfg, inputs.key), "fit_reference_id": plan.fit_reference_id}
                if plan.fit_reference_id else None),
        "leaflet_cohort": cohort_receipt,
    }
    return plan, topology, open_trajectory, open_msd, root, receipt


def check_burial(burial, parents, root, *, binding=None):
    """Admit published burial evidence only for its exact request, binding and current parent receipts.

    Reuses ``validate_saved_evidence``: the manifest, every part and its
    dependency receipts must equal ``(parent key, parent evidence identity)``
    of the parents published now, on the parents' exact frames.
    """
    from ..core.evidence_io import load_evidence_manifest
    from .persisted_inputs import validate_saved_evidence

    destination = evidence_root(root, burial.key)
    manifest = load_evidence_manifest(destination, key=burial.key)
    found = tuple(load_evidence_manifest(evidence_root(root, parent.key), key=parent.key) for parent in parents)
    validate_saved_evidence(manifest, burial, destination, binding=binding,
                            dependency_receipts=tuple((item.binding.key, item.scientific_id) for item in found))
    if any((manifest.replica, manifest.source_id, manifest.grid_sha256)
           != (item.replica, item.source_id, item.grid_sha256) for item in found):
        raise ValueError("it does not cover its parents' exact frames")
    return manifest


def execute(cfg, base, requests, *, systems=None, log=print):
    """Produce every missing frame measurement and burial of the selected systems' replicas."""
    from ..analyses.structure.burial import publish_burial
    from ..config.runs import bind_measurement_selections
    from ..contracts.outputs import EvidenceBinding
    from ..core.persistence import atomic_json

    by_key = {request.key: request for request in requests}
    burials = burial_requests(requests)
    chunk, encoding = setting(cfg, "execution", "chunk_frames"), setting(cfg, "execution", "encoding")
    summary = []
    for inputs in replicas(cfg, base, systems):
        plan, topology, open_trajectory, open_msd, root, receipt = plan_study_replica(cfg, base, requests, inputs)
        root.mkdir(parents=True, exist_ok=True)
        atomic_json(root / RECEIPT, receipt)
        log(f"{'/'.join(inputs.key)}: {len(plan.ready)} ready, {len(plan.pending)} to produce")
        produced = run_replica(plan, build_observers(plan), open_trajectory, root, chunk_frames=chunk,
                               encoding=encoding, open_msd_trajectory=open_msd) if plan.pending else {}
        published = kept = 0
        if burials:
            table, bound = bind_measurement_selections(topology, frame_requests(requests) + burials,
                                                       species_anchors=species_anchors(cfg, topology))
            invalid = {}
            for burial in burials:
                parents = tuple(by_key[key] for key in burial.dependencies)
                destination = evidence_root(root, burial.key)
                if destination.exists():
                    try:
                        check_burial(burial, parents, root,
                                     binding=EvidenceBinding.from_resolved(burial, table, bound))
                        kept += 1
                    except (OSError, ValueError) as exc:
                        invalid[destination] = str(exc)
                    continue
                publish_burial(destination, burial, parents, tuple(evidence_root(root, key) for key in
                                                                   burial.dependencies),
                               table, bound, encoding=encoding)
                published += 1
            if invalid:
                raise ValueError("Published burial evidence is invalid for its configured parents and was left "
                                 "unchanged; move it aside to recompute it: "
                                 + "; ".join(f"{path}: {reason}" for path, reason in invalid.items()))
        summary.append((inputs.key, len(plan.ready) + kept, len(produced) + published))
    return summary


def saved_sources(cfg, base, requests, keys, *, budget_bytes=64 << 20):
    """``{key: {replica: ReplicaSource}}`` of the measurements ``keys``, from saved output only.

    ``requests`` are every configured request (a burial's parents are checked
    against their own); ``keys`` are the frame or burial measurements one
    inference reads, so no inventory outlives the inference that needs it.

    Opens no topology or trajectory. Each replica's input receipt must exist
    (``mdscope execute`` writes it) and every manifest must be the configured
    generation: the configured frames of the attested trajectory, the
    receipt's topology, fit and MSD source, and, for a burial, the current
    receipts of its parents. Manifests are admitted from their file sizes
    against ``budget_bytes`` before any is decoded; only bindings are kept.
    """
    from ..contracts.statistics import ReplicaSource, SystemDefinition
    from ..core.evidence_io import load_evidence_manifest, manifest_read_bytes

    by_key = {request.key: request for request in requests}
    burials = burial_requests(requests)
    measured = tuple(request for request in frame_requests(requests) + burials if request.key in keys)
    frames = configured_frames(cfg)
    sources, charge = {}, 0
    for inputs in replicas(cfg, base):
        label = "/".join(inputs.key)
        root = replica_root(cfg, base, *inputs.key[1:])
        receipt = read_receipt(root, budget_bytes=budget_bytes)
        if receipt is None:
            raise ValueError(f"{label} has no input receipt ({root / RECEIPT}); run mdscope execute first")
        trajectory = receipt["sources"]["trajectory"]["identity"]
        expected_source = source_identity(trajectory, frames)
        if receipt["frames"] != list(frames) or receipt["source_id"] != expected_source:
            raise ValueError(f"{label} was executed with frames {receipt['frames']}, not the configured "
                             f"{list(frames)}; run mdscope execute to plan the configured sample")
        spec = cfg["systems"][inputs.key[1]]
        system = SystemDefinition(tuple(spec["composition"].items()), spec["chemistry"], spec["condition"])
        for request in measured:
            where = f"{label}: {request.key.estimator_id}/{request.key.run_id}"
            path = evidence_root(root, request.key)
            if not path.exists():
                raise ValueError(f"{where} has no evidence; run mdscope execute first")
            charge += manifest_read_bytes(path, bytes_per_file_byte=5)
            if charge > budget_bytes // 2:
                raise ValueError("Saved evidence manifests exceed the statistics metadata budget before they are "
                                 "read; raise statistics.budget_bytes or infer fewer runs")
            manifest = load_evidence_manifest(path, key=request.key, budget_bytes=budget_bytes // 2)
            if tuple(manifest.replica) != inputs.key or manifest.binding.topology_id != receipt["topology_id"]:
                raise ValueError(f"{where} was bound to another replica or topology than {RECEIPT} attests")
            if request in burials:
                check_burial(request, tuple(by_key[key] for key in request.dependencies), root)
            elif manifest.source_id != expected_source:
                raise ValueError(f"{where} was sampled from other frames or another trajectory than the "
                                 "configured, attested sample; run mdscope execute to report it")
            if request.coordinate_role == "fitted" and (
                    receipt["fit"] is None or manifest.fit_reference_id != receipt["fit"]["fit_reference_id"]
                    or {key: receipt["fit"][key] for key in ("selection", "reference")}
                    != fit_definition(cfg, inputs.key)):
                raise ValueError(f"{where} was fitted onto another reference than the configured fit")
            if (request.coordinate_role == "validated_msd_source"
                    and manifest.binding.displacement_source_id not in (None, receipt["msd_source_id"])):
                raise ValueError(f"{where} was measured on another MSD trajectory than the attested one")
            sources.setdefault(request.key, {})[inputs.key] = ReplicaSource(path, manifest.binding, system)
            del manifest
    return sources
