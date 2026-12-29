"""Run a configured study's replicas: attest inputs, bind, plan, produce missing evidence, publish burial.

Each replica of ``systems`` is planned with ``plan_replica`` on its own
topology (the replica's ``topology``, else its system's). Ready evidence
(complete for the exact request, binding, frames and fit) is kept; only
pending measurements are produced, so running again after an interruption
or after adding runs replays nothing that exists. Evidence lives under
``<output>/replicas/<system>/<replica>``.

Input identity. A trajectory (and an MSD trajectory) is identified by the
SHA-256 of its bytes, not by its name or size, so different content can
never reuse evidence: the sampled-frame identity of every manifest changes
and planning refuses the existing evidence, leaving it in place. Each replica
directory keeps ``inputs.json``, the receipt of what its evidence was made
from: every input's digest with the filesystem receipt it was computed
under (resolved path, size, modification and status-change times, inode,
device), the topology census of the configured populations
(``core.census``), the configured frames, the fit and the fixed leaflet
cohort. Before anything is written, a topology-only preflight derives every
selected replica's census and refuses replicas of one system that bind
different molecular populations (``census_preflight``). A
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
from functools import partial
from hashlib import sha256
import json
import logging
from pathlib import Path

import numpy as np

from ..config.normalize import analysis_runs, fit_definition, fit_library, population_anchors
from ..config.options import DEFAULT_OUTPUT, setting
from ..core.census import SCHEME as CENSUS_SCHEME
from ..core.diagnostics import phase
from ..core.sampling import (RESOLVER, agrees, canonical_request, check_resolution, describe, describe_resolution,
                             frame_slice, is_physical, resolve, sampled_frames_check, time_grid)
from .observers import FitReference, build_observers, evidence_root, plan_replica, source_identity
from .streaming import run_replica

_LOG = logging.getLogger(__name__)

RECEIPT = "inputs.json"
# Version 2 keys receipts by (system, replica) (#406); other versions are refused.
RECEIPT_VERSION = 2
# A receipt holds digests, frame settings and at most two cohort marker lists.
RECEIPT_BYTES_PER_FILE_BYTE = 24
# The allowance under which one receipt is read (``read_receipt``) and so, the same, under which it is written
# (``check_receipt``): a receipt execution writes is always one execution, replay and saved inference can read.
RECEIPT_BYTES = 16 << 20
# File bytes kept for a replica's own receipt metadata (attestations, census, bindings) beside the study's grid
# record, so an automatic grid resolution too large for its receipts is refused before any replica is measured.
RECEIPT_REPLICA_BYTES = 64 << 10


def output_root(cfg, base):
    """Top-level ``output`` resolved against the configuration's directory."""
    output = Path(cfg.get("output") or DEFAULT_OUTPUT)
    return output if output.is_absolute() else Path(base) / output


def replica_root(cfg, base, system, replica):
    """Evidence directory of one configured replica."""
    return output_root(cfg, base) / "replicas" / system / replica


@dataclass(frozen=True)
class ReplicaInputs:
    """Configured input files of one replica, resolved against the configuration's directory.

    ``fit_references`` maps every named fit to this replica's reference
    file: its own ``fit_references`` entry, else ``fits.<name>.reference``;
    ``None`` fits onto the replica topology's coordinates.
    """

    key: tuple[str, str]
    topology: Path
    trajectory: Path
    fit_references: dict[str, Path | None]
    source_declarations: dict[str, str | None]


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
    fits = cfg.get("fits") or {}

    def path(value):
        return None if value is None else Path(base) / value

    for system in selected_systems(cfg, systems):
        spec = cfg["systems"][system]
        for replica, item in spec["replicas"].items():
            declared = {"topology": item.get("topology", spec.get("topology")),
                        "trajectory": item["trajectory"]}
            declared = {name: str(Path(value)) if value is not None else None for name, value in declared.items()}
            own = item.get("fit_references") or {}
            references = {name: path(own.get(name, fit.get("reference"))) for name, fit in fits.items()}
            yield ReplicaInputs((system, replica), **{name: path(value) for name, value in declared.items()},
                                fit_references=references, source_declarations=declared)


def _universe(*paths):
    import MDAnalysis as mda

    return mda.Universe(*map(str, paths))


def configured_sampling(cfg):
    """The canonical ``frames`` request shared by every replica (``core.sampling``)."""
    return canonical_request(cfg.get("frames"))


def resolve_sampling(request, trajectory_id, open_trajectory, previous, label):
    """``(frames, sample_times, receipt)`` of one replica's sampling request.

    Frame indices are the request itself. Physical time is resolved on the
    trajectory's stored timestamps; a previous resolution of the same request
    on the same attested trajectory is reused without reading it again.
    """
    if not is_physical(request):
        return frame_slice(request), None, {"request": request}
    if (previous and previous.get("request") == request and previous.get("trajectory") == trajectory_id
            and (previous.get("resolved") or {}).get("resolver") == RESOLVER):
        frames, sample_times = check_resolution(previous, request, label)
        return frames, sample_times, previous
    universe = open_trajectory()
    try:
        grid = time_grid(universe, label)
    finally:
        universe.trajectory.close()
    frames, sample_times, report = resolve(request, grid, label)
    return frames, sample_times, {"request": request, "trajectory": trajectory_id, "time_grid": grid.receipt(),
                                  "resolved": report, "sample_times": list(sample_times)}


def _sampled_as_resolved(manifest, n_sampled, sample_times):
    """Whether saved evidence covers exactly the samples, at the times, of its checked physical resolution.

    ``sample_times`` come from ``check_resolution``; each saved time must agree
    with its grid time at its own precision (``core.sampling.agrees``).
    """
    first, interval, storage = sample_times
    return (manifest.frames.start == 0 and manifest.frames.stop == n_sampled
            and agrees(storage, [manifest.window.start_ps, manifest.window.stop_ps],
                       [first, first + (n_sampled - 1) * interval]))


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


def receipt_charge(file_bytes):
    """The admission charge of a receipt file of ``file_bytes``: its decoded objects and transient JSON."""
    return 16_384 + RECEIPT_BYTES_PER_FILE_BYTE * file_bytes


def written_bytes(value):
    """The bytes ``atomic_json`` writes for ``value`` (indented, ASCII-escaped JSON)."""
    return len(json.dumps(value, indent=2, default=str))


def check_receipt(receipt, where):
    """Refuse, before it is written, a receipt that ``read_receipt`` could not admit again."""
    size = written_bytes(receipt)
    if receipt_charge(size) > RECEIPT_BYTES:
        raise ValueError(f"{where}: its input receipt would be {size} bytes, charged {receipt_charge(size)} when read "
                         f"again, over the {RECEIPT_BYTES}-byte receipt allowance; nothing was measured for it. Give "
                         "large distribution grids coarser widths or explicit boundaries, or split the study")


def check_grid_record(record):
    """Refuse a study's grid record that would not leave a replica's own metadata room in its receipt.

    Every executed replica's receipt holds the record; ``RECEIPT_REPLICA_BYTES``
    are kept for the rest, so a resolution too large for its receipts is
    refused before any replica is measured (``check_receipt`` still checks
    each whole receipt before its replica is).
    """
    size = written_bytes({"grids": record})
    charge = receipt_charge(size + RECEIPT_REPLICA_BYTES)
    if charge > RECEIPT_BYTES:
        raise ValueError(f"The automatic grid resolution takes {size} bytes of every replica's input receipt; with "
                         f"{RECEIPT_REPLICA_BYTES} bytes kept for the replica's own metadata a receipt is charged "
                         f"{charge} bytes when read again, over the {RECEIPT_BYTES}-byte receipt allowance; nothing "
                         "was measured. Give large distribution grids coarser widths or explicit boundaries, or "
                         "split the study")


def receipt_read_bytes(root):
    """Charge the decoded input receipt and its transient JSON from its on-disk extent."""
    path = Path(root) / RECEIPT
    return receipt_charge(path.stat().st_size) if path.is_file() else 0


def read_receipt(root, *, budget_bytes=None):
    """A replica's input receipt, or ``None`` before its first execution; admitted from its file size.

    ``budget_bytes`` defaults to the receipt allowance ``RECEIPT_BYTES``.
    """
    allowance = RECEIPT_BYTES if budget_bytes is None else budget_bytes
    path = Path(root) / RECEIPT
    charge = receipt_read_bytes(root)
    if not charge:
        return None
    if charge > allowance:
        if budget_bytes is None:
            raise ValueError(f"{path} exceeds the metadata budget ({charge} bytes charged, {allowance} allowed)")
        raise ValueError(f"{path} needs {charge:,} bytes of memory to be read, but {max(allowance, 0):,} are "
                         "available; run with more memory")
    try:
        receipt = json.loads(path.read_text())
    except (UnicodeDecodeError, json.JSONDecodeError) as exc:
        raise ValueError(f"Damaged input receipt {path} ({exc}); move it aside and run mdscope execute to attest "
                         "the replica's inputs again") from None
    if not isinstance(receipt, dict) or receipt.get("version") != RECEIPT_VERSION:
        raise ValueError(f"{path} is not a version {RECEIPT_VERSION} input receipt")
    return receipt


def species_anchors(cfg, topology, where=""):
    """Bound anchor atoms of each configured population on one topology; ``None`` without populations."""
    from ..core.census import resolve_anchors

    return resolve_anchors(topology, population_anchors(cfg), where) or None


def topology_census(cfg, system, topology, where):
    """Anchors and the checked molecular census of the configured populations on one topology.

    The census comes from topology binding alone (``core.census``) and must
    meet ``systems.<name>.composition`` where that asserts counts.
    """
    from ..core.census import check_census, population_census

    anchors = species_anchors(cfg, topology, f"{where}: ")
    census = population_census(topology, anchors or {}, f"{where}: ")
    check_census(census, cfg["systems"][system].get("composition"), system, where)
    return anchors, census


def replica_specific_populations(cfg):
    """``{system: populations}`` each system's composition declares replica-specific."""
    from ..core.census import replica_specific

    return {system: replica_specific(spec.get("composition")) for system, spec in cfg["systems"].items()}


def check_system_censuses(censuses, variable=None):
    """Every replica of one system must bind an equal census: equal molecular signatures and counts.

    ``censuses`` maps replica keys to censuses. A population a system declares
    replica-specific (``variable``: ``{system: populations}``) keeps its
    molecule type but may differ in count. Systems may differ, and replicas
    may differ in molecules no population names (solvent, ions).
    """
    from ..core.census import REPLICA_SPECIFIC, describe_census, system_census

    first = {}
    for replica, census in censuses.items():
        own = system_census(census, (variable or {}).get(replica[0], frozenset()))
        other, expected, reference = first.setdefault(replica[0], (replica, census, own))
        if own == reference:
            continue
        counts = {name: entry["count"] for name, entry in own["species"].items()}
        if counts != {name: entry["count"] for name, entry in reference["species"].items()}:
            reason = f"{describe_census(expected)} versus {describe_census(census)}"
        else:
            reason = (("equal counts but " if census["species"].keys() == expected["species"].keys() and all(
                census["species"][name]["count"] == expected["species"][name]["count"] for name in census["species"])
                else "") + "different molecular signatures or topology attributes "
                f"({', '.join(expected['attributes'])} versus {', '.join(census['attributes'])})")
        raise ValueError(
            f"Replicas {'/'.join(other)} and {'/'.join(replica)} of system {replica[0]} bind different molecular "
            f"populations: {reason}. Replicas of one system must share their scientific definition; use separate "
            "systems for different molecular compositions, or declare a population whose count legitimately "
            f"differs between replicas (solvent, ions) with systems.{replica[0]}.composition: "
            f"{{<population>: {REPLICA_SPECIFIC}}}")


def _parsed_census(cfg, inputs, label):
    with phase(_LOG, f"execute {label}: reading the topology"):
        return topology_census(cfg, inputs.key[0], _universe(inputs.topology), label)[1]


def census_preflight(cfg, base, systems=None, *, log=None):
    """Topology-only census of every replica of the selected systems, checked before anything is written.

    A replica whose receipt attests the same topology bytes (unchanged
    filesystem receipt) and population selections reuses its saved census;
    others parse their topology once. No trajectory is opened.
    """
    censuses, by_topology = {}, {}
    for inputs in replicas(cfg, base, systems):
        label = "/".join(inputs.key)
        previous = read_receipt(replica_root(cfg, base, *inputs.key)) or {}
        try:
            current = _filesystem_receipt(inputs.topology.resolve())
        except FileNotFoundError:
            raise ValueError(f"{label}: topology {inputs.topology} does not exist") from None
        saved = previous.get("sources", {}).get("topology") or {}
        if (saved.get("receipt") == current and previous.get("populations") == population_anchors(cfg)
                and (previous.get("census") or {}).get("scheme") == CENSUS_SCHEME):
            census = previous["census"]
            from ..core.census import check_census

            check_census(census, cfg["systems"][inputs.key[0]].get("composition"), inputs.key[0], label)
        else:
            key = (inputs.key[0], str(inputs.topology.resolve()))
            if key not in by_topology:
                by_topology[key] = _parsed_census(cfg, inputs, label)
            census = by_topology[key]
        censuses[inputs.key] = census
        if log is not None:
            from ..core.census import describe_census

            log(f"{label}: populations {describe_census(census)}")
    check_system_censuses(censuses, replica_specific_populations(cfg))
    return censuses


def fit_reference(selection, topology, reference_path, where="fit"):
    """Fit sites and reference coordinates of one alignment on one topology.

    Reference files must supply every site in topology order with validated
    chain, residue and atom correspondence.
    """
    from ..core.molecules import validate_atom_correspondence

    coordinates = topology
    if reference_path is not None:
        coordinates = _universe(reference_path)
        try:
            validate_atom_correspondence(topology, coordinates)
        except ValueError as exc:
            raise ValueError(f"{where}: reference {reference_path} {exc}") from exc
    sites = np.unique(topology.select_atoms(selection).indices)
    positions = np.asarray(coordinates.atoms.positions, dtype=np.float64)
    try:
        return FitReference(sites, positions[sites], positions)
    except ValueError as exc:
        raise ValueError(f"{where}: {exc} (selection {selection!r} binds {len(sites)} atoms)") from exc


def request_fits(cfg):
    """The fit each RMSD or RMSF run names: ``(estimator, run) → fit name``."""
    return {(run.estimator, run.name): run.options["fit"] for run in analysis_runs(cfg) if "fit" in run.options}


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


def plan_study_replica(cfg, base, requests, inputs, expected_census=None, *, grids=None, preflight=None):
    """Attest, bind and plan one replica; returns ``(plan, topology, open_trajectory, root, receipt)``.

    Nothing is written. Every existing measurement of the replica must be
    valid for the attested inputs, or planning stops naming it. ``grids`` is
    the study's automatic grid record (``pipeline.grids.study_grids``) and
    ``preflight`` this replica's trajectory receipt and sampling from it: the
    trajectory must still be the one the grids were resolved on.
    """
    from ..config.runs import automatic_grid

    if any(map(automatic_grid, requests)):
        raise ValueError("Automatic distribution grids are resolved for the whole study before planning")
    topology = _universe(inputs.topology)
    measured = frame_requests(requests)
    label = "/".join(inputs.key)
    anchors, census = topology_census(cfg, inputs.key[0], topology, label)
    if expected_census is not None and census != expected_census:
        raise ValueError(f"{label}: the topology census changed since the preflight; run again")
    root = replica_root(cfg, base, *inputs.key)
    previous = read_receipt(root) or {}
    sources = previous.get("sources", {})
    preflight = preflight or {}
    attested = {"topology": attest_input(inputs.topology, sources.get("topology")),
                "trajectory": attest_input(inputs.trajectory, preflight.get("trajectory") or sources.get("trajectory"))}

    if preflight and attested["trajectory"]["identity"] != preflight["trajectory"]["identity"]:
        raise ValueError(f"{label}: the trajectory changed after the automatic grids were resolved; run again")

    def open_trajectory():
        return _universe(inputs.topology, inputs.trajectory)

    fitted = [request for request in measured if request.coordinate_role == "fitted"]
    cohort = cohort_receipt = None
    if any(map(_fixed, measured)):
        basis = {name: attested[name]["identity"] for name in ("topology", "trajectory")}
        cohort, cohort_receipt = leaflet_cohort(cfg, open_trajectory, anchors, basis, previous.get("leaflet_cohort"))
    frames, sample_times, sampling = resolve_sampling(
        configured_sampling(cfg), attested["trajectory"]["identity"], open_trajectory,
        preflight.get("sampling") or previous.get("sampling"), label)
    # Each named fit used here, bound once on this topology with its reference file's receipt.
    names = request_fits(cfg) if fitted else {}
    library = fit_library(cfg) if fitted else {}
    references = {}
    for name in sorted({names[request.key.estimator_id, request.key.run_id] for request in fitted}):
        path = inputs.fit_references[name]
        file = path.resolve() if path is not None else None
        file_receipt = _filesystem_receipt(file) if file is not None else None
        references[name] = (fit_reference(library[name]["selection"], topology, path, f"{label}: fits.{name}"),
                            file, file_receipt)
    plan = plan_replica(
        measured, topology, root, replica=inputs.key, trajectory_id=attested["trajectory"]["identity"],
        frames=slice(*frames),
        fits={request.key: references[names[request.key.estimator_id, request.key.run_id]][0]
              for request in fitted},
        species_anchors=anchors, leaflet_cohort=cohort, sample_times=sample_times)
    for name, (_, file, file_receipt) in references.items():
        if file is not None and _filesystem_receipt(file) != file_receipt:
            raise ValueError(f"{file} changed while fits.{name} was resolved")
    fit_ids = {names[key.estimator_id, key.run_id]: fit_id for key, fit_id in plan.fit_ids.items()}
    receipt = {
        "version": RECEIPT_VERSION, "replica": list(inputs.key), "topology_id": plan.table.topology_id,
        "sources": attested, "source_declarations": inputs.source_declarations,
        "populations": population_anchors(cfg), "grouping_id": plan.table.grouping_id, "census": census,
        "frames": list(plan.frames), "sampling": sampling, "source_id": plan.source_id,
        "fits": {name: {**fit_definition(cfg, inputs.key, name), "fit_reference_id": fit_ids[name],
                        "file_receipt": file_receipt}
                 for name, (_, _, file_receipt) in references.items()},
        "leaflet_cohort": cohort_receipt,
        "fixed_bindings": {f"{request.key.estimator_id}/{request.key.run_id}":
                           plan.bindings[request.key].bound_scientific_id
                           for request in measured if _fixed(request)},
        "grids": grids,
    }
    return plan, topology, open_trajectory, root, receipt


def check_burial(burial, parents, root, *, binding=None, budget_bytes=16 << 20):
    """Verify the burial and both parents under one retained-manifest and reload allowance."""
    from ..core.evidence_io import load_evidence_manifest, manifest_decode_bytes, manifest_retained_bytes
    from .persisted_inputs import validate_saved_evidence

    paths = tuple(evidence_root(root, request.key) for request in (burial, *parents))
    retained = sum(manifest_retained_bytes(path) for path in paths)
    reload = max(manifest_decode_bytes(path, request.key)
                 for path, request in zip(paths, (burial, *parents)))
    remaining = budget_bytes - retained
    if reload > remaining:
        raise ValueError(f"Burial metadata exceeds byte budget before manifests are read: "
                         f"needs {retained + reload} bytes, budget {budget_bytes}; run with more memory")
    destination, *parent_paths = paths
    manifest = load_evidence_manifest(destination, key=burial.key, budget_bytes=remaining)
    found = tuple(load_evidence_manifest(path, key=parent.key, budget_bytes=remaining)
                  for path, parent in zip(parent_paths, parents))

    def correspondence(item):
        return (item.replica, item.source_id, item.grid_sha256, item.binding.topology_id, item.binding.grouping_id)

    if any(item.binding.key != parent.key or correspondence(manifest) != correspondence(item)
           for item, parent in zip(found, parents)):
        raise ValueError("it does not cover its configured parents' exact identities and frames")
    validate_saved_evidence(manifest, burial, destination, binding=binding, budget_bytes=remaining,
                            dependency_receipts=tuple((item.binding.key, item.scientific_id) for item in found))
    return manifest


def _publish_burials(cfg, topology, requests, burials, by_key, root, encoding):
    """Check each saved burial against its configured parents and publish each missing one.

    Returns the numbers kept and published. Saved burials that fail their
    check are refused together and left unchanged.
    """
    from ..analyses.structure.burial import publish_burial
    from ..config.runs import bind_measurement_selections
    from ..contracts.outputs import EvidenceBinding

    table, bound = bind_measurement_selections(topology, frame_requests(requests) + burials,
                                               species_anchors=species_anchors(cfg, topology))
    invalid, kept, published = {}, 0, 0
    for burial in burials:
        parents = tuple(by_key[key] for key in burial.dependencies)
        destination = evidence_root(root, burial.key)
        if not destination.exists():
            publish_burial(destination, burial, parents, tuple(evidence_root(root, key) for key in
                                                               burial.dependencies),
                           table, bound, encoding=encoding)
            published += 1
            continue
        try:
            check_burial(burial, parents, root, binding=EvidenceBinding.from_resolved(burial, table, bound))
            kept += 1
        except (OSError, ValueError) as exc:
            invalid[destination] = str(exc)
    if invalid:
        raise ValueError("Published burial evidence is invalid for its configured parents and was left "
                         "unchanged; move it aside to recompute it: "
                         + "; ".join(f"{path}: {reason}" for path, reason in invalid.items()))
    return kept, published


def execute(cfg, base, requests, *, systems=None, log=_LOG.info):
    """Produce every missing frame measurement and burial of the selected systems' replicas.

    Automatic distribution grids are resolved first over every configured
    replica, selected or not (``pipeline.grids.study_grids``), and frozen in
    each executed replica's receipt.
    """
    from ..core.persistence import atomic_json
    from ..core.resources import Allowance
    from .grids import study_grids
    from .scale import warn_large_pair_evidence

    log("execute: checking topologies and resolving sampling")
    censuses = census_preflight(cfg, base, systems, log=log)
    requests, grids, preflight = study_grids(cfg, base, requests, log=log)
    by_key = {request.key: request for request in requests}
    burials = burial_requests(requests)
    chunk, encoding = setting(cfg, "execution", "chunk_frames"), setting(cfg, "execution", "encoding")
    summary, sized = [], set()
    for inputs in replicas(cfg, base, systems):
        with phase(_LOG, f"execute {'/'.join(inputs.key)}: checking inputs and planning"):
            plan, topology, open_trajectory, root, receipt = plan_study_replica(
                cfg, base, requests, inputs, censuses[inputs.key], grids=grids, preflight=preflight.get(inputs.key))
        root.mkdir(parents=True, exist_ok=True)
        if is_physical(receipt["sampling"]["request"]):
            log(f"{'/'.join(inputs.key)}: {describe_resolution(receipt['sampling'])}")
        log(f"{'/'.join(inputs.key)}: {len(plan.ready)} ready, {len(plan.pending)} to produce")
        # The receipt is written only once any interrupted stream and its committed parts are verified, and only
        # if it can be read again: one too large is refused before this replica is measured.
        check_receipt(receipt, "/".join(inputs.key))
        write_receipt = partial(atomic_json, root / RECEIPT, receipt)
        if plan.pending:
            # Replicas may hold different numbers of solvent molecules, so every replica's runs are sized.
            warnings = warn_large_pair_evidence(
                _LOG, [plan.requests[key] for key in plan.requests if key in plan.pending], plan.table, plan.bound,
                chunk_frames=chunk, stage="execute", system=inputs.key[0], replica=inputs.key[1], sized=sized)
            # Resolved here, where the replica is measured, with its topology already resident.
            allowance = Allowance.detect(cfg.get("memory"))
            log(f"{'/'.join(inputs.key)}: memory allowance {allowance.describe()}")
            produced = run_replica(plan, build_observers(plan, allowance), open_trajectory, root, chunk_frames=chunk,
                                   encoding=encoding, admitted=write_receipt,
                                   allowance=allowance, warnings=warnings)
        else:
            write_receipt()
            produced = {}
        del receipt, write_receipt
        with phase(_LOG, f"execute {'/'.join(inputs.key)}: checking and publishing burials"):
            kept, published = (_publish_burials(cfg, topology, requests, burials, by_key, root, encoding)
                               if burials else (0, 0))
        summary.append((inputs.key, len(plan.ready) + kept, len(produced) + published))
    return summary


def _check_available_input(path, receipt, where):
    """Detect changes to an available input using file metadata alone."""
    if path is None:
        return
    try:
        current = _filesystem_receipt(path.resolve())
    except (FileNotFoundError, NotADirectoryError, PermissionError):
        return  # a saved generation is usable when the original files are inaccessible
    if receipt is None or current != receipt:
        raise ValueError(f"{where} has changed filesystem metadata; run mdscope execute to attest the available input")


def _file_status(path):
    """A file's identity and content-change receipt, or ``None`` when it does not exist."""
    try:
        status = Path(path).stat()
    except FileNotFoundError:
        return None
    return status.st_dev, status.st_ino, status.st_size, status.st_mtime_ns, status.st_ctime_ns


def _saved_projection(receipt):
    """The parts of an input receipt that saved-only admission reads, kept between its calls.

    The study's grid record (``grids``) and the fixed leaflet membership lists
    are the large parts of a receipt; admission reads neither, only the
    cohort's basis.
    """
    kept = {key: value for key, value in receipt.items() if key != "grids"}
    if kept.get("leaflet_cohort"):
        kept["leaflet_cohort"] = {"basis": kept["leaflet_cohort"].get("basis", {})}
    return kept


def _cache_receipt(receipts, root, status, receipt):
    """Cache this read's saved projection of ``root``'s receipt; the projection and the bytes it retains.

    The replaced entry's charge stays deducted for the calling read: a
    conservative bound.
    """
    receipts.pop(root, None)
    if receipt is None:
        return None, 0
    receipt = _saved_projection(receipt)
    retained = receipt_charge(written_bytes(receipt))  # decoded objects, from JSON size
    receipts[root] = (status, receipt, retained)
    return receipt, retained


def _check_saved_fit(cfg, inputs, receipt, manifest, name, where):
    """Saved fitted evidence used the configured fit on this replica, and its reference file is unchanged."""
    saved = receipt["fits"].get(name)
    if (saved is None or manifest.fit_reference_id != saved["fit_reference_id"]
            or {key: saved[key] for key in ("selection", "reference")} != fit_definition(cfg, inputs.key, name)):
        raise ValueError(f"{where} was not fitted with the configured fits.{name} on this replica; run "
                         "mdscope execute")
    _check_available_input(inputs.fit_references[name], saved.get("file_receipt"), f"{where} fits.{name} reference")


def _check_fixed_cohort(cfg, receipt, attested, manifest, run, where):
    """Saved fixed-cohort evidence has the configured cohort frame and definition, and this run's binding."""
    basis = (receipt["leaflet_cohort"] or {}).get("basis", {})
    expected = {name: attested[name]["identity"] for name in ("topology", "trajectory")}
    expected.update({name: setting(cfg, "leaflet_cohort", name) for name in ("frame", "axis")})
    if (any(basis.get(name) != value for name, value in expected.items())
            or receipt["fixed_bindings"].get(run) != manifest.binding.bound_scientific_id):
        raise ValueError(f"{where} has a different saved fixed leaflet-cohort frame, definition or binding")


def saved_sources(cfg, base, requests, keys, *, budget_bytes=64 << 20, receipts=None):
    """Return saved ReplicaSources and the budget remaining while their bindings are live.

    Each manifest is decoded, checked and released in turn; only its binding
    stays live in the returned source and stays charged
    (``binding_retained_bytes``). Inference charges the whole manifests it
    retains itself, when it loads them (``statistics.common.admit_inputs``).

    Relative source declarations travel with a relocated study directory.
    Changed declarations require execution to attest their content against
    the existing evidence. No original input is opened for saved inference.
    ``receipts``, a dict shared by the calls of one command, holds each
    replica's admission projection of its input receipt after its first read,
    so inferring many measurements reads every receipt once. The retained
    projections are charged to every call's budget, and a receipt whose file
    was removed or rewritten since it was cached is read (or refused) again.
    """
    from ..contracts.statistics import ReplicaSource, SystemDefinition
    from ..core.census import check_census, system_census
    from ..core.evidence_io import (binding_retained_bytes, load_evidence_manifest, manifest_decode_bytes,
                                    verify_frame_grid)

    by_key = {request.key: request for request in requests}
    burials = burial_requests(requests)
    measured = tuple(request for request in frame_requests(requests) + burials if request.key in keys)
    sampled = configured_sampling(cfg)
    populations = population_anchors(cfg)
    fit_names = request_fits(cfg)
    sources, saved_censuses = {}, {}
    held = sum(entry[2] for entry in (receipts or {}).values())
    remaining = budget_bytes - held
    if remaining < 0:
        raise ValueError(f"The retained input receipts need {held:,} bytes of memory, but {budget_bytes:,} are "
                         "available; run with more memory")
    for inputs in replicas(cfg, base):
        label = "/".join(inputs.key)
        root = replica_root(cfg, base, *inputs.key)
        read_charge = receipt_read_bytes(root)
        status = _file_status(root / RECEIPT)
        cached = receipts.get(root) if receipts is not None else None
        if cached is not None and status is not None and cached[0] == status:
            if read_charge > remaining:
                raise ValueError(f"{root / RECEIPT} exceeds the metadata budget ({read_charge} bytes charged, "
                                 f"{remaining} allowed); run with more memory")
            receipt = cached[1]
        else:
            receipt = read_receipt(root, budget_bytes=remaining)
            if receipts is not None:
                receipt, retained = _cache_receipt(receipts, root, status, receipt)
                remaining -= retained
        if receipt is None:
            raise ValueError(f"{label} has no input receipt ({root / RECEIPT}); run mdscope execute first")
        if receipt.get("replica") != list(inputs.key):
            raise ValueError(f"{label} cannot use an input receipt for another replica")
        declarations = receipt.get("source_declarations")
        if (declarations is None or not {"populations", "grouping_id", "census"} <= receipt.keys()
                or receipt["census"].get("scheme") != CENSUS_SCHEME):
            raise ValueError(f"{label} needs a fresh input receipt; run mdscope execute to attest the saved inputs")
        for name, declared in inputs.source_declarations.items():
            if declarations.get(name) != declared:
                raise ValueError(f"{label} configured {name} differs from the saved input declaration; "
                                 "run mdscope execute to attest the configured inputs")
        if receipt["populations"] != populations:
            raise ValueError(f"{label} configured population anchor selections differ from the saved inputs")
        check_census(receipt["census"], cfg["systems"][inputs.key[0]].get("composition"), inputs.key[0], label)
        saved_censuses[inputs.key] = receipt["census"]
        attested = receipt["sources"]
        for name in inputs.source_declarations:
            source = attested[name]
            _check_available_input(getattr(inputs, name), source["receipt"] if source else None, f"{label}: {name}")
        del source
        sampling = receipt.get("sampling") or {}
        if sampling.get("request") != sampled:
            raise ValueError(f"{label} was executed with {describe(sampling.get('request'))}, not the configured "
                             f"{describe(sampled)}; run mdscope execute to plan the configured sample")
        if is_physical(sampled):
            # Resolved on the attested trajectory's timestamps when it was executed.
            if sampling.get("trajectory") != attested["trajectory"]["identity"]:
                raise ValueError(f"{label} resolved its physical sampling on another trajectory; run mdscope execute")
            frames, sample_times = check_resolution(sampling, sampled, label)
        else:
            frames, sample_times = frame_slice(sampled), None
        # Distinct attested frame grids of this replica already held to its resolution.
        held_grids = set()
        expected_source = source_identity(attested["trajectory"]["identity"], frames)
        if receipt["frames"] != list(frames) or receipt["source_id"] != expected_source:
            raise ValueError(f"{label} was executed with frames {receipt['frames']}, not the configured "
                             f"{list(frames)}; run mdscope execute to plan the configured sample")
        variable = replica_specific_populations(cfg)[inputs.key[0]]
        system = SystemDefinition.from_census(system_census(receipt["census"], variable))
        own_markers = {name: entry["count"] for name, entry in receipt["census"]["species"].items() if entry["count"]}
        for request in measured:
            run = f"{request.key.estimator_id}/{request.key.run_id}"
            where = f"{label}: {run}"
            path = evidence_root(root, request.key)
            if not path.exists():
                raise ValueError(f"{where} has no evidence; run mdscope execute first")
            available = remaining - read_charge
            needed = manifest_decode_bytes(path, request.key)
            if needed > available:
                raise ValueError(f"{where}: its saved evidence manifest needs {needed:,} bytes of memory before it "
                                 f"is read, but {available:,} are available; run with more memory or infer fewer runs")
            if request in burials:
                manifest = check_burial(request, tuple(by_key[key] for key in request.dependencies), root,
                                        budget_bytes=available)
            else:
                manifest = load_evidence_manifest(path, key=request.key, budget_bytes=available)
            if (manifest.binding.key != request.key or manifest.replica != inputs.key
                    or manifest.binding.topology_id != receipt["topology_id"]
                    or manifest.binding.grouping_id != receipt["grouping_id"]):
                raise ValueError(f"{where} has an incompatible saved request, replica, topology or grouping binding")
            if manifest.source_id != expected_source:
                raise ValueError(f"{where} was sampled from other frames or another trajectory than the "
                                 "configured, attested sample; run mdscope execute to report it")
            if manifest.binding.bonded_population_bound and dict(manifest.binding.marker_population) != own_markers:
                raise ValueError(f"{where} was bound to another molecular census than the replica's attested one; "
                                 "run mdscope execute")
            if sample_times is not None and not _sampled_as_resolved(manifest, sampling["resolved"]["n_sampled"],
                                                                      sample_times):
                raise ValueError(f"{where} evidence covers sample ordinals {manifest.frames.start}–"
                                 f"{manifest.frames.stop - 1} at {manifest.window.start_ps:g}–"
                                 f"{manifest.window.stop_ps:g} ps, not the {sampling['resolved']['n_sampled']} "
                                 f"samples at {sampling['resolved']['first_sampled_ps']:g}–"
                                 f"{sampling['resolved']['last_sampled_ps']:g} ps of its recorded physical "
                                 "resolution; run mdscope execute")
            if sample_times is not None and manifest.grid_sha256 not in held_grids:
                # Every saved sample's source frame and stored time, not only the window's ends.
                verify_frame_grid(manifest, path, sampled_frames_check(frames, sample_times, f"{where} evidence"),
                                  budget_bytes=available)
                held_grids.add(manifest.grid_sha256)
            if request.coordinate_role == "fitted":
                _check_saved_fit(cfg, inputs, receipt, manifest,
                                 fit_names[request.key.estimator_id, request.key.run_id], where)
            if request.coordinate_role == "native_source" and manifest.binding.displacement_source_id != expected_source:
                raise ValueError(f"{where} was reconstructed from another trajectory or frame selection than the "
                                 "attested one; run mdscope execute")
            if _fixed(request):
                _check_fixed_cohort(cfg, receipt, attested, manifest, run, where)
            sources.setdefault(request.key, {})[inputs.key] = ReplicaSource(path, manifest.binding, system,
                                                                          manifest.fit_reference_id)
            remaining -= binding_retained_bytes(manifest.binding)
            if remaining < read_charge:
                raise ValueError(f"{where}: the saved bindings kept for inference need more memory than the "
                                 f"{budget_bytes:,} bytes available; run with more memory or infer fewer runs")
            del manifest
        # Release this call's references into the receipt before decoding the next (a cached
        # projection stays charged to the budget above).
        del receipt, declarations, attested
    check_system_censuses(saved_censuses, replica_specific_populations(cfg))
    return sources, remaining
