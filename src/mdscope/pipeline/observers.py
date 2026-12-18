"""Replica preflight and frame-observer construction for canonical measurements.

``plan_replica`` binds exact ``MeasurementRequest`` identities to one validated
topology and classifies each measurement's published evidence as ready,
missing or invalid before anything is written. ``build_observers`` constructs
the observers for the pending measurements only. ``streaming.run_replica``
then drives every observer through one shared frame loop.

Scheduling is by ``MeasurementKey`` and coordinate phase. The eight approved
scientific families (geometry, structure, membrane, contacts, hydrogen bonds,
distributions, displacement, derived) own numerical kernels, not scheduling.
"""
from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass, replace
from hashlib import sha256
import json
from pathlib import Path
from typing import TYPE_CHECKING, Literal, Protocol

import numpy as np
from numpy.typing import NDArray

from ..config.runs import (CONTACT_ESTIMATORS, HBOND_ESTIMATORS, HBOND_PAIR_ESTIMATORS, PAIR_ESTIMATORS,
                           bind_measurement_selections)
from ..contracts.measurements import MeasurementKey, estimator_definition
from ..contracts.outputs import EvidenceBinding, RMSD_CORRESPONDENCE_PREFIX
from ..core.evidence_io import DEFAULT_MAX_PART_BYTES, load_evidence_manifest
from ..core.molecules import residue_keys
from ..core.periodic import DISPLACEMENT_RECONSTRUCTION, RECONSTRUCTION
from ..core.resources import Allowance
from ..core.sampling import agrees, sampled_frames_check
from .persisted_inputs import validate_saved_evidence

if TYPE_CHECKING:
    import MDAnalysis as mda

    from ..config.runs import BoundMeasurement, MeasurementRequest
    from ..contracts.outputs import EvidenceBatch, FrameGrid, ReplicaKey
    from ..core.coordinate_contracts import FrameView
    from ..core.molecules import IdentityTable

FRAME_PHASES = ("source", "fitted", "native_source")


class Observer(Protocol):
    """A frame producer of evidence for one or more exact measurement keys.

    ``update`` receives every sampled frame of the replica in ordinal order,
    in the observer's ``coordinate_role``. Source observers see a frame before
    any fitted observer does. The view is borrowed: copy or reduce what is
    needed before returning, and record an invalid view as a missing
    observation. ``flush`` receives the frame grid of the rows updated since
    the previous flush and returns one time-first ``EvidenceBatch`` per role
    for each key, then forgets those rows.

    Observers write no files and keep no rows across a flush: the pipeline
    commits each chunk's batches, prunes uncommitted output and publishes the
    complete generation. A resumed stream therefore rebuilds fresh observers
    at the next uncommitted chunk and produces the same evidence as an
    uninterrupted run. A ``native_source`` observer (displacement) also
    receives every stored frame between sampled frames (``advance``) and,
    at the start of every chunk after the first, the previous sampled frame
    (``seed``); the continuity it keeps between frames is rebuilt from that
    seed, never carried across committed parts.
    """

    keys: tuple[MeasurementKey, ...]
    coordinate_role: Literal["source", "fitted", "native_source"]

    def update(self, frame: FrameView) -> None: ...

    def flush(self, grid: FrameGrid) -> tuple[EvidenceBatch, ...]: ...


@dataclass(frozen=True, eq=False)
class FitReference:
    """Reference coordinates (Å) of the atoms each frame is rigidly fitted onto.

    Fitted observers receive every frame after an unweighted least-squares
    superposition of ``atom_indices`` onto ``positions``.
    """

    atom_indices: NDArray[np.int64]
    positions: NDArray[np.float64]
    measurement_positions: NDArray[np.float64] | None = None

    def __post_init__(self):
        indices = np.array(self.atom_indices, dtype=np.int64)
        positions = np.array(self.positions, dtype=np.float64)
        if (indices.ndim != 1 or len(indices) < 3 or np.any(indices[1:] <= indices[:-1]) or indices[0] < 0
                or positions.shape != (len(indices), 3) or not np.isfinite(positions).all()):
            raise ValueError("A fit reference needs at least three ordered unique atoms with finite [atom, 3] Å "
                             "reference coordinates")
        if self.measurement_positions is not None:
            reference = np.array(self.measurement_positions, dtype=np.float64)
            if (reference.ndim != 2 or reference.shape[1] != 3 or len(reference) <= indices[-1]
                    or not np.isfinite(reference).all() or not np.array_equal(reference[indices], positions)):
                raise ValueError("Measurement reference must match the fitted reference at its fit sites")
            reference.flags.writeable = False
            object.__setattr__(self, "measurement_positions", reference)
        indices.flags.writeable = positions.flags.writeable = False
        object.__setattr__(self, "atom_indices", indices)
        object.__setattr__(self, "positions", positions)

    def coordinates_for(self, atoms):
        """Select ordered reference coordinates for the requested measurement atoms."""
        if self.measurement_positions is not None:
            return self.measurement_positions[atoms]
        if np.setdiff1d(atoms, self.atom_indices).size:
            raise ValueError("RMSD needs explicit reference coordinates for measurement sites outside the fit")
        return self.positions[np.searchsorted(self.atom_indices, atoms)]


@dataclass(frozen=True, eq=False)
class ReplicaPlan:
    """Topology-bound frame requests of one replica and their classification.

    ``source_id`` identifies the sampled frames: the caller's trajectory
    identity together with ``frames`` (start, stop, step). Each fitted
    measurement has its own alignment: ``fit_ids`` maps its key to the
    ``fit_reference_id`` of its fit on this topology, and ``fits`` maps each
    distinct ``fit_reference_id`` to its ``FitReference``, so measurements
    naming the same alignment share one transform per frame. ``ready``
    measurements have complete published evidence for exactly these inputs;
    ``pending`` ones have none.
    """

    replica: ReplicaKey
    requests: Mapping[MeasurementKey, MeasurementRequest]
    table: IdentityTable
    bound: Mapping[MeasurementKey, BoundMeasurement]
    bindings: Mapping[MeasurementKey, EvidenceBinding]
    frames: tuple[int, int | None, int]
    source_id: str
    fits: Mapping[str, FitReference]
    fit_ids: Mapping[MeasurementKey, str]
    ready: frozenset[MeasurementKey]
    pending: frozenset[MeasurementKey]
    ready_grid_sha256: str | None
    # Fixed leaflet membership as (axis, upper-leaflet mask over
    # ``table.anchor_indices``) when a fixed-cohort membrane run is configured.
    leaflet_cohort: tuple[str, NDArray[np.bool_]] | None = None
    # Physical-time sampling: (first_ps, interval_ps, storage) every sampled
    # frame's stored time must agree with (``core.sampling``); None for frame indices.
    sample_times: tuple[float, float, str] | None = None


def evidence_root(repout: Path, key: MeasurementKey) -> Path:
    """Directory of a measurement's published evidence generation in a replica."""
    return Path(repout) / "evidence" / key.estimator_id / key.run_id


def _fit_correspondence(table, atoms, positions) -> str:
    """Canonical identity of the fit: each site's residue key and atom name with its reference coordinates.

    It is independent of topology atom order, so replicas of different
    topologies correspond only when they fit the same canonical sites onto the
    same reference coordinates. Sites without unique canonical identities
    leave it undefined ("").
    """
    try:
        keys = residue_keys(table, table.residue_index[atoms])
    except ValueError:
        return ""
    sites = sorted(((keys[int(table.residue_index[atom])], str(table.atom_name[atom])), position.tolist())
                   for atom, position in zip(atoms, positions))
    labels = [label for label, _ in sites]
    if any(not name for _, name in labels) or len(set(labels)) != len(labels):
        return ""
    return _digest({"sites": sites, "reconstruction": RECONSTRUCTION})


def _digest(identity) -> str:
    return sha256(json.dumps(identity, sort_keys=True, allow_nan=False).encode()).hexdigest()


def source_identity(trajectory_id: str, frames: tuple[int, int | None, int]) -> str:
    """Identity of the sampled frames: the trajectory's attested identity and (start, stop, step)."""
    return _digest({"trajectory": trajectory_id, "frames": list(frames)})


def _frame_selection(frames: slice) -> tuple[int, int | None, int]:
    start = 0 if frames.start is None else frames.start
    stop = frames.stop
    step = 1 if frames.step is None else frames.step
    if (any(type(value) is not int for value in (start, step)) or start < 0 or step < 1
            or stop is not None and (type(stop) is not int or stop <= start)):
        raise ValueError(f"Frames must be a forward slice of nonnegative source indices, got {frames}")
    return start, stop, step


def plan_replica(
    requests: tuple[MeasurementRequest, ...], topology: mda.Universe, repout: Path, *,
    replica: ReplicaKey, trajectory_id: str, frames: slice = slice(None),
    fits: FitReference | Mapping[MeasurementKey, FitReference] | None = None, species_anchors: Mapping[str, NDArray[np.int64]] | None = None,
    leaflet_cohort: Mapping[str, object] | None = None,
    sample_times: tuple[float, float, str] | None = None,
) -> ReplicaPlan:
    """Bind frame measurements to ``topology`` and classify their published evidence.

    Frame measurements include source, native source (displacement) and fitted phases;
    measurements derived from saved evidence are not planned here. Required
    selections, bonded populations (``species_anchors``) and the fit
    reference are resolved without reading coordinates. Published evidence
    is ready only if it validates completely for the exact request, binding,
    replica, sampled frames and fit reference. Invalid evidence stops the
    plan, naming each measurement, before anything is written: it is never
    replaced or reinterpreted.

    ``leaflet_cohort`` maps ``axis`` to the axis its membership was resolved
    along and ``lower`` and ``upper`` to integer bound-marker indices of each
    fixed leaflet (``analyses.membrane.fixed_leaflet_cohort`` derives it from
    a chosen frame). It must partition ``species_anchors`` exactly. Fixed
    order runs require it on their own axis, and it is part of their bound
    identity; a run on another axis is refused.
    """
    frame_requests = tuple(request for request in requests if request.coordinate_role != "saved")
    for request in frame_requests:
        label = f"{request.key.estimator_id}/{request.key.run_id}"
        if request.coordinate_role not in FRAME_PHASES:
            raise ValueError(f"{label} needs {request.coordinate_role} coordinates; "
                             "the frame stream provides only source and fitted coordinates")
        if request.dependencies:
            raise ValueError(f"{label} depends on other measurements, whose evidence receipts "
                             "the frame stream does not resolve")
    table, bound = bind_measurement_selections(topology, frame_requests, species_anchors=species_anchors)
    bindings = {request.key: EvidenceBinding.from_resolved(request, table, bound) for request in frame_requests}
    selection = _frame_selection(frames)
    start, stop, step = selection
    max_samples = (stop - start + step - 1) // step if stop is not None else None
    source_id = source_identity(trajectory_id, selection)
    fitted = [request for request in frame_requests if request.coordinate_role == "fitted"]
    if isinstance(fits, FitReference):
        fits = {request.key: fits for request in fitted}
    fits = dict(fits or {})
    distinct, fit_ids = {}, {}
    for request in fitted:
        label = f"{request.key.estimator_id}/{request.key.run_id}"
        fit = fits.get(request.key)
        if fit is None:
            raise ValueError(f"{label} is fitted and needs its fit reference")
        if fit.atom_indices[-1] >= len(table.atom_index):
            raise ValueError(f"{label}: fit reference atoms are outside the topology")
        sites = next((item.atom_indices for item in bound[request.key].selections if item.selection.id == "fit"),
                     None)
        if sites is not None and not np.array_equal(sites, fit.atom_indices):
            raise ValueError(f"{label}: the fit reference sites differ from the run's fit selection")
        fit_identity = {"topology": table.topology_id, "atoms": fit.atom_indices.tolist(),
                        "positions": fit.positions.tolist(), "reconstruction": RECONSTRUCTION}
        if fit.measurement_positions is not None:
            if len(fit.measurement_positions) != len(table.atom_index):
                raise ValueError("Measurement reference must cover the ordered replica topology")
            fit_identity["measurement_positions"] = fit.measurement_positions.tolist()
        fit_ids[request.key] = fit_id = _digest(fit_identity)
        distinct.setdefault(fit_id, fit)
        selected = _fit_correspondence(table, fit.atom_indices, fit.positions)
        if request.key.estimator_id == "rmsd":
            atoms = bound[request.key].selections[0].atom_indices
            measurement = _fit_correspondence(table, atoms, fit.coordinates_for(atoms))
            union = np.union1d(fit.atom_indices, atoms)
            unambiguous = _fit_correspondence(table, union, fit.coordinates_for(union))
            selected = (RMSD_CORRESPONDENCE_PREFIX + _digest((selected, measurement))
                        if selected and measurement and unambiguous else "")
        bindings[request.key] = replace(bindings[request.key], fit_correspondence=selected)
    cohort = _leaflet_cohort(table, leaflet_cohort)
    for request in frame_requests:
        criteria = dict(request.criterion_values)
        if json.loads(criteria.get("leaflets", '""')) == "fixed":
            label = f"{request.key.estimator_id}/{request.key.run_id}"
            if cohort is None:
                raise ValueError(f"{label} needs the replica's fixed leaflet_cohort")
            axis = json.loads(criteria["axis"])
            if cohort[0] != axis:
                raise ValueError(f"{label} measures along {axis}, but the fixed leaflet_cohort was resolved "
                                 f"along {cohort[0]}")
            binding = bindings[request.key]
            if request.coordinate_role == "native_source":
                from ..analyses.displacement import bind_cohorts

                members = bind_cohorts(request, table, bound[request.key].selections[0].atom_indices, cohort[1])
                identity = {"bound": binding.bound_scientific_id, "cohorts": members, "source": source_id,
                            "reconstruction": DISPLACEMENT_RECONSTRUCTION}
                if json.loads(criteria.get("reference_frame", '"laboratory"')) == "membrane":
                    identity["membrane_reference"] = table.anchor_indices.tolist()
                bindings[request.key] = replace(binding, displacement_cohorts=members,
                                                displacement_source_id=source_id,
                                                bound_scientific_id=_digest(identity))
                continue
            bindings[request.key] = replace(binding, bound_scientific_id=_digest({
                "bound": binding.bound_scientific_id, "cohort_axis": axis,
                "upper_markers": table.anchor_indices[cohort[1]].tolist()}))
    ready, invalid = set(), {}
    saved_grid = None
    grid_check = None if sample_times is None else sampled_frames_check(selection, sample_times)
    for request in frame_requests:
        root = evidence_root(repout, request.key)
        if not root.exists():
            continue
        expected_fit = fit_ids.get(request.key)
        manifest = None
        try:
            manifest = load_evidence_manifest(root, key=request.key)
            if (manifest.replica, manifest.source_id, manifest.fit_reference_id) != (
                    tuple(replica), source_id, expected_fit):
                raise ValueError("it was computed from different frames, replica or fit reference")
            if manifest.frames.start != 0 or (max_samples is not None and manifest.frames.stop > max_samples):
                raise ValueError("published ordinal coverage is outside the planned frame selection")
            if sample_times is not None:
                first, interval, storage = sample_times
                if not agrees(storage, [manifest.window.start_ps, manifest.window.stop_ps],
                              [first, first + (manifest.frames.stop - 1) * interval]):
                    raise ValueError(f"its sampled times {manifest.window.start_ps:g}–{manifest.window.stop_ps:g} ps "
                                     "are off the resolved physical sampling grid")
            validate_saved_evidence(manifest, request, root, binding=bindings[request.key],
                                    source_start_step=(start, step), grid_check=grid_check)
            # The digest covers ordinal, source index, physical time and validity,
            # independent of phase and physical stripe layout.
            if saved_grid is not None and manifest.grid_sha256 != saved_grid:
                raise ValueError("published frame coverage differs between replica measurements")
            saved_grid = manifest.grid_sha256
        except (OSError, ValueError) as exc:
            invalid[root] = str(exc)
            continue
        ready.add(request.key)
    if invalid:
        raise ValueError("Published evidence is invalid for the configured measurements and was left unchanged; "
                         "move it aside to recompute it: "
                         + "; ".join(f"{root}: {reason}" for root, reason in invalid.items()))
    keys = frozenset(bindings)
    return ReplicaPlan(tuple(replica), {request.key: request for request in frame_requests}, table, bound,
                       bindings, selection, source_id, distinct, fit_ids, frozenset(ready), keys - ready, saved_grid,
                       cohort, sample_times)


def _leaflet_cohort(table, cohort):
    """``(axis, upper-leaflet mask over the bound markers)`` from an exact two-leaflet partition."""
    if cohort is None:
        return None
    markers = table.anchor_indices
    if set(cohort) != {"axis", "lower", "upper"} or cohort["axis"] not in ("x", "y", "z"):
        raise ValueError("A leaflet cohort maps axis (x, y or z), lower and upper to bound markers")
    from ..analyses.membrane import cohort_marker_indices

    lower, upper = (cohort_marker_indices(cohort[name]) for name in ("lower", "upper"))
    if lower.ndim != 1 or upper.ndim != 1:
        raise ValueError("A leaflet cohort lists integer bound-marker indices")
    if (not lower.size or not upper.size or np.intersect1d(lower, upper).size
            or len(np.unique(np.r_[lower, upper])) != len(lower) + len(upper)
            or not np.array_equal(np.sort(np.r_[lower, upper]), markers)):
        raise ValueError("A leaflet cohort must partition every bound marker into two nonempty leaflets")
    mask = np.isin(markers, upper)
    mask.flags.writeable = False
    return cohort["axis"], mask


def build_observers(plan: ReplicaPlan, allowance: Allowance | None = None) -> tuple[Observer, ...]:
    """Construct the observers for the plan's pending measurements only.

    Select by exact estimator key. Producers receive their topology-local
    binding and write no files. Producers size their batches and kept
    tables from ``allowance``, the one process memory allowance shared by
    every observer (detected now when omitted), and each reports the
    ``frame_bytes`` it retains per frame so the stream flushes all of them
    together within that allowance.
    """
    from ..analyses.contacts.bridges import BridgeReduction
    from ..analyses.contacts.coordination import CoordinationReduction
    from ..analyses.contacts.pairs import ContactSearch, PairReduction
    from ..analyses.distributions.density import CartesianDensity
    from ..analyses.distributions.rdf import RadialDistribution
    from ..analyses.displacement import DisplacementSource
    from ..analyses.geometry import Geometry
    from ..analyses.hydrogen_bonds import HydrogenBondSearch
    from ..analyses.membrane import MEMBRANE_ESTIMATORS, MembraneGeometry, WholeLeafletAPL
    from ..analyses.structure.alignment import RMSD
    from ..analyses.structure.dssp import DSSP
    from ..analyses.structure.gyration import Gyration
    from ..analyses.structure.rmsf import AlignedRMSF
    from ..analyses.structure.sasa import SASA

    if allowance is None:
        allowance = Allowance.detect()
    observers = []
    contacts, hbonds, membrane = {}, {}, []
    missing = []
    for key in sorted(plan.pending, key=lambda key: (key.estimator_id, key.run_id)):
        family = estimator_definition(key.estimator_id).family
        args = (plan.requests[key], plan.bindings[key], plan.bound[key])
        if key.estimator_id == "area_per_lipid":
            observers.append(WholeLeafletAPL(*args, plan.table.anchor_indices))
        elif key.estimator_id in MEMBRANE_ESTIMATORS:
            # Every #353 run shares one face and leaflet resolution per frame and axis.
            membrane.append(args)
        elif key.estimator_id == "rdf":
            observers.append(RadialDistribution(*args, allowance, DEFAULT_MAX_PART_BYTES))
        elif family == "distributions":
            observers.append(CartesianDensity(*args, plan.table, allowance, DEFAULT_MAX_PART_BYTES))
        elif family == "displacement":
            observers.append(DisplacementSource(plan.requests[key], plan.bindings[key], allowance,
                                                DEFAULT_MAX_PART_BYTES, membrane=plan.table.anchor_indices))
        elif key.estimator_id == "sasa":
            observers.append(SASA(*args, plan.table, allowance))
        elif key.estimator_id == "rmsd":
            observers.append(RMSD(*args, plan.fits[plan.fit_ids[key]]))
        elif key.estimator_id in {"radius_of_gyration", "shape_anisotropy"}:
            observers.append(Gyration(*args, plan.table))
        elif key.estimator_id == "rmsf":
            observers.append(AlignedRMSF(*args, plan.table, plan.fits[plan.fit_ids[key]]))
        elif key.estimator_id == "dssp":
            observers.append(DSSP(*args, plan.table))
        elif key.estimator_id in CONTACT_ESTIMATORS | HBOND_ESTIMATORS:
            # One search per exact atom populations, geometric or triplet; criteria filter it exactly.
            reduction = (PairReduction if key.estimator_id in PAIR_ESTIMATORS | HBOND_PAIR_ESTIMATORS
                         else BridgeReduction if key.estimator_id == "shared_entity_bridge_occupancy"
                         else CoordinationReduction)
            chemical = any(item.selection.id == "hydrogens" for item in args[2].selections)
            (hbonds if chemical else contacts).setdefault(
                tuple(s.fingerprint for s in args[2].selections), []).append((*args, reduction))
        elif family == "geometry":
            observers.append(Geometry(*args, plan.table, allowance))
        else:
            missing.append(f"{key.estimator_id}/{key.run_id} ({family})")
    if missing:
        raise ValueError("No frame producer is implemented yet for: " + ", ".join(missing))
    if membrane:
        observers.append(MembraneGeometry(membrane, plan.table, allowance, plan.leaflet_cohort))
    observers.extend(ContactSearch(entries, plan.table, allowance) for entries in contacts.values())
    observers.extend(HydrogenBondSearch(entries, plan.table, allowance) for entries in hbonds.values())
    for observer in observers:
        # Every producer carries the one allowance it was sized from, so a stream started without an explicit
        # allowance flushes against it rather than a fresh one.
        observer.allowance = allowance
    unsized = sorted({type(observer).__name__ for observer in observers if not hasattr(observer, "frame_bytes")})
    if unsized:
        # Every producer's retained rows count toward the one allowance (#411).
        raise TypeError(f"Frame producers must report frame_bytes: {', '.join(unsized)}")
    return tuple(observers)
