"""One shared frame stream per replica: update, flush, commit, recovery and publication.

Layout under a replica's output directory::

    evidence/<estimator>/<run>/             published complete generation
    stream/checkpoint.json                  restart state, replaced last per chunk
    stream/parts/<estimator>/<run>/part-NNNNNN/   committed per-chunk generations
    stream/staging/part-NNNNNN/<estimator>/<run>/sub-NNNNNN/   uncommitted rows of the chunk in progress

Every chunk of sampled frames is committed as one immutable
``core.evidence_io`` generation per pending measurement, then recorded in the
checkpoint, which is replaced atomically last. Anything in ``stream/`` that
a validated checkpoint does not record is uncommitted and pruned on restart;
a nonempty stream without a checkpoint is refused. Once every chunk is committed, the
parts are consolidated into one published generation per measurement and
``stream/`` is removed. Ready measurements are never scheduled, read or
rewritten, and the trajectory is opened only when frames remain.

Observers that report ``frame_bytes`` (every frame producer that retains
rows) are flushed within a chunk whenever the rows that all of them
retain together would outgrow the process allowance
(``core.resources.flush_frames``). Each such flush is written to staging as
raw group-major rows (``core.evidence_io.stage_rows``); at the end of the
chunk each staged measurement's part is written from its staged rows and its
last rows, one role and group over the whole chunk at a time
(``core.evidence_io.chunk_batches``),
and committed with every other measurement's part exactly as before. The
checkpoint boundary, the part's bytes and every recorded receipt are those
of an unstaged chunk, so staging is invisible to recovery: anything staged is
uncommitted, and is pruned and recomputed after an interruption.
"""
from __future__ import annotations

from collections import Counter
from collections.abc import Callable, Mapping, Sequence
from contextlib import ExitStack
from dataclasses import replace
from fcntl import LOCK_EX, LOCK_NB, flock
import json
import logging
from math import isfinite
import os
from pathlib import Path
import re
import shutil
from typing import TYPE_CHECKING

import numpy as np

from ..contracts.measurements import MeasurementKey, estimator_definition
from ..contracts.outputs import FrameGrid, FrameRange
from ..core.alignment import apply_transform, fit_transform
from ..core.coordinate_contracts import FrameView
from ..core.diagnostics import Progress, phase, warning
from ..core.evidence_io import (
    DEFAULT_ADMISSION_BYTES, chunk_batches, grid_sha256, iter_evidence, load_evidence_manifest, profile_metadata_bytes,
    stage_rows, verify_evidence, verify_frame_grid, write_evidence,
)
from ..core.molecules import topology_identity
from ..core.periodic import PeriodicCell, SelectionImage
from ..core.persistence import atomic_json
from ..core.resources import Allowance, flush_frames
from ..core.sampling import check_sampled_frames, sampled_frames_check
from .observers import FRAME_PHASES, evidence_root

if TYPE_CHECKING:
    import MDAnalysis as mda

    from ..contracts.outputs import EvidenceBatch, EvidenceManifest
    from .observers import Observer, ReplicaPlan

_LOG = logging.getLogger(__name__)
_DIGEST = re.compile(r"[0-9a-f]{64}")
_GRID_METADATA = ("replica", "source_id", "coordinate_role", "box_provenance", "fit_reference_id")
_GRID_ARRAYS = ("ordinals", "source_indices", "time_ps", "valid")
# Decoding budget for one committed stripe during consolidation; write_evidence
# caps each stripe at 1 MiB by default.
_READ_BUDGET = 32 << 20


# Version 2 keys replicas by (system, replica) (#406); other versions are refused before any write.
CHECKPOINT_VERSION = 2
# Per placed site of one fitted view, beside its whole-topology coordinate matrix: the gathered float64
# path, its minimum-image bond temporaries, the selected sites, the transformed copy and the fit anchor.
FITTED_NODE_BYTES = 256
# Per fitted view regardless of size: the transform, the view object and NumPy's small temporaries.
FITTED_VIEW_BYTES = 16 << 10


def frame_box(ts):
    """The ``[3, 3]`` Å cell vectors of one MDAnalysis timestep, or ``None`` when it has no positive box.

    The one reading of a frame's cell: measurement (``run_replica``) and the
    automatic-grid preflight (``pipeline.grids``) see the same box.
    """
    if ts.dimensions is None or not np.all(ts.dimensions[:3] > 0):
        return None
    return ts.triclinic_dimensions.astype(np.float64)


def _label(key: MeasurementKey) -> str:
    return f"{key.estimator_id}/{key.run_id}"


def _part_root(repout: Path, key: MeasurementKey, part: int) -> Path:
    return (repout / "stream") / "parts" / key.estimator_id / key.run_id / f"part-{part:06d}"


def _staging(repout: Path, part: int) -> Path:
    return (repout / "stream") / "staging" / f"part-{part:06d}"


def _staged_root(repout: Path, key: MeasurementKey, part: int, index: int) -> Path:
    return _staging(repout, part) / key.estimator_id / key.run_id / f"sub-{index:06d}"


def run_replica(
    plan: ReplicaPlan, observers: tuple[Observer, ...], open_trajectory: Callable[[], mda.Universe],
    repout: Path, *, chunk_frames: int, encoding: str, admitted: Callable[[], None] | None = None,
    allowance: Allowance | None = None, warnings: Sequence[dict] = (),
) -> dict[MeasurementKey, EvidenceManifest]:
    """Produce and publish evidence for every pending measurement of ``plan``.

    ``observers`` must produce each pending key exactly once. A previous
    interrupted stream resumes from its last committed chunk if it was started
    with the same replica, topology, sampled frames, fit reference, keys,
    ``chunk_frames`` and ``encoding``; otherwise it is refused unchanged.
    ``encoding`` is an explicit ``core.evidence_io`` layout; there is no
    default. ``admitted`` runs once any interrupted stream and its committed
    parts are verified, before anything is pruned, streamed or published (the
    caller's input receipt is written there). ``allowance`` (by default the
    one the sized observers share) decides how often their rows are flushed
    within a chunk; it never affects what is measured or recorded.
    ``warnings`` are the planning diagnostics of the pending measurements,
    saved with the replica once it is admitted. Returns the newly published
    manifests.
    """
    repout = Path(repout)
    _check_observers(plan, observers)
    if type(chunk_frames) is not int or chunk_frames < 1:
        raise ValueError("chunk_frames must be a positive integer")
    if not repout.exists() and not plan.pending:
        return {}
    repout.mkdir(parents=True, exist_ok=True)
    # Lock the directory inode, which remains in place through publication.
    # Closing the descriptor also releases the lock on exceptions or exit.
    fd = os.open(repout, os.O_RDONLY | os.O_DIRECTORY)
    try:
        try:
            flock(fd, LOCK_EX | LOCK_NB)
        except BlockingIOError as exc:
            raise ValueError(f"Another writer is active for {repout}") from exc
        except OSError as exc:
            raise ValueError(f"The filesystem of {repout} cannot lock the replica for its single writer ({exc}); "
                             "execute this replica from one job at a time on a filesystem with flock support") from exc
        return _run_locked(plan, observers, open_trajectory, repout, chunk_frames, encoding, admitted, allowance,
                           warnings)
    finally:
        os.close(fd)


def _run_locked(plan, observers, open_trajectory, repout, chunk_frames, encoding, admitted, allowance, warnings):
    if any(evidence_root(repout, key).exists() != (key in plan.ready) for key in plan.requests):
        raise ValueError("Published evidence changed since planning; rebuild the replica plan")
    header = {"version": CHECKPOINT_VERSION, "replica": list(plan.replica), "topology_id": plan.table.topology_id,
              "grouping_id": plan.table.grouping_id, "source_id": plan.source_id,
              "fit_reference_ids": {_label(key): fit_id for key, fit_id in sorted(plan.fit_ids.items(),
                                                                                    key=lambda item: _label(item[0]))},
              "chunk_frames": chunk_frames, "encoding": encoding}
    root = repout / "stream"
    label = f"execute {'/'.join(plan.replica)}"
    with phase(_LOG, f"{label}: checking for interrupted work"):
        checkpoint, committed = _restore(repout, header, plan)
    if admitted is not None:
        admitted()
    _save_warnings(repout, plan, warnings)
    if checkpoint is None and not plan.pending:
        return {}
    if checkpoint is None or checkpoint["next_part"] < checkpoint["n_parts"]:
        with ExitStack() as readers:
            with phase(_LOG, f"{label}: opening the trajectory"):
                universe = open_trajectory()
            readers.callback(universe.trajectory.close)
            topology_id, _ = topology_identity(universe)
            if topology_id != plan.table.topology_id:
                raise ValueError("The trajectory does not match the planned topology identity or atom order")
            indices = range(len(universe.trajectory))[slice(*plan.frames)]
            if not indices:
                raise ValueError("The frame selection contains no frames")
            # Checked before any checkpoint is written, so lowering chunk_frames as directed starts afresh.
            pending = (len(indices) if checkpoint is None else
                       len(indices) - checkpoint["next_part"] * checkpoint["chunk_frames"])
            _check_stripes(observers, min(chunk_frames if checkpoint is None else checkpoint["chunk_frames"],
                                          pending))
            if checkpoint is None:
                checkpoint = {**header, "keys": sorted([[k.estimator_id, k.run_id, k.scientific_id]
                                                        for k in plan.pending]),
                              "n_frames": len(indices), "n_parts": (len(indices) + chunk_frames - 1) // chunk_frames,
                              "next_part": 0, "last_time_ps": None, "invalid_frames": 0,
                              "parts": {_label(key): [] for key in plan.pending}}
                atomic_json(root / "checkpoint.json", checkpoint)
            elif checkpoint["n_frames"] != len(indices):
                raise ValueError("The trajectory has a different number of sampled frames than its interrupted stream")
            _prune_parts(root, committed)
            checkpoint = _stream(plan, observers, universe, indices, repout, checkpoint, allowance=allowance)
    else:
        _prune_parts(root, committed)
    _save_frame_warning(repout, plan, checkpoint)
    for key in plan.pending:
        # A killed publisher leaves its writer staging beside the generations.
        for stale in evidence_root(repout, key).parent.glob(".evidence-*"):
            shutil.rmtree(stale)
    progress = Progress(_LOG, f"{label}: consolidating measurements", len(plan.pending))
    published = {}
    for done, key in enumerate(sorted(plan.pending, key=_label), 1):
        published[key] = write_evidence(evidence_root(repout, key), _committed_batches(repout, key, checkpoint),
                                        plan.requests[key], encoding=encoding,
                                        expected_grid_sha256=plan.ready_grid_sha256)
        progress.update(done)
    shutil.rmtree(root)
    return published


def _save_frame_warning(repout, plan, checkpoint):
    count = checkpoint["invalid_frames"]
    if not count:
        return
    message = "Sampled frames with nonfinite coordinates were marked invalid in the frame grid"
    record = warning(_LOG, "nonfinite_frame_coordinates", message, stage="execute",
                     system=plan.replica[0], replica=plan.replica[1], frames=count)
    _save_warnings(repout, plan, [record])


def _save_warnings(repout, plan, records):
    """Merge ``records`` into the replica's warnings, one per code and measurement, in a fixed order.

    A resumed attempt replaces its own records. Those of measurements published earlier from the same frames stay.
    """
    if not records:
        return
    path = repout / "warnings.json"
    saved = json.loads(path.read_text()) if path.exists() else {}
    kept = saved["warnings"] if saved.get("source_id") == plan.source_id else []
    merged = {(record["code"], record["context"].get("measurement", "")): record for record in (*kept, *records)}
    atomic_json(path, {"source_id": plan.source_id, "warnings": [merged[key] for key in sorted(merged)]})


def _check_observers(plan, observers):
    produced = Counter(key for observer in observers for key in observer.keys)
    missing = plan.pending - set(produced)
    extra = {key for key, count in produced.items() if count > 1 or key not in plan.pending}
    if missing or extra:
        raise ValueError("Observers must produce each pending measurement exactly once: missing "
                         f"{sorted(map(_label, missing))}, unexpected or repeated {sorted(map(_label, extra))}")
    for observer in observers:
        if observer.coordinate_role not in FRAME_PHASES or any(
                plan.requests[key].coordinate_role != observer.coordinate_role for key in observer.keys):
            raise ValueError(f"{type(observer).__name__} must observe its measurements' coordinate phase")


def _check_stripes(observers, frames):
    """Refuse a pending part of ``frames`` frames that one stored evidence stripe of an observer cannot hold.

    ``frames`` is the largest part still to be measured: a short selection or
    a resumed tail is checked by its own length, not the configured chunk.
    """
    for observer in observers:
        # The evidence format bounds the frames of one stored stripe, whatever the memory.
        if getattr(observer, "stripe_frames", frames) < frames:
            raise ValueError(f"{_label(observer.keys[0])}: one stored evidence stripe holds at most "
                             f"{observer.stripe_frames} of its frames; lower trajectory.chunk_frames to at most "
                             f"{observer.stripe_frames}")


def _dispatch(plan, phases, images, view):
    """Send one sampled frame to every observer, in its own coordinate phase."""
    for observer in phases["source"]:
        observer.update(view)
    if phases["native_source"]:
        native_view = replace(view, coordinate_role="native_source")
        for observer in phases["native_source"]:
            observer.update(native_view)
    if phases["fitted"]:
        for fitted, members in _fitted_views(plan, images, view):
            for observer in members:
                observer.update(fitted)
            # Only one fitted coordinate array is alive at a time.
            del fitted


def _stream(plan, observers, universe, indices, repout, checkpoint, *, allowance=None):
    """Update observers frame by frame, then flush and commit each chunk.

    Sized observers (``frame_bytes``) are also flushed to staging every
    ``flush`` frames within a chunk, when their retained rows together would
    otherwise outgrow ``allowance``. Native-source observers (displacement)
    also follow every stored frame between sampled frames (``_native``); no
    other observer sees a frame that is not sampled.
    """
    phases = {phase: [o for o in observers if o.coordinate_role == phase] for phase in FRAME_PHASES}
    images = _fitted_images(plan, phases["fitted"]) if phases["fitted"] else None
    chunk = checkpoint["chunk_frames"]
    last_time = checkpoint["last_time_ps"]
    sized = tuple(observer for observer in observers if hasattr(observer, "frame_bytes"))
    if allowance is None:
        # The observers' shared allowance (build_observers), or the process's own.
        allowance = next((o.allowance for o in observers if getattr(o, "allowance", None) is not None),
                         None) or Allowance.detect()
    if images:
        # One fitted view at a time: its whole-topology matrix and its placed sites, beside the fit anchor.
        n_atoms = len(plan.table.atom_index)
        allowance.require_batch(f"One fitted frame of {n_atoms} topology atoms", _fitted_bytes(n_atoms, images),
                                "Run with more memory or narrow the fitted selections.")
    # Rows are held for the largest part still to measure: a short selection or resumed tail holds fewer.
    largest = min(chunk, len(indices) - checkpoint["next_part"] * chunk)
    flush = flush_frames(allowance, sum(o.frame_bytes for o in sized), max(1, largest))
    native = phases["native_source"]
    progress = Progress(_LOG, f"execute {'/'.join(plan.replica)}: sampled frames", len(indices),
                        committed=min(len(indices), checkpoint["next_part"] * chunk))
    for part in range(checkpoint["next_part"], checkpoint["n_parts"]):
        ordinals = np.arange(part * chunk, min(len(indices), (part + 1) * chunk), dtype=np.int64)
        sources = indices.start + ordinals * indices.step
        times = np.empty(len(ordinals))
        valid = np.empty(len(ordinals), dtype=bool)
        read = held = staged = 0
        if native:
            frames = _native(universe, sources, indices.step, part, native)
        else:
            frames = ((ts, True) for ts in universe.trajectory[sources])
        for ts, sampled in frames:
            if not sampled:
                continue
            row = read
            if row >= len(sources) or ts.frame != sources[row]:
                raise ValueError("The trajectory reader returned an unexpected source frame")
            read += 1
            time = float(ts.time)
            if not np.isfinite(time) or (last_time is not None and time <= last_time):
                raise ValueError(f"Frame {sources[row]} time {time} ps does not follow {last_time} ps")
            if plan.sample_times is not None:
                check_sampled_frames(plan.frames, plan.sample_times, ordinals[row:row + 1], sources[row:row + 1],
                                     [time], f"Frame {sources[row]}")
            last_time = times[row] = time
            view = _view(ts, int(ordinals[row]))
            valid[row] = view.valid
            _dispatch(plan, phases, images, view)
            if view.ordinal + 1 < len(indices):
                progress.update(view.ordinal + 1)
            if row + 1 - held == flush and row + 1 < len(sources):
                _stage(repout, part, staged, plan, sized,
                       _frame_grids(plan, *(a[held:row + 1] for a in (ordinals, sources, times, valid))))
                held, staged = row + 1, staged + 1
        if read != len(sources):
            raise ValueError("The trajectory ended before the expected chunk coverage")
        grids = _frame_grids(plan, ordinals, sources, times, valid)
        tail = _frame_grids(plan, *(a[held:] for a in (ordinals, sources, times, valid))) if staged else grids
        batches = tuple(batch for observer in observers for batch in observer.flush(
            _grid(tail if staged and observer in sized else grids, plan, observer.keys[0])))
        checkpoint = commit_evidence_part(repout, part, batches, checkpoint=checkpoint, plan=plan, grids=grids,
                                          staged={key: staged for o in sized for key in o.keys} if staged else {})
    progress.update(len(indices))
    return checkpoint


def _view(ts, ordinal, role="source"):
    """The borrowed, read-only view of one decoded frame."""
    positions = ts.positions.view()
    positions.flags.writeable = False
    box = frame_box(ts)
    if box is not None:
        box.flags.writeable = False
    return FrameView(ordinal, int(ts.frame), float(ts.time), positions, box, role,
                     bool(np.isfinite(positions).all()))


def _native(universe, sources, step, part, observers):
    """Every stored frame a chunk's native-source observers follow, as ``(timestep, sampled)``.

    The chunk's frames run contiguously from its first sampled frame (after
    the first chunk, from the previous chunk's last sampled frame, which
    seeds the observers and is not sampled again) to its last sampled frame.
    Frames between sampled frames reach only these observers. Displacement
    continuity is defined only along increasing stored time: a frame whose
    time does not strictly follow its predecessor (a duplicated or rewound
    frame where restart segments were joined) breaks continuity there, as an
    unreconstructable frame does, without stopping the replica's other
    measurements. Sampled frame times are admitted with the frame grid.
    """
    first = int(sources[0]) - (step if part else 0)
    wanted = set(sources.tolist())
    previous = None
    for ts in universe.trajectory[first:int(sources[-1]) + 1]:
        time = float(ts.time)
        if previous is not None and not (np.isfinite(time) and time > previous):
            # The interval ending here has no physical duration: no step is summed across it.
            broken = FrameView(-1, int(ts.frame), time, ts.positions.view(), None, "native_source", False)
            for observer in observers:
                observer.advance(broken)
            del broken
        if np.isfinite(time):
            previous = time if previous is None else max(previous, time)
        if ts.frame in wanted:
            yield ts, True
            continue
        view = _view(ts, -1, "native_source")
        for observer in observers:
            if part and ts.frame == first:
                observer.seed(view)
            else:
                observer.advance(view)
        del view


def _frame_grids(plan, ordinals, sources, times, valid):
    """The expected frame grid of every coordinate phase over these sampled frames."""
    # Immutable backing prevents an observer from rewriting its own expected grid.
    rows = tuple(np.frombuffer(array.tobytes(), dtype=array.dtype) for array in (ordinals, sources, times, valid))
    return {"source": FrameGrid(plan.replica, *rows, plan.source_id, "source", "trajectory"),
            "native_source": FrameGrid(plan.replica, *rows, plan.source_id, "native_source",
                                              "trajectory"),
            **{("fitted", fit_id): FrameGrid(plan.replica, *rows, plan.source_id, "fitted", "none", fit_id)
               for fit_id in plan.fits}}


def _stage(repout, part, index, plan, observers, grids):
    """Write the rows the sized observers hold since their last flush to staging, one observer at a time."""
    for observer in observers:
        grouped = {}
        for batch in observer.flush(_grid(grids, plan, observer.keys[0])):
            grouped.setdefault(batch.binding.key, []).append(batch)
        if set(grouped) != set(observer.keys):
            raise ValueError(f"{type(observer).__name__} must flush every measurement it produces")
        for key, batches in grouped.items():
            _check_batches(key, batches, plan, _grid(grids, plan, key))
            stage_rows(_staged_root(repout, key, part, index), batches)
        del grouped


def _check_batches(key, batches, plan, expected):
    for batch in batches:
        if batch.binding != plan.bindings[key]:
            raise ValueError(f"Incompatible bound measurement identity for {_label(key)}")
        if (any(getattr(batch.grid, name) != getattr(expected, name) for name in _GRID_METADATA)
                or any(not np.array_equal(getattr(batch.grid, name), getattr(expected, name))
                       for name in _GRID_ARRAYS)):
            raise ValueError(f"Evidence frame grid differs from the expected chunk for {_label(key)}")


def _grid(grids, plan, key):
    """The expected frame grid of one measurement: its phase's, and for a fitted one its own fit's."""
    role = plan.requests[key].coordinate_role
    return grids[("fitted", plan.fit_ids[key])] if role == "fitted" else grids[role]


def _fitted_images(plan, observers):
    """Per distinct fit: its fit-site image, and per distinct site set the image and fitted observers it serves.

    An observer's image covers only its fit's sites and its own measurement
    sites, so adding, removing or replaying another fitted measurement, or
    another fit, never changes its coordinates or support. Observers of one
    fit on one site set share an image.
    """
    n_atoms, fits = len(plan.table.atom_index), {}
    for observer in observers:
        fit_id = plan.fit_ids[observer.keys[0]]
        if any(plan.fit_ids[key] != fit_id for key in observer.keys):
            raise ValueError(f"{type(observer).__name__} must observe measurements of one alignment")
        fit = plan.fits[fit_id].atom_indices
        _, shared = fits.setdefault(fit_id, (SelectionImage(plan.table.bonds, fit, n_atoms), {}))
        atoms = fit
        for key in observer.keys:
            for selection in plan.bound[key].selections:
                atoms = np.union1d(atoms, selection.atom_indices)
        if atoms.tobytes() not in shared:
            image = SelectionImage(plan.table.bonds, atoms, n_atoms)
            shared[atoms.tobytes()] = image, np.searchsorted(image.atoms, fit), []
        shared[atoms.tobytes()][2].append(observer)
    return {fit_id: (image, tuple(shared.values())) for fit_id, (image, shared) in fits.items()}


def _fitted_bytes(n_atoms, images):
    """Working bytes of the largest fitted view: its full coordinate matrix and the sites placed for it."""
    return FITTED_VIEW_BYTES + 24 * n_atoms + FITTED_NODE_BYTES * max(
        len(fit_image.nodes) + max(len(image.nodes) for image, _, _ in groups)
        for fit_image, groups in images.values())


def _fitted_views(plan, images, view):
    """Each distinct fitted view with its observers: one transform per fit and frame, shared by its observers.

    A fit's transform superposes its sites, placed by the declared
    reconstruction policy, onto its reference. Each image's sites are placed
    with the fit sites and translated so that those fit sites coincide with
    the fit's own image. A frame whose fit image is ambiguous is unsupported
    for every observer of that fit, never for another fit's, and one whose
    recorded cell is degenerate is unsupported for every fit; one whose
    observer image is ambiguous, or places the fit sites differently, only
    for that image. Every view starts from the frame's source coordinates,
    so no fit sees another's result. Views are built one at a time: the
    caller releases each before the next.
    """
    cell, supported = None, view.valid
    if supported and view.box is not None:
        try:
            cell = PeriodicCell(view.box)
        except (ValueError, np.linalg.LinAlgError):
            supported = False  # a recorded but degenerate cell places no image
    for fit_id, (fit_image, groups) in images.items():
        fit = plan.fits[fit_id]
        anchor = (_place(fit_image, cell, view.positions) if cell is not None
                  else view.positions[fit.atom_indices].astype(np.float64))
        transform = fit_transform(anchor, fit.positions) if supported and anchor is not None else None
        for image, fit_rows, members in groups:
            yield _fitted_view(view, image, fit_rows, anchor, cell, transform), members


def _fitted_view(view, image, fit_rows, anchor, cell, transform):
    """One fitted view: the image's sites (fit and measurement sites) placed and superposed, every other atom NaN.

    Its observers read only these sites, so only they are copied and
    transformed; an observer reading another atom would see NaN, never a
    stale or unfitted coordinate.
    """
    sites, supported = view.positions[image.atoms].astype(np.float64), transform is not None
    if supported and cell is not None:
        placed = _place(image, cell, view.positions)
        # The fit sites of both images differ by one lattice translation when they agree.
        shift = None if placed is None else placed[fit_rows] - anchor
        supported = shift is not None and np.allclose(shift, shift[0], rtol=0, atol=1e-6)
        if supported:
            sites = placed - shift[0]
    if supported:
        sites = apply_transform(sites, transform)
    fitted = np.full(view.positions.shape, np.nan)
    fitted[image.atoms] = sites
    del sites
    fitted.flags.writeable = False
    return FrameView(view.ordinal, view.source_index, view.time_ps, fitted, None, "fitted", supported)


def _place(image, cell, positions):
    try:
        return image.place(cell, positions)
    except (ValueError, np.linalg.LinAlgError):
        return None


def commit_evidence_part(
    repout: Path, part: int, batches: tuple[EvidenceBatch, ...], *,
    checkpoint: Mapping[str, object], plan: ReplicaPlan, grids: Mapping[str, FrameGrid],
    staged: Mapping[MeasurementKey, int] | None = None,
) -> dict:
    """Commit one chunk of evidence for every key of ``checkpoint``, or nothing.

    Each key's batches become one immutable evidence generation (written and
    validated by ``write_evidence``). After checking schema continuity, the checkpoint is replaced,
    atomically, with the generations' physical IDs and the next part number.
    A failure before that replacement leaves the previous checkpoint in force;
    the partial output is uncommitted and pruned on restart. A key in
    ``staged`` has that many staged generations of this chunk's leading frames
    (``_stage``); its ``batches`` hold the rest, and its part is written from
    both, in order, and must cover exactly the chunk's grid. Returns the new
    checkpoint.
    """
    staged = staged or {}
    if part != checkpoint["next_part"]:
        raise ValueError(f"Evidence part {part} cannot follow committed part {checkpoint['next_part'] - 1}")
    keys = {MeasurementKey(*key) for key in checkpoint["keys"]}
    grouped = {}
    for batch in batches:
        grouped.setdefault(batch.binding.key, []).append(batch)
    if set(grouped) != keys:
        raise ValueError(f"Evidence part {part} must hold every pending measurement: missing "
                         f"{sorted(map(_label, keys - set(grouped)))}, unexpected "
                         f"{sorted(map(_label, set(grouped) - keys))}")
    first_grid = grids["source"]
    start = part * checkpoint["chunk_frames"]
    stop = min(start + checkpoint["chunk_frames"], checkpoint["n_frames"])
    if not np.array_equal(first_grid.ordinals, np.arange(start, stop)):
        raise ValueError(f"Evidence part {part} must cover sample ordinals [{start}, {stop})")
    if set(staged) - keys:
        raise ValueError("Staged evidence must belong to pending measurements")
    for key, key_batches in grouped.items():
        if key in staged:
            # The staged rows and these last rows are checked as one whole part once it is written.
            if any(batch.binding != plan.bindings[key] for batch in key_batches):
                raise ValueError(f"Incompatible bound measurement identity for {_label(key)}")
        else:
            _check_batches(key, key_batches, plan, _grid(grids, plan, key))
    parts = {label: list(ids) for label, ids in checkpoint["parts"].items()}
    for key in sorted(keys, key=_label):
        profile = estimator_definition(key.estimator_id).family in {"distributions", "displacement"}
        previous = load_evidence_manifest(_part_root(repout, key, part - 1), key=key) if part and profile else None
        budget = DEFAULT_ADMISSION_BYTES - profile_metadata_bytes(previous) if previous is not None else None
        batches = grouped[key]
        if key in staged:
            batches = chunk_batches([_staged_root(repout, key, part, index) for index in range(staged[key])],
                                    grouped[key])
        manifest = write_evidence(_part_root(repout, key, part), batches, plan.requests[key],
                                  encoding=checkpoint["encoding"], admission_budget_bytes=budget)
        expected = _grid(grids, plan, key)
        if key in staged and (manifest.frames != FrameRange(start, stop)
                              or manifest.grid_sha256 != grid_sha256(expected)
                              or (manifest.replica, manifest.source_id, manifest.coordinate_role,
                                  manifest.box_provenance, manifest.fit_reference_id)
                              != tuple(getattr(expected, name) for name in _GRID_METADATA)):
            raise ValueError(f"Evidence frame grid differs from the expected chunk for {_label(key)}")
        if part:
            if previous is None:
                previous = load_evidence_manifest(_part_root(repout, key, part - 1))
            _require_matching_schema(manifest, previous)
        parts[_label(key)].append(manifest.physical_id)
        del manifest, previous
    committed = {**checkpoint, "next_part": part + 1, "parts": parts,
                 "invalid_frames": checkpoint.get("invalid_frames", 0) + len(first_grid.valid)
                 - int(np.count_nonzero(first_grid.valid)),
                 "last_time_ps": float(first_grid.time_ps[-1])}
    atomic_json((repout / "stream") / "checkpoint.json", committed)
    if _staging(repout, part).exists():
        shutil.rmtree(_staging(repout, part))
    return committed


def _restore(repout, header, plan):
    """Validate the checkpoint and every committed part before permitting pruning."""
    root = repout / "stream"
    path = root / "checkpoint.json"
    if not path.exists():
        if root.exists() and any(root.iterdir()):
            raise ValueError(f"Missing checkpoint for nonempty stream {root}; preserved for recovery")
        return None, set()
    try:
        checkpoint = json.loads(path.read_text())
    except (UnicodeDecodeError, json.JSONDecodeError) as exc:
        checkpoint = exc
    if not isinstance(checkpoint, dict):
        # An empty or truncated file is what an interrupted write on a host that lost power can leave.
        reason = checkpoint if isinstance(checkpoint, Exception) else "not a JSON object"
        raise ValueError(f"Damaged checkpoint {path} ({reason}); its interrupted stream cannot resume. Move {root} "
                         "aside to produce the replica's pending measurements anew")
    if checkpoint.get("version") != header["version"]:
        raise ValueError(f"The interrupted stream in {root} is a checkpoint version {checkpoint.get('version')!r} "
                         f"generation; this version resumes version {header['version']} streams only. Move it "
                         "aside to produce the replica anew")
    changed = sorted(name for name, value in header.items()
                     if type(checkpoint.get(name)) is not type(value) or checkpoint.get(name) != value)
    if changed:
        raise ValueError(f"The interrupted stream in {root} was started with a different {', '.join(changed)}")
    keys = _checkpoint_keys(checkpoint)
    complete = checkpoint["next_part"] == checkpoint["n_parts"]
    unpublished = keys - plan.ready if complete else keys
    if keys - plan.requests.keys() or unpublished != plan.pending or (not complete and keys & plan.ready):
        raise ValueError(f"The interrupted stream in {root} was started for {sorted(map(_label, keys))}, not the "
                         f"pending {sorted(map(_label, plan.pending))}")
    committed = _verify_parts(repout, checkpoint, plan, keys)
    if "invalid_frames" not in checkpoint:
        checkpoint["invalid_frames"] = _previous_invalid_frames(repout, checkpoint, min(keys, key=_label))
    return checkpoint, committed


def _previous_invalid_frames(repout, checkpoint, key):
    """Read only a single committed grid per part when resuming an older checkpoint."""
    count = 0

    def tally(rows):
        nonlocal count
        count += len(rows) - int(np.count_nonzero(rows["valid"]))

    for part in range(checkpoint["next_part"]):
        root = _part_root(repout, key, part)
        verify_frame_grid(load_evidence_manifest(root, key=key), root, tally)
    return count


def _checkpoint_keys(checkpoint):
    """Admit exact inventory keys, counts and receipts before looking at disk parts."""
    n_frames, n_parts, next_part = (checkpoint.get(name) for name in ("n_frames", "n_parts", "next_part"))
    chunk = checkpoint["chunk_frames"]
    if (any(type(n) is not int for n in (n_frames, n_parts, next_part))
            or n_frames < 1 or n_parts != (n_frames + chunk - 1) // chunk or not 0 <= next_part <= n_parts):
        raise ValueError("Invalid checkpoint part or frame counters")
    invalid = checkpoint.get("invalid_frames", 0)
    if type(invalid) is not int or not 0 <= invalid <= min(n_frames, next_part * chunk):
        raise ValueError("Invalid checkpoint count of frames with nonfinite coordinates")
    last_time = checkpoint.get("last_time_ps")
    if ("last_time_ps" not in checkpoint or (next_part == 0 and last_time is not None)
            or (next_part > 0 and (type(last_time) is not float or not isfinite(last_time)))):
        raise ValueError("Invalid checkpoint last time")
    entries = checkpoint.get("keys")
    if (not isinstance(entries, list) or not entries or any(
            not isinstance(item, list) or len(item) != 3 or any(not isinstance(x, str) or not x for x in item)
            for item in entries)):
        raise ValueError("Invalid checkpoint measurement keys")
    keys = {MeasurementKey(*entry) for entry in entries}
    labels = {_label(key) for key in keys}
    recorded = checkpoint.get("parts")
    if len(labels) != len(entries) or not isinstance(recorded, dict) or set(recorded) != labels:
        raise ValueError("Invalid checkpoint inventory keys")
    for ids in recorded.values():
        if not isinstance(ids, list) or len(ids) != next_part or any(
                not isinstance(item, str) or not _DIGEST.fullmatch(item) for item in ids):
            raise ValueError("Invalid checkpoint part receipts")
    return keys


def _check_committed_part(path, receipt, plan, key, frames, previous, last_time, grids, part):
    """One committed part matches its receipt, the plan, its predecessor's schema and every measurement's coverage.

    ``grids`` holds each part's grid digest and window, shared across
    measurements. Returns the part's manifest.
    """
    budget = DEFAULT_ADMISSION_BYTES - profile_metadata_bytes(previous) if previous is not None else None
    manifest = load_evidence_manifest(path, key=key, budget_bytes=budget)
    _verify_part(path, manifest, receipt, plan, key, frames, budget_bytes=budget)
    coverage = (manifest.grid_sha256, manifest.window)
    if (coverage != grids.setdefault(part, coverage)
            or last_time is not None and manifest.window.start_ps <= last_time):
        raise ValueError("Inconsistent committed frame coverage")
    if previous is not None:
        _require_matching_schema(manifest, previous)
    return manifest


def _verify_parts(repout, checkpoint, plan, keys):
    """Verify recorded parts against the plan and reconcile their shared coverage."""
    committed = set()
    grids = {}
    chunk = checkpoint["chunk_frames"]
    # Like normal commits, retain only the prior manifest for the current key.
    # Across measurements we only need each chunk's grid digest and window.
    for key in sorted(keys, key=_label):
        previous = None
        last_time = None
        for part, receipt in enumerate(checkpoint["parts"][_label(key)]):
            frames = FrameRange(part * chunk, min((part + 1) * chunk, checkpoint["n_frames"]))
            path = _part_root(repout, key, part)
            try:
                manifest = _check_committed_part(path, receipt, plan, key, frames, previous, last_time, grids, part)
            except ValueError as exc:
                raise ValueError(f"Committed evidence part {path} is missing or damaged: {exc}") from exc
            last_time = manifest.window.stop_ps
            previous = manifest
            del manifest
            committed.add(path)
        if last_time != checkpoint["last_time_ps"]:
            raise ValueError("Checkpoint last time differs from the last committed frame")
    return committed


def _require_matching_schema(current, previous):
    # Per-part data digests differ even when role/group schemas match.
    if (tuple(replace(stream, sha256="") for stream in current.streams)
            != tuple(replace(stream, sha256="") for stream in previous.streams)):
        raise ValueError(f"Inconsistent role/group schema for {_label(current.binding.key)}")


def _verify_part(path, manifest, physical_id, plan, key, frames, *, budget_bytes=None):
    role = plan.requests[key].coordinate_role
    box, fit = ("trajectory", None) if role != "fitted" else ("none", plan.fit_ids[key])
    if (manifest.physical_id != physical_id or manifest.binding != plan.bindings[key]
            or manifest.frames != frames or manifest.dependencies
            or (manifest.replica, manifest.source_id, manifest.coordinate_role,
                manifest.box_provenance, manifest.fit_reference_id) != (plan.replica, plan.source_id, role, box, fit)):
        raise ValueError("Incompatible committed part identity or frame interval")
    # Interrupted physical-time parts are held to the resolution like streamed frames and published evidence.
    verify_evidence(manifest, path, budget_bytes=budget_bytes, source_start_step=(plan.frames[0], plan.frames[2]),
                    grid_check=None if plan.sample_times is None else sampled_frames_check(
                        plan.frames, plan.sample_times, "Committed part"))


def _prune_parts(root, committed):
    # Staged rows are never committed: a resumed chunk recomputes them.
    if (root / "staging").exists():
        shutil.rmtree(root / "staging")
    for entry in sorted(root.glob("parts/*/*/*")):
        if entry not in committed:
            if entry.is_dir():
                shutil.rmtree(entry)
            else:
                entry.unlink()


def _committed_batches(repout, key, checkpoint):
    """Re-read one measurement's committed parts in ordinal order, one stripe at a time.

    Each part is verified and projected once over all of its streams, so
    receipt verification is linear rather than quadratic in its streams.
    """
    for index, physical_id in enumerate(checkpoint["parts"][_label(key)]):
        root = _part_root(repout, key, index)
        manifest = load_evidence_manifest(root, key=key, budget_bytes=_READ_BUDGET)
        if manifest.physical_id != physical_id:
            raise ValueError(f"Committed evidence part {root} changed before publication")
        yield from iter_evidence(manifest, root, replica=manifest.replica, key=key, window=manifest.window,
                                 groups=tuple(dict.fromkeys(stream.group for stream in manifest.streams)),
                                 roles=tuple(dict.fromkeys(stream.role for stream in manifest.streams)),
                                 budget_bytes=_READ_BUDGET)
        del manifest
