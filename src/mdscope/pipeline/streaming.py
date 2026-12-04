"""One shared frame stream per replica: update, flush, commit, recovery and publication.

Layout under a replica's output directory::

    evidence/<estimator>/<run>/             published complete generation
    stream/checkpoint.json                  restart state, replaced last per chunk
    stream/parts/<estimator>/<run>/part-NNNNNN/   committed per-chunk generations

Every chunk of sampled frames is committed as one immutable
``core.evidence_io`` generation per pending measurement, then recorded in the
checkpoint, which is replaced atomically last. Anything in ``stream/`` that
the checkpoint does not record is uncommitted and pruned on restart;
anything it records is verified first. Once every chunk is committed, the
parts are consolidated into one published generation per measurement and
``stream/`` is removed. Ready measurements are never scheduled, read or
rewritten, and the trajectory is opened only when frames remain.
"""
from __future__ import annotations

from collections import Counter
from collections.abc import Callable, Mapping
import json
from math import ceil
from pathlib import Path
import re
import shutil
from typing import TYPE_CHECKING

import numpy as np

from ..contracts.measurements import MeasurementKey
from ..contracts.outputs import FrameGrid
from ..core.alignment import apply_transform, fit_transform
from ..core.coordinate_contracts import FrameView
from ..core.evidence_io import iter_evidence, load_evidence_manifest, verify_evidence, write_evidence
from ..core.persistence import atomic_json
from .fused_all import FRAME_PHASES, evidence_root

if TYPE_CHECKING:
    import MDAnalysis as mda

    from ..config.runs import MeasurementRequest
    from ..contracts.outputs import EvidenceBatch, EvidenceManifest
    from .fused_all import Observer, ReplicaPlan

_PART = re.compile(r"part-(\d{6})")
# Decoding budget for one committed stripe during consolidation; write_evidence
# caps each stripe at 1 MiB by default.
_READ_BUDGET = 32 << 20


def _stream_root(repout: Path) -> Path:
    return Path(repout) / "stream"


def _label(key: MeasurementKey) -> str:
    return f"{key.estimator_id}/{key.run_id}"


def _part_root(repout: Path, key: MeasurementKey, part: int) -> Path:
    return _stream_root(repout) / "parts" / key.estimator_id / key.run_id / f"part-{part:06d}"


def run_replica(
    plan: ReplicaPlan, observers: tuple[Observer, ...], open_trajectory: Callable[[], mda.Universe],
    repout: Path, *, chunk_frames: int, encoding: str,
) -> dict[MeasurementKey, EvidenceManifest]:
    """Produce and publish evidence for every pending measurement of ``plan``.

    ``observers`` must produce each pending key exactly once. A previous
    interrupted stream resumes from its last committed chunk if it was started
    with the same replica, topology, sampled frames, fit reference, keys,
    ``chunk_frames`` and ``encoding``; otherwise it is refused unchanged.
    ``encoding`` is an explicit ``core.evidence_io`` layout; there is no
    default. Returns the newly published manifests.
    """
    repout = Path(repout)
    _check_observers(plan, observers)
    if type(chunk_frames) is not int or chunk_frames < 1:
        raise ValueError("chunk_frames must be a positive integer")
    header = {"version": 1, "replica": list(plan.replica), "topology_id": plan.table.topology_id,
              "grouping_id": plan.table.grouping_id, "source_id": plan.source_id,
              "fit_reference_id": plan.fit_reference_id, "chunk_frames": chunk_frames, "encoding": encoding}
    checkpoint = _restore(repout, header, plan)
    if checkpoint is None and not plan.pending:
        return {}
    if checkpoint is None or checkpoint["next_part"] < checkpoint["n_parts"]:
        universe = open_trajectory()
        try:
            if universe.atoms.n_atoms != len(plan.table.atom_index):
                raise ValueError("The trajectory does not match the planned topology")
            start, stop, step = plan.frames
            indices = np.arange(len(universe.trajectory), dtype=np.int64)[start:stop:step]
            if not len(indices):
                raise ValueError("The frame selection contains no frames")
            if checkpoint is None:
                checkpoint = {**header, "keys": sorted([[k.estimator_id, k.run_id, k.scientific_id]
                                                        for k in plan.pending]),
                              "n_frames": len(indices), "n_parts": ceil(len(indices) / chunk_frames),
                              "next_part": 0, "last_time_ps": None,
                              "parts": {_label(key): [] for key in plan.pending}}
                atomic_json(_stream_root(repout) / "checkpoint.json", checkpoint)
            elif checkpoint["n_frames"] != len(indices):
                raise ValueError("The trajectory has a different number of sampled frames than its interrupted stream")
            checkpoint = _stream(plan, observers, universe, indices, repout, checkpoint)
        finally:
            universe.trajectory.close()
    for key in plan.pending:
        # A killed publisher leaves its writer staging beside the generations.
        for stale in evidence_root(repout, key).parent.glob(".evidence-*"):
            shutil.rmtree(stale)
    published = {key: write_evidence(evidence_root(repout, key), _committed_batches(repout, key, checkpoint),
                                     plan.requests[key], encoding=encoding)
                 for key in sorted(plan.pending, key=_label)}
    shutil.rmtree(_stream_root(repout))
    return published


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


def _stream(plan, observers, universe, indices, repout, checkpoint):
    """Update observers frame by frame, then flush and commit each chunk."""
    phases = {phase: [o for o in observers if o.coordinate_role == phase] for phase in FRAME_PHASES}
    chunk = checkpoint["chunk_frames"]
    last_time = checkpoint["last_time_ps"]
    for part in range(checkpoint["next_part"], checkpoint["n_parts"]):
        ordinals = np.arange(part * chunk, min(len(indices), (part + 1) * chunk), dtype=np.int64)
        sources = indices[ordinals]
        times = np.empty(len(ordinals))
        valid = np.empty(len(ordinals), dtype=bool)
        for row, ts in enumerate(universe.trajectory[sources]):
            time = float(ts.time)
            if not np.isfinite(time) or (last_time is not None and time <= last_time):
                raise ValueError(f"Frame {sources[row]} time {time} ps does not follow {last_time} ps")
            last_time = times[row] = time
            positions = ts.positions.view()
            positions.flags.writeable = False
            valid[row] = np.isfinite(positions).all()
            box = None
            if ts.dimensions is not None and np.all(ts.dimensions[:3] > 0):
                box = ts.triclinic_dimensions.astype(np.float64)
                box.flags.writeable = False
            view = FrameView(int(ordinals[row]), int(sources[row]), time, positions, box, "source", bool(valid[row]))
            for observer in phases["source"]:
                observer.update(view)
            if phases["fitted"]:
                fitted = (apply_transform(positions, fit_transform(positions[plan.fit.atom_indices],
                                                                   plan.fit.positions))
                          if valid[row] else positions.astype(np.float64))
                fitted.flags.writeable = False
                view = FrameView(view.ordinal, view.source_index, time, fitted, None, "fitted", view.valid)
                for observer in phases["fitted"]:
                    observer.update(view)
        for array in (ordinals, sources, times, valid):
            array.flags.writeable = False
        grids = {"source": FrameGrid(plan.replica, ordinals, sources, times, valid, plan.source_id,
                                     "source", "trajectory"),
                 "fitted": FrameGrid(plan.replica, ordinals, sources, times, valid, plan.source_id,
                                     "fitted", "none", plan.fit_reference_id)}
        batches = tuple(batch for observer in observers for batch in observer.flush(grids[observer.coordinate_role]))
        checkpoint = commit_evidence_part(repout, part, batches, checkpoint=checkpoint, requests=plan.requests)
    return checkpoint


def commit_evidence_part(
    repout: Path, part: int, batches: tuple[EvidenceBatch, ...], *,
    checkpoint: Mapping[str, object], requests: Mapping[MeasurementKey, MeasurementRequest],
) -> dict:
    """Commit one chunk of evidence for every key of ``checkpoint``, or nothing.

    Each key's batches become one immutable evidence generation (written and
    validated by ``write_evidence``). Only then is the checkpoint replaced,
    atomically, with the generations' physical IDs and the next part number.
    A failure before that replacement leaves the previous checkpoint in force;
    the partial output is uncommitted and pruned on restart. Returns the new
    checkpoint.
    """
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
    start = part * checkpoint["chunk_frames"]
    if any(int(batch.grid.ordinals[0]) != start for batch in batches):
        raise ValueError(f"Evidence part {part} must start at sample ordinal {start}")
    parts = {label: list(ids) for label, ids in checkpoint["parts"].items()}
    for key in sorted(keys, key=_label):
        manifest = write_evidence(_part_root(repout, key, part), grouped[key], requests[key],
                                  encoding=checkpoint["encoding"])
        parts[_label(key)].append(manifest.physical_id)
    committed = {**checkpoint, "next_part": part + 1, "parts": parts,
                 "last_time_ps": float(batches[0].grid.time_ps[-1])}
    atomic_json(_stream_root(repout) / "checkpoint.json", committed)
    return committed


def _restore(repout, header, plan):
    """Return the validated checkpoint of an interrupted stream, or ``None``.

    Without a checkpoint nothing was committed, so the stream directory is
    removed. Otherwise every recorded part must still have its committed
    physical ID and verified content, and everything else is pruned.
    """
    root = _stream_root(repout)
    path = root / "checkpoint.json"
    if not path.exists():
        shutil.rmtree(root, ignore_errors=True)
        return None
    checkpoint = json.loads(path.read_text())
    changed = sorted(name for name, value in header.items() if checkpoint.get(name) != value)
    if changed:
        raise ValueError(f"The interrupted stream in {root} was started with a different {', '.join(changed)}; "
                         f"resume it with its original inputs or remove {root} to start again")
    keys = {MeasurementKey(*key) for key in checkpoint["keys"]}
    unpublished = keys - plan.ready if checkpoint["next_part"] == checkpoint["n_parts"] else keys
    if unpublished != plan.pending:
        raise ValueError(f"The interrupted stream in {root} was started for {sorted(map(_label, keys))}, not the "
                         f"pending {sorted(map(_label, plan.pending))}; resume it with its original measurements "
                         f"or remove {root} to start again")
    _verify_and_prune_parts(root, checkpoint)
    return checkpoint


def _verify_and_prune_parts(root, checkpoint):
    """Verify every part the checkpoint records, then remove every part it does not."""
    recorded = checkpoint["parts"]
    found = {label: set() for label in recorded}
    uncommitted = []
    for entry in sorted(root.glob("parts/*/*/*")):
        label = f"{entry.parent.parent.name}/{entry.parent.name}"
        match = _PART.fullmatch(entry.name)
        if label in recorded and match and int(match.group(1)) < checkpoint["next_part"]:
            index = int(match.group(1))
            try:
                manifest = load_evidence_manifest(entry)
                if manifest.physical_id != recorded[label][index]:
                    raise ValueError("it differs from the committed generation")
                verify_evidence(manifest, entry)
            except ValueError as exc:
                raise ValueError(f"Committed evidence part {entry} is damaged: {exc}") from exc
            found[label].add(index)
        else:
            uncommitted.append(entry)
    for label, ids in recorded.items():
        if len(ids) != checkpoint["next_part"] or found[label] != set(range(len(ids))):
            raise ValueError(f"Committed evidence parts of {label} are missing from {root}")
    for entry in uncommitted:
        if entry.is_dir():
            shutil.rmtree(entry)
        else:
            entry.unlink()


def _committed_batches(repout, key, checkpoint):
    """Re-read one measurement's committed parts in ordinal order, one stripe at a time."""
    for index, physical_id in enumerate(checkpoint["parts"][_label(key)]):
        root = _part_root(repout, key, index)
        manifest = load_evidence_manifest(root)
        if manifest.physical_id != physical_id:
            raise ValueError(f"Committed evidence part {root} changed before publication")
        for stream in manifest.streams:
            yield from iter_evidence(manifest, root, replica=manifest.replica, key=key, window=manifest.window,
                                     groups=(stream.group,), roles=(stream.role,), budget_bytes=_READ_BUDGET)
