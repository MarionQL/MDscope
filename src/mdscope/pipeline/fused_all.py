"""Observer construction and the one source-coordinate replay of pending fused outputs.

``build_observers`` is the only place that knows the fused observer families.
The primary stream (``streaming.run_streaming_pass``) and the replay below
drive whatever it returns through the same ``update / flush / prune_from /
finalize`` lifecycle, so a new observer family is added here and in
``registry.fused_output_plan`` without editing either frame loop.
"""
from __future__ import annotations

from contextlib import ExitStack
from functools import partial
from itertools import chain
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import TYPE_CHECKING, Protocol

import MDAnalysis as mda
import pandas as pd

from ..config import time_ps

from ..config import analysis_runs
from ..config.runs import distance_enabled_names as distance_enabled
from ..config.runs import extensions_enabled_names as extension_enabled
from ..config.runs import membrane_enabled_names as membrane_enabled
from ..core.persistence import ensure_dir
from ..core.progress import track
from ..mechanisms.fused import build_mechanism_observers
from ..config.mechanisms import mechanism_names

from .fused_distance import FusedDistances
from .fused_extensions import FusedExtensions
from .fused_membrane import FusedMembrane

if TYPE_CHECKING:
    from collections.abc import Callable, Iterable

    from ..contracts.outputs import EvidenceBatch


class Observer(Protocol):
    """Frame lifecycle shared by the primary stream and fused replay.

    ``update`` receives the borrowed source frame before any fitted
    coordinates exist and must copy or reduce what it keeps before it returns.
    ``flush(part)`` writes or hands off one chunk; it may return time-first
    ``EvidenceBatch`` objects for the pipeline to commit. ``prune_from``
    removes this observer's chunks at and after a part number, and
    ``finalize`` publishes its products.
    """

    def update(self, ts, frame_index: int) -> None: ...

    def flush(self, part: int) -> Iterable[EvidenceBatch] | None: ...

    def prune_from(self, next_part: int) -> None: ...

    def finalize(self) -> dict: ...


def build_observers(rep, cfg: dict, repout: Path, source: Callable[[], object], *,
                    pending=None, staging: Callable[[str], Path] | None = None,
                    ) -> tuple[Observer, ...]:
    """Construct the fused observers for one replica, in source-update order.

    ``pending`` holds registry ``FusedOutput`` entries (name and run ID) or
    bare analysis names. ``None`` builds every enabled output with its
    canonical chunk cache, as the primary stream does. Otherwise only pending
    identities are constructed, and each family writes its chunks to
    ``staging(family)`` so completed siblings and their caches are never
    touched. ``source()`` returns the shared source-coordinate Universe and
    is called only once something is selected: an empty tuple means nothing
    was pending and no reader was opened.
    """
    requested = None if pending is None else {
        (entry.name, entry.run_id) if hasattr(entry, "run_id") else (str(entry), "*")
        for entry in pending
    }
    if requested is not None and staging is None:
        raise ValueError("Replaying selected outputs requires a staging cache directory")

    def wants(name, run_id=None):
        return (requested is None or (name, "*") in requested
                or (name, run_id) in requested)

    def options(family, **selection):
        # The primary stream keeps each family's own defaults and cache.
        return {} if requested is None else {**selection, "cache_dir": staging(family)}

    membrane = tuple(name for name in membrane_enabled(cfg) if wants(name))
    extensions = extension_enabled(cfg)
    sasa_run_ids = tuple(
        run.run_id for run in analysis_runs(cfg, "sasa")
        if wants("sasa", None if run.run_id == "default" else run.run_id)
    ) if "sasa" in extensions else ()
    selected = tuple(name for name in extensions
                     if (name == "sasa" and sasa_run_ids) or (name != "sasa" and wants(name)))
    distance = tuple(run_id for run_id in distance_enabled(cfg)
                     if wants("residue_membrane_distance", run_id))
    mechanisms = tuple(name for name in mechanism_names(cfg) if wants(name))
    if not (membrane or selected or distance or mechanisms):
        return ()

    universe = source()
    repout = ensure_dir(Path(repout))
    observers = []
    if membrane:
        observers.append(FusedMembrane(universe, cfg, repout, **options("membrane", names=membrane)))
    if selected:
        observers.append(FusedExtensions(universe, cfg, repout, **options(
            "extensions", names=selected, sasa_run_ids=sasa_run_ids)))
    if distance:
        observer = FusedDistances(universe, cfg, repout, **options("distance", run_ids=distance))
        # Its finalizer alone needs the replica; bind it so the loops stay generic.
        observer.finalize = partial(observer.finalize, rep)
        observers.append(observer)
    if mechanisms:
        observers.extend(build_mechanism_observers(
            universe, cfg, repout, names=mechanisms,
            **({} if requested is None else {"cache_dir": staging("sdc4")})))
    return tuple(observers)


def flush_observers(observers: tuple[Observer, ...], part: int) -> tuple[EvidenceBatch, ...]:
    """Flush every observer for one chunk and collect the evidence they hand off."""
    return tuple(chain.from_iterable(observer.flush(part) or () for observer in observers))


def finalize_observers(observers: tuple[Observer, ...], on_finalized=None) -> dict:
    """Publish each observer in order; ``on_finalized`` runs after each success."""
    results = {}
    for observer in observers:
        key = type(observer).__name__
        if key in results:
            key += f"-{len(results)}"
        results[key] = observer.finalize()
        if on_finalized is not None:
            on_finalized()
    return results


def require_no_evidence(batches: tuple[EvidenceBatch, ...]) -> None:
    """Reject handed-off evidence until a family adapter supplies its part stage."""
    if batches:
        keys = sorted({(batch.binding.key.estimator_id, batch.binding.key.run_id) for batch in batches})
        raise ValueError(
            f"Observers handed off committed evidence for {keys}, but no per-part evidence "
            "stage exists for them yet. Their family adapter must stage the batches with "
            "core.evidence_io before an observer returns them from flush()."
        )


def run_fused_only(rep, cfg, repout, *, only=None, validate_summary_grid=False,
                   on_finalized=None):
    """Replay only pending outputs in a shared source-frame pass.

    `only` accepts registry FusedOutput entries (including their run_id)
    or legacy family-name strings. None means all enabled fused outputs.
    Selected families use short-lived chunk staging so existing completed
    observer chunks are not overwritten during an independent replay.
    When recovering a primary-stream run, validate the saved time grid before
    finalizing any newly produced output. The optional callback records each
    successfully finalized observer before a later observer can fail.
    """
    repout = Path(repout)
    u = None
    with ExitStack() as stack:
        def staging(name):
            return Path(stack.enter_context(
                TemporaryDirectory(dir=repout, prefix=f".fused-only-{name}-")
            ))

        def universe():
            nonlocal u
            if u is None:
                u = mda.Universe(str(rep.topology), str(rep.trajectory))
                stack.callback(u.trajectory.close)  # an open reader locks the file on Windows
                start = cfg["trajectory"].get("start")
                u.trajectory[0 if start is None else int(start)]
            return u

        observers = build_observers(rep, cfg, repout, universe, pending=only,
                                    staging=None if only is None else staging)
        if not observers:
            return {}
        for observer in observers:
            observer.prune_from(0)
        tr = cfg["trajectory"]
        frames = u.trajectory[slice(tr.get("start"), tr.get("stop"), int(tr["stride"]))]
        expected = None
        if validate_summary_grid:
            summary = repout / "summary" / "timeseries.parquet"
            if summary.is_file():
                expected = pd.read_parquet(summary, columns=["time_ps"])["time_ps"]
        if not len(frames) or (expected is not None and len(expected) != len(frames)):
            raise ValueError("Trajectory frame count does not match the replicate frame grid")
        chunk = max(1, int(tr.get("chunk_frames", 1000)))
        count = 0
        for count, ts in enumerate(track(
            frames, total=len(frames), desc=f"{rep.system}/{rep.label}: fused observers",
            enabled=cfg.get("progress", {}).get("enabled", True),
        ), start=1):
            if expected is not None and time_ps(ts, count - 1, cfg) != expected.iat[count - 1]:
                raise ValueError("Trajectory times do not match the replicate frame grid")
            for observer in observers:
                observer.update(ts, count - 1)
            if count % chunk == 0:
                require_no_evidence(flush_observers(observers, (count - 1) // chunk))
        if count % chunk:
            require_no_evidence(flush_observers(observers, count // chunk))
        return finalize_observers(observers, on_finalized)

