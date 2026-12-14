"""Study-wide resolution of automatic distribution grids, frozen before any replica is measured.

A distribution run without explicit boundaries (``config.runs.automatic_grid``)
is measured on one grid for the whole study: every configured system and
replica, whatever ``execute --system`` selects. ``study_grids`` scans the
periodic cell of every sampled frame of every replica (``core.grids``),
resolves each automatic axis once from their smallest support and expands
the configuration again with those exact edges, so a resolved run has the
scientific identity of the same grid written explicitly.

Only boxes are read. An XTC frame's box is read in place from its 52-byte
frame header (magic, atom count, step, time, then the 3 × 3 box in nm) and
converted exactly as the reader converts it; the first and last sampled
frames are decoded and must give the same cells, or every sampled frame is
decoded instead. Headers are read in chunks of ``CHUNK_FRAMES``, and the
axis-aligned cells of a chunk are converted and evaluated together
(``_aligned_lengths``, ``SupportScan.extend``). Other formats decode each
sampled frame once. The scan holds one chunk of boxes and a few numbers
per replica however many frames it reads.

Every executed replica's input receipt records the resolution (``RECORD``):
the policy, each replica's trajectory identity, sampled frames and support,
and each resolved run's authored grid, edges, widths and limiting
dimensions. A replica's support is reused from any receipt while its
trajectory's content identity, frames and the policy are unchanged, so a
resumed or repeated execution scans nothing and resolves the same grid.
Saved-only statistics (``saved_resolution``) and publication
(``published_resolution``) recompute the resolved runs from the recorded
supports and refuse any record that differs; neither opens a trajectory.
"""
from __future__ import annotations

import json
import os

import numpy as np

from ..config.runs import automatic_grid, measurement_requests
from ..core.grids import POLICY, GridSupport, valid_support

# The record's resolution keys; ``attested`` holds per-replica reuse receipts that do not define the grid.
RECORD = ("policy", "replicas", "runs")
HEADER_BYTES = 52
READS = ("frame headers", "decoded frames")


def has_automatic_grids(requests):
    return any(map(automatic_grid, requests))


def _header_box(raw, reader):
    """One XTC frame header's ``[3, 3]`` nm box as the reader converts it (``streaming.frame_box``)."""
    from MDAnalysis.lib.mdamath import triclinic_box, triclinic_vectors

    dimensions = np.asarray(triclinic_box(*raw), dtype=np.float32)
    reader.convert_pos_from_native(dimensions[:3])
    return triclinic_vectors(dimensions).astype(np.float64) if np.all(dimensions[:3] > 0) else None


def _aligned_lengths(raws, reader):
    """``(aligned, lengths)``: which ``[frame, 3, 3]`` nm header boxes are diagonal with finite positive lengths,
    and those cells' Å lengths as the reader converts them.

    For such a box the reader's dimensions are its diagonal (each vector's
    norm is its one component) with right angles, converted in place in
    single precision, and its matrix is their diagonal: ``_header_box``
    without a per-frame call.
    """
    diagonal = raws[:, [0, 1, 2], [0, 1, 2]]
    aligned = (np.isfinite(diagonal).all(axis=1) & (diagonal > 0).all(axis=1)
               & ~raws.reshape(-1, 9)[:, [1, 2, 3, 5, 6, 7]].any(axis=1))
    lengths = np.array(diagonal[aligned], dtype=np.float32)
    reader.convert_pos_from_native(lengths)
    return aligned, lengths.astype(np.float64)


def _same_box(left, right):
    return (left is None) == (right is None) and (left is None or np.array_equal(left, right))


# Header boxes held at once: 36 bytes each.
CHUNK_FRAMES = 4096


def _header_scan(reader, indices, scan):
    """Add every sampled frame's header box to ``scan``; ``False`` if headers cannot be read (``scan`` is then
    partial and discarded)."""
    from ..core.sampling import xtc_header, xtc_offsets
    from .streaming import frame_box

    if type(reader).__name__ != "XTCReader":
        return False
    found = xtc_offsets(reader, HEADER_BYTES)
    if found is None:
        return False
    path, offsets = found
    descriptor = os.open(path, os.O_RDONLY)
    try:
        def raw(index):
            chunk = xtc_header(descriptor, offsets[index], HEADER_BYTES, reader.n_atoms)
            return None if chunk is None else np.frombuffer(chunk[16:52], dtype=">f4").reshape(3, 3)

        # The ends of the sample, decoded, hold the header conversion to the reader's own.
        for index in {indices[0], indices[-1]}:
            header = raw(index)
            if header is None or not _same_box(_header_box(header, reader), frame_box(reader[index])):
                return False
        for start in range(0, len(indices), CHUNK_FRAMES):
            raws = np.empty((min(CHUNK_FRAMES, len(indices) - start), 3, 3), dtype=np.float32)
            for row, index in enumerate(indices[start:start + CHUNK_FRAMES]):
                header = raw(index)
                if header is None:
                    return False
                raws[row] = header
            aligned, lengths = _aligned_lengths(raws, reader)
            scan.extend(lengths)
            for header in raws[~aligned]:
                scan.add(_header_box(header, reader))
    finally:
        os.close(descriptor)
    return True


def replica_support(universe, frames, where):
    """``(support, read)`` of one replica's sampled frames: the smallest periodic support of their cells."""
    from ..analyses.distributions.support import SupportScan
    from .streaming import frame_box

    reader = universe.trajectory
    indices = range(len(reader))[slice(*frames)]
    if not len(indices):
        raise ValueError(f"{where}: the configured frames sample nothing, so no grid can be resolved")
    scan = SupportScan()
    if _header_scan(reader, indices, scan):
        return scan.receipt(), READS[0]
    scan = SupportScan()
    for ts in reader[slice(*frames)]:
        scan.add(frame_box(ts))
    return scan.receipt(), READS[1]


def _recorded(cfg, base, keys):
    """Per replica label, ``(entry, reuse receipt)`` candidates from every configured replica's input receipt.

    A replica's own receipt comes first with no support entry: its attested
    trajectory and sampling can still be reused. Each receipt is read once.
    """
    from .runner import read_receipt, replica_root

    found = {}
    for key in keys:
        receipt = read_receipt(replica_root(cfg, base, *key)) or {}
        found.setdefault("/".join(key), []).insert(0, (None, {
            "trajectory": receipt.get("sources", {}).get("trajectory"), "sampling": receipt.get("sampling")}))
        record = receipt.get("grids") or {}
        if record.get("policy") != POLICY:
            continue
        for name, entry in (record.get("replicas") or {}).items():
            reuse = (record.get("attested") or {}).get(name)
            if isinstance(entry, dict) and isinstance(reuse, dict):
                found.setdefault(name, []).append((entry, reuse))
    return found


def study_grids(cfg, base, requests, *, log=None):
    """``(requests, record, attested)``: every automatic grid resolved over all configured replicas.

    ``requests`` without automatic grids are returned unchanged with no
    record. ``attested`` maps each replica key to the trajectory receipt and
    sampling resolution the scan used, which planning reuses rather than
    reading the trajectory again.
    """
    from .runner import _filesystem_receipt, _universe, attest_input, configured_sampling, replicas, resolve_sampling

    if not has_automatic_grids(requests):
        return requests, None, {}
    configured = list(replicas(cfg, base))
    recorded = _recorded(cfg, base, [inputs.key for inputs in configured])
    sampling_request = configured_sampling(cfg)
    supports, entries, attested = {}, {}, {}
    for inputs in configured:
        label = "/".join(inputs.key)
        candidates = recorded.get(label, [])
        # A digest is reused under its unchanged filesystem receipt; otherwise the file is hashed once.
        file_receipt = _filesystem_receipt(inputs.trajectory.resolve())
        previous = next((reuse["trajectory"] for _, reuse in candidates if isinstance(reuse.get("trajectory"), dict)
                         and reuse["trajectory"].get("receipt") == file_receipt), None)
        current = attest_input(inputs.trajectory, previous)
        identity = current["identity"]
        prior = next((reuse["sampling"] for _, reuse in candidates if isinstance(reuse.get("sampling"), dict)
                      and reuse["sampling"].get("trajectory") == identity), None)

        def open_trajectory(inputs=inputs):
            return _universe(inputs.topology, inputs.trajectory)

        # Physical sampling reads (and closes) the trajectory's timestamps unless a receipt resolved them.
        frames, _, sampling = resolve_sampling(sampling_request, identity, open_trajectory, prior, label)
        reused = next((entry for entry, _ in candidates if entry is not None
                       and entry.get("trajectory") == identity and entry.get("frames") == list(frames)
                       and entry.get("read") in READS and valid_support(entry.get("support"))), None)
        if reused is None:
            universe = open_trajectory()
            try:
                support, read = replica_support(universe, frames, label)
            finally:
                universe.trajectory.close()
            entry = {"trajectory": identity, "frames": list(frames), "read": read, "support": support}
        else:
            entry = reused
        if log is not None:
            log(f"{label}: grid support from {entry['support']['frames']} sampled frames"
                + (" (recorded)" if reused is not None else f" ({entry['read']})"))
        supports[label], entries[label] = entry["support"], entry
        attested[inputs.key] = {"trajectory": current, "sampling": sampling}
    runs = {}
    resolved = measurement_requests(cfg, grids=GridSupport(supports), records=runs)
    record = {"policy": POLICY, "replicas": entries, "runs": runs,
              "attested": {"/".join(key): value for key, value in attested.items()}}
    if log is not None:
        for path, item in runs.items():
            log(f"{path}: grid " + " × ".join(f"{axis[0]:g}…{axis[-1]:g} Å ({len(axis) - 1} bins)"
                                              for axis in item["edges_A"]))
    return resolved, record, attested


def resolution(record):
    """The grid-defining part of a record: what every receipt and the statistics generation must agree on."""
    return {key: record[key] for key in RECORD}


def resolved_from(cfg, record, where):
    """The requests a saved resolution record defines, refused unless it recomputes exactly.

    The record's supports are expanded again through ``measurement_requests``;
    its resolved runs (authored grid, edges, widths and limits) must be those
    the expansion records, so an edited, stale or foreign record is refused.
    """
    if (not isinstance(record, dict) or set(record) - {"attested"} != set(RECORD) or record["policy"] != POLICY
            or not isinstance(record["replicas"], dict)
            or any(not isinstance(entry, dict) or set(entry) != {"trajectory", "frames", "read", "support"}
                   or entry["read"] not in READS for entry in record["replicas"].values())):
        raise ValueError(f"{where} does not hold a {POLICY} grid resolution; run mdscope execute")
    configured = {f"{system}/{replica}" for system, spec in cfg["systems"].items() for replica in spec["replicas"]}
    if set(record["replicas"]) != configured:
        raise ValueError(f"{where} resolved its grids over replicas {', '.join(sorted(record['replicas']))}, not the "
                         f"configured {', '.join(sorted(configured))}; run mdscope execute")
    runs = {}
    try:
        requests = measurement_requests(cfg, grids=GridSupport({name: entry["support"] for name, entry in
                                                                record["replicas"].items()}), records=runs)
    except ValueError as exc:
        raise ValueError(f"{where} holds a grid resolution the configuration cannot use: {exc}") from exc
    if json.loads(json.dumps(runs)) != record["runs"]:
        raise ValueError(f"{where} records grids its supports and the configuration do not resolve to; "
                         "run mdscope execute")
    return requests


def saved_resolution(cfg, base, requests, *, budget_bytes=16 << 20):
    """``(requests, record)`` of a study's automatic grids from its replicas' input receipts alone.

    Every configured replica must have been executed on one resolution: equal
    records in every receipt, each naming that replica's attested trajectory
    and frames. No trajectory is read.
    """
    from .runner import read_receipt, replica_root, replicas

    if not has_automatic_grids(requests):
        return requests, None
    found = None
    for inputs in replicas(cfg, base):
        label = "/".join(inputs.key)
        receipt = read_receipt(replica_root(cfg, base, *inputs.key), budget_bytes=budget_bytes)
        if receipt is None:
            raise ValueError(f"{label} has no input receipt; run mdscope execute first")
        record = receipt.get("grids")
        if not isinstance(record, dict) or set(RECORD) - set(record):
            raise ValueError(f"{label} has no automatic grid resolution in its input receipt; run mdscope execute")
        record = resolution(record)
        if found is None:
            found = (label, record)
        elif record != found[1]:
            raise ValueError(f"{label} and {found[0]} were executed on different automatic grid resolutions "
                             "(their trajectories, frames or configuration changed in between); run mdscope "
                             "execute for every system")
        entry = record["replicas"].get(label) or {}
        if entry.get("trajectory") != receipt["sources"]["trajectory"]["identity"] or entry.get("frames") != receipt[
                "frames"]:
            raise ValueError(f"{label}: its grid support was not scanned from its attested trajectory and frames; "
                             "run mdscope execute")
        del receipt
    resolved = resolved_from(cfg, found[1], "The replicas' input receipts")
    return resolved, found[1]


def published_resolution(cfg, statistics_root, requests, *, budget_bytes):
    """The requests a statistics generation was inferred on, recomputed from its recorded grid resolution."""
    if not has_automatic_grids(requests):
        return requests
    with (statistics_root / "manifest.json").open("rb") as stream:
        raw = stream.read(budget_bytes // 8 + 1)
    if not raw or len(raw) > budget_bytes // 8:
        raise ValueError("Statistics inventory exceeds the metadata budget")
    record = json.loads(raw).get("grids")
    if record is None:
        raise ValueError(f"{statistics_root} records no automatic grid resolution; run mdscope statistics")
    return resolved_from(cfg, record, f"{statistics_root}")
