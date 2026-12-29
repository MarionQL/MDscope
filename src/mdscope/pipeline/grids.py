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
import logging
import os
from hashlib import sha256

import numpy as np

from ..config.runs import automatic_grid, measurement_requests
from ..core.diagnostics import phase
from ..core.grids import POLICY, GridSupport, valid_support
from ..core.resources import MemoryLimitError
from ..errors import needs

_LOG = logging.getLogger(__name__)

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


def _header_chunk(raw, indices):
    """The raw header boxes of ``indices``, or ``None`` when any header cannot be read."""
    raws = np.empty((len(indices), 3, 3), dtype=np.float32)
    for row, index in enumerate(indices):
        header = raw(index)
        if header is None:
            return None
        raws[row] = header
    return raws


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
            raws = _header_chunk(raw, indices[start:start + CHUNK_FRAMES])
            if raws is None:
                return False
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


ENTRY = ("trajectory", "frames", "trajectory_frames", "read", "support")
# Unique grid metadata retained while every input receipt is admitted, charged like a decoded receipt.
ADMISSION_BYTES = 64 << 20
_REMEDY = ("Restore it from its execution, or remove that input receipt (its measurements are kept and checked "
           "again) and run mdscope execute")


def _canonical(value):
    return json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False)


def _key(value):
    """A hashable lookup key of a decoded JSON value (lists and objects become tuples)."""
    if isinstance(value, list):
        return tuple(_key(item) for item in value)
    if isinstance(value, dict):
        return tuple(sorted((name, _key(item)) for name, item in value.items()))
    return value


def support_id(entry):
    """The content identity of one replica's support, bound to the policy, its trajectory, sampling and read."""
    return "sha256:" + sha256(_canonical({"policy": POLICY, **{key: entry[key] for key in ENTRY}}).encode()).hexdigest()


def _sampled(trajectory_frames, frames):
    return len(range(trajectory_frames)[slice(*frames)])


def _frames(value):
    return (isinstance(value, list) and len(value) == 3 and all(x is None or type(x) is int for x in value)
            and value[2] != 0)


def checked_entry(entry, where):
    """One recorded replica support, refused unless well formed, consistent and bound by its ``support_id``.

    Its support must count exactly the frames its slice selects from the
    trajectory's frame count, and its ``support_id`` must be that of its
    policy, trajectory identity, frames, read and support: an ordinary edit of
    any of them is refused.
    """
    if not isinstance(entry, dict) or set(entry) != {*ENTRY, "support_id"}:
        problem = f"is not a {POLICY} support record"
    elif not isinstance(entry["trajectory"], str) or not entry["trajectory"].startswith("sha256:"):
        problem = "names no trajectory content identity"
    elif not _frames(entry["frames"]) or type(entry["trajectory_frames"]) is not int or entry["trajectory_frames"] < 1:
        problem = "has no frame slice of a trajectory frame count"
    elif entry["read"] not in READS or not valid_support(entry["support"]):
        problem = "holds a malformed support"
    elif entry["support"]["frames"] != _sampled(entry["trajectory_frames"], entry["frames"]):
        problem = (f"counts {entry['support']['frames']} sampled frames, but its slice selects "
                   f"{_sampled(entry['trajectory_frames'], entry['frames'])} of its trajectory's frames")
    elif entry["support_id"] != support_id(entry):
        problem = "does not match its support_id: it was altered after it was scanned"
    else:
        return entry
    raise ValueError(f"{where} {problem}. {_REMEDY}")


def _support_key(entry):
    """A support's lookup key, its trajectory identity and frame slice; ``None`` unless both are well formed."""
    if isinstance(entry, dict) and isinstance(entry.get("trajectory"), str) and _frames(entry.get("frames")):
        return entry["trajectory"], tuple(entry["frames"])
    return None


def _attestation(value):
    return (isinstance(value, dict) and set(value) == {"identity", "receipt"} and isinstance(value["identity"], str)
            and value["identity"].startswith("sha256:") and isinstance(value["receipt"], list))


class Admission:
    """Every configured replica's input receipt, read once and reconciled into the unique grid metadata.

    The one admission of recorded grid metadata for execution, its replays
    and saved-only statistics. Each receipt is read under its own metadata
    budget and released; what is kept is what differs: per replica, its own
    receipt's attested trajectory, frames and sampling, and every distinct
    trajectory attestation (by filesystem receipt), physical sampling (by
    trajectory identity and request) and support (by trajectory identity and
    frames) any receipt records for it; and each distinct grid resolution
    once, with the replicas whose receipts hold it. Records that must agree
    and do not are refused, not chosen between: two attestations of one
    unchanged file, two samplings of one request on one trajectory, two
    supports of one trajectory's frames. A record of another policy is
    stale and not admitted; a malformed one is refused (``checked_entry``).
    The kept metadata is charged like decoded receipts against
    ``budget_bytes``. With a process memory ``allowance_bytes`` (saved-only
    statistics), the kept metadata and the receipt being decoded are bounded
    together by it as well: each receipt is admitted against what the kept
    metadata leaves, before it is decoded.
    """

    def __init__(self, cfg, base, keys, *, budget_bytes=ADMISSION_BYTES, receipt_bytes=None, allowance_bytes=None):
        from .runner import RECEIPT, RECEIPT_BYTES, RECEIPT_BYTES_PER_FILE_BYTE, read_receipt, replica_root

        self.own, self.resolutions, self.charged = {}, {}, 0
        self.attestations, self.samplings, self.supports = {}, {}, {}
        self._per_byte = RECEIPT_BYTES_PER_FILE_BYTE
        self._budget = budget_bytes if allowance_bytes is None else min(budget_bytes, allowance_bytes)
        self._allowance = allowance_bytes
        for key in keys:
            label = "/".join(key)
            root = replica_root(cfg, base, *key)
            where = str(root / RECEIPT)
            limit = receipt_bytes
            if allowance_bytes is not None:
                limit = min(RECEIPT_BYTES if receipt_bytes is None else receipt_bytes, allowance_bytes - self.charged)
            receipt = read_receipt(root, budget_bytes=limit)
            if receipt is None:
                self.own[label] = None
                continue
            trajectory = (receipt.get("sources") or {}).get("trajectory")
            own = {"trajectory": trajectory, "frames": receipt.get("frames"), "sampling": receipt.get("sampling"),
                   "resolution": None}
            if _attestation(trajectory):
                self._keep(self.attestations, label, _key(trajectory["receipt"]), trajectory, where,
                           "attestations of one unchanged trajectory file")
                self._sampling(label, trajectory["identity"], receipt.get("sampling"), where)
            record = receipt.get("grids")
            del receipt
            if record is not None:
                own["resolution"] = self._record(label, record, where)
            self.own[label] = own
            self._charge(own)

    def _charge(self, value):
        self._add(self._per_byte * len(_canonical(value)))

    def _add(self, charge):
        self.charged += charge
        if self.charged > self._budget:
            if self._allowance is not None and self._budget == self._allowance:
                raise MemoryLimitError(needs("The input receipts' distinct grid metadata", self.charged, self._budget)
                                       + "; run with more memory, give the distribution runs explicit grids or "
                                       "split the study")
            raise ValueError(f"The input receipts' distinct grid metadata exceeds its {self._budget}-byte "
                             "admission allowance; give the distribution runs explicit grids or split the study")

    def _keep(self, table, label, key, value, where, what):
        found = table.setdefault(label, {})
        if key not in found:
            found[key] = (value, where)
            self._charge(value)
        elif found[key][0] != value:
            raise ValueError(f"{found[key][1]} and {where} hold different {what} of {label}; one was altered. "
                             f"{_REMEDY}")

    def _sampling(self, label, identity, sampling, where):
        if isinstance(sampling, dict) and sampling.get("trajectory") == identity and "resolved" in sampling:
            self._keep(self.samplings, label, _key([identity, sampling.get("request")]), sampling, where,
                       "physical sampling resolutions of one request on one trajectory")

    def _record(self, label, record, where):
        """Admit one receipt's grid record; the digest of its resolution, or ``None`` for another policy."""
        if not isinstance(record, dict) or not isinstance(record.get("policy"), str):
            raise ValueError(f"{where}: its grids record is malformed. {_REMEDY}")
        if record["policy"] != POLICY:
            return None
        if (set(record) != {*RECORD, "attested"} or not isinstance(record["replicas"], dict)
                or not isinstance(record["runs"], dict) or not isinstance(record["attested"], dict)):
            raise ValueError(f"{where}: its {POLICY} grids record is malformed. {_REMEDY}")
        for name, entry in record["replicas"].items():
            key = _support_key(entry)
            if key is not None and (self.supports.get(name, {}).get(key) or (None,))[0] == entry:
                continue  # the very record another receipt held, already checked
            entry = checked_entry(entry, f"{where}: grids.replicas.{name}")
            key = _support_key(entry)
            self._keep(self.supports, name, key, entry, where, "supports of one trajectory's sampled frames")
        for name, reuse in record["attested"].items():
            if (not isinstance(reuse, dict) or set(reuse) != {"trajectory", "sampling"}
                    or not _attestation(reuse["trajectory"]) or not isinstance(reuse["sampling"], dict)):
                raise ValueError(f"{where}: grids.attested.{name} is malformed. {_REMEDY}")
            self._keep(self.attestations, name, _key(reuse["trajectory"]["receipt"]), reuse["trajectory"],
                       where, "attestations of one unchanged trajectory file")
            self._sampling(name, reuse["trajectory"]["identity"], reuse["sampling"], where)
        digest = sha256(_canonical(resolution(record)).encode()).hexdigest()
        if digest not in self.resolutions:
            self.resolutions[digest] = (resolution(record), [])
            self._add(resolution_bytes(record))
        self.resolutions[digest][1].append(label)
        return digest

    def attestation(self, label, file_receipt):
        """The recorded attestation of ``label``'s trajectory under this unchanged filesystem receipt, if any."""
        return (self.attestations.get(label, {}).get(_key(file_receipt)) or (None,))[0]

    def sampling(self, label, identity, request):
        return (self.samplings.get(label, {}).get(_key([identity, request])) or (None,))[0]

    def support(self, label, identity, frames):
        return (self.supports.get(label, {}).get((identity, tuple(frames))) or (None,))[0]


def _check_sampling(entry, sampling, label):
    """Hold a support's frame counts to the replica's attested physical sampling, where it has one."""
    if "resolved" not in sampling:
        return
    stored, sampled = sampling["time_grid"]["n_frames"], sampling["resolved"]["n_sampled"]
    if entry["trajectory_frames"] != stored or entry["support"]["frames"] != sampled:
        raise ValueError(f"{label}: its grid support counts {entry['support']['frames']} of "
                         f"{entry['trajectory_frames']} frames, but its attested sampling resolves {sampled} of "
                         f"{stored}. {_REMEDY}")


def _replica_entry(inputs, label, admission, sampling_request):
    """``(entry, scanned, attestation, sampling)`` of one replica: its recorded grid support, or a new scan's."""
    from .runner import _filesystem_receipt, _universe, attest_input, resolve_sampling

    path = inputs.trajectory.resolve()
    # A digest is reused under its unchanged filesystem receipt; otherwise the file is hashed once.
    current = attest_input(path, admission.attestation(label, _filesystem_receipt(path)))
    identity = current["identity"]
    prior = admission.sampling(label, identity, sampling_request)

    def open_trajectory():
        return _universe(inputs.topology, inputs.trajectory)

    # Physical sampling reads (and closes) the trajectory's timestamps unless a receipt resolved them.
    frames, _, sampling = resolve_sampling(sampling_request, identity, open_trajectory, prior, label)
    read = sampling is not prior and "resolved" in sampling
    entry = admission.support(label, identity, frames)
    scanned = entry is None
    if scanned:
        universe = open_trajectory()
        try:
            support, how = replica_support(universe, frames, label)
            entry = {"trajectory": identity, "frames": list(frames), "trajectory_frames": len(universe.trajectory),
                     "read": how, "support": support}
        finally:
            universe.trajectory.close()
        entry["support_id"] = support_id(entry)
        read = True
    _check_sampling(entry, sampling, label)
    if read:
        after = attest_input(path, current)
        if after["identity"] != identity:
            raise ValueError(f"{label}: {path} changed while its periodic cells or times were read for the "
                             "automatic grids; nothing was written. Run again once it is complete")
        current = after
    return entry, scanned, current, sampling


def study_grids(cfg, base, requests, *, log=None):
    """``(requests, record, attested)``: every automatic grid resolved over all configured replicas.

    ``requests`` without automatic grids are returned unchanged with no
    record. The input receipts are admitted once (``Admission``); a replica
    reuses a support recorded for its attested trajectory and exact frames,
    and is otherwise scanned. A trajectory whose geometry or times are read
    here is attested again afterwards and must be unchanged, selected by
    ``execute --system`` or not; once every support is taken, every
    configured trajectory is attested a final time (a stat while its
    filesystem receipt is unchanged) before the study grid is admitted, so
    one changed during a later replica's scan is refused. ``attested`` maps each replica key to the
    trajectory receipt and sampling resolution the scan used, which planning
    reuses rather than reading the trajectory again.
    """
    from .runner import attest_input, check_grid_record, configured_sampling, replicas

    if not has_automatic_grids(requests):
        return requests, None, {}
    configured = list(replicas(cfg, base))
    admission = Admission(cfg, base, [inputs.key for inputs in configured])
    sampling_request = configured_sampling(cfg)
    supports, entries, attested = {}, {}, {}
    for inputs in configured:
        label = "/".join(inputs.key)
        with phase(_LOG, f"execute {label}: resolving sampling and grid support"):
            entry, scanned, current, sampling = _replica_entry(inputs, label, admission, sampling_request)
        if log is not None:
            log(f"{label}: grid support from {entry['support']['frames']} sampled frames"
                + (f" ({entry['read']})" if scanned else " (recorded)"))
        supports[label], entries[label] = entry["support"], entry
        attested[inputs.key] = {"trajectory": current, "sampling": sampling}
    # The study grid depends on every configured trajectory: before it is admitted, each is attested once more,
    # selected or not, recorded or scanned. An unchanged file costs one stat; one changed since its own support was
    # taken (while a later replica was read) is hashed again and refused if its content changed.
    for inputs in configured:
        held = attested[inputs.key]["trajectory"]
        after = attest_input(inputs.trajectory.resolve(), held)
        if after["identity"] != held["identity"]:
            raise ValueError(f"{'/'.join(inputs.key)}: {inputs.trajectory.resolve()} changed after its grid support "
                             "was taken, while the study's automatic grids were resolved; nothing was written. Run "
                             "again once it is complete")
        attested[inputs.key]["trajectory"] = after
    runs = {}
    resolved = measurement_requests(cfg, grids=GridSupport(supports), records=runs)
    record = {"policy": POLICY, "replicas": entries, "runs": runs,
              "attested": {"/".join(key): value for key, value in attested.items()}}
    check_grid_record(record)  # every executed replica's receipt holds it: refused before anything is measured
    if log is not None:
        for path, item in runs.items():
            log(f"{path}: grid " + " × ".join(f"{axis[0]:g}…{axis[-1]:g} Å ({len(axis) - 1} bins)"
                                              for axis in item["edges_A"]))
    return resolved, record, attested


def resolution(record):
    """The grid-defining part of a record: what every receipt and the statistics generation must agree on."""
    return {key: record[key] for key in RECORD}


def resolution_bytes(record):
    """The retained-memory charge of a record's resolution, as admission charges it (``Admission``)."""
    from .runner import RECEIPT_BYTES_PER_FILE_BYTE

    return RECEIPT_BYTES_PER_FILE_BYTE * len(_canonical(resolution(record)))


def resolved_from(cfg, record, where):
    """The requests a saved resolution record defines, refused unless it recomputes exactly.

    Each replica's support must be well formed and bound by its
    ``support_id`` (``checked_entry``); the supports are expanded again
    through ``measurement_requests``, and the record's resolved runs
    (authored grid, edges, widths, limits and scientific identity) must be
    those the expansion records, so an edited, stale or foreign record is
    refused.
    """
    if (not isinstance(record, dict) or set(record) - {"attested"} != set(RECORD) or record["policy"] != POLICY
            or not isinstance(record["replicas"], dict)):
        raise ValueError(f"{where} does not hold a {POLICY} grid resolution; run mdscope execute")
    for name, entry in record["replicas"].items():
        checked_entry(entry, f"{where}: grids.replicas.{name}")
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


def saved_resolution(cfg, base, requests, *, budget_bytes=None, allowance_bytes=None):
    """``(requests, record)`` of a study's automatic grids from its replicas' input receipts alone.

    The receipts are admitted as for execution (``Admission``): every
    configured replica must have been executed on one resolution, recorded
    alike in every receipt, each naming that replica's attested trajectory
    and frames. No trajectory is read. ``allowance_bytes`` bounds the
    receipts kept and decoded together (``Admission``).
    """
    from .runner import replicas

    if not has_automatic_grids(requests):
        return requests, None
    keys = [inputs.key for inputs in replicas(cfg, base)]
    keys_order = ["/".join(key) for key in keys]
    admission = Admission(cfg, base, keys, receipt_bytes=budget_bytes, allowance_bytes=allowance_bytes)
    for key in keys:
        label = "/".join(key)
        own = admission.own[label]
        if own is None:
            raise ValueError(f"{label} has no input receipt; run mdscope execute first")
        if own["resolution"] is None:
            raise ValueError(f"{label} has no {POLICY} automatic grid resolution in its input receipt; run "
                             "mdscope execute")
    if len(admission.resolutions) > 1:
        # Every distinct resolution, each with the replicas executed on it, in configured order.
        groups = sorted((sorted(labels, key=keys_order.index) for _, labels in admission.resolutions.values()),
                        key=lambda labels: keys_order.index(labels[0]))
        raise ValueError(f"The replicas were executed on {len(groups)} different automatic grid resolutions: "
                         + "; ".join(", ".join(labels) for labels in groups)
                         + " (their trajectories, frames or configuration changed in between); run mdscope execute "
                         "for every system")
    (record, _), = admission.resolutions.values()
    for key in keys:
        label, own = "/".join(key), admission.own["/".join(key)]
        entry = record["replicas"].get(label) or {}
        if (not _attestation(own["trajectory"]) or entry.get("trajectory") != own["trajectory"]["identity"]
                or entry.get("frames") != own["frames"]):
            raise ValueError(f"{label}: its grid support was not scanned from its attested trajectory and frames; "
                             "run mdscope execute")
        if isinstance(own["sampling"], dict):
            _check_sampling(entry, own["sampling"], label)
    resolved = resolved_from(cfg, record, "The replicas' input receipts")
    return resolved, record


def published_resolution(cfg, statistics_root, requests, *, budget_bytes):
    """The requests a statistics generation was inferred on, recomputed from its recorded grid resolution."""
    if not has_automatic_grids(requests):
        return requests
    with (statistics_root / "manifest.json").open("rb") as stream:
        raw = stream.read(budget_bytes // 8 + 1)
    if not raw or len(raw) > budget_bytes // 8:
        raise ValueError("Statistics inventory exceeds the metadata budget; run with more memory")
    record = json.loads(raw).get("grids")
    if record is None:
        raise ValueError(f"{statistics_root} records no automatic grid resolution; run mdscope statistics")
    return resolved_from(cfg, record, f"{statistics_root}")
