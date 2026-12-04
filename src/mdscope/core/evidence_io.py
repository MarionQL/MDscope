"""Immutable temporal evidence generations and projected, budgeted reads.

Each physical part holds one stream and one bounded ordinal stripe. Time is
stored separately once per generation. Parquet and NPY are explicit layout
candidates. No layout is selected by default.
"""
from __future__ import annotations

from dataclasses import asdict, replace
from hashlib import sha256
from itertools import groupby
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import TYPE_CHECKING

import numpy as np

from ..contracts.measurements import MeasurementKey, estimator_definition
from ..contracts.outputs import (
    EvidenceBatch, EvidenceBinding, EvidenceManifest, EvidencePart, EvidenceRole,
    EvidenceRequest, EvidenceStream, FrameGrid, FrameRange, GroupKey, ObservationState, PhysicalWindow,
    ReplicaKey, validate_evidence_batch, validate_related_evidence,
)
from .persistence import atomic_json, ensure_dir
from .provenance import file_digest

if TYPE_CHECKING:
    from collections.abc import Iterable, Iterator



_GRID = np.dtype([("ordinal", "<i8"), ("source", "<i8"), ("time", "<f8"), ("valid", "?")])
_CODECS = {"npy": (None, None), "parquet-snappy": ("snappy", None),
           **{f"parquet-zstd-{level}": ("zstd", level) for level in (1, 3, 6)}}
_DEFAULT_MAX_PART_BYTES = 1 << 20
# Existing streaming file_digest reads in 1 MiB blocks. Two reads may coexist.
_READ_OVERHEAD = 2 << 20


def _digest(data):
    return sha256(json.dumps(data, sort_keys=True, allow_nan=False).encode()).hexdigest()


def _bytes(rows):
    return memoryview(rows).cast("B")


def _row_dtype(dtype, axes):
    value = np.dtype(dtype)
    if value.kind not in "biuf" or value.itemsize > 8:
        raise ValueError("Unsupported evidence value dtype")
    shape = tuple(map(len, axes))
    return np.dtype([("value", value.newbyteorder("<"), shape),
                     ("state", "u1", shape), ("eligible", "?", shape)])


def _ids(manifest):
    logical = asdict(manifest)
    parts = logical.pop("parts")
    del logical["scientific_id"], logical["physical_id"]
    scientific_id = _digest(logical)
    return scientific_id, _digest({"logical": scientific_id, "parts": parts})


def _write_rows(root, path, rows, encoding):
    if encoding == "npy":
        np.save(root / path, rows, allow_pickle=False)
    else:
        import pyarrow as pa
        import pyarrow.parquet as pq

        codec, level = _CODECS[encoding]
        # Fixed-width rows retain int64 precision and arbitrary intrinsic axes.
        # Each file is one bounded decoder stripe, with dictionary/page buffering disabled or capped.
        array = pa.Array.from_buffers(pa.binary(rows.dtype.itemsize), len(rows), [None, pa.py_buffer(_bytes(rows))])
        pq.write_table(pa.table({"rows": array}), root / path, compression=codec,
                       compression_level=level, use_dictionary=False, write_statistics=False,
                       row_group_size=len(rows), data_page_size=65536)


def _write_part(root, parts, rows, grid, encoding, role=None, group=None):
    path = f"part-{len(parts):06d}.{encoding.split('-')[0]}"
    _write_rows(root, path, rows, encoding)
    digest = sha256(_bytes(rows)).hexdigest()
    parts.append(EvidencePart(
        path, encoding, FrameRange(int(grid["ordinal"][0]), int(grid["ordinal"][-1]) + 1),
        PhysicalWindow(float(grid["time"][0]), float(grid["time"][-1])),
        (root / path).stat().st_size, file_digest(root / path), digest, rows.nbytes, role, group,
    ))


def _grid_rows(grid):
    rows = np.empty(len(grid.ordinals), dtype=_GRID)
    rows["ordinal"], rows["source"], rows["time"], rows["valid"] = (
        grid.ordinals, grid.source_indices, grid.time_ps, grid.valid,
    )
    return rows


def _group_rows(batch, group_index):
    rows = np.zeros(len(batch.grid.ordinals), dtype=_row_dtype(batch.values.dtype, batch.intrinsic_axes))
    rows["state"], rows["eligible"] = batch.state[:, group_index], batch.eligible[:, group_index]
    if batch.sparse_indices is None:
        np.copyto(rows["value"], batch.values[:, group_index], where=rows["state"] == ObservationState.OBSERVED)
    else:
        loc = batch.sparse_indices[:, 1] == group_index
        sparse = batch.sparse_indices[loc]
        rows["value"][tuple(sparse[:, [0, *range(2, sparse.shape[1])]].T)] = batch.values[loc]
    return rows


def _frame_metadata(grid):
    return (grid.replica, grid.source_id, grid.coordinate_role, grid.box_provenance, grid.fit_reference_id)


def write_evidence(
    destination: Path, batches: Iterable[EvidenceBatch], request: EvidenceRequest, *,
    encoding: str, dependencies: tuple[tuple[MeasurementKey, str], ...] = (),
    max_part_bytes: int = _DEFAULT_MAX_PART_BYTES, expected_scientific_id: str | None = None,
    validation_budget_bytes: int = 16 << 20,
) -> EvidenceManifest:
    """Publish a complete new generation in one same-filesystem rename.

    A caller retains its checkpoint and previous generations until its own
    transaction accepts the new receipt. This writer never replaces results.
    Incoming grids must arrive in ordinal order per stream, with aligned stripes.
    """
    if encoding not in _CODECS or type(max_part_bytes) is not int or max_part_bytes < _GRID.itemsize:
        raise ValueError("Unsupported evidence encoding or part size")
    if (tuple(key for key, _ in dependencies) != request.dependencies
            or any(not _is_digest(value) for _, value in dependencies)
            or request.key.scientific_id != request.scientific_fingerprint()):
        raise ValueError("Incompatible request or evidence dependencies")
    destination = Path(destination).resolve()
    if destination.exists():
        raise FileExistsError(destination)
    ensure_dir(destination.parent)
    definition = estimator_definition(request.key.estimator_id)
    with TemporaryDirectory(prefix=".evidence-", dir=destination.parent) as staging:
        root = Path(staging) / "generation"
        root.mkdir()
        parts, grids, streams = [], {}, {}
        grid_digest = sha256()
        first = None
        last_source = -1
        for batch in batches:
            validate_evidence_batch(batch, definition)
            if first is None:
                first = (batch.binding, _frame_metadata(batch.grid))
            if (batch.binding.key != request.key or batch.binding.grouping_axes != request.grouping
                    or first != (batch.binding, _frame_metadata(batch.grid))):
                raise ValueError("Incompatible evidence binding or frame provenance")
            dtype = _row_dtype(batch.values.dtype, batch.intrinsic_axes)
            size = len(batch.grid.ordinals)
            if size * max(dtype.itemsize, _GRID.itemsize) > max_part_bytes:
                raise ValueError("Evidence stripe exceeds writer part budget")
            grid = _grid_rows(batch.grid)
            start = int(grid["ordinal"][0])
            grid_id = sha256(_bytes(grid)).hexdigest()
            if start not in grids:
                if grids and start != grids[next(reversed(grids))].frames.stop:
                    raise ValueError("Noncontiguous evidence grid")
                if int(grid["source"][0]) <= last_source:
                    raise ValueError("Out-of-order source indices across evidence stripes")
                last_source = int(grid["source"][-1])
                _write_part(root, parts, grid, grid, encoding)
                grids[start] = parts[-1]
                grid_digest.update(_bytes(grid))
            elif grids[start].logical_sha256 != grid_id:
                raise ValueError("Inconsistent shared ordinal/time grid")
            for group_index, group in enumerate(batch.groups):
                stream = (batch.role, group)
                schema = (batch.unit, batch.values.dtype.newbyteorder("<").str, batch.intrinsic_axes)
                digest, old_schema, stop = streams.get(stream, (sha256(), schema, next(iter(grids))))
                if schema != old_schema or start != stop:
                    raise ValueError("Incompatible stream schema or repeated/missing ordinal coverage")
                rows = _group_rows(batch, group_index)
                _write_part(root, parts, rows, grid, encoding, *stream)
                digest.update(_bytes(rows))
                streams[stream] = (digest, schema, start + size)
        if first is None:
            raise ValueError("Cannot publish empty evidence")
        initial, last = next(iter(grids.values())), grids[next(reversed(grids))]
        manifest = EvidenceManifest(
            1, True, first[0], first[1][0], FrameRange(initial.frames.start, last.frames.stop),
            PhysicalWindow(initial.window.start_ps, last.window.stop_ps), *first[1][1:],
            dependencies, grid_digest.hexdigest(),
            tuple(EvidenceStream(role, group, *schema, digest.hexdigest())
                  for (role, group), (digest, schema, _) in sorted(streams.items())),
            tuple(parts), "", "",
        )
        manifest = replace(manifest, **dict(zip(("scientific_id", "physical_id"), _ids(manifest))))
        verify_evidence(manifest, root, budget_bytes=validation_budget_bytes)
        if expected_scientific_id is not None and manifest.scientific_id != expected_scientific_id:
            raise ValueError("Lossless conversion changed scientific evidence identity")
        atomic_json(root / "manifest.json", asdict(manifest))
        # A competing successful writer has a nonempty destination; rename fails
        # rather than replacing that generation.
        root.rename(destination)
    return manifest


def _is_digest(value):
    return isinstance(value, str) and len(value) == 64 and all(c in "0123456789abcdef" for c in value)


def _inventory(manifest):
    if manifest.version != 1 or manifest.complete is not True:
        raise ValueError("Unsupported or incomplete evidence manifest")
    if _ids(manifest) != (manifest.scientific_id, manifest.physical_id):
        raise ValueError("Stale evidence manifest receipt")
    definition = estimator_definition(manifest.binding.key.estimator_id)
    if definition.coordinate_role != manifest.coordinate_role:
        raise ValueError("Incompatible evidence coordinate role")
    streams = {(stream.role, stream.group): stream for stream in manifest.streams}
    roles = set(definition.required_evidence_roles)
    groups = {group for _, group in streams}
    if (len(streams) != len(manifest.streams) or not groups
            or set(streams) != {(role, group) for role in roles for group in groups}):
        raise ValueError("Incomplete or duplicate role/group evidence")
    if manifest.binding.requires_bonded_population and not manifest.binding.bonded_population_bound:
        raise ValueError("Evidence requires a bound bonded population")
    if (type(manifest.binding.bonded_population_bound) is not bool
            or any(not _is_digest(value) for value in (
                manifest.binding.key.scientific_id, manifest.binding.topology_id,
                manifest.binding.grouping_id, manifest.binding.bound_scientific_id,
                manifest.source_id, manifest.grid_sha256,
            ))
            or any(not _is_digest(receipt) for _, receipt in manifest.dependencies)
            or any(not _is_digest(stream.sha256) for stream in manifest.streams)):
        raise ValueError("Invalid scientific evidence receipt")
    files, grid = set(), {}
    inventory = {key: [] for key in streams}
    for part in manifest.parts:
        if (part.path in files or Path(part.path).name != part.path or part.path in {"", ".", ".."}
                or part.encoding not in _CODECS or part.nbytes <= 0
                or not _is_digest(part.sha256) or not _is_digest(part.logical_sha256)):
            raise ValueError("Invalid evidence part receipt")
        files.add(part.path)
        if part.role is None:
            if part.group is not None or part.frames.start in grid:
                raise ValueError("Duplicate or malformed grid stripe")
            grid[part.frames.start] = part
        else:
            key = (part.role, part.group)
            if key not in inventory:
                raise ValueError("Undeclared role/group evidence stripe")
            inventory[key].append(part)
    ordered = sorted(grid.values(), key=lambda part: part.frames.start)
    start, previous_time = manifest.frames.start, None
    for part in ordered:
        if part.frames.start != start or (previous_time is not None and part.window.start_ps <= previous_time):
            raise ValueError("Noncontiguous evidence or unordered physical time")
        start, previous_time = part.frames.stop, part.window.stop_ps
    if (not ordered or start != manifest.frames.stop
            or PhysicalWindow(ordered[0].window.start_ps, ordered[-1].window.stop_ps) != manifest.window):
        raise ValueError("Incomplete committed grid coverage")
    for key, parts in inventory.items():
        parts.sort(key=lambda part: part.frames.start)
        if [(p.frames, p.window) for p in parts] != [(p.frames, p.window) for p in ordered]:
            raise ValueError("Incomplete or duplicate committed role coverage")
        width = _row_dtype(streams[key].dtype, streams[key].intrinsic_axes).itemsize
        if any(p.decoded_bytes != width * (p.frames.stop - p.frames.start) for p in parts):
            raise ValueError("Invalid evidence stripe extent")
    if any(p.decoded_bytes != _GRID.itemsize * (p.frames.stop - p.frames.start) for p in ordered):
        raise ValueError("Invalid grid stripe extent")
    return streams, grid, inventory


def load_evidence_manifest(root: Path) -> EvidenceManifest:
    """Load typed metadata only. Data are admitted separately from metadata."""
    try:
        return _load_manifest(root)
    except (OSError, KeyError, TypeError, AttributeError) as exc:
        raise ValueError("Missing or invalid committed evidence manifest") from exc


def _load_manifest(root):
    data = json.loads((Path(root) / "manifest.json").read_text())
    binding = data["binding"]
    data["binding"] = EvidenceBinding(**{**binding, "key": MeasurementKey(**binding["key"]),
                                          "grouping_axes": tuple(binding["grouping_axes"])})
    data["replica"] = tuple(data["replica"])
    data["dependencies"] = tuple((MeasurementKey(**key), identity) for key, identity in data["dependencies"])
    for part in [data, *data["parts"]]:
        part["frames"], part["window"] = FrameRange(**part["frames"]), PhysicalWindow(**part["window"])
        if part.get("group") is not None:
            part["group"] = tuple(part["group"])
    data["parts"] = tuple(EvidencePart(**part) for part in data["parts"])
    data["streams"] = tuple(EvidenceStream(**{
        **item, "group": tuple(item["group"]),
        "intrinsic_axes": tuple(map(tuple, item["intrinsic_axes"])),
    }) for item in data["streams"])
    manifest = EvidenceManifest(**data)
    _inventory(manifest)
    return manifest


def _read_rows(root, part, dtype):
    path = (root / part.path).resolve()
    if (path.parent != root or not path.is_file() or path.stat().st_size != part.nbytes
            or file_digest(path) != part.sha256):
        raise ValueError(f"Missing or corrupt evidence receipt: {part.path}")
    n = part.frames.stop - part.frames.start
    if part.encoding == "npy":
        rows = np.load(path, mmap_mode="r", allow_pickle=False)
    else:
        import pyarrow as pa
        import pyarrow.parquet as pq

        with pq.ParquetFile(path, memory_map=True, pre_buffer=False) as reader:
            meta = reader.metadata
            if (meta.num_row_groups != 1 or meta.num_rows != n or meta.num_columns != 1
                    or meta.row_group(0).total_byte_size > part.decoded_bytes + 65536
                    or reader.schema_arrow.field(0).type != pa.binary(dtype.itemsize)):
                raise ValueError("Incompatible or oversized projected Parquet stripe")
            table = reader.read_row_group(0, columns=["rows"], use_threads=False)
            array = table.column(0).chunk(0)
            if array.null_count:
                raise ValueError("Unexpected null physical evidence row")
            rows = np.frombuffer(array.buffers()[1], dtype=dtype, count=n)
    if rows.dtype != dtype or rows.shape != (n,) or sha256(_bytes(rows)).hexdigest() != part.logical_sha256:
        raise ValueError("Incompatible logical evidence receipt")
    rows.flags.writeable = False
    return rows


def _read_grid(root, part):
    rows = _read_rows(root, part, _GRID)
    if (int(rows["ordinal"][0]) != part.frames.start or int(rows["ordinal"][-1]) != part.frames.stop - 1
            or PhysicalWindow(float(rows["time"][0]), float(rows["time"][-1])) != part.window):
        raise ValueError("Grid interval differs from receipt")
    return rows


def _batch(manifest, stream, grid, rows):
    state = rows["state"][:, None, ...]
    eligible = rows["eligible"][:, None, ...]
    mask = state != ObservationState.OBSERVED
    mask.flags.writeable = False
    values = np.ma.array(rows["value"][:, None, ...], mask=mask, copy=False)
    values.flags.writeable = False
    return EvidenceBatch(manifest.binding, FrameGrid(
        manifest.replica, grid["ordinal"], grid["source"], grid["time"], grid["valid"],
        manifest.source_id, manifest.coordinate_role, manifest.box_provenance, manifest.fit_reference_id,
    ), stream.role, stream.unit, (stream.group,), values, state, eligible,
        intrinsic_axes=stream.intrinsic_axes)


def _require_read_budget(part, grid, budget_bytes):
    # Allow for integrity streams, compressed pages, decoding, validation
    # masks, intrinsic-axis rows and the bounded returned lease together.
    needed = (_READ_OVERHEAD + 65536 + 6 * (part.decoded_bytes + grid.decoded_bytes)
              + part.nbytes + grid.nbytes)
    if needed > budget_bytes:
        raise ValueError(f"Evidence stripe exceeds read budget ({needed} bytes); smaller stored stripes required")


def iter_evidence(
    manifest: EvidenceManifest, root: Path, *, replica: ReplicaKey, key: MeasurementKey,
    window: PhysicalWindow, groups: tuple[GroupKey, ...], roles: tuple[EvidenceRole, ...],
    frames: FrameRange | None = None, budget_bytes: int, binding: EvidenceBinding | None = None,
) -> Iterator[EvidenceBatch]:
    """Decode only requested group/role stripes, with pre-decode admission.

    Returned batches borrow one grid and one role stripe. Finish with a lease
    before advancing, or explicitly copy within the caller's own budget.
    """
    streams, grid, inventory = _inventory(manifest)
    if (replica, key) != (manifest.replica, manifest.binding.key):
        raise ValueError("Incompatible saved replica or measurement key")
    if binding is not None and binding != manifest.binding:
        raise ValueError("Incompatible topology-bound evidence binding")
    if (type(budget_bytes) is not int or budget_bytes <= 0 or not groups or not roles
            or len(set(groups)) != len(groups) or len(set(roles)) != len(roles)):
        raise ValueError("Invalid evidence projection or byte budget")
    root = Path(root).resolve()
    if manifest != load_evidence_manifest(root):
        raise ValueError("Stale saved evidence manifest")
    definition = estimator_definition(key.estimator_id)
    wanted = {}
    for group in groups:
        for role in roles:
            selector = (role, group)
            if selector not in streams:
                raise ValueError("Unknown group or evidence role in projection")
            for part in inventory[selector]:
                if (part.window.start_ps > window.stop_ps or part.window.stop_ps < window.start_ps
                        or frames and (part.frames.start >= frames.stop or part.frames.stop <= frames.start)):
                    continue
                shared = grid[part.frames.start]
                _require_read_budget(part, shared, budget_bytes)
                wanted.setdefault(part.frames.start, []).append((selector, part))
    for start, selected in sorted(wanted.items()):
        whole_grid = _read_grid(root, grid[start])
        start = int(whole_grid["ordinal"][0])
        times = whole_grid["time"]
        lo, hi = np.searchsorted(times, window.start_ps), np.searchsorted(times, window.stop_ps, side="right")
        if frames:
            lo, hi = max(lo, frames.start - start), min(hi, frames.stop - start)
        if lo >= hi:
            continue
        for selector, part in selected:
            stream = streams[selector]
            rows = _read_rows(root, part, _row_dtype(stream.dtype, stream.intrinsic_axes))
            batch = _batch(manifest, stream, whole_grid, rows)
            validate_evidence_batch(batch, definition)
            yield _batch(manifest, stream, whole_grid[lo:hi], rows[lo:hi])
            del rows, batch


def verify_evidence(manifest: EvidenceManifest, root: Path, *, budget_bytes: int = 16 << 20) -> None:
    """Admit complete evidence with bounded, jointly validated aligned role stripes."""
    streams, grids, inventory = _inventory(manifest)
    root = Path(root).resolve()
    definition = estimator_definition(manifest.binding.key.estimator_id)
    if type(budget_bytes) is not int or budget_bytes <= 0:
        raise ValueError("Invalid evidence validation budget")
    grid_digest = sha256()
    stream_digests = {key: sha256() for key in inventory}
    sections = sorted((p.frames.start, key[1], key[0], p)
                      for key, parts in inventory.items() for p in parts)
    # Admit every group/stripe before opening any payload. Account for all
    # simultaneously held roles, decoder buffers, masks and shared grid.
    for (start, _), entries in groupby(sections, key=lambda entry: entry[:2]):
        shared = grids[start]
        parts = [entry[3] for entry in entries]
        needed = (_READ_OVERHEAD + 65536 * len(parts)
                  + 6 * (shared.decoded_bytes + sum(p.decoded_bytes for p in parts))
                  + shared.nbytes + sum(p.nbytes for p in parts))
        if needed > budget_bytes:
            raise ValueError("Aligned evidence stripe exceeds validation budget")
    previous_source = -1
    for start, entries in groupby(sections, key=lambda entry: entry[0]):
        grid = _read_grid(root, grids[start])
        if grid["source"][0] <= previous_source:
            raise ValueError("Out-of-order source indices across evidence stripes")
        previous_source = int(grid["source"][-1])
        grid_digest.update(_bytes(grid))
        for group, aligned in groupby(entries, key=lambda entry: entry[1]):
            batches = []
            for _, _, role, part in aligned:
                key = (role, group)
                stream = streams[key]
                rows = _read_rows(root, part, _row_dtype(stream.dtype, stream.intrinsic_axes))
                batch = _batch(manifest, stream, grid, rows)
                validate_evidence_batch(batch, definition)
                stream_digests[key].update(_bytes(rows))
                for previous in batches:
                    validate_related_evidence(previous, batch)
                batches.append(batch)
                del rows, batch
            del batches
            if 'previous' in locals():
                del previous
    if (grid_digest.hexdigest() != manifest.grid_sha256
            or any(digest.hexdigest() != streams[key].sha256 for key, digest in stream_digests.items())):
        raise ValueError("Inconsistent logical evidence manifest")


def convert_evidence(source: Path, destination: Path, request: EvidenceRequest, *,
                     encoding: str, budget_bytes: int) -> EvidenceManifest:
    """Re-encode verified logical rows into a new immutable generation."""
    manifest = load_evidence_manifest(source)
    batches = iter_evidence(
        manifest, source, replica=manifest.replica, key=request.key, window=manifest.window,
        groups=tuple(sorted({stream.group for stream in manifest.streams})),
        roles=tuple(sorted({stream.role for stream in manifest.streams})), budget_bytes=budget_bytes,
    )
    return write_evidence(
        destination, batches, request, encoding=encoding, dependencies=manifest.dependencies,
        expected_scientific_id=manifest.scientific_id,
    )
