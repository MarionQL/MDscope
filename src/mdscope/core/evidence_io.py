"""Immutable temporal evidence generations and projected, budgeted reads.

Each physical part holds one stream and one bounded ordinal stripe. Time is
stored separately once per generation. A generation is two files, whatever
its number of groups: ``manifest.json`` and one pack holding every part end
to end. A part's receipt gives its offset, size and digest, so a reader
fetches and verifies only the byte ranges of the parts it projects. Version 2
generations, which hold one file per part, are still read. Parquet and NPY
are explicit part encodings. No encoding is selected by default.

Publication validates each incoming batch once, checks cross-role support
with one digest per stripe and group, compares declared cross-role bounds
(``EvidenceRoleContract.at_most``) on that support, and round-trips each
encoded part in memory before writing it. It rereads bounded groups of
staged stripes for cross-role, population and physical exposure checks
(``_Bounds``).
Every reader still verifies physical and logical receipts before using
values.
"""
from __future__ import annotations

from dataclasses import asdict, replace
from hashlib import sha256
from io import DEFAULT_BUFFER_SIZE, BytesIO
from itertools import product
import json
from math import prod
import os
from pathlib import Path
import stat
from tempfile import TemporaryDirectory
from typing import TYPE_CHECKING
import weakref

import numpy as np

from ..contracts.measurements import MeasurementKey, cartesian_bin_measure, estimator_definition, radial_shell_volumes
from ..contracts.outputs import (
    EvidenceBatch, EvidenceBinding, EvidenceManifest, EvidencePart, EvidenceRole,
    EvidenceRequest, EvidenceStream, FrameGrid, FrameRange, GroupKey, ObservationState, PhysicalWindow,
    EVIDENCE_VERSION, ReplicaKey, density_profile_groups, displacement_groups, population_limits, valid_replica,
    validate_evidence_batch, validate_profile_group,
    validate_profile_streams,
)
from .persistence import atomic_json, ensure_dir, sync_directory
from .provenance import json_digest

if TYPE_CHECKING:
    from collections.abc import Callable, Iterable, Iterator


_GRID = np.dtype([("ordinal", "<i8"), ("source", "<i8"), ("time", "<f8"), ("valid", "?")])
_CODECS = {"npy": (None, None), "parquet-snappy": ("snappy", None),
           **{f"parquet-zstd-{level}": ("zstd", level) for level in (1, 3, 6)}}
# The one payload file of a generation.
PACK = "evidence.pack"
# The earlier layout, one file per part: read, never written.
_FILES_VERSION = 2
# What evidence rows, streams and grids mean. Packing (version 3) moved the
# encoded parts between files only, so a measurement keeps the scientific
# identity its version 2 generation has.
_LOGICAL_VERSION = 2
DEFAULT_MAX_PART_BYTES = 1 << 20
DEFAULT_ADMISSION_BYTES = 16 << 20
# Reader scratch beside the charged stripe bytes (verified payload and decoded rows). Two reads may coexist.
_READ_OVERHEAD = 2 << 20
# Parquet pages are capped at this size; the decoder may hold one per part.
_PAGE_BYTES = 65536


def _bytes(rows):
    return memoryview(rows).cast("B")


def _row_dtype(dtype, axes):
    value = np.dtype(dtype)
    if value.kind not in "biuf" or value.itemsize > 8:
        raise ValueError("Unsupported evidence value dtype")
    shape = tuple(map(len, axes))
    return np.dtype([("value", value.newbyteorder("<"), shape),
                     ("state", "u1", shape), ("eligible", "?", shape)])


def _manifest_data(manifest):
    data = asdict(manifest)
    for field in ("profile_population", "radial_population", "displacement_cohorts", "displacement_source_id"):
        if not data["binding"][field]:
            del data["binding"][field]
    for part in data["parts"]:
        if part["offset"] is None:  # a version 2 part is its own file
            del part["offset"]
    return data


def _ids(manifest):
    logical = _manifest_data(manifest)
    parts = logical.pop("parts")
    del logical["scientific_id"], logical["physical_id"]
    logical["version"] = _LOGICAL_VERSION
    scientific_id = json_digest(logical)
    return scientific_id, json_digest({"logical": scientific_id, "parts": parts})


def _encode(rows, encoding):
    if encoding == "npy":
        stream = BytesIO()
        np.save(stream, rows, allow_pickle=False)
        return stream.getbuffer()
    import pyarrow as pa
    import pyarrow.parquet as pq

    codec, level = _CODECS[encoding]
    # Fixed-width rows retain int64 precision and arbitrary intrinsic axes.
    # Each file is one bounded decoder stripe, with dictionary/page buffering disabled or capped.
    array = pa.Array.from_buffers(pa.binary(rows.dtype.itemsize), len(rows), [None, pa.py_buffer(_bytes(rows))])
    sink = pa.BufferOutputStream()
    pq.write_table(pa.table({"rows": array}), sink, compression=codec,
                   compression_level=level, use_dictionary=False, write_statistics=False,
                   row_group_size=len(rows), data_page_size=_PAGE_BYTES)
    return memoryview(sink.getvalue())


def _write_part(pack, parts, rows, grid, encoding, role=None, group=None):
    """Encode one stripe, prove it decodes to the logical receipt, then append it to the open ``pack``.

    The round trip reads the in-memory encoding of this stripe only, so a
    defective encoder cannot publish an undecodable immutable generation.
    The bytes are readable through the pack's path on return, and durable
    once the writer flushes the whole pack.
    """
    payload = _encode(rows, encoding)
    part = EvidencePart(
        PACK, encoding,
        FrameRange(int(grid["ordinal"][0]), int(grid["ordinal"][-1]) + 1),
        PhysicalWindow(float(grid["time"][0]), float(grid["time"][-1])),
        payload.nbytes, sha256(payload).hexdigest(), sha256(_bytes(rows)).hexdigest(), rows.nbytes, role, group,
        parts[-1].offset + parts[-1].nbytes if parts else 0,
    )
    _decode(payload, part, rows.dtype)
    pack.write(payload)
    pack.flush()
    parts.append(part)


def grid_sha256(grid: FrameGrid) -> str:
    """The ``grid_sha256`` a generation covering exactly ``grid`` records, however its stripes divide it."""
    return sha256(_bytes(_grid_rows(grid))).hexdigest()


def _grid_rows(grid):
    rows = np.empty(len(grid.ordinals), dtype=_GRID)
    rows["ordinal"], rows["source"], rows["time"], rows["valid"] = (
        grid.ordinals, grid.source_indices, grid.time_ps, grid.valid,
    )
    return rows


def _sparse_cells(batch):
    """Each group's sparse cells, as ``(order, bounds)``: group ``g`` owns ``order[bounds[g]:bounds[g + 1]]``.

    One stable sort by group per batch, so laying out every group of a sparse
    batch is linear in its cells instead of rescanning all cells per group.
    """
    if batch.sparse_indices is None:
        return None
    order = np.argsort(batch.sparse_indices[:, 1], kind="stable")
    return order, np.searchsorted(batch.sparse_indices[order, 1], np.arange(len(batch.groups) + 1))


def _group_rows(batch, group_index, cells):
    """One group's rows of ``batch``; ``cells`` is ``_sparse_cells(batch)`` for a sparse batch."""
    rows = np.zeros(len(batch.grid.ordinals), dtype=_row_dtype(batch.values.dtype, batch.intrinsic_axes))
    rows["state"], rows["eligible"] = batch.state[:, group_index], batch.eligible[:, group_index]
    if batch.sparse_indices is None:
        np.copyto(rows["value"], batch.values[:, group_index], where=rows["state"] == ObservationState.OBSERVED)
    else:
        order, bounds = cells
        loc = order[bounds[group_index]:bounds[group_index + 1]]
        sparse = batch.sparse_indices[loc]
        rows["value"][tuple(sparse[:, [0, *range(2, sparse.shape[1])]].T)] = batch.values[loc]
    return rows


def _frame_metadata(grid):
    return (grid.replica, grid.source_id, grid.coordinate_role, grid.box_provenance, grid.fit_reference_id)


def _support(rows, axes):
    """Digest one group stripe's support: intrinsic axes, state and eligibility.

    Every currently declared role contract is aligned with the other roles of
    its estimator (see ``EstimatorDefinition.evidence_role``); equal digests on
    a shared grid stripe prove equal support without holding several role
    payloads. A future compound contract with different supports is the one
    place that would relax ``_require_aligned``.
    """
    digest = sha256(json.dumps(axes, allow_nan=False).encode())
    digest.update(rows["state"].tobytes())
    digest.update(rows["eligible"].tobytes())
    return digest.digest()


def _require_displacement_grid(supports, start, rows, axes):
    """All populated cohorts share one native-frame continuity on the source grid: the same linked rows."""
    if axes[0] == ("absent",):
        return
    observed = rows["state"][:, 0, 0] == ObservationState.OBSERVED
    linked = np.where(observed, rows["value"][:, 0, 2], -1.)
    digest = sha256(linked.tobytes()).digest()
    if supports.setdefault((start, ()), digest) != digest:
        raise ValueError("Displacement cohorts disagree on their native-frame continuity")


def _require_aligned(supports, start, group, support):
    if supports.setdefault((start, group), support) != support:
        raise ValueError("Contradictory aligned evidence support")


# Float bounds allow this many units in the last place of the bounding value:
# a sum of per-target fractions, each at most one, may round just above its
# integer population. A contradiction is refused, never clipped.
_BOUND_ULPS = 1024


class _Bounds:
    """Cross-role and disjoint-leaflet bounds declared by the role contracts.

    No validation payload is retained. A bounded or bounding role stripe that
    arrives before its partner leaves only its committed or staged part
    receipt; when the partner arrives on the same group and grid stripe,
    ``load`` rereads that one stripe (receipt-verified) and the pair is
    compared on their aligned observed cells. Aligned support
    (``_require_aligned``) guarantees the cells correspond. Comparison
    therefore holds at most the arriving stripe and one reread stripe, each
    within the writer's ``max_part_bytes``, however many groups a role-major
    batch carries. The receipts held never span grid stripes: a stripe's
    bounded roles must all arrive before the next stripe's, as every producer
    and ``iter_evidence`` deliver them. Each arrival costs constant work.
    """

    def __init__(self, definition, load):
        roles = definition.required_evidence_roles
        self.pairs = tuple((role, bound) for role in roles
                           if (bound := definition.evidence_role(role).at_most) in roles)
        self.scale = {(role, bound): definition.evidence_role(role).bound_scale for role, bound in self.pairs}
        self.roles = {role for pair in self.pairs for role in pair}
        self.partners = {role: tuple(pair for pair in self.pairs if role in pair) for role in self.roles}
        self.partitions = tuple((role, contract.partition, contract.population) for role in roles
                                if (contract := definition.evidence_role(role)).partition)
        self.load, self.start, self.groups = load, None, {}
        self.profile = definition.id if definition.family == "distributions" else None

    def add(self, start, group, role, rows, part):
        if role not in self.roles:
            return
        if start != self.start:
            if self.groups:
                raise ValueError("Bounded evidence roles of one grid stripe must all arrive before the next stripe")
            self.start = start
        seen, held = self.groups.setdefault(group, (set(), {}))
        for lower, upper in self.partners[role]:
            other = upper if role == lower else lower
            if other in seen:
                stored = self.load(*held[other])
                _require_bound(*((rows, stored) if role == lower else (stored, rows)), lower, upper,
                               self.scale[lower, upper])
                del stored
        seen.add(role)
        held[role] = (part, rows.dtype)
        for name in [name for name in held if all(a in seen and b in seen for a, b in self.partners[name])]:
            del held[name]
        if len(seen) == len(self.roles):
            del self.groups[group]


    def check_profiles(self, binding, streams, grids, inventory, budget_bytes):
        """Check physical profile totals and matched roles from bounded receipt stripes."""
        if self.profile is None:
            return
        radial = self.profile == "rdf"
        roles = (("radial_pair_count", "radial_expected_pairs", "radial_target_count", "radial_reference_density",
                  "radial_reference_count", "radial_reference_volume") if radial else
                 ("bin_weight", "bin_measure", "bin_cross_section") if self.profile == "density_1d" else
                 ("bin_weight", "bin_measure"))
        expected_axes = next(iter(streams.values())).intrinsic_axes
        if not radial and len({spec.unit for spec in streams.values() if spec.role == roles[0]}) != 1:
            raise ValueError("Density groups disagree on weight units")
        for role, group in streams:
            if role != roles[0]:
                continue
            selectors = tuple((name, group) for name in roles)
            specs = tuple(streams[key] for key in selectors)
            dtypes = tuple(_row_dtype(spec.dtype, spec.intrinsic_axes) for spec in specs)
            limit = validate_profile_group(binding, group)
            grid_axes = specs[0].intrinsic_axes
            if any(spec.intrinsic_axes != expected_axes for spec in specs):
                raise ValueError("Distribution roles or groups disagree on physical bin axes")
            edges = tuple(_profile_edges(axis) for axis in grid_axes)
            measure = radial_shell_volumes(edges[0]) if radial else cartesian_bin_measure(edges)
            other = None
            if not radial and binding.grouping_axes[-1] == "leaflet" and group[-1] == "lower":
                other = (role, (group[0], "upper"))
                if other in streams and (streams[other].intrinsic_axes != grid_axes or streams[other].unit != specs[0].unit):
                    raise ValueError("Density leaflets disagree on physical bin axes or weight units")
            mate = inventory[other] if other in streams else None
            mate_dtype = _row_dtype(streams[other].dtype, grid_axes) if mate is not None else None
            for i, parts in enumerate(zip(*(inventory[key] for key in selectors), strict=True)):
                leases = (*parts, mate[i]) if mate is not None else parts
                _require_budget(grids[parts[0].frames.start], leases, budget_bytes, "Matched distribution stripe")
                rows = tuple(self.load(part, dtype) for part, dtype in zip(parts, dtypes, strict=True))
                if radial:
                    _require_radial_profile(rows, measure, limit, group[0])
                else:
                    other_rows = self.load(mate[i], mate_dtype) if mate is not None else None
                    _require_cartesian_profile(rows, measure, limit, specs[0].unit, other_rows)
                    del other_rows
                del rows
        if self.profile == "density_1d":
            self._check_cross_sections(streams, grids, inventory, budget_bytes)

    def _check_cross_sections(self, streams, grids, inventory, budget_bytes):
        """Compare the physical cross-section of all supported groups in each frame."""
        selectors = [key for key in streams if key[0] == "bin_cross_section"]
        if len(selectors) <= 1:
            return
        row_types = [_row_dtype(streams[key].dtype, streams[key].intrinsic_axes) for key in selectors]
        for parts in zip(*(inventory[key] for key in selectors), strict=True):
            grid = grids[parts[0].frames.start]
            reference_bytes = 8 * (grid.frames.stop - grid.frames.start)
            _require_budget(grid, (parts[0],), budget_bytes - reference_bytes, "Density cross-section stripe")
            reference = np.full(grid.frames.stop - grid.frames.start, np.nan)
            for part, dtype in zip(parts, row_types, strict=True):
                _require_budget(grid, (part,), budget_bytes - reference_bytes, "Density cross-section stripe")
                rows = self.load(part, dtype)
                _merge_cross_sections(reference, rows)
                del rows

    def check_partitions(self, binding, streams, grids, inventory, budget_bytes):
        """Compare disjoint leaflets using the same staged or committed stripe receipts."""
        for role, partition, population in self.partitions:
            for selector, stream in streams.items():
                if stream.role != role:
                    continue
                group = stream.group
                other = _partition_partner(binding, role, partition, group)
                if other is None or other not in streams:
                    # Each leaflet pair is checked once, from its lower leaflet; a one-leaflet projection
                    # already passed its individual population bound.
                    continue

                limit, = population_limits(binding, population, (group,))
                first_dtype = _row_dtype(stream.dtype, stream.intrinsic_axes)
                second = streams[other]
                second_dtype = _row_dtype(second.dtype, second.intrinsic_axes)
                # Inventory has verified identical grid coverage for every stream.
                for left, right in zip(inventory[selector], inventory[other], strict=True):
                    _require_budget(grids[left.frames.start], (left, right), budget_bytes,
                                    "Disjoint leaflet evidence stripe")
                    _require_partition(self.load(left, first_dtype), self.load(right, second_dtype),
                                       role, other[0], limit)


def _merge_cross_sections(reference, rows):
    """Fill ``reference`` with each frame's observed cross-section; refuse one that differs from it."""
    for i, row in enumerate(rows):
        observed = row["state"] == ObservationState.OBSERVED
        if not observed.any():
            continue
        area = row["value"][np.argmax(observed)]
        if np.isfinite(reference[i]) and reference[i] != area:
            raise ValueError("Density cross-section differs across groups of the same frame")
        reference[i] = area


def _partition_partner(binding, role, partition, group):
    """The stream a group is compared with, or ``None`` for an upper leaflet (its pair is checked once)."""
    if partition != "leaflet":
        return (partition, group)
    i = binding.grouping_axes.index("leaflet")
    if group[i] != "lower":
        return None
    return (role, group[:i] + ("upper",) + group[i + 1:])


def _profile_edges(axis):
    """Decode the ordered saved bins after canonical axis validation."""
    edges = np.empty(len(axis) + 1)
    for i, label in enumerate(axis):
        left, right = label.split(":")
        edges[i] = float.fromhex(left)
    edges[-1] = float.fromhex(right)
    return edges


def _scalar_role(row, observed, role):
    values = row["value"][observed]
    first = values[0].item()
    if np.any(values != first):
        raise ValueError(f"Repeated {role} disagrees across supported bins")
    return first


def _require_radial_profile(rows, shell, population, reference):
    targets, partners, overlap = population
    maximum = targets * partners - overlap
    for count, expected, target, density, census, volume in zip(*rows, strict=True):
        observed = count["state"] == ObservationState.OBSERVED
        if not observed.any():
            continue
        if not partners or sum(map(int, count["value"][observed])) > maximum:
            raise ValueError("Radial pair counts exceed the bound ordered non-self population")
        if _scalar_role(target, observed, "radial target count") != targets:
            raise ValueError("Radial target count disagrees with the bound target selection")
        reference_count = _scalar_role(census, observed, "radial reference count")
        rho = _scalar_role(density, observed, "radial reference density")
        reference_volume = _scalar_role(volume, observed, "radial reference volume")
        if reference_count > partners or reference == "bulk" and reference_count != partners:
            raise ValueError("Radial reference count disagrees with the bound partner population")
        total = reference_count * targets - overlap
        if not np.isclose(rho * reference_volume * targets, total, rtol=1e-12, atol=0):
            raise ValueError("Radial reference density contradicts its reference volume or eligible count")
        if not np.allclose(expected["value"][observed], shell[observed] * (rho * targets), rtol=1e-12, atol=0):
            raise ValueError("Radial exposure contradicts its shell, reference density or target population")


def _require_cartesian_profile(rows, measure, population, unit, other):
    size, mass = population
    limit = size if unit == "sites" else mass
    # Summation order can differ between the binding census and the histogram.
    slack = 0 if unit == "sites" else np.finfo(float).eps * max(size, 16) * 4 * mass
    for index, (weight, exposure, *area) in enumerate(zip(*rows, strict=True)):
        observed = weight["state"] == ObservationState.OBSERVED
        if observed.any():
            if not size:
                raise ValueError("Observed bins for an absent density population")
            cross_section = _scalar_role(area[0], observed, "density cross-section") if area else 1.
            if not np.allclose(exposure["value"][observed], measure[observed] * cross_section, rtol=1e-12, atol=0):
                raise ValueError("Cartesian bin measure contradicts its full physical bin or cross-section")
        subtotal = float(np.sum(weight["value"], where=observed))
        if subtotal > limit + slack:
            raise ValueError("Density bin weights exceed the bound selected population")
        if other is not None:
            opposite = other[index]
            subtotal += float(np.sum(opposite["value"], where=opposite["state"] == ObservationState.OBSERVED))
            if subtotal > limit + slack:
                raise ValueError("Density weights across disjoint leaflets exceed the bound selected population")


def _require_partition(first, second, role, other, limit):
    # Either unavailable contribution leaves only the observed count, which
    # has already passed its own bound. Use exact integers even for uint64.
    observed = (first["state"] == ObservationState.OBSERVED) & (second["state"] == ObservationState.OBSERVED)
    left, right = first["value"][observed], second["value"][observed]
    if limit <= np.iinfo(np.uint64).max:
        exceeds = np.any(right.astype(np.uint64) > limit - left.astype(np.uint64))
    else:
        exceeds = any(int(a) + int(b) > limit for a, b in zip(left, right))
    if exceeds:
        raise ValueError(f"Contradictory evidence: combined {role} and {other} across leaflets "
                         "exceed their bound eligible population")


def _require_bound(lower, upper, lower_role, upper_role, scale=None):
    """``value ≤ bound`` on the aligned observed cells, or ``lo·bound ≤ value ≤ hi·bound`` with ``scale``."""
    observed = lower["state"] == ObservationState.OBSERVED
    low, high = lower["value"][observed], upper["value"][observed]
    kinds = {low.dtype.kind, high.dtype.kind}
    if scale is None:
        if "f" in kinds:
            eps = max(np.finfo(a.dtype).eps for a in (low, high) if a.dtype.kind == "f")
            exceeds = low > high + _BOUND_ULPS * eps * np.abs(high)
        else:
            exceeds = low > high
    else:
        eps = max((np.finfo(a.dtype).eps for a in (low, high) if a.dtype.kind == "f"), default=0.)
        bound = high.astype(np.float64)
        slack = _BOUND_ULPS * eps * np.abs(bound) * max(abs(scale[0]), abs(scale[1]))
        exceeds = (low > scale[1] * bound + slack) | (low < scale[0] * bound - slack)
    if np.any(exceeds):
        where = "exceeds" if scale is None else "lies outside the bound of"
        raise ValueError(f"Contradictory evidence: {lower_role} {where} {upper_role} "
                         f"in {int(np.count_nonzero(exceeds))} observed cells")


def _write_batches(root, pack, batches, request, definition, encoding, max_part_bytes):
    """Append every batch's grid and group rows to ``pack``, the open pack file of ``root``.

    Returns the first binding and frame metadata, the parts, the grid parts by
    start ordinal, the streams' digests and coverage, the partition bounds and
    the grid digest.
    """
    parts, grids, streams, supports = [], {}, {}, {}
    bounds = _Bounds(definition, lambda part, dtype: _read_rows(root, part, dtype))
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
        last_source = _admit_grid(pack, parts, grids, grid, last_source, encoding, grid_digest)
        cells = _sparse_cells(batch)
        for group_index, group in enumerate(batch.groups):
            stream = (batch.role, group)
            schema = (batch.unit, batch.values.dtype.newbyteorder("<").str, batch.intrinsic_axes)
            digest, old_schema, stop = streams.get(stream, (sha256(), schema, next(iter(grids))))
            if schema != old_schema or start != stop:
                raise ValueError("Incompatible stream schema or repeated/missing ordinal coverage")
            rows = _group_rows(batch, group_index, cells)
            _require_aligned(supports, start, group, _support(rows, batch.intrinsic_axes))
            if definition.family == "displacement":
                _require_displacement_grid(supports, start, rows, batch.intrinsic_axes)
            _write_part(pack, parts, rows, grid, encoding, *stream)
            bounds.add(start, group, batch.role, rows, parts[-1])
            digest.update(_bytes(rows))
            streams[stream] = (digest, schema, start + size)
    if first is None:
        raise ValueError("Cannot publish empty evidence")
    return first, parts, grids, streams, bounds, grid_digest


def _admit_grid(pack, parts, grids, grid, last_source, encoding, grid_digest):
    """Write a stripe's grid the first time its start ordinal is seen; the last source index written.

    A repeated start ordinal must carry the identical grid.
    """
    start = int(grid["ordinal"][0])
    if start in grids:
        if grids[start].logical_sha256 != sha256(_bytes(grid)).hexdigest():
            raise ValueError("Inconsistent shared ordinal/time grid")
        return last_source
    if grids and start != grids[next(reversed(grids))].frames.stop:
        raise ValueError("Noncontiguous evidence grid")
    if int(grid["source"][0]) <= last_source:
        raise ValueError("Out-of-order source indices across evidence stripes")
    _write_part(pack, parts, grid, grid, encoding)
    grids[start] = parts[-1]
    grid_digest.update(_bytes(grid))
    return int(grid["source"][-1])


def write_evidence(
    destination: Path, batches: Iterable[EvidenceBatch], request: EvidenceRequest, *,
    encoding: str, dependencies: tuple[tuple[MeasurementKey, str], ...] = (),
    max_part_bytes: int = DEFAULT_MAX_PART_BYTES, expected_scientific_id: str | None = None,
    admission_budget_bytes: int = DEFAULT_ADMISSION_BYTES,
    expected_grid_sha256: str | None = None,
) -> EvidenceManifest:
    """Publish a complete new generation in one same-filesystem rename.

    A caller retains its checkpoint and previous generations until its own
    transaction accepts the new receipt. This writer never replaces results.
    Incoming grids must arrive in ordinal order per stream, with aligned stripes.
    Publication is refused unless ``verify_evidence`` could admit the result
    under ``admission_budget_bytes`` (see ``_admission_plan``); that check uses
    receipts only. Profile and displacement manifests must also fit the saved reload budget.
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
        root = (Path(staging) / "generation").resolve()
        root.mkdir()
        with open(root / PACK, "xb") as pack:
            first, parts, grids, streams, bounds, grid_digest = _write_batches(
                root, pack, batches, request, definition, encoding, max_part_bytes)
            os.fsync(pack.fileno())
        initial, last = next(iter(grids.values())), grids[next(reversed(grids))]
        manifest = EvidenceManifest(
            EVIDENCE_VERSION, True, first[0], first[1][0], FrameRange(initial.frames.start, last.frames.stop),
            PhysicalWindow(initial.window.start_ps, last.window.stop_ps), *first[1][1:],
            dependencies, grid_digest.hexdigest(),
            tuple(EvidenceStream(role, group, *schema, digest.hexdigest())
                  for (role, group), (digest, schema, _) in sorted(streams.items())),
            tuple(parts), "", "",
        )
        admission_budget = DEFAULT_ADMISSION_BYTES if admission_budget_bytes is None else admission_budget_bytes
        payload_budget = _budget_after_metadata(admission_budget, profile_metadata_bytes(manifest, validation=True))
        manifest = replace(manifest, **dict(zip(("scientific_id", "physical_id"), _ids(manifest))))
        validate_profile_streams(request, manifest.streams, budget_bytes=payload_budget)
        admitted, byte_budget = _admission_plan(manifest, admission_budget)
        bounds.check_partitions(manifest.binding, *admitted, byte_budget)
        bounds.check_profiles(manifest.binding, *admitted, byte_budget)
        if expected_grid_sha256 is not None and manifest.grid_sha256 != expected_grid_sha256:
            raise ValueError("Evidence frame grid differs from the admitted ready sibling")
        if expected_scientific_id is not None and manifest.scientific_id != expected_scientific_id:
            raise ValueError("Lossless conversion changed scientific evidence identity")
        atomic_json(root / "manifest.json", _manifest_data(manifest))
        if definition.family in {"distributions", "displacement"}:
            # Planning reloads the persisted manifest while retaining one typed copy.
            _budget_after_metadata(
                admission_budget, profile_manifest_read_bytes(root) + profile_metadata_bytes(manifest),
            )
        # A competing successful writer has a nonempty destination; rename fails
        # rather than replacing that generation.
        root.rename(destination)
        sync_directory(destination.parent)
    return manifest


def _is_digest(value):
    return isinstance(value, str) and len(value) == 64 and all(c in "0123456789abcdef" for c in value)


def _check_layout(manifest):
    """Every part has its own bytes: consecutive ranges of the pack, or one file each in version 2."""
    if manifest.version == _FILES_VERSION:
        paths = {part.path for part in manifest.parts}
        if (len(paths) != len(manifest.parts) or any(part.offset is not None for part in manifest.parts)
                or any(Path(path).name != path or path in {"", ".", ".."} for path in paths)):
            raise ValueError("Invalid evidence part receipt")
        return
    end = 0
    for part in manifest.parts:
        if part.path != PACK or type(part.offset) is not int or part.offset != end:
            raise ValueError("Invalid evidence part receipt")
        end += part.nbytes


def _check_pack(manifest, root):
    """Refuse a pack holding fewer or more bytes than its manifest's parts, without reading it."""
    if manifest.version == _FILES_VERSION:
        return
    try:
        size = os.lstat(root / PACK).st_size
    except OSError as exc:
        raise ValueError(f"Missing or corrupt evidence receipt: {PACK}") from exc
    if size != manifest.parts[-1].offset + manifest.parts[-1].nbytes:
        raise ValueError(f"Missing or corrupt evidence receipt: {PACK} has {size} bytes, not those its manifest lists")


def _inventory(manifest):
    if manifest.version not in (_FILES_VERSION, EVIDENCE_VERSION) or manifest.complete is not True:
        raise ValueError(f"Unsupported or incomplete evidence manifest (this version reads versions {_FILES_VERSION} "
                         f"and {EVIDENCE_VERSION}; write a new output generation)")
    if not valid_replica(manifest.replica):
        raise ValueError("Invalid replica identity in the evidence manifest")
    if _ids(manifest) != (manifest.scientific_id, manifest.physical_id):
        raise ValueError("Stale evidence manifest receipt")
    definition = estimator_definition(manifest.binding.key.estimator_id)
    if definition.coordinate_role != manifest.coordinate_role:
        raise ValueError("Incompatible evidence coordinate role")
    streams = {(stream.role, stream.group): stream for stream in manifest.streams}
    roles = set(definition.required_evidence_roles)
    groups = {group for _, group in streams}
    if definition.family == "distributions" and definition.id != "rdf":
        expected = density_profile_groups(manifest.binding)
        if missing := expected - groups:
            raise ValueError(f"Missing required density groups: {sorted(missing)}")
        if extra := groups - expected:
            raise ValueError(f"Unknown density groups: {sorted(extra)}")
    if definition.family == "displacement" and groups != displacement_groups(manifest.binding).keys():
        raise ValueError("Missing or unknown required displacement cohort groups")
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
    grid = {}
    inventory = {key: [] for key in streams}
    for part in manifest.parts:
        if (part.encoding not in _CODECS or part.nbytes <= 0
                or not _is_digest(part.sha256) or not _is_digest(part.logical_sha256)):
            raise ValueError("Invalid evidence part receipt")
        if part.role is None:
            if part.group is not None or part.frames.start in grid:
                raise ValueError("Duplicate or malformed grid stripe")
            grid[part.frames.start] = part
        else:
            key = (part.role, part.group)
            if key not in inventory:
                raise ValueError("Undeclared role/group evidence stripe")
            inventory[key].append(part)
    _check_layout(manifest)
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


def _stripe_bytes(grid, parts):
    # Allow for integrity streams, compressed pages, decoding, validation
    # masks, intrinsic-axis rows and bounded returned leases together.
    return (_READ_OVERHEAD + _PAGE_BYTES * len(parts)
            + 6 * (grid.decoded_bytes + sum(p.decoded_bytes for p in parts))
            + grid.nbytes + sum(p.nbytes for p in parts))


def projected_read_bytes(manifest, root):
    """Largest single role and grid read, including the preceding manifest reload."""
    grid = {p.frames.start: p for p in manifest.parts if p.role is None}
    stripe = max((_stripe_bytes(grid[p.frames.start], (p,)) for p in manifest.parts if p.role is not None),
                 default=0)
    key = manifest.binding.key
    if estimator_definition(key.estimator_id).family in {"distributions", "displacement"}:
        stripe += profile_metadata_bytes(manifest) + profile_manifest_read_bytes(root)
    return max(stripe, manifest_decode_bytes(root, key))


def _require_budget(grid, parts, budget_bytes, scope):
    needed = _stripe_bytes(grid, parts)
    if needed > budget_bytes:
        raise ValueError(f"{scope} exceeds byte budget: needs {needed} bytes, budget {budget_bytes}. "
                         "Run with more memory or rewrite with smaller stripes (write_evidence max_part_bytes)")


def manifest_read_bytes(root, *, bytes_per_file_byte, kind=""):
    """Preflight a committed manifest's decoded JSON, receipts and scratch from its file size.

    Nothing is decoded: the charge is a fixed part plus ``bytes_per_file_byte``
    for every byte of ``manifest.json``.
    """
    try:
        return 16_384 + bytes_per_file_byte * (Path(root) / "manifest.json").stat().st_size
    except OSError as exc:
        raise ValueError(f"Missing committed {kind}evidence manifest") from exc


MANIFEST_BYTES_PER_FILE_BYTE = 5
MANIFEST_RELOAD_BYTES_PER_FILE_BYTE = 10


def manifest_retained_bytes(root):
    """Conservative charge for a retained manifest or its binding/inventory projection."""
    return manifest_read_bytes(root, bytes_per_file_byte=MANIFEST_BYTES_PER_FILE_BYTE)


def binding_retained_bytes(binding):
    """Charge for one retained binding, the projection of its manifest a saved source keeps.

    Charged like the manifest bytes it is decoded from (``MANIFEST_BYTES_PER_FILE_BYTE``
    per byte of its JSON), so a wide population or cohort costs what it holds.
    """
    return 4096 + MANIFEST_BYTES_PER_FILE_BYTE * len(json.dumps(asdict(binding), separators=(",", ":")))


def manifest_decode_bytes(root, key):
    """Transient allowance for a whole manifest decode, including any intrinsic axes."""
    if estimator_definition(key.estimator_id).family in {"distributions", "displacement"}:
        return profile_manifest_read_bytes(root) + 1  # profile admission requires positive headroom
    return manifest_read_bytes(root, bytes_per_file_byte=MANIFEST_RELOAD_BYTES_PER_FILE_BYTE)


def profile_manifest_read_bytes(root):
    """Preflight the decoded JSON, immutable receipts and digest scratch from file size."""
    return manifest_read_bytes(root, bytes_per_file_byte=24, kind="profile ")


def profile_metadata_bytes(manifest, *, validation=False):
    """Charge logical metadata and one physical grid before constructing inventory or axes."""
    if estimator_definition(manifest.binding.key.estimator_id).family not in {"distributions", "displacement"}:
        return 0
    axes = sum(512 + sum(96 + 8 * (len(label) if isinstance(label, str) else 8)
                           for axis in stream.intrinsic_axes for label in axis)
               for stream in manifest.streams)
    grid = (max((prod(map(len, stream.intrinsic_axes)) for stream in manifest.streams), default=0)
            if validation else 0)
    cohorts = sum(256 + 48 * len(atoms) for _, atoms in manifest.binding.displacement_cohorts)
    return 16_384 + 768 * len(manifest.parts) + axes + 32 * grid + cohorts


def _budget_after_metadata(budget_bytes, charge):
    if type(budget_bytes) is not int or budget_bytes <= 0:
        raise ValueError("Invalid evidence byte budget")
    if charge and charge >= budget_bytes:
        raise ValueError(f"Evidence grid metadata exceeds byte budget: needs {charge} bytes "
                         f"before opening evidence, budget {budget_bytes}. Run with more memory or use fewer bins")
    return budget_bytes - charge


def _admission_plan(manifest, budget_bytes):
    """Check receipts and the admission budget before any payload opens.

    Check the combined roles of one group on one grid stripe, such as APL
    area with its count. ``_Bounds.check_partitions`` additionally checks the
    budget of each disjoint-leaflet pair before rereading its two stripes.
    """
    if budget_bytes is None:
        budget_bytes = DEFAULT_ADMISSION_BYTES
    if type(budget_bytes) is not int or budget_bytes <= 0:
        raise ValueError("Invalid evidence admission budget")
    budget_bytes = _budget_after_metadata(budget_bytes, profile_metadata_bytes(manifest, validation=True))
    streams, grids, inventory = _inventory(manifest)
    aligned = {}
    for (_, group), parts in inventory.items():
        for part in parts:
            aligned.setdefault((part.frames.start, group), []).append(part)
    for (start, _), parts in aligned.items():
        _require_budget(grids[start], parts, budget_bytes, "Aligned evidence stripe")
    return (streams, grids, inventory), budget_bytes


def load_evidence_manifest(
    root: Path, *, key: MeasurementKey | None = None, budget_bytes: int | None = None,
    retained: Iterable[EvidenceManifest] = (),
) -> EvidenceManifest:
    """Load typed receipts and their inventory.

    An expected distribution key enables preflight before JSON decoding.
    Charge already retained profile manifests against the same caller budget.
    """
    if key is not None and estimator_definition(key.estimator_id).family in {"distributions", "displacement"}:
        budget = DEFAULT_ADMISSION_BYTES if budget_bytes is None else budget_bytes
        charge = profile_manifest_read_bytes(root) + sum(profile_metadata_bytes(m) for m in retained)
        _budget_after_metadata(budget, charge)
    try:
        return _load_manifest(root)
    except (OSError, KeyError, TypeError, AttributeError) as exc:
        raise ValueError("Missing or invalid committed evidence manifest") from exc


def _load_manifest(root):
    data = json.loads((Path(root) / "manifest.json").read_text())
    binding = data["binding"]
    for name in ("marker_population", "eligible_population", "profile_population"):
        if name in binding:
            binding[name] = tuple(map(tuple, binding[name]))
    if "displacement_cohorts" in binding:
        binding["displacement_cohorts"] = tuple((tuple(group), tuple(atoms))
                                                 for group, atoms in binding["displacement_cohorts"])
    if "radial_population" in binding:
        binding["radial_population"] = tuple(binding["radial_population"])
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
    """Read one stripe's bytes once, verify their size and digest, and decode exactly those bytes.

    Only the stripe's own range of the pack is read, so reading a group costs
    its own bytes however many groups the generation holds. A version 2 part
    is a whole file and must end where its receipt says. ``_inventory`` admits
    only plain file names, and a symbolic link in the generation is refused
    rather than followed.
    """
    offset, size = (0, part.nbytes + 1) if part.offset is None else (part.offset, part.nbytes)
    try:
        fd = os.open(root / part.path, os.O_RDONLY | getattr(os, "O_NOFOLLOW", 0))
    except OSError as exc:
        raise ValueError(f"Missing or corrupt evidence receipt: {part.path}") from exc
    # A buffer no larger than the stripe: the default one would also fetch its neighbours in the pack.
    with os.fdopen(fd, "rb", buffering=max(2, min(size, DEFAULT_BUFFER_SIZE))) as handle:
        handle.seek(offset)
        payload = handle.read(size) if stat.S_ISREG(os.fstat(fd).st_mode) else b""
    if len(payload) != part.nbytes or sha256(payload).hexdigest() != part.sha256:
        raise ValueError(f"Missing or corrupt evidence receipt: {part.path}")
    return _decode(payload, part, dtype)


def _decode(source, part, dtype):
    """Decode one stripe from its verified in-memory encoding."""
    n = part.frames.stop - part.frames.start
    if part.encoding == "npy":
        rows = np.load(BytesIO(source), allow_pickle=False)
    else:
        import pyarrow as pa
        import pyarrow.parquet as pq

        with pq.ParquetFile(pa.BufferReader(source), pre_buffer=False) as reader:
            meta = reader.metadata
            if (meta.num_row_groups != 1 or meta.num_rows != n or meta.num_columns != 1
                    or meta.row_group(0).total_byte_size > part.decoded_bytes + _PAGE_BYTES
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


def _layout(batch):
    """Digest of what a batch's rows mean: measurement, role, unit, groups, intrinsic axes and row dtype."""
    dtype = _row_dtype(batch.values.dtype, batch.intrinsic_axes)
    return sha256(repr((batch.binding.key, batch.role, batch.unit, batch.groups, batch.intrinsic_axes,
                        dtype.descr)).encode()).hexdigest()


def stage_rows(root: Path, batches: Iterable[EvidenceBatch]) -> None:
    """Write one flush of a measurement's batches as transient rows for ``chunk_batches``.

    The flush's frame grid and, per batch, one group-major row array (one
    row per group over the flush's frames) are written group by group, so
    staging holds one group's rows beyond the batches themselves. Staged
    rows are scratch of the process that wrote them, never evidence: they
    are read back only by that process, at the end of the same chunk, and
    are discarded after an interruption, so they carry no manifest, digest
    or receipt.
    """
    root = ensure_dir(Path(root))
    layout = []
    for index, batch in enumerate(batches):
        if not index:
            np.save(root / "grid.npy", _grid_rows(batch.grid))
        dtype = _row_dtype(batch.values.dtype, batch.intrinsic_axes)
        rows = np.lib.format.open_memmap(root / f"rows-{index:06d}.npy", mode="w+", dtype=dtype,
                                         shape=(len(batch.groups), len(batch.grid.ordinals)))
        cells = _sparse_cells(batch)
        for group in range(len(batch.groups)):
            rows[group] = _group_rows(batch, group, cells)
        rows.flush()
        del rows
        layout.append(_layout(batch))
    (root / "layout.json").write_text(json.dumps(layout))


def chunk_batches(staged: Iterable[Path], batches: Iterable[EvidenceBatch]) -> Iterator[EvidenceBatch]:
    """One batch per role and group over consecutive staged flushes followed by ``batches``.

    Each staged flush was written (``stage_rows``) from an earlier flush of
    the producer that flushed ``batches``, over the frames just before the
    next; ``batches`` hold the last frames. Every yielded batch covers all of
    these frames for one role and group, in the order of ``batches`` and
    their groups, so ``write_evidence`` lays the result out exactly as it
    lays out one flush of all the frames. Staged rows are memory-mapped and
    read one group at a time; only the shared grid rows are held throughout.
    """
    generations = []
    for root in staged:
        root = Path(root)
        generations.append((root, json.loads((root / "layout.json").read_text()), np.load(root / "grid.npy")))
    definition, count = None, 0
    for index, batch in enumerate(batches):
        definition = definition or estimator_definition(batch.binding.key.estimator_id)
        grid = np.concatenate([rows for *_, rows in generations] + [_grid_rows(batch.grid)])
        layout, dtype = _layout(batch), _row_dtype(batch.values.dtype, batch.intrinsic_axes)
        staged_rows = []
        for root, layouts, rows in generations:
            if index >= len(layouts) or layouts[index] != layout:
                raise ValueError("Staged evidence differs from its chunk's measurement, groups or role schema")
            staged_rows.append(np.load(root / f"rows-{index:06d}.npy", mmap_mode="r"))
            if staged_rows[-1].dtype != dtype or staged_rows[-1].shape != (len(batch.groups), len(rows)):
                raise ValueError("Staged evidence differs from its chunk's role schema")
        if np.any(np.diff(grid["ordinal"]) != 1):
            raise ValueError("Staged evidence does not cover its chunk's leading frames contiguously")
        whole = replace(batch.grid, ordinals=grid["ordinal"], source_indices=grid["source"], time_ps=grid["time"],
                        valid=grid["valid"])
        cells = _sparse_cells(batch)
        for group_index, group in enumerate(batch.groups):
            rows = np.concatenate([held[group_index] for held in staged_rows]
                                  + [_group_rows(batch, group_index, cells)])
            state, eligible = rows["state"][:, None, ...], rows["eligible"][:, None, ...]
            values = np.ma.array(rows["value"][:, None, ...], mask=state != ObservationState.OBSERVED, copy=False)
            merged = EvidenceBatch(batch.binding, whole, batch.role, batch.unit, (group,), values, state, eligible,
                                   intrinsic_axes=batch.intrinsic_axes)
            validate_evidence_batch(merged, definition)
            yield merged
            del rows, values, merged
        del staged_rows
        count = index + 1
    if any(len(layouts) != count for _, layouts, _ in generations):
        raise ValueError("Staged evidence differs from its chunk's measurement, groups or role schema")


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


# Inventories of manifests already checked against their committed file, keyed by the manifest
# object's identity and released with it, with the file's status receipt at that check.
_CHECKED: dict[int, tuple[weakref.ref, tuple[str, tuple[int, ...]], tuple]] = {}


def _status(path):
    status = path.stat()
    return status.st_size, status.st_mtime_ns, status.st_ctime_ns, status.st_ino, status.st_dev


def _current_inventory(manifest, root):
    """``_inventory(manifest)``, refusing a manifest that differs from the one committed under ``root``.

    The committed file is decoded and compared once per manifest object; later
    projections of the same object reuse that inventory while the file's
    status receipt (size, times, inode, device) is unchanged, so reading a
    manifest's groups one at a time costs constant work per call instead of
    a whole reload.
    """
    path = root / "manifest.json"
    try:
        receipt = (str(root), _status(path))
    except OSError as exc:
        raise ValueError("Missing or invalid committed evidence manifest") from exc
    held = _CHECKED.get(id(manifest))
    if held is not None and held[0]() is manifest and held[1] == receipt:
        return held[2]
    inventory = _inventory(manifest)
    _check_pack(manifest, root)
    if manifest != load_evidence_manifest(root):
        raise ValueError("Stale saved evidence manifest")
    try:
        receipt_after = (str(root), _status(path))
    except OSError as exc:
        raise ValueError("Missing or invalid committed evidence manifest") from exc
    if receipt_after == receipt:
        key = id(manifest)
        _CHECKED[key] = (weakref.ref(manifest, lambda _, key=key: _CHECKED.pop(key, None)), receipt, inventory)
    return inventory


def iter_evidence(
    manifest: EvidenceManifest, root: Path, *, replica: ReplicaKey, key: MeasurementKey,
    window: PhysicalWindow, groups: tuple[GroupKey, ...], roles: tuple[EvidenceRole, ...],
    frames: FrameRange | None = None, budget_bytes: int, binding: EvidenceBinding | None = None,
) -> Iterator[EvidenceBatch]:
    """Decode only requested group/role stripes, with pre-decode admission.

    Returned batches borrow one grid and one role stripe. Finish with a lease
    before advancing, or explicitly copy within the caller's own budget.
    """
    if (replica, key) != (manifest.replica, manifest.binding.key):
        raise ValueError("Incompatible saved replica or measurement key")
    if binding is not None and binding != manifest.binding:
        raise ValueError("Incompatible topology-bound evidence binding")
    if (type(budget_bytes) is not int or budget_bytes <= 0 or not groups or not roles
            or len(set(groups)) != len(groups) or len(set(roles)) != len(roles)):
        raise ValueError("Invalid evidence projection or byte budget")
    root = Path(root).resolve()
    definition = estimator_definition(key.estimator_id)
    if definition.family in {"distributions", "displacement"}:
        budget_bytes = _budget_after_metadata(
            budget_bytes, profile_metadata_bytes(manifest) + profile_manifest_read_bytes(root),
        )
    streams, grid, inventory = _current_inventory(manifest, root)
    wanted = {}
    for group, role in product(groups, roles):
        selector = (role, group)
        if selector not in streams:
            raise ValueError("Unknown group or evidence role in projection")
        for part in inventory[selector]:
            if (part.window.start_ps > window.stop_ps or part.window.stop_ps < window.start_ps
                    or frames and (part.frames.start >= frames.stop or part.frames.stop <= frames.start)):
                continue
            _require_budget(grid[part.frames.start], (part,), budget_bytes, "Evidence stripe")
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
            validate_evidence_batch(_batch(manifest, stream, whole_grid, rows), definition)
            yield _batch(manifest, stream, whole_grid[lo:hi], rows[lo:hi])
            # Release this lease before the consumer's next stripe is decoded.
            del rows


def _admit_stripe(root, manifest, definition, stream, part, grid, stream_digest):
    """Verify, validate and digest one committed role stripe; return its rows.

    The caller keeps the decoded stripe only for its support digest and
    any cross-role comparison it completes (``_Bounds``).
    """
    rows = _read_rows(root, part, _row_dtype(stream.dtype, stream.intrinsic_axes))
    validate_evidence_batch(_batch(manifest, stream, grid, rows), definition)
    stream_digest.update(_bytes(rows))
    return rows


def verify_evidence(
    manifest: EvidenceManifest, root: Path, *, budget_bytes: int | None = None,
    source_start_step: tuple[int, int] | None = None,
    grid_check: Callable[[np.ndarray], None] | None = None,
) -> None:
    """Admit complete committed evidence without trusting the writer.

    Receipts and the conservative combined-role budget (``_admission_plan``,
    default 16 MiB) are checked before any payload opens. Stripes are then
    decoded, digest-verified and validated sequentially, one grid stripe and
    one role stripe at a time, group by group; aligned roles are compared
    through their support digests rather than held together, and a declared
    cross-role bound rereads its partner's stripe when the second of the two
    is admitted. Disjoint-leaflet bounds reread pairs of aligned stripes
    after individual admission. Both comparisons hold at most two role
    stripes (``_Bounds``). When the execution plan is available, check each
    source index against its ordinal and sampling stride, and each grid
    stripe with ``grid_check`` (ordinal, source and time rows).
    """
    (streams, grids, inventory), byte_budget = _admission_plan(manifest, budget_bytes)
    root = Path(root).resolve()
    _check_pack(manifest, root)
    definition = estimator_definition(manifest.binding.key.estimator_id)
    bounds = _Bounds(definition, lambda part, dtype: _read_rows(root, part, dtype))
    # Group-major order keeps bounded roles of one group adjacent.
    ordered = sorted(inventory, key=lambda selector: (selector[1], selector[0]))
    grid_digest = sha256()
    stream_digests = {key: sha256() for key in inventory}
    previous_source = -1
    for index, (start, grid_part) in enumerate(sorted(grids.items())):
        supports = {}
        grid = _read_grid(root, grid_part)
        if source_start_step is not None:
            first, step = source_start_step
            if not np.array_equal(grid["source"], first + step * grid["ordinal"]):
                raise ValueError("Saved source indices differ from the planned frame selection")
        if grid["source"][0] <= previous_source:
            raise ValueError("Out-of-order source indices across evidence stripes")
        previous_source = int(grid["source"][-1])
        if grid_check is not None:
            grid_check(grid)
        grid_digest.update(_bytes(grid))
        for role, group in ordered:
            stream = streams[role, group]
            rows = _admit_stripe(root, manifest, definition, stream, inventory[role, group][index], grid,
                                 stream_digests[role, group])
            _require_aligned(supports, start, group, _support(rows, stream.intrinsic_axes))
            if definition.family == "displacement":
                _require_displacement_grid(supports, start, rows, stream.intrinsic_axes)
            bounds.add(start, group, role, rows, inventory[role, group][index])
            del rows
    if (grid_digest.hexdigest() != manifest.grid_sha256
            or any(digest.hexdigest() != streams[key].sha256 for key, digest in stream_digests.items())):
        raise ValueError("Inconsistent logical evidence manifest")
    del grid
    bounds.check_partitions(manifest.binding, streams, grids, inventory, byte_budget)
    bounds.check_profiles(manifest.binding, streams, grids, inventory, byte_budget)


def verify_frame_grid(manifest: EvidenceManifest, root: Path, grid_check: Callable[[np.ndarray], None], *,
                      budget_bytes: int | None = None) -> None:
    """Check every committed frame-grid stripe with ``grid_check``, then the grid digest, without any payload.

    One grid stripe (ordinal, source index, time and validity rows) is decoded
    at a time, each charged against ``budget_bytes`` (default 16 MiB) before it
    opens.
    """
    if budget_bytes is None:
        budget_bytes = DEFAULT_ADMISSION_BYTES
    _, grids, _ = _inventory(manifest)
    for part in grids.values():
        _require_budget(part, (), budget_bytes, "Evidence grid stripe")
    root = Path(root).resolve()
    digest = sha256()
    for _, part in sorted(grids.items()):
        grid = _read_grid(root, part)
        grid_check(grid)
        digest.update(_bytes(grid))
        del grid
    if digest.hexdigest() != manifest.grid_sha256:
        raise ValueError("Inconsistent logical evidence manifest")
