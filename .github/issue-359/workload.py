"""Bounded publication, admission and projection workload for the existing #338 command harness.

Usage: workload.py OUTPUT ENCODING [FRAMES] [MODE]

Publication and admission are timed separately over five in-process
repetitions (median reported) because a single small-fixture call is
dominated by timer and filesystem noise. The projection oracle is exact.
MODE ``no-roundtrip`` disables only the writer's per-part in-memory decode
check during publication, to price that check; it is never a shipped path.
Per-phase I/O is the median /proc/self/io delta (rchar/wchar are logical bytes
through read/write syscalls, page-cache hits included; mmap reads are not
counted). One extra traced admission reports its tracemalloc peak next to the
decoded bytes of one grid+role stripe and of all roles of one group stripe.
"""
from dataclasses import asdict
import json
from pathlib import Path
from resource import getrusage, RUSAGE_SELF
from statistics import median
import sys
from time import perf_counter
import tracemalloc

import numpy as np

from mdscope.config.runs import measurement_requests
from mdscope.contracts.outputs import (
    EvidenceBatch, EvidenceBinding, FrameGrid, FrameRange, ObservationState, PhysicalWindow,
)
from mdscope.core.evidence_io import iter_evidence, write_evidence
from mdscope.core.persistence import atomic_json, atomic_npz
from mdscope.pipeline.persisted_inputs import validate_saved_evidence

root = Path(sys.argv[1])
codec = sys.argv[2]
frames = int(sys.argv[3]) if len(sys.argv) > 3 else 8192
mode = sys.argv[4] if len(sys.argv) > 4 else "shipped"
if mode not in {"shipped", "no-roundtrip"}:
    raise SystemExit(f"Unknown mode {mode}")
repeats = 5
rng = np.random.default_rng(2026)
request, = measurement_requests({"analyses": {"membrane": {
    "enabled": True, "headgroup_selection": "name P",
}}})
binding = EvidenceBinding(request.key, "a" * 64, "b" * 64, "c" * 64, True, request.grouping)
replica = ("synthetic-project", "condition", "replica")
groups = (("lower",), ("upper",))
ordinals = np.arange(frames, dtype=np.int64)
time_ps = ordinals * 2.0
valid = ordinals % 29 != 0
area = np.tile(rng.uniform(23., 25., (frames, 1)), (1, 2))
counts = np.tile(np.array([2, 3], dtype=np.int64), (frames, 1))
state = np.repeat(np.where(valid[:, None], 0, ObservationState.MISSING_OBSERVATION), 2, axis=1).astype("u1")
eligible = state == 0


def batches():
    for start in range(0, frames, 512):
        section = slice(start, start + 512)
        grid = FrameGrid(replica, ordinals[section], ordinals[section] * 2, time_ps[section],
                         valid[section], "d" * 64, "source", "orthorhombic")
        for role, unit, values in (("projected_area", "Å²", area),
                                   ("eligible_lipid_count", "lipids", counts)):
            yield EvidenceBatch(binding, grid, role, unit, groups, values[section],
                                state[section], eligible[section])


def io_counters():
    return {key: int(value) for key, value in (
        line.split(": ") for line in Path("/proc/self/io").read_text().splitlines())}


def io_delta(before):
    after = io_counters()
    return {key: after[key] - before[key] for key in ("rchar", "wchar", "read_bytes", "write_bytes")}


publication, admission, publication_io, admission_io = [], [], [], []
for index in range(repeats):
    target = root / f"generation-{index}"
    counters = io_counters()
    start = perf_counter()
    if codec == "npz-control":
        target.mkdir(parents=True)
        atomic_npz(target / "whole.npz", ordinal=ordinals, source_indices=ordinals * 2, time_ps=time_ps,
                   valid=valid, area=area, counts=counts, state=state, eligible=eligible)
        manifest = None
    elif mode == "no-roundtrip":
        from mdscope.core import evidence_io

        decode, evidence_io._decode = evidence_io._decode, lambda *args: None
        try:
            manifest = write_evidence(target, batches(), request, encoding=codec)
        finally:
            evidence_io._decode = decode
    else:
        manifest = write_evidence(target, batches(), request, encoding=codec)
    publication.append(perf_counter() - start)
    publication_io.append(io_delta(counters))
    if manifest is not None:
        counters = io_counters()
        start = perf_counter()
        validate_saved_evidence(manifest, request, target)
        admission.append(perf_counter() - start)
        admission_io.append(io_delta(counters))
generation = root / "generation-0"
scientific_id = None if manifest is None else manifest.scientific_id
bytes_written = sum(path.stat().st_size for path in generation.rglob("*") if path.is_file())
admission_memory = None
if manifest is not None:
    tracemalloc.start()
    validate_saved_evidence(manifest, request, generation)
    traced_peak = tracemalloc.get_traced_memory()[1]
    tracemalloc.stop()
    grids = {part.frames.start: part.decoded_bytes for part in manifest.parts if part.role is None}
    aligned = {}
    for part in manifest.parts:
        if part.role is not None:
            aligned.setdefault((part.frames.start, part.group), []).append(part.decoded_bytes)
    admission_memory = dict(
        traced_peak_bytes=traced_peak,
        largest_single_role_stripe_decoded_bytes=max(grids[s] + max(v) for (s, _), v in aligned.items()),
        largest_combined_role_stripe_decoded_bytes=max(grids[s] + sum(v) for (s, _), v in aligned.items()),
    )
counters = io_counters()
start = perf_counter()
lo, hi = 2000, 2128
if codec == "npz-control":
    # Compressed ZIP members cannot decode just the requested strided rows.
    with np.load(generation / "whole.npz", allow_pickle=False) as archive:
        raw, mask = archive["area"], archive["state"]
        values = np.ma.array(raw[lo:hi, 0], mask=mask[lo:hi, 0] != 0)
    rows_decoded = frames
    selected_part_bytes = bytes_written  # file size, not member bytes read
else:
    wanted = [part for part in manifest.parts if part.frames.start < hi and part.frames.stop > lo
              and (part.role is None or (part.role, part.group) == ("projected_area", groups[0]))]
    parts = list(iter_evidence(
        manifest, generation, replica=replica, key=request.key,
        window=PhysicalWindow(time_ps[lo], time_ps[hi - 1]), groups=groups[:1],
        roles=("projected_area",), frames=FrameRange(lo, hi), budget_bytes=4 << 20,
    ))
    values = np.ma.concatenate([part.values[:, 0] for part in parts])
    rows_decoded = sum(part.frames.stop - part.frames.start for part in wanted if part.role is not None)
    selected_part_bytes = sum(part.nbytes for part in wanted)
read_seconds = perf_counter() - start
read_io = io_delta(counters)
np.testing.assert_array_equal(values.mask, state[lo:hi, 0] != 0)
np.testing.assert_array_equal(values.compressed(), area[lo:hi, 0][eligible[lo:hi, 0]])
result = dict(codec=codec, mode=mode, frames=frames, groups=len(groups), roles=2, seed=2026, repeats=repeats,
              publication_seconds_median=median(publication), publication_seconds=publication,
              admission_seconds_median=median(admission) if admission else None, admission_seconds=admission,
              reader_seconds=read_seconds, admission_memory=admission_memory,
              publication_io_median={k: median(d[k] for d in publication_io) for k in publication_io[0]},
              admission_io_median=({k: median(d[k] for d in admission_io) for k in admission_io[0]}
                                   if admission_io else None),
              read_io=read_io, peak_rss_kib=getrusage(RUSAGE_SELF).ru_maxrss,
              persisted_bytes=bytes_written, selected_part_bytes=selected_part_bytes,
              value_rows_decoded=rows_decoded, projected_rows=len(values),
              observed_rows=int(values.count()), scientific_id=scientific_id, key=asdict(request.key))
atomic_json(root / "result.json", result)
print(json.dumps(result))
