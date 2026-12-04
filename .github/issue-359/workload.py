"""Bounded storage workload for the existing #338 command harness."""
from dataclasses import asdict
import json
from pathlib import Path
from resource import getrusage, RUSAGE_SELF
import sys
from time import perf_counter

import numpy as np

from mdscope.config.runs import measurement_requests
from mdscope.contracts.outputs import (
    EvidenceBatch, EvidenceBinding, FrameGrid, FrameRange, ObservationState, PhysicalWindow,
)
from mdscope.core.evidence_io import iter_evidence, write_evidence
from mdscope.core.persistence import atomic_json, atomic_npz

root = Path(sys.argv[1])
codec = sys.argv[2]
frames = 8192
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


start = perf_counter()
if codec == "npz-control":
    atomic_npz(root / "whole.npz", ordinal=ordinals, source_indices=ordinals * 2, time_ps=time_ps, valid=valid,
               area=area, counts=counts, state=state, eligible=eligible)
    scientific_id = None
else:
    manifest = write_evidence(root / "generation", batches(), request, encoding=codec)
    scientific_id = manifest.scientific_id
write_seconds = perf_counter() - start
bytes_written = sum(path.stat().st_size for path in root.rglob("*") if path.is_file())
start = perf_counter()
lo, hi = 2000, 2128
if codec == "npz-control":
    # Compressed ZIP members cannot decode just the requested strided rows.
    with np.load(root / "whole.npz", allow_pickle=False) as archive:
        raw, mask = archive["area"], archive["state"]
        values = np.ma.array(raw[lo:hi, 0], mask=mask[lo:hi, 0] != 0)
    rows_decoded = frames
    stored_parts_accessed = 1
    selected_part_bytes = bytes_written  # file size, not member bytes read
else:
    wanted = [part for part in manifest.parts if part.frames.start < hi and part.frames.stop > lo
              and (part.role is None or (part.role, part.group) == ("projected_area", groups[0]))]
    parts = list(iter_evidence(
        manifest, root / "generation", replica=replica, key=request.key,
        window=PhysicalWindow(time_ps[lo], time_ps[hi - 1]), groups=groups[:1],
        roles=("projected_area",), frames=FrameRange(lo, hi), budget_bytes=4 << 20,
    ))
    values = np.ma.concatenate([part.values[:, 0] for part in parts])
    rows_decoded = sum(part.frames.stop - part.frames.start for part in wanted if part.role is not None)
    stored_parts_accessed = len(wanted)
    selected_part_bytes = sum(part.nbytes for part in wanted)
read_seconds = perf_counter() - start
np.testing.assert_array_equal(values.mask, state[lo:hi, 0] != 0)
np.testing.assert_array_equal(values.compressed(), area[lo:hi, 0][eligible[lo:hi, 0]])
result = dict(codec=codec, frames=frames, groups=len(groups), roles=2, seed=2026,
              writer_seconds=write_seconds, reader_seconds=read_seconds,
              peak_rss_kib=getrusage(RUSAGE_SELF).ru_maxrss,
              persisted_bytes=bytes_written, selected_part_bytes=selected_part_bytes,
              stored_parts_accessed=stored_parts_accessed, value_rows_decoded=rows_decoded,
              projected_rows=len(values), observed_rows=int(values.count()), scientific_id=scientific_id,
              key=asdict(request.key))
atomic_json(root / "result.json", result)
print(json.dumps(result))
