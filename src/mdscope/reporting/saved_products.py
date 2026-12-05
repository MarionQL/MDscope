"""Receipt-bound reads for the canonical saved scalar products."""

import hashlib
import json
from pathlib import Path

from ..contracts.measurements import MeasurementKey
from ..contracts.outputs import ObservationState, PhysicalWindow
from ..contracts.statistics import StatisticalRecord


def read_statistics(root, *, budget_bytes):
    """Return the admitted export bytes and typed numerical rows."""
    root = Path(root)
    receipt = json.loads((root / "manifest.json").read_text())
    data = root / "records.jsonl"
    if (not isinstance(receipt, dict) or receipt.get("version") != 1 or receipt.get("complete") is not True
            or not 0 < data.stat().st_size <= budget_bytes // 8
            or data.stat().st_size != receipt.get("bytes")):
        raise ValueError("Invalid statistics receipt or scalar read budget")
    with data.open("rb") as stream:
        payload = stream.read(receipt["bytes"] + 1)
    if len(payload) != receipt["bytes"] or hashlib.sha256(payload).hexdigest() != receipt.get("sha256"):
        raise ValueError("Saved statistical record digest differs from receipt")
    records = tuple(_decode_record(json.loads(line)) for line in payload.splitlines())
    if not records or len(records) != receipt.get("rows"):
        raise ValueError("Saved statistical row count differs from receipt")
    return payload, records


def _decode_record(row):
    row["measurement"] = MeasurementKey(**row["measurement"])
    row["window"] = PhysicalWindow(**row["window"])
    row["observation_status"] = ObservationState(row["observation_status"])
    for name in ("group", "metric_coordinate", "system", "replica", "reference_system",
                 "confidence_interval", "block_lengths", "coverage_receipts", "scientific_evidence_receipts",
                 "effective_observations"):
        if row.get(name) is not None:
            row[name] = tuple(row[name])
    for name in ("expected_replicas", "contributing_replicas", "sample_windows_ps"):
        if name in row:
            row[name] = tuple(tuple(entry) if entry is not None else None for entry in row[name])
    return StatisticalRecord(**row)
