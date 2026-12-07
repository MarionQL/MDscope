"""Receipt-bound reads for the canonical saved scalar products."""

import hashlib
import json
from pathlib import Path

from ..contracts.measurements import MeasurementKey
from ..contracts.outputs import ObservationState, PhysicalWindow
from ..contracts.statistics import LEGACY_RESAMPLING_ALGORITHM, RESAMPLING_ALGORITHM, StatisticalRecord

# Resampling recipe of each readable statistics receipt version. A version 2
# generation predates the recorded field: its draws are the legacy sequential
# recipe, and its files are read as they are, never rewritten.
_RECIPES = {2: LEGACY_RESAMPLING_ALGORITHM, 3: RESAMPLING_ALGORITHM}


def read_statistics_inventory(root, *, budget_bytes):
    """Admit scalar range receipts before opening a numerical record file.

    Each range carries its generation's resampling recipe: version 3 records
    it, version 2 is the legacy sequential recipe.
    """
    root = Path(root)
    with (root / "manifest.json").open("rb") as stream:
        raw = stream.read(budget_bytes // 8 + 1)
    if not raw or len(raw) > budget_bytes // 8:
        raise ValueError("Statistics inventory exceeds the metadata budget")
    receipt = json.loads(raw)
    version = receipt.get("version")
    if (type(version) is not int or version not in _RECIPES or receipt.get("complete") is not True
            or receipt["bytes"] != (root / "records.jsonl").stat().st_size):
        raise ValueError("Invalid statistics receipt")
    recipe = _RECIPES[version]
    if receipt.get("resampling_algorithm", recipe if version == 2 else None) != recipe or (
            version == 2 and "resampling_algorithm" in receipt):
        raise ValueError(f"Statistics receipt version {version} does not record the {recipe} resampling recipe")
    inventory = {}
    offset = rows = 0
    for item in receipt["scalars"]:
        key = (MeasurementKey(**item["measurement"]), tuple(item["group"]), tuple(item["coordinate"]))
        if (key in inventory or item["offset"] != offset or type(item["bytes"]) is not int
                or item["bytes"] < 1 or type(item["rows"]) is not int or item["rows"] < 1):
            raise ValueError("Invalid scalar range inventory")
        inventory[key] = {**item, "resampling_algorithm": recipe}
        offset += item["bytes"]
        rows += item["rows"]
    if not inventory or (offset, rows) != (receipt["bytes"], receipt["rows"]):
        raise ValueError("Incomplete scalar range inventory")
    return hashlib.sha256(raw).hexdigest(), receipt["sha256"], inventory


def iter_statistical_records(root, inventory, plan, *, budget_bytes):
    """Read and validate only the exact ranges requested by one scalar plan."""
    size = sum(inventory[key]["bytes"] for key in plan.record_keys)
    if size > budget_bytes // 8:
        raise ValueError("Scalar plan exceeds the numerical record budget")
    with (Path(root) / "records.jsonl").open("rb") as stream:
        for key in plan.record_keys:
            item = inventory[key]
            stream.seek(item["offset"])
            payload = stream.read(item["bytes"])
            if hashlib.sha256(payload).hexdigest() != item["sha256"]:
                raise ValueError("Saved statistical record digest differs from receipt")
            lines = payload.splitlines()
            if len(lines) != item["rows"]:
                raise ValueError("Saved statistical row count differs from receipt")
            for line in lines:
                record = _decode_record(json.loads(line), item["resampling_algorithm"])
                if ((record.measurement, record.group, record.metric_coordinate) != key
                        or record.units != item["units"] or record.window != PhysicalWindow(**item["window"])):
                    raise ValueError("Saved scalar record identity differs from its range receipt")
                yield record


def _decode_record(row, recipe):
    # Version 2 rows have no recipe field; a recorded recipe must be its generation's.
    if "resampling_algorithm" in row:
        if recipe == LEGACY_RESAMPLING_ALGORITHM or row["resampling_algorithm"] not in (
                (recipe,) if row.get("bootstrap_draws") else (None,)):
            raise ValueError("Saved record resampling recipe differs from its generation")
    elif recipe == LEGACY_RESAMPLING_ALGORITHM:
        row["resampling_algorithm"] = recipe if row.get("bootstrap_draws") else None
    else:
        raise ValueError("Saved record lacks its generation's resampling recipe")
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
