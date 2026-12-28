"""Immutable numerical record generation for saved-only consumers."""

from dataclasses import asdict
from hashlib import sha256
import json
import os
from pathlib import Path
from tempfile import TemporaryDirectory

from ..contracts.statistics import RESAMPLING_ALGORITHM, STATISTICS_VERSION
from ..core.persistence import atomic_json, sync_directory
from ..core.provenance import file_digest


def _write_records(path, records, alignments):
    """Write each record as one JSON line, durably; the count and each range's entry and digest."""
    count, ranges = 0, {}
    with path.open("wb") as stream:
        for record in records:
            entry, digest = _range_of(ranges, record, stream.tell(), alignments)
            payload = _record_line(record)
            stream.write(payload)
            digest.update(payload)
            entry["bytes"] += len(payload)
            entry["rows"] += 1
            count += 1
        stream.flush()
        os.fsync(stream.fileno())
    return count, ranges


def _range_of(ranges, record, offset, alignments):
    """The range entry and digest ``record`` extends at byte ``offset``.

    A range is one exact scalar identity: its records are contiguous and
    share feature identities, units, one window per panel and one
    resampling algorithm.
    """
    key = (record.measurement, record.group, record.metric_coordinate)
    entry, digest = ranges.setdefault(key, ({"offset": offset, "bytes": 0, "rows": 0,
        "measurement": asdict(record.measurement), "group": record.group,
        "coordinate": record.metric_coordinate, "units": record.units,
        "windows": [], "systems": [],
        **({"alignment": alignments[record.measurement]} if record.measurement in alignments else {})},
        sha256()))
    features = record.pair_features
    if not entry["rows"] and features is not None:
        entry["pair_features"] = features
    if entry.get("pair_features") != features:
        raise ValueError("Incompatible feature identities within a statistical range")
    for system in (record.reference_system, record.system):
        if system is not None and system not in entry["systems"]:
            entry["systems"].append(system)
    if offset != entry["offset"] + entry["bytes"]:
        raise ValueError("Statistical records must be contiguous per exact scalar identity")
    if entry["units"] != record.units:
        raise ValueError("Incompatible statistics units within a scalar identity")
    # Each system has its own window and a contrast the window its two systems share: one
    # window per panel (system, reference system), whose replica records share it.
    panel = {"system": record.system, "reference_system": record.reference_system}
    held = next((item for item in entry["windows"] if {name: item[name] for name in panel} == panel), None)
    if held is None:
        entry["windows"].append({**panel, **asdict(record.window)})
    elif {name: held[name] for name in ("start_ps", "stop_ps")} != asdict(record.window):
        raise ValueError("Incompatible statistics windows within one system or contrast")
    if record.resampling_algorithm not in ((RESAMPLING_ALGORITHM,) if record.bootstrap_draws else (None,)):
        raise ValueError("A statistics generation records one resampling algorithm for its draws")
    return entry, digest


def _record_line(record):
    """One record as a JSON line; family-specific diagnostics only when the record carries them."""
    row = asdict(record)
    for name in ("diffusion_fit", "episode_support", "conditional_support", "pair_features", "bootstrap_precision"):
        if row[name] is None:
            del row[name]
    return (json.dumps(row, allow_nan=False, sort_keys=True) + "\n").encode()


def write_statistics(destination, records, *, unavailable=(), alignments=None, grids=None, contrasts=None,
                     incompatible=None, warnings=()):
    """Commit one JSON-lines record set and its receipt in a single rename.

    ``unavailable`` lists ``(MeasurementKey, reason)`` of configured runs
    that have no saved inference; the receipt names them so an omission is
    never silent. ``alignments`` maps a fitted measurement's key to the
    alignment it was measured in (fit name, selection, authored reference
    and bound fit reference identity per replica), recorded with each of its ranges as provenance. ``grids``
    is the automatic grid resolution the evidence was measured on (``pipeline.grids.resolution``), from which
    publication recomputes the measured requests. ``contrasts`` maps each
    configured contrast name to its ordered ``(reference, target)`` systems;
    the receipt names them, and every contrast record of that pair is the
    named contrast. ``incompatible`` maps ``(MeasurementKey, reference,
    target, reason)`` to the number of groups whose contrast was not
    supported; the receipt lists them. ``warnings`` collects stage diagnostics
    as the records are generated. None changes a record. Each range
    lists the systems whose records it holds, so publication can plan a
    system subset without decoding values.
    """
    alignments = alignments or {}
    destination = Path(destination)
    if destination.exists():
        raise FileExistsError(destination)
    destination.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=".statistics-", dir=destination.parent) as temporary:
        stage = Path(temporary) / "generation"
        stage.mkdir()
        data = stage / "records.jsonl"
        count, ranges = _write_records(data, records, alignments)
        if not count:
            raise ValueError("No statistical records to publish")
        atomic_json(stage / "manifest.json", {"version": STATISTICS_VERSION, "complete": True, "rows": count,
            "resampling_algorithm": RESAMPLING_ALGORITHM,
            "bytes": data.stat().st_size, "sha256": file_digest(data),
            "scalars": [{**entry, "sha256": digest.hexdigest(),
                         **({"pair_features": [(asdict(measurement), group) for measurement, group in entry["pair_features"]]}
                            if "pair_features" in entry else {})}
                        for entry, digest in ranges.values()],
            **({"unavailable": [{"measurement": asdict(key), "reason": reason} for key, reason in unavailable]}
               if unavailable else {}),
            **({"grids": grids} if grids is not None else {}),
            **({"warnings": warnings} if warnings else {}),
            **({"contrasts": {name: {"reference": reference, "target": target}
                              for name, (reference, target) in contrasts.items()}} if contrasts else {}),
            **({"incompatible_contrasts": [
                {"measurement": asdict(key), "reference": reference, "target": target, "reason": reason,
                 "groups": groups} for (key, reference, target, reason), groups in incompatible.items()]}
               if incompatible else {})})
        stage.rename(destination)
        sync_directory(destination.parent)
