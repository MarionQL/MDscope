"""Immutable numerical record generation for saved-only consumers."""

from dataclasses import asdict
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from ..core.persistence import atomic_json
from ..core.provenance import file_digest


def write_statistics(destination, records):
    """Commit one JSON-lines record set and its receipt in a single rename."""
    destination = Path(destination)
    if destination.exists():
        raise FileExistsError(destination)
    destination.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=".statistics-", dir=destination.parent) as temporary:
        stage = Path(temporary) / "generation"
        stage.mkdir()
        data = stage / "records.jsonl"
        count = 0
        with data.open("w", encoding="utf-8", newline="\n") as stream:
            for record in records:
                stream.write(json.dumps(asdict(record), allow_nan=False, sort_keys=True) + "\n")
                count += 1
        if not count:
            raise ValueError("No statistical records to publish")
        atomic_json(stage / "manifest.json", {"version": 1, "complete": True, "rows": count,
                                            "bytes": data.stat().st_size, "sha256": file_digest(data)})
        stage.rename(destination)
