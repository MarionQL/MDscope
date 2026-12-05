"""Publish scalar figures from a completed immutable statistics generation."""

from dataclasses import asdict
import hashlib
from pathlib import Path
from tempfile import TemporaryDirectory

from ..config.reporting import scalar_publication_plan
from ..core.persistence import atomic_json
from ..core.provenance import file_digest
from .prepare import plan_figures
from .render import render_figure
from .saved_products import read_statistics


def publish_project(cfg, statistics_root, destination, *, budget_bytes=16 << 20):
    """Atomically publish figures, exact exports and their scientific receipts."""
    statistics_root, destination = Path(statistics_root), Path(destination)
    if destination.exists():
        raise FileExistsError(destination)
    systems, compositions, formats, mode = scalar_publication_plan(cfg)
    manifest_digest = file_digest(statistics_root / "manifest.json")
    payload, records = read_statistics(statistics_root, budget_bytes=budget_bytes)
    statistics_digest = hashlib.sha256(payload).hexdigest()
    planned = tuple(plan_figures(records, systems, compositions, mode))
    destination.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=".publication-", dir=destination.parent) as temporary:
        stage = Path(temporary) / "generation"
        stage.mkdir()
        exact = stage / "records.jsonl"
        exact.write_bytes(payload)
        figures = []
        generated = [exact]
        for plan, rows in planned:
            paths = render_figure(plan, rows, systems, formats=formats, destination=stage)
            generated.extend(paths)
            figures.append({"plan": asdict(plan), "artifacts": [path.name for path in paths]})
        if (file_digest(statistics_root / "manifest.json") != manifest_digest
                or file_digest(statistics_root / "records.jsonl") != statistics_digest):
            raise ValueError("Saved statistics changed during publication")
        atomic_json(stage / "manifest.json", {
            "version": 1, "complete": True, "statistics_manifest_sha256": manifest_digest,
            "statistics_records_sha256": statistics_digest, "mode": mode, "figures": figures,
            "systems": [{"key": key, "label": label, "color": color} for key, (label, color) in systems.items()],
            "artifacts": {path.name: file_digest(path) for path in generated},
        })
        stage.rename(destination)
