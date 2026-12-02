"""Read-only statistics manifest facts shared by saved-data consumers.

Publication requires an explicit completed lifecycle. Legacy readers may
accept a missing manifest or missing method metadata, but cannot silently
promote a manifest with no completion status to a completed publication.
"""
from __future__ import annotations

import json
from dataclasses import dataclass
from pathlib import Path


@dataclass(frozen=True)
class StatisticsManifest:
    path: Path
    state: str
    payload: dict | None = None
    error: str | None = None

    @property
    def status(self):
        return self.payload.get("status") if self.payload is not None else None

    @property
    def methods_present(self):
        return self.payload is not None and "methods" in self.payload

    def family_disabled(self, family: str) -> bool:
        return (self.payload is not None and
                self.payload.get("families", {}).get(family) == "disabled")

    @property
    def complete(self) -> bool:
        return self.state == "complete"


def _project_publication(path):
    if path.parent.name == "statistics" and path.parent.parent.name == "project_summary":
        attempt = path.parents[2] / ".state/finalization.json"
        if attempt.exists():
            try:
                publication = json.loads(attempt.read_text())
                if not isinstance(publication, dict) or publication.get("status") not in {"running", "complete"}:
                    raise ValueError("invalid finalization status")
            except (OSError, ValueError, TypeError) as exc:
                return StatisticsManifest(path, "invalid", error=f"{attempt}: {exc}")
            if publication["status"] != "complete":
                return StatisticsManifest(path, "incomplete", error="latest project finalization did not complete; previous results were preserved")
    return None


def read_statistics_manifest(path: str | Path) -> StatisticsManifest:
    """Separate parsing/shape/lifecycle facts from consumer admission policy."""
    path = Path(path)
    publication = _project_publication(path)
    if publication is not None:
        return publication
    if not path.is_file():
        return StatisticsManifest(path, "missing")
    try:
        payload = json.loads(path.read_text())
    except (OSError, ValueError, TypeError) as exc:
        return StatisticsManifest(path, "invalid", error=str(exc))
    if not isinstance(payload, dict):
        return StatisticsManifest(path, "invalid", error="expected a JSON object")
    families = payload.get("families", {})
    if not isinstance(families, dict) or any(value not in ('enabled', 'disabled') for value in families.values()):
        return StatisticsManifest(path, "invalid", error="families must be an object")
    if "methods" in payload and not isinstance(payload["methods"], dict):
        return StatisticsManifest(path, "invalid", error="methods must be an object")
    if "status" in payload and not isinstance(payload['status'], str):
        return StatisticsManifest(path, "invalid", error="status must be a string")
    if "status" not in payload:
        return StatisticsManifest(path, "legacy", payload=payload)
    return StatisticsManifest(
        path, "complete" if payload["status"] == "complete" else "incomplete",
        payload=payload,
    )


def statistics_status(cfg, root, family):
    """Explain eligibility with explicit legacy and publication policies."""
    from ..statistics.manifest import read_statistics_manifest
    stats = cfg.get('statistics', {})
    option = stats.get('families', {}).get(family, True)
    if (not stats.get('enabled', True) or option is False or
            (isinstance(option, dict) and not option.get('enabled', True))):
        return 'disabled'
    facts = read_statistics_manifest(Path(root)/'project_summary/statistics/manifest.json')
    if facts.state == 'missing':
        return 'legacy_unverified'
    if facts.state == 'invalid':
        return 'invalid_manifest'
    if facts.state == 'incomplete':
        return 'incomplete'
    if facts.family_disabled(family):
        return 'unavailable'
    if facts.state == 'legacy' or not facts.methods_present:
        return 'legacy_unverified'
    return 'valid'


def current_statistics(cfg, root, family):
    """Do not ingest disabled, incomplete, or malformed statistical products."""
    return statistics_status(cfg, root, family) in {'valid', 'legacy_unverified'}

