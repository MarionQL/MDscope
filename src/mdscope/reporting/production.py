"""Production publication from canonical saved statistics and exact selections."""

import json
from pathlib import Path
import shutil
from tempfile import TemporaryDirectory
from urllib.parse import quote

from ..config.reporting import composition_eligibility, publication_plan
from ..core.persistence import atomic_json, publish_directory
from ..statistics.manifest import read_statistics_manifest


def publish_project(cfg, root):
    """Publish all configured comparisons through the accepted catalog transaction.

    Reads only saved statistics and replica products. The outer publication keeps
    the previous complete project generation if any selected comparison fails.
    """
    from .catalog import _catalog_lock, current_catalog_receipt, publish_catalog
    from .prototype_data import verify_catalog_sources
    from ..statistics.evidence import file_digest

    root = Path(root).resolve()
    selection = publication_plan(cfg)
    destination = root / "project_summary/figures"
    if not cfg.get("plots", {}).get("enabled", False):
        return destination
    empty = not selection["figure_ids"] and not selection["table_analyses"]
    if empty and not destination.exists():
        return destination
    statistics = root / "project_summary/statistics"
    if not empty:
        finalization = root / ".state/finalization.json"
        if finalization.is_file():
            state = json.loads(finalization.read_text())
            if state.get("status") != "complete":
                raise RuntimeError(f"Project finalization did not complete: {finalization}; finish statistics first")
        manifest = statistics / "manifest.json"
        facts = read_statistics_manifest(manifest)
        if not facts.complete:
            raise ValueError(f"Reporting requires completed saved statistics: {manifest} "
                             f"({facts.state}: {facts.error or facts.status}); run mdscope statistics first")
        for identifier in selection["figure_ids"]:
            eligibility = composition_eligibility(cfg, identifier)
            if eligibility["availability"] == "unavailable_configuration":
                raise ValueError(f"Composition {identifier} unavailable: {eligibility['reason']}")
    destination.parent.mkdir(parents=True, exist_ok=True)
    with _catalog_lock(destination):
        requests = []
        if selection["figure_ids"]:
            for first, second in selection["comparisons"]:
                name = "__".join(quote(value, safe="").replace("_", "%5F") for value in (first, second))
                tables = selection["table_analyses"] if len(selection["comparisons"]) == 1 else []
                requests.append((name, (first, second), selection["figure_ids"], tables))
        if selection["table_analyses"] and (not selection["figure_ids"] or len(selection["comparisons"]) != 1):
            requests.append(("statistics", tuple(cfg.get("systems", {})), [], selection["table_analyses"]))
        if destination.is_symlink():
            raise ValueError("Existing publication contains symbolic links")
        manifest = destination / "publication.json"
        if manifest.is_file():
            try:
                unchanged = (json.loads(manifest.read_text()) == selection
                             and {path.name for path in destination.iterdir()}
                             == {"publication.json", *(name for name, *_ in requests)}
                             and not any(path.is_symlink() for path in destination.rglob("*")))
            except (OSError, ValueError):
                unchanged = False
            if unchanged:
                receipts = [current_catalog_receipt(cfg, statistics, destination / name,
                                                    systems, figures, tables)
                            for name, systems, figures, tables in requests]
                if all(receipt is not None for receipt in receipts):
                    sources = {} if empty else {
                        statistics / "manifest.json": file_digest(statistics / "manifest.json")}
                    for receipt in receipts:
                        for relative, digest in receipt["sources"].items():
                            source = (statistics / relative).resolve()
                            if source in sources and sources[source] != digest:
                                raise ValueError(f"Saved source changed between condition comparisons: {source}")
                            sources[source] = digest
                    verify_catalog_sources({"sources": sources})
                    return destination
        with TemporaryDirectory(prefix=".production-reporting-", dir=destination.parent) as scratch:
            staging = Path(scratch) / "figures"
            staging.mkdir()
            sources = {} if empty else {statistics / "manifest.json": file_digest(statistics / "manifest.json")}
            for name, systems, figures, tables in requests:
                previous = destination / name
                if previous.exists():
                    if previous.is_symlink() or any(path.is_symlink() for path in previous.rglob("*")):
                        raise ValueError("Existing publication contains symbolic links")
                    shutil.copytree(previous, staging / name)
                try:
                    publish_catalog(cfg, statistics, staging / name, systems, figures, table_analyses=tables)
                except (FileNotFoundError, ValueError) as exc:
                    raise ValueError(f"Publication unavailable for {name}: {exc}") from exc
                receipt = json.loads((staging / name / "catalog.json").read_text())
                for relative, digest in receipt.get("sources", {}).items():
                    source = (statistics / relative).resolve()
                    if source in sources and sources[source] != digest:
                        raise ValueError(f"Saved source changed between condition comparisons: {source}")
                    sources[source] = digest
            verify_catalog_sources({"sources": sources})
            shutil.rmtree(staging / ".archives", ignore_errors=True)
            for lock in staging.glob(".*.catalog.lock"):
                lock.unlink()
            atomic_json(staging / "publication.json", selection)
            with publish_directory(staging, destination, destination.parent / ".archives/figures", "previous"):
                pass
    return destination
