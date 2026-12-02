"""Production publication from canonical saved statistics and exact selections."""

import json
from pathlib import Path
import shutil
from tempfile import TemporaryDirectory
from urllib.parse import quote

from ..contracts.reporting import publication_plan
from ..core.persistence import atomic_json, publish_directory
from ..statistics.manifest import read_statistics_manifest


def publish_project(cfg, root):
    """Publish all configured comparisons through the accepted catalog transaction.

    Reads only saved statistics and replica products. The outer publication keeps
    the previous complete project generation if any selected comparison fails.
    """
    from .catalog import _catalog_lock, publish_catalog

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
        if not selection["comparisons"]:
            raise ValueError("The scientific catalog requires two configured conditions for publication")
    destination.parent.mkdir(parents=True, exist_ok=True)
    with _catalog_lock(destination):
        with TemporaryDirectory(prefix=".production-reporting-", dir=destination.parent) as scratch:
            staging = Path(scratch) / "figures"
            if destination.is_symlink():
                raise ValueError("Existing publication contains symbolic links")
            staging.mkdir()
            selected_pairs = []
            for first, second in ([] if empty else selection["comparisons"]):
                name = quote(first, safe="").replace("_", "%5F") + "__" + quote(second, safe="").replace("_", "%5F")
                selected_pairs.append(name)
                previous = destination / name
                if previous.exists():
                    if previous.is_symlink() or any(path.is_symlink() for path in previous.rglob("*")):
                        raise ValueError("Existing publication contains symbolic links")
                    shutil.copytree(previous, staging / name)
                try:
                    publish_catalog(cfg, statistics, staging / name, (first, second),
                                    selection["figure_ids"], table_analyses=selection["table_analyses"])
                except (FileNotFoundError, ValueError) as exc:
                    raise ValueError(f"Publication unavailable for {second} minus {first}: {exc}") from exc
            for child in staging.iterdir():
                if child.is_dir() and child.name not in selected_pairs:
                    shutil.rmtree(child)
            atomic_json(staging / "publication.json", selection)
            with publish_directory(staging, destination, destination.parent / ".archives/figures", "previous"):
                pass
    return destination
