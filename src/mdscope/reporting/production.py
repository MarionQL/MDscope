"""Production publication from canonical saved statistics and exact selections."""

from itertools import combinations
from pathlib import Path
import shutil
from tempfile import TemporaryDirectory
from urllib.parse import quote

from ..contracts.reporting import resolve_reporting_selection
from ..core.persistence import atomic_json, publish_directory
from ..statistics.manifest import read_statistics_manifest


def publication_plan(cfg):
    """Resolve the same deterministic publication request for planning and execution."""
    plots = cfg.get("plots", {})
    ids = resolve_reporting_selection(plots)
    if plots.get("include") is None:
        ids = [identifier for identifier in ids
               if identifier.split(".", 1)[0] in {"quality_control", "integrative"}
               or cfg.get("analyses", {}).get(identifier.split(".", 1)[0], {}).get("enabled", False)]
    tables = plots.get("tables", [])
    if not isinstance(tables, list) or any(not isinstance(owner, str) for owner in tables):
        raise ValueError("plots.tables must be a list of analysis-owned statistical tables")
    if len(set(tables)) != len(tables):
        raise ValueError("plots.tables contains duplicate owners")
    owners = set(cfg.get("analyses", {})) | {"evidence", "integrative", "coupling_screen"}
    unknown = set(tables) - owners
    if unknown:
        raise ValueError(f"Unknown statistical table owners: {sorted(unknown)}")
    if not plots.get("enabled", False):
        tables = []
    return {"figure_ids": ids, "table_analyses": tables,
            "comparisons": list(combinations(cfg.get("systems", {}), 2))}


def publish_project(cfg, root):
    """Publish all configured comparisons through the accepted catalog transaction.

    Reads only saved statistics and replica products. The outer publication keeps
    the previous complete project generation if any selected comparison fails.
    """
    from .catalog import _catalog_lock, publish_catalog

    root = Path(root).resolve()
    selection = publication_plan(cfg)
    destination = root / "project_summary/figures"
    if not selection["figure_ids"] and not selection["table_analyses"]:
        return destination
    if not selection["comparisons"]:
        raise ValueError("The scientific catalog requires two configured conditions for publication")
    statistics = root / "project_summary/statistics"
    facts = read_statistics_manifest(statistics / "manifest.json")
    if not facts.complete:
        raise ValueError(f"Reporting requires completed saved statistics at {statistics}; run mdscope statistics first")
    destination.parent.mkdir(parents=True, exist_ok=True)
    with _catalog_lock(destination):
        with TemporaryDirectory(prefix=".production-reporting-", dir=destination.parent) as scratch:
            staging = Path(scratch) / "figures"
            if destination.exists():
                if destination.is_symlink() or any(path.is_symlink() for path in destination.rglob("*")):
                    raise ValueError("Existing publication contains symbolic links")
                shutil.copytree(destination, staging)
            else:
                staging.mkdir()
            selected_pairs = []
            for first, second in selection["comparisons"]:
                name = quote(first, safe="") + "__" + quote(second, safe="")
                selected_pairs.append(name)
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
