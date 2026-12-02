"""Canonical selection and rendering bindings for the replacement catalog."""

from contextlib import contextmanager
from functools import partial
from importlib import import_module
from pathlib import Path
from tempfile import TemporaryDirectory
import hashlib
import json
import os
import shutil

from ..core.persistence import atomic_json, publish_directory

from ..contracts.reporting import COMPOSITION_BINDINGS, composition_descriptor
from .prototype_data import (SavedProducts, register_catalog_sources, saved_read_session,
                             verify_catalog_sources)

# Render bindings are derived from the sole lightweight catalog contract.
# Consumers that only author or validate selections use COMPOSITION_BINDINGS.
COMPOSITIONS = {
    identifier: partial(getattr(import_module(module), function), **arguments)
    for identifier, (module, function, arguments, *_metadata) in COMPOSITION_BINDINGS.items()
}


def assemble_pdf_reports(staging, figure_ids, table_results=None, *, selected_reports=None):
    """Build selected scientific/QC PDF books from the completed vector page files.

    A source page retains the exact composition identity and byte digest. These
    are assembled inside the outer catalog staging directory, so any failure
    leaves the previously published generation intact.
    """
    import re

    from pypdf import PdfReader, PdfWriter

    from .table_reports import file_digest, pdf_digest

    groups = {}
    for identifier in figure_ids:
        owner = identifier.split(".", 1)[0]
        folder = staging / owner / identifier
        pages = sorted(folder.glob("*.pdf"), key=lambda path: [
            int(part) if part.isdigit() else part for part in re.split(r"(\d+)", path.name)
        ])
        if not pages:
            raise ValueError(f"Selected composition has no source vector PDF: {identifier}")
        report_type = ("quality_control" if composition_descriptor(identifier)["collection"] == "quality_control"
                       else "scientific")
        for page in pages:
            groups.setdefault(report_type, []).append({
                "figure_id": identifier,
                "source": page.relative_to(staging).as_posix(),
                "sha256": pdf_digest(page), "page_count": 1,
            })

    # Full-precision analysis tables are already published PDFs. Append their
    # pages as native vectors, retaining the source IDs and distinct table
    # identity in the report receipt, never rerendering exported CSVs.
    for analysis, record in sorted((table_results or {}).items()):
        if record["status"] != "complete":
            continue
        source = staging / "tables" / analysis / record["pdf"]
        count = len(PdfReader(source, strict=True).pages)
        if count != record["page_count"]:
            raise ValueError(f"Saved table PDF page count changed: {analysis}")
        groups.setdefault("scientific", []).append({
            "table_analysis": analysis, "source_ids": record["source_ids"],
            "source": source.relative_to(staging).as_posix(),
            "sha256": pdf_digest(source), "page_count": count,
        })

    reports = {}
    for name, pages in groups.items():
        if selected_reports is not None and name not in selected_reports:
            continue
        directory = staging / "reports"
        directory.mkdir(exist_ok=True)
        output = directory / f"{name}.pdf"
        writer = PdfWriter()
        try:
            for page in pages:
                path = staging / page["source"]
                if file_digest(path) != page["sha256"]:
                    raise ValueError(f"Source PDF changed during assembly: {path}")
                writer.append(str(path))
            writer.add_metadata({"/Title": f"MDscope {name.replace('_', ' ')} figures",
                                 "/Creator": "MDscope"})
            with output.open("wb") as stream:
                writer.write(stream)
        finally:
            writer.close()
        reports[name] = {"path": output.relative_to(staging).as_posix(),
                         "page_count": sum(page["page_count"] for page in pages),
                         "sha256": pdf_digest(output), "source_pages": pages}
    return reports


def _publication_request(cfg, systems, synthetic):
    """Conservative presentation fingerprint: changing config invalidates reuse."""
    from importlib.metadata import version

    settings_cfg = dict(cfg)
    settings_cfg["plots"] = {key: value for key, value in cfg.get("plots", {}).items()
                             if key not in {"include", "subjects", "tables", "reports", "enabled"}}
    settings = json.dumps(
        {"config": settings_cfg, "systems": list(systems), "synthetic": synthetic},
        sort_keys=True, separators=(",", ":"), default=str,
    )
    source = hashlib.sha256()
    package = Path(__file__).parents[1]
    for path in sorted(package.rglob("*.py")):
        source.update(path.relative_to(package).as_posix().encode())
        source.update(path.read_bytes())
    # The same source may rasterize/paginate differently across library versions.
    for library in ("matplotlib", "pandas", "numpy", "pypdf"):
        source.update(f"{library}:{version(library)}".encode())
    return {"configuration_sha256": hashlib.sha256(settings.encode()).hexdigest(),
            "renderer_sha256": source.hexdigest(),
            "selected_reports": cfg.get("plots", {}).get("reports")}


def _source_current(statistics, relative, expected):
    """Verify a recorded saved input, including recorded missingness."""
    from ..statistics.evidence import file_digest

    source = (statistics / relative).resolve()
    if not source.is_relative_to(statistics.parent.parent.resolve()):
        return False
    current = file_digest(source) if source.is_file() else None
    return current == expected


def _reusable_composition(source, statistics, target, session):
    """Reuse the existing dependency/output receipt; do not invent a cache."""
    from ..statistics.dependencies import reuse_family

    if not source.is_dir() or source.is_symlink():
        return False
    receipt = source / "dependencies.json"
    if not receipt.is_file():
        return False
    try:
        record = json.loads(receipt.read_text())
        inputs = record["dependencies"]["inputs"]
        if not isinstance(inputs, dict) or not all(
                _source_current(statistics, relative, digest)
                for relative, digest in inputs.items()):
            return False
        if any(path.is_symlink() for path in source.rglob("*")):
            return False
        # Canonical reuse_family also checks the complete saved output digest
        # set and refuses altered/missing numerical exports and figure pages.
        if not reuse_family(source, target, record["dependencies"]):
            return False
        products = SavedProducts(statistics, synthetic=True)
        products.digests.update(inputs)
        register_catalog_sources(products)
        return True
    except (OSError, ValueError, KeyError, TypeError):
        return False


def _table_inventory(statistics):
    """Detect additions/removals, not only changes to previously read products."""
    from ..contracts.statistics import CONTRAST_SOURCES, STATISTICS_CANDIDATES
    from ..statistics.evidence import file_digest

    # Watch the complete canonical family inventory: newly added products in
    # RDF, diffusion, coupling or lipid families can add rows to an already
    # published analysis table without changing any previously consumed file.
    paths = {family: family for family in STATISTICS_CANDIDATES}
    paths.update({family: folder for family, folder, *_ in CONTRAST_SOURCES
                  if family in paths})
    inventory = {
        f"{folder}/{name}": file_digest(statistics / folder / name)
        for family, folder in sorted(paths.items())
        for name in STATISTICS_CANDIDATES[family]
        if (statistics / folder / name).is_file()
    }
    for relative in ("evidence/findings.parquet", "evidence/manifest.json",
                     "coverage/contrast_coverage.parquet"):
        source = statistics / relative
        if source.is_file():
            inventory[relative] = file_digest(source)
    return inventory


def _reusable_table(source, statistics, record):
    """Admit an earlier analysis table only with valid PDF/CSV and saved sources."""
    from .table_reports import file_digest, pdf_digest

    if (not source.is_dir() or source.is_symlink()
            or record.get("status") != "complete"
            or any(path.is_symlink() for path in source.rglob("*"))):
        return False
    try:
        receipt = json.loads((source / "manifest.json").read_text())
        if receipt != record:
            return False
        if (pdf_digest(source / record["pdf"]) != record["pdf_sha256"]
                or file_digest(source / record["csv"]) != record["csv_sha256"]):
            return False
        return all(_source_current(statistics,
                                   str(Path("..") / ".." / item["path"]),
                                   item["sha256"])
                   for item in record["sources"])
    except (OSError, ValueError, KeyError, TypeError):
        return False


def _catalog_current(destination, statistics, previous, request, figure_ids,
                     table_analyses, *, table_inventory):
    """Do not replace/archival-publish a byte-identical, source-current catalog."""
    from .table_reports import file_digest, pdf_digest

    if (previous.get("request") != request
            or previous.get("figure_ids") != list(figure_ids)
            or previous.get("table_analyses") != list(table_analyses)
            or previous.get("table_inventory") != table_inventory):
        return False
    if set(previous.get("table_results", {})) != set(table_analyses):
        return False
    if any(not _reusable_composition(
            destination / identifier.split(".", 1)[0] / identifier,
            statistics, destination / identifier.split(".", 1)[0] / identifier, None)
           for identifier in figure_ids):
        return False
    if any(not _reusable_table(destination / "tables" / owner, statistics, record)
           for owner, record in previous.get("table_results", {}).items()
           if record.get("status") == "complete"):
        return False
    if any(record.get("status") != "complete" for record in previous.get("table_results", {}).values()):
        return False
    expected_reports = {
        "quality_control" if composition_descriptor(identifier)["collection"] == "quality_control"
        else "scientific" for identifier in figure_ids
    }
    if table_analyses:
        expected_reports.add("scientific")
    if request["selected_reports"] is not None:
        expected_reports.intersection_update(request["selected_reports"])
    if set(previous.get("reports", {})) != expected_reports:
        return False
    try:
        for record in previous.get("reports", {}).values():
            pdf = destination / record["path"]
            if pdf_digest(pdf) != record["sha256"]:
                return False
            if any(file_digest(destination / page["source"]) != page["sha256"]
                   for page in record["source_pages"]):
                return False
        return True
    except (OSError, ValueError, KeyError, TypeError):
        return False


def current_catalog_receipt(cfg, statistics, destination, systems, figure_ids, table_analyses):
    """Return the verified live receipt without staging or copying any outputs."""
    from ..statistics.evidence import validate_evidence

    try:
        previous = json.loads((destination / "catalog.json").read_text())
        request = _publication_request(cfg, systems, False)
        inventory = _table_inventory(statistics) if table_analyses else {}
        validate_evidence(statistics)
        if not _catalog_current(destination, statistics, previous, request,
                                figure_ids, table_analyses, table_inventory=inventory):
            return None
        sources = previous["sources"]
        if not isinstance(sources, dict) or not sources:
            return None
        if not all(_source_current(statistics, name, digest) for name, digest in sources.items()):
            return None
        return previous
    except (OSError, ValueError, KeyError, TypeError, AttributeError):
        return None


@contextmanager
def _catalog_lock(destination):
    """Process-scoped lock releases automatically after crashes or interruption.

    The stable lock inode is retained. Unlinking it would permit another process
    to lock a different inode while an existing publisher still holds this one.
    """
    lock = destination.parent / f".{destination.name}.catalog.lock"
    lock.parent.mkdir(parents=True, exist_ok=True)
    with lock.open("a+b") as handle:
        if os.name == "nt":
            import msvcrt
            handle.seek(0)
            if not handle.read(1):
                handle.write(b"0")
                handle.flush()
            handle.seek(0)
            try:
                msvcrt.locking(handle.fileno(), msvcrt.LK_NBLCK, 1)
            except OSError as exc:
                raise RuntimeError(f"Catalog publication already active: {lock}") from exc
        else:
            import fcntl
            try:
                fcntl.flock(handle.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
            except BlockingIOError as exc:
                raise RuntimeError(f"Catalog publication already active: {lock}") from exc
        try:
            yield
        finally:
            if os.name == "nt":
                handle.seek(0)
                msvcrt.locking(handle.fileno(), msvcrt.LK_UNLCK, 1)
            else:
                fcntl.flock(handle.fileno(), fcntl.LOCK_UN)


def publish_catalog(cfg, statistics, destination, systems, figure_ids, *,
                    synthetic=False, table_analyses=()):
    """Resolve exact IDs and publish the selected compositions as one review."""
    figure_ids = tuple(figure_ids)
    table_analyses = tuple(table_analyses)
    if len(set(table_analyses)) != len(table_analyses):
        raise ValueError("Duplicate selected statistical table analysis")
    if len(set(figure_ids)) != len(figure_ids):
        raise ValueError("Duplicate composition ID")
    unknown = set(figure_ids) - COMPOSITIONS.keys()
    if unknown:
        raise ValueError(f"Unknown composition IDs: {sorted(unknown)}")
    destination = Path(destination).resolve()
    statistics = Path(statistics).resolve()
    if (destination == statistics or destination in statistics.parents
            or statistics in destination.parents):
        raise ValueError("Review destination must be outside the saved statistics generation")
    with _catalog_lock(destination):
        return _publish_catalog_locked(cfg, statistics, destination, systems,
                                      figure_ids, table_analyses, synthetic)


def _publish_catalog_locked(cfg, statistics, destination, systems, figure_ids,
                            table_analyses, synthetic):
    if not synthetic:
        from ..statistics.manifest import read_statistics_manifest
        from ..statistics.evidence import validate_evidence

        if read_statistics_manifest(statistics / "manifest.json").state != "complete":
            raise ValueError("Catalog reuse requires completed saved statistics")
        validate_evidence(statistics)
    request = _publication_request(cfg, systems, synthetic)
    inventory = _table_inventory(statistics) if table_analyses else {}
    previous = {}
    if (destination / "catalog.json").is_file():
        try:
            previous = json.loads((destination / "catalog.json").read_text())
        except (OSError, ValueError):
            previous = {}
    if _catalog_current(destination, statistics, previous, request, figure_ids,
                        table_analyses, table_inventory=inventory):
        return destination
    destination.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=".catalog-review-", dir=destination.parent) as temporary:
        staging = Path(temporary) / "figures"
        staging.mkdir()
        with saved_read_session() as reads:
            reusable = all(previous.get("request", {}).get(key) == request[key]
                           for key in ("configuration_sha256", "renderer_sha256"))
            reused_ids = []
            for identifier in figure_ids:
                owner, _ = identifier.split(".", 1)
                target = staging / owner / identifier
                origin = destination / owner / identifier
                if reusable and _reusable_composition(origin, statistics, target, reads):
                    reused_ids.append(identifier)
                else:
                    try:
                        COMPOSITIONS[identifier](cfg, statistics, target,
                                                 systems, synthetic=synthetic)
                    except (OSError, ValueError) as exc:
                        raise ValueError(f"Composition {identifier} unavailable: {exc}") from exc
            table_results = {}
            if table_analyses:
                from ..statistics.evidence import file_digest
                from ..statistics.manifest import read_statistics_manifest
                from .statistical_tables import render_statistical_reports

                # Tables consume canonical saved products through the same
                # single-generation reader used by scientific figure pages.
                if statistics.parent.name != "project_summary":
                    raise ValueError("Analysis tables need project_summary/statistics")
                facts = read_statistics_manifest(statistics / "manifest.json")
                if not synthetic and facts.state != "complete":
                    raise ValueError("Analysis tables require completed saved statistics")
                products = SavedProducts(statistics, synthetic=synthetic)
                if not synthetic:
                    products.validate_evidence()
                manifest_path = statistics / "manifest.json"
                products.digests["manifest.json"] = (
                    file_digest(manifest_path) if manifest_path.is_file() else None)
                # Reuse completed per-owner tables only when the complete
                # candidate-file inventory is unchanged. Newly produced table
                # products cannot hide behind an older no-rows receipt.
                old = previous.get("table_results", {})
                if (reusable and previous.get("table_inventory") == inventory
                        and all(_reusable_table(destination / "tables" / name,
                                                statistics, old.get(name, {}))
                                for name in table_analyses)):
                    for name in table_analyses:
                        shutil.copytree(destination / "tables" / name,
                                        staging / "tables" / name)
                        table_results[name] = old[name]
                        for source in old[name]["sources"]:
                            key = str(Path("..") / ".." / source["path"])
                            products.digests[key] = source["sha256"]
                else:
                    table_results = render_statistical_reports(
                        cfg, statistics.parent.parent,
                        destination=staging / "tables", analysis_filter=table_analyses,
                        read_saved=products.read, synthetic=synthetic)
                register_catalog_sources(products)
            verify_catalog_sources(reads)
            reports = assemble_pdf_reports(staging, figure_ids, table_results,
                                           selected_reports=cfg.get("plots", {}).get("reports"))
            atomic_json(staging / "catalog.json", {
                "figure_ids": figure_ids, "table_analyses": table_analyses,
                "table_results": table_results, "request": request,
                "table_inventory": inventory, "reused_figure_ids": reused_ids,
                "saved_table_reads": reads["reads"],
                "saved_table_cache_hits": reads["hits"], "cache_limit_bytes": reads["max_bytes"],
                "tracked_saved_sources": len(reads["sources"]),
                "sources": {Path(os.path.relpath(path, statistics)).as_posix(): digest
                            for path, digest in reads["sources"].items()},
                "reports": reports,
            })
        with publish_directory(staging, destination, destination.parent / ".archives", destination.name):
            pass
    return destination
