"""Publish scalar figures from a completed immutable statistics generation."""

from dataclasses import asdict
from shutil import copyfile
from pathlib import Path
from tempfile import TemporaryDirectory

from collections import Counter

from ..config.reporting import saved_figure_requests, scalar_publication_plan
from ..contracts.sequence_annotations import sequence_annotations
from ..core.persistence import atomic_json
from ..core.provenance import file_digest
from .pairwise import prepare_atlas, render_atlas
from .prepare import plan_figures, plan_saved_figures, prepare_figure, prepare_saved_figure
from .profiles import plan_structural_figures, render_structural
from .render import render_figure
from .saved_products import iter_statistical_records, read_statistics_inventory
from .spatial import render_spatial


def publish_project(cfg, statistics_root, destination, *, budget_bytes=16 << 20, attestation=None):
    """Atomically publish figures, exact exports and their scientific receipts.

    ``attestation`` = ``(statistics manifest sha256, recipe)`` states the
    resampling recipe of a version 2 statistics generation, which records
    none (``saved_products.read_statistics_inventory``); the publication
    receipt keeps it beside the statistics digests.
    """
    statistics_root, destination = Path(statistics_root), Path(destination)
    if destination.exists():
        raise FileExistsError(destination)
    sections = {"saved_publication", "structural_publication", "scalar_publication"} & cfg.keys()
    if len(sections) != 1:
        raise ValueError("Choose one publication composition per generation")
    section, = sections
    structural, saved = section == "structural_publication", section == "saved_publication"
    systems, compositions, formats, mode = scalar_publication_plan(cfg, section=section)
    annotations = sequence_annotations(cfg[section]) if structural or saved else ()
    if (structural or saved) and compositions:
        raise ValueError("Named scalar compositions are only available for scalar publication")
    if type(budget_bytes) is not int or budget_bytes < 16:
        raise ValueError("Publication needs a positive metadata and record budget")
    read_budget = budget_bytes // 2
    manifest_digest, statistics_digest, inventory = read_statistics_inventory(
        statistics_root, budget_bytes=read_budget, attestation=attestation)
    if saved:
        planned = tuple(plan_saved_figures(inventory, systems, saved_figure_requests(cfg[section])))
    else:
        planned = tuple(plan_structural_figures(inventory, systems) if structural
                        else plan_figures(inventory, systems, compositions, mode))
    destination.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=".publication-", dir=destination.parent) as temporary:
        stage = Path(temporary) / "generation"
        stage.mkdir()
        exact = stage / "records.jsonl"
        copyfile(statistics_root / "records.jsonl", exact)
        if file_digest(exact) != statistics_digest:
            raise ValueError("Saved statistical record digest differs from receipt")
        figures = []
        generated = [exact]
        for plan in planned:
            entry = {"plan": asdict(plan), "artifacts": []}
            figures.append(entry)
            if not plan.eligible:
                continue
            records = iter_statistical_records(statistics_root, inventory, plan, budget_bytes=read_budget)
            if saved:
                data = prepare_saved_figure(plan, records, budget_bytes=read_budget)
                paths = ()
                if data.rows and plan.geometry == "atlas":
                    atlas = prepare_atlas(data, systems, budget_bytes=read_budget)
                    paths = render_atlas(atlas, systems, formats=formats, destination=stage)
                    if atlas.diagnostic_reason:
                        entry["diagnostic_unavailable_reason"] = atlas.diagnostic_reason
                    del atlas
                elif data.rows:
                    paths = render_spatial(data, systems, annotations, formats=formats, destination=stage)
                entry["support"] = dict(Counter(
                    f"{row.observation_status.name.lower()}/{row.screening_status}/{row.uncertainty_status}"
                    for row in data.rows))
                for attribute in ("conditional_support", "episode_support"):
                    counts = Counter(getattr(row, attribute).status for row in data.rows
                                     if getattr(row, attribute) is not None)
                    if counts:
                        entry[attribute] = dict(counts)
                if not paths:
                    entry["unavailable_reason"] = "No matching saved display records"
                del data
            else:
                rows = prepare_figure(plan, records)
                if structural:
                    paths = render_structural(plan, rows, systems, annotations, formats=formats, destination=stage)
                else:
                    paths = render_figure(plan, rows, systems, formats=formats, destination=stage)
            generated.extend(paths)
            entry["artifacts"] = [path.name for path in paths]
        if (file_digest(statistics_root / "manifest.json") != manifest_digest
                or file_digest(statistics_root / "records.jsonl") != statistics_digest):
            raise ValueError("Saved statistics changed during publication")
        atomic_json(stage / "manifest.json", {
            "version": 1, "complete": True, "statistics_manifest_sha256": manifest_digest,
            "statistics_records_sha256": statistics_digest,
            "statistics_resampling_attestation": None if attestation is None else list(attestation),
            "mode": mode, "figures": figures,
            "sequence_annotations": annotations,
            "systems": [{"key": key, "label": label, "color": color} for key, (label, color) in systems.items()],
            "artifacts": {path.name: file_digest(path) for path in generated},
        })
        stage.rename(destination)
