"""Publish scalar figures from a completed immutable statistics generation."""

from dataclasses import asdict, replace
from math import ceil
from shutil import copyfile
from pathlib import Path
from tempfile import TemporaryDirectory

from ..config.reporting import (saved_figure_requests, saved_presentation_charge, saved_sequence_annotations,
                                scalar_publication_plan)
from ..contracts.sequence_annotations import sequence_annotations
from ..core.persistence import atomic_json
from ..core.provenance import file_digest
from .interpretation import admitted_context, interpret, write_caption
from .pairwise import iter_atlas_pages, prepare_atlas, render_atlas
from .prepare import (plan_figures, plan_saved_figures, prepare_figure, prepare_saved_figure,
                      profile_read_budget, saved_rows, summarize_display)
from .profiles import plan_structural_figures, render_structural
from .render import render_figure
from .saved_products import iter_statistical_records, read_statistics_inventory
from .spatial import render_spatial


def publish_project(cfg, statistics_root, destination, *, budget_bytes=None, attestation=None, measurement_context=()):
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
    if budget_bytes is None:
        budget_bytes = (128 if saved else 16) << 20
    if type(budget_bytes) is not int or budget_bytes < 16:
        raise ValueError("Publication needs a positive metadata and record budget")
    read_budget = budget_bytes // 2
    metadata = saved_presentation_charge(cfg[section], read_budget) if saved else 0
    context, context_charge = admitted_context(measurement_context, read_budget - metadata) if saved else ({}, 0)
    metadata += context_charge
    study = cfg[section].get("study_label", "") if saved else ""
    if not isinstance(study, str) or len(study) > 100 or "\n" in study:
        raise ValueError("Publication study_label needs one short display line")
    systems, compositions, formats, mode = scalar_publication_plan(cfg, section=section)
    annotations = (saved_sequence_annotations(cfg[section]) if saved else
                   sequence_annotations(cfg[section]) if structural else ())
    if (structural or saved) and compositions:
        raise ValueError("Named scalar compositions are only available for scalar publication")
    manifest_digest, statistics_digest, inventory = read_statistics_inventory(
        statistics_root, budget_bytes=read_budget - metadata, attestation=attestation)
    if saved:
        requests = saved_figure_requests(cfg[section])
        # Inventory decoding and the concurrently retained plan/annotation indexes
        # have their own half. The other half admits one projection and page.
        metadata += 8 * (statistics_root / "manifest.json").stat().st_size
        counts = {}
        for measurement, _, _ in inventory:
            counts[measurement] = counts.get(measurement, 0) + 1
        references = sum(counts.get(req.measurement, 0) * max(1, len(req.slices)) for req in requests)
        category_plans = sum(counts.get(req.measurement, 0) for req in requests if req.family == "categorical")
        metadata += 384 * len(inventory) + 512 * references + 1536 * category_plans + 4096 * len(requests)
        if metadata > read_budget:
            raise ValueError("Saved publication plans exceed the metadata budget; narrow figure selection or raise budget_bytes")
        planned = tuple(plan_saved_figures(inventory, systems, requests))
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
        captions = stage / "captions.md"
        if saved:
            captions.write_text("# Figure legends\n\nEditable baseline captions for the receipt-linked figures.\n\n", encoding="utf-8")
            generated.append(captions)
        map_scales = {}
        for plan in planned:
            entry = {"plan": asdict(plan), "artifacts": []}
            figures.append(entry)
            if saved:
                description = interpret(plan, context, study)
                entry.update(title=description.heading.replace("\n", " · "),
                             request_context_verified=plan.measurement in context,
                             caption={"path": captions.name, "anchor": plan.id})
            if not plan.eligible:
                if saved:
                    with captions.open("a", encoding="utf-8") as stream:
                        write_caption(stream, plan, description, None, systems, (), entry, annotations)
                continue
            if saved:
                def load(keys, available=read_budget, active=plan):
                    def read(exact_keys, budget):
                        return iter_statistical_records(statistics_root, inventory,
                                                        replace(active, record_keys=exact_keys), budget_bytes=budget)
                    return saved_rows(active, keys, inventory, read, budget_bytes=available)

                paths = ()
                if plan.geometry == "atlas":
                    atlas = prepare_atlas(plan, inventory, load, systems, annotations,
                                          metadata_bytes=read_budget - metadata, budget_bytes=read_budget)
                    atlas = replace(atlas, interpretation=description)
                    summary = atlas.summary
                    if atlas.panels:
                        # In the smallest possible tile one cell can need a page.
                        # Bound retained file receipts even for a sparse Cartesian union.
                        metadata += 256 * len(formats) * (
                            len(atlas.facets) * len(atlas.axes[0]) * len(atlas.axes[1]) * ceil(len(atlas.panels) / 3)
                            + bool(atlas.connections))
                        if metadata + 256 * len(atlas.overlays) > read_budget:
                            raise ValueError("Atlas page receipts exceed the metadata budget; narrow the axes or raise budget_bytes")
                        paths = render_atlas(atlas, iter_atlas_pages(atlas, inventory, load, read_budget), systems,
                                             formats=formats, destination=stage, budget_bytes=read_budget)
                    if atlas.diagnostic_reason:
                        entry["diagnostic_unavailable_reason"] = atlas.diagnostic_reason
                    entry.update(atlas.support)
                    del atlas
                else:
                    count = len(plan.record_keys)
                    if plan.geometry == "categories":
                        page_bound = ceil((count + len(plan.category_order)) / 24)
                    elif plan.geometry == "map":
                        page_bound = ceil(count * len(systems)**2 / 6)
                    else:
                        page_bound = ceil(count / 5)
                    metadata += 256 * len(formats) * page_bound
                    if metadata > read_budget:
                        raise ValueError("Saved profile page receipts exceed the metadata budget; narrow the figure selection")
                    available = profile_read_budget(plan, inventory, systems, read_budget, annotations)
                    common = None
                    if plan.geometry == "map":
                        if plan.measurement not in map_scales:
                            keys = dict.fromkeys(key for sibling in planned if sibling.geometry == "map"
                                                 and sibling.measurement == plan.measurement for key in sibling.record_keys)
                            map_scales[plan.measurement] = summarize_display(
                                (row for key in keys for row in load((key,))), systems)
                            del keys
                        common = map_scales[plan.measurement]
                    data = prepare_saved_figure(plan, load(plan.record_keys, available), systems, common=common)
                    data = replace(data, interpretation=description)
                    summary = data.summary
                    if data.rows:
                        paths = render_spatial(data, systems, annotations, formats=formats, destination=stage)
                    entry.update(data.summary.support)
                    del data
                if not paths:
                    entry["unavailable_reason"] = "No matching saved display records"
                with captions.open("a", encoding="utf-8") as stream:
                    write_caption(stream, plan, description, summary if paths else None, systems, paths, entry, annotations)
            else:
                records = iter_statistical_records(statistics_root, inventory, plan, budget_bytes=read_budget)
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
