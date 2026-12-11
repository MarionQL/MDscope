"""Publish scalar figures from a completed immutable statistics generation."""

from dataclasses import asdict, replace
from math import ceil
from shutil import copyfile
from pathlib import Path
from tempfile import TemporaryDirectory

from ..config.reporting import (saved_figure_requests, saved_presentation_charge, saved_sequence_annotations,
                                scalar_publication_plan)
from ..contracts.reporting import COMPOSITIONS, PUBLICATION_SECTIONS, draws, figure_style, section_draws
from ..contracts.sequence_annotations import sequence_annotations
from ..core.persistence import atomic_json
from ..core.provenance import file_digest
from .interpretation import admitted_context, interpret
from .layout import ATLAS_PANELS, CATEGORIES_PER_PAGE, LINE_ROWS, MAP_PANELS
from .pairwise import iter_atlas_pages, prepare_atlas
from .prepare import (plan_figures, plan_saved_figures, prepare_figure, prepare_saved_figure,
                      profile_read_budget, saved_rows, summarize_display)
from .profiles import plan_structural_figures, render_structural
from .render import render_figure
from .saved_products import iter_statistical_records, read_statistics_inventory
from .spatial import render_atlas, render_spatial


def drawable_inventory(section, inventory, *, context=None):
    """Split a statistics inventory into what one fixed section draws and what it does not.

    A statistics generation may hold every configured family. The scalar and
    structural sections draw only the estimators their composition accepts
    (``contracts.reporting.draws``); every other measurement is listed with
    the sections that can draw it. The exact export always keeps all records.
    """
    drawn, skipped, excluded = {}, {}, set()
    for key, item in inventory.items():
        measurement, group, coordinate = key
        estimator = measurement.estimator_id
        # A scalar forest draws one value per exact group, never a coordinate axis or a pair range.
        shaped = section != "scalar_publication" or ((not coordinate or estimator == "minimum_distance_proximity")
                                                     and "pair_features" not in item)
        if not shaped or not section_draws(section, estimator):
            reason = f"{section} does not draw {estimator}"
        elif context is not None and measurement not in context:
            reason = "Saved scientific identity does not match an exact configured measurement"
            if section == "scalar_publication":
                excluded.update((key, (estimator, measurement.run_id, *group)))
        else:
            drawn[key] = item
            continue
        if measurement not in skipped:
            skipped[measurement] = {
                "measurement": asdict(measurement), "reason": reason,
                "drawn_by": sorted({candidate.section for candidate in COMPOSITIONS.values()
                                    if draws(candidate, estimator)}),
            }
    if not drawn and context is None:
        raise ValueError(f"No saved measurement in this statistics generation can be drawn by {section}; "
                         "mdscope catalog lists each estimator's compositions")
    return drawn, list(skipped.values()), excluded


def publish_project(cfg, statistics_root, destination, *, budget_bytes=None, measurement_context=None):
    """Atomically publish figures, exact exports and their scientific receipts.

    Publication reads only the saved statistics generation: it opens no
    trajectory and performs no inference. Its section's ``style`` and
    ``formats`` change presentation only; the exact numerical export and its
    digests are copied unchanged.
    """
    statistics_root, destination = Path(statistics_root), Path(destination)
    if destination.exists():
        raise FileExistsError(destination)
    sections = set(PUBLICATION_SECTIONS) & cfg.keys()
    if len(sections) != 1:
        raise ValueError(f"Choose exactly one of {', '.join(PUBLICATION_SECTIONS)} per publication generation")
    section, = sections
    structural, saved = section == "structural_publication", section == "saved_publication"
    if budget_bytes is None:
        budget_bytes = 128 << 20
    if type(budget_bytes) is not int or budget_bytes < 16:
        raise ValueError("Publication needs a positive metadata and record budget")
    read_budget = budget_bytes // 2
    metadata = saved_presentation_charge(cfg[section], read_budget) if saved else 0
    context, context_charge = (admitted_context(measurement_context, read_budget - metadata)
                               if measurement_context is not None else ({}, 0))
    metadata += context_charge
    study = cfg[section].get("study_label", "") if saved else ""
    if not isinstance(study, str) or len(study) > 100 or "\n" in study:
        raise ValueError("Publication study_label needs one short display line")
    systems, compositions, formats, mode = scalar_publication_plan(cfg, section=section)
    style = figure_style(cfg[section].get("style"))
    annotations = (saved_sequence_annotations(cfg[section]) if saved else
                   sequence_annotations(cfg[section]) if structural else ())
    if (structural or saved) and compositions:
        raise ValueError("Named scalar compositions are only available for scalar publication")
    manifest_digest, statistics_digest, inventory = read_statistics_inventory(
        statistics_root, budget_bytes=read_budget - metadata)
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
        not_drawn = []
    else:
        inventory, not_drawn, excluded = drawable_inventory(
            section, inventory, context=context if measurement_context is not None else None)
        if excluded and compositions:
            # An alias shared by an excluded generation and an exact match
            # still selects the exact match. Preserve errors for unknown selectors.
            aliases = {(key.estimator_id, key.run_id, *group) for key, group, _ in inventory}
            compositions = {name: tuple(member for member in members if member not in excluded or member in aliases)
                            for name, members in compositions.items()}
            compositions = {name: members for name, members in compositions.items() if members}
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
        alignments = {key[0]: item["alignment"] for key, item in inventory.items() if "alignment" in item}
        generated = [exact]
        map_scales = {}
        for plan in planned:
            entry = {"plan": asdict(plan), "artifacts": []}
            drawn = dict.fromkeys(key for key, _, _ in plan.record_keys if key in alignments)
            if drawn:
                entry["alignment"] = [alignments[key] for key in drawn]
            figures.append(entry)
            if saved:
                description = interpret(plan, context, study)
                entry.update(title=description.heading.replace("\n", " · "),
                             request_context_verified=plan.measurement in context)
            if not plan.eligible:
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
                                          metadata_bytes=read_budget - metadata, budget_bytes=read_budget, style=style)
                    atlas = replace(atlas, interpretation=description)
                    if atlas.panels:
                        # In the smallest possible tile one cell can need a page.
                        # Bound retained file receipts even for a sparse Cartesian union.
                        metadata += 256 * len(formats) * (
                            len(atlas.facets) * len(atlas.axes[0]) * len(atlas.axes[1])
                            * ceil(len(atlas.panels) / ATLAS_PANELS)
                            + bool(atlas.connections))
                        if metadata + 256 * len(atlas.overlays) > read_budget:
                            raise ValueError("Atlas page receipts exceed the metadata budget; narrow the axes or raise budget_bytes")
                        paths = render_atlas(atlas, iter_atlas_pages(atlas, inventory, load, read_budget, style), systems,
                                             formats=formats, destination=stage, budget_bytes=read_budget, style=style)
                    if atlas.diagnostic_reason:
                        entry["diagnostic_unavailable_reason"] = atlas.diagnostic_reason
                    entry.update(atlas.support)
                    del atlas
                else:
                    count = len(plan.record_keys)
                    if plan.geometry == "categories":
                        page_bound = ceil((count + len(plan.category_order)) / CATEGORIES_PER_PAGE)
                    elif plan.geometry == "map":
                        page_bound = ceil(count * len(systems)**2 / MAP_PANELS)
                    else:
                        page_bound = ceil(count / LINE_ROWS)
                    metadata += 256 * len(formats) * page_bound
                    if metadata > read_budget:
                        raise ValueError("Saved profile page receipts exceed the metadata budget; narrow the figure selection")
                    available = profile_read_budget(plan, inventory, systems, read_budget, annotations, style)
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
                    if data.rows:
                        paths = render_spatial(data, systems, annotations, formats=formats, destination=stage, style=style)
                    entry.update(data.summary.support)
                    del data
                if not paths:
                    entry["unavailable_reason"] = "No matching saved display records"
            else:
                records = iter_statistical_records(statistics_root, inventory, plan, budget_bytes=read_budget)
                rows = prepare_figure(plan, records)
                if structural:
                    paths = render_structural(plan, rows, systems, annotations, formats=formats, destination=stage,
                                              budget_bytes=read_budget, style=style)
                else:
                    paths = render_figure(plan, rows, systems, formats=formats, destination=stage,
                                          budget_bytes=read_budget, style=style)
            generated.extend(paths)
            entry["artifacts"] = [path.name for path in paths]
        if (file_digest(statistics_root / "manifest.json") != manifest_digest
                or file_digest(statistics_root / "records.jsonl") != statistics_digest):
            raise ValueError("Saved statistics changed during publication")
        atomic_json(stage / "manifest.json", {
            # Version 2 names systems by their configured names and records replica labels (#406).
            "version": 2, "complete": True, "statistics_manifest_sha256": manifest_digest,
            "statistics_records_sha256": statistics_digest,
            "mode": mode, "style": asdict(style), "figures": figures, "not_drawn": not_drawn,
            "sequence_annotations": annotations,
            "systems": [{"system": key, "label": label, "color": color,
                         "replicas": {replica: name for (system, replica), name in
                                      getattr(systems, "replicas", {}).items() if system == key}}
                        for key, (label, color) in systems.items()],
            "artifacts": {path.name: file_digest(path) for path in generated},
        })
        stage.rename(destination)
