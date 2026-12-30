"""Publish the figures of one publication section from a completed immutable statistics generation."""

from dataclasses import asdict, dataclass, replace
from functools import partial
import logging
from math import ceil
from shutil import copyfile
from pathlib import Path
from tempfile import TemporaryDirectory

from ..errors import ResourceRefusal, needs
from ..config.reporting import publication_plan, saved_presentation_charge, saved_sequence_annotations
from ..config.runs import measurement_path
from ..contracts.reporting import SavedFigurePlan, figure_style
from ..contracts.sequence_annotations import sequence_annotations
from ..core.diagnostics import Progress, warning
from ..core.resources import available_bytes
from ..core.persistence import atomic_json, sync_directory, sync_file
from ..core.provenance import file_digest
from .interpretation import admitted_context, interpret
from .layout import ATLAS_PANELS, LINE_ROWS, MAP_PANELS
from .pairwise import iter_atlas_pages, prepare_atlas
from .prepare import (plan_figures, plan_saved_figures, prepare_figure, prepare_saved_figure,
                      profile_read_budget, saved_row_charge, saved_rows, summarize_display)
from .profiles import plan_structural_figures, render_structural
from .render import render_figure
from .saved_products import (iter_statistical_records, read_statistics_inventory, record_selection,
                             records_screened, verify_range_systems)
from .selection import dispositions, select_figures
from .spatial import render_atlas, render_spatial


_LOG = logging.getLogger(__name__)


def _draw_groups(plan, draw):
    """Retry automatic scalar groups separately, after releasing the failed page's rows."""
    try:
        return draw(plan)
    except ResourceRefusal:
        if plan.composition != "scalar_forest" or plan.scalar_composition or len(plan.record_keys) == 1:
            raise
    return tuple(path for i, key in enumerate(plan.record_keys, 1)
                 for path in draw(replace(plan, id=f"{plan.id}_p{i:02}", record_keys=(key,))))


@dataclass(frozen=True)
class _Drawing:
    """What every figure of one publication is drawn from, and where its pages are staged."""
    statistics_root: Path
    inventory: dict
    systems: object
    annotations: object
    structural_annotations: object
    records_drawn: object
    formats: tuple
    style: object
    stage: Path
    budget_bytes: int


def _discard(stage, written):
    """Remove what a skipped figure left in the stage since ``written`` was listed."""
    for path in sorted(set(stage.rglob("*")) - written, reverse=True):
        path.unlink() if path.is_file() else path.rmdir()


def _saved_loader(job, plan, read_budget):
    """The saved rows of ``plan``'s record keys, read within a budget (``read_budget`` unless given)."""
    def load(keys, available=read_budget):
        def read(exact_keys, budget):
            return iter_statistical_records(job.statistics_root, job.inventory, replace(plan, record_keys=exact_keys),
                                            budget_bytes=budget, selection=job.records_drawn)
        return saved_rows(plan, keys, job.inventory, read, budget_bytes=available)
    return load


def _draw_atlas(job, plan, description, load, entry, metadata):
    """Draw a pair atlas; returns its paths and the metadata charge with its page receipts."""
    read_budget = job.budget_bytes - metadata
    atlas = prepare_atlas(plan, job.inventory, load, job.systems, job.annotations,
                          metadata_bytes=read_budget, budget_bytes=read_budget, style=job.style)
    atlas = replace(atlas, interpretation=description)
    paths = ()
    if atlas.panels:
        # In the smallest possible tile one cell can need a page.
        # Bound retained file receipts even for a sparse Cartesian union.
        metadata += 256 * len(job.formats) * (
            len(atlas.facets) * len(atlas.axes[0]) * len(atlas.axes[1]) * ceil(len(atlas.panels) / ATLAS_PANELS)
            + bool(atlas.connections))
        read_budget = job.budget_bytes - metadata - 256 * len(atlas.overlays)
        if read_budget <= 0:
            raise ResourceRefusal(needs("Atlas page receipts", metadata + 256 * len(atlas.overlays),
                                        job.budget_bytes) + "; narrow the axes or run with more memory")
        paths = render_atlas(atlas, iter_atlas_pages(atlas, job.inventory, load, read_budget, job.style), job.systems,
                             formats=job.formats, destination=job.stage, budget_bytes=read_budget, style=job.style)
    if atlas.diagnostic_reason:
        entry["diagnostic_unavailable_reason"] = atlas.diagnostic_reason
    entry.update(atlas.support)
    return paths, metadata


def _profile_pages(plan, systems):
    """The most pages a saved profile, category or map figure can draw."""
    count = len(plan.record_keys)
    if plan.geometry == "categories":
        return count + len(plan.category_order)  # at most one page per row
    if plan.geometry == "map":
        return ceil(count * len(systems)**2 / MAP_PANELS)
    return ceil(count / LINE_ROWS)


def _map_scale(plan, planned, map_scales, load, read_budget, systems):
    """The display scale shared by every map of the plan's measurement, summarized once."""
    if plan.measurement not in map_scales:
        keys = dict.fromkeys(key for sibling in planned
                             if isinstance(sibling, SavedFigurePlan) and sibling.geometry == "map"
                             and sibling.measurement == plan.measurement for key in sibling.record_keys)
        map_scales[plan.measurement] = summarize_display(
            (row for key in keys for row in load((key,), read_budget)), systems)
    return map_scales[plan.measurement]


def _draw_profile(job, plan, description, load, entry, metadata, planned, map_scales):
    """Draw a saved profile, category or map figure; returns its paths and the metadata charge."""
    metadata += 256 * len(job.formats) * _profile_pages(plan, job.systems)
    if metadata >= job.budget_bytes:
        raise ResourceRefusal(needs("Profile page receipts", metadata, job.budget_bytes)
                              + "; narrow the figure selection or run with more memory")
    read_budget = job.budget_bytes - metadata
    available, page_bytes = profile_read_budget(plan, job.inventory, job.systems, read_budget, job.annotations,
                                                job.style, job.records_drawn.contrasts)
    common = (_map_scale(plan, planned, map_scales, load, read_budget, job.systems)
              if plan.geometry == "map" else None)
    data = prepare_saved_figure(plan, load(plan.record_keys, available), job.systems, common=common)
    data = replace(data, interpretation=description, page_bytes=page_bytes)
    paths = ()
    if data.rows:
        paths = render_spatial(data, job.systems, job.annotations, formats=job.formats, destination=job.stage,
                               style=job.style)
    entry.update(data.summary.support)
    return paths, metadata


def _draw_scalar(job, plan, read_budget):
    """Draw a scalar forest or structural profile, retrying automatic scalar groups separately."""
    def draw(part):
        charge = saved_row_charge(part.record_keys, job.inventory)
        if charge > read_budget:
            raise ResourceRefusal(needs("Saved figure records", charge, read_budget)
                                  + "; narrow the figure or run with more memory")
        records = iter_statistical_records(job.statistics_root, job.inventory, part, budget_bytes=read_budget,
                                           selection=job.records_drawn)
        rows = prepare_figure(part, records)
        options = dict(destination=job.stage, formats=job.formats, budget_bytes=read_budget - charge, style=job.style)
        if part.composition == "structural_profile":
            return render_structural(part, rows, job.systems, job.structural_annotations, **options)
        return render_figure(part, rows, job.systems, **options)

    return _draw_groups(plan, draw)


def _draw_plan(job, plan, description, entry, metadata, planned, map_scales):
    """Draw one eligible figure; returns its paths and the metadata charge with its page receipts."""
    if not isinstance(plan, SavedFigurePlan):
        return _draw_scalar(job, plan, job.budget_bytes - metadata), metadata
    load = _saved_loader(job, plan, job.budget_bytes - metadata)
    if plan.geometry == "atlas":
        paths, metadata = _draw_atlas(job, plan, description, load, entry, metadata)
    else:
        paths, metadata = _draw_profile(job, plan, description, load, entry, metadata, planned, map_scales)
    if not paths:
        entry["unavailable_reason"] = "No matching saved display records"
    return paths, metadata


def publish_project(cfg, statistics_root, destination, *, budget_bytes=None, measurement_context=None):
    """Atomically publish figures, exact exports and their scientific receipts.

    ``cfg`` is the resolved ``publication`` section
    (``config.reporting.publication_config``). Every saved measurement is
    routed to its figures by ``reporting.selection.select_figures``: its
    overrides, else its baseline figure. The receipt records, and the call
    returns, each measurement's final disposition: generated (with its
    artifacts), skipped or unsupported (with the reason). A figure over its
    own presentation, read or page-receipt budget (``ResourceRefusal``) is
    skipped and the others are drawn; any other refusal publishes nothing.
    Publication reads only the saved statistics generation: it opens no
    trajectory and performs no inference. ``style`` and ``formats`` change
    presentation only; the exact numerical export and its digests are copied
    unchanged, whatever is drawn.
    """
    statistics_root, destination = Path(statistics_root), Path(destination)
    if destination.exists():
        raise FileExistsError(destination)
    if "publication" not in cfg:
        raise ValueError("Publish one resolved publication section")
    spec = cfg["publication"]
    budget_bytes = available_bytes(budget_bytes)
    if type(budget_bytes) is not int or budget_bytes < 16:
        raise ValueError("Publication needs a positive metadata and record budget")
    metadata = saved_presentation_charge(spec, budget_bytes)
    context, context_charge = (admitted_context(measurement_context, budget_bytes - metadata)
                               if measurement_context is not None else ({}, 0))
    metadata += context_charge
    study = spec.get("study_label", "")
    if not isinstance(study, str) or len(study) > 100 or "\n" in study:
        raise ValueError("Publication study_label needs one short display line")
    systems, compositions, formats, mode = publication_plan(cfg)
    style = figure_style(spec.get("style"))
    annotations = saved_sequence_annotations(spec)
    structural_annotations = sequence_annotations(spec)
    manifest_digest, statistics_digest, inventory, named = read_statistics_inventory(
        statistics_root, budget_bytes=budget_bytes - metadata, named_contrasts=True)
    # Figures draw only the published systems and the contrasts between them; the export keeps every record.
    records_drawn, contrasts = record_selection(systems, named, spec.get("contrasts"))
    paths = {key: measurement_path(request) for key, request in context.items()}
    metadata += 8 * (statistics_root / "manifest.json").stat().st_size
    # Plan only the ranges holding a published system: a residue that only unpublished systems have (another
    # oligomer's) is not drawn. A range without recorded systems is planned, as before they were recorded.
    planned_ranges = {key: item for key, item in inventory.items()
                      if "systems" not in item or not records_drawn.systems.isdisjoint(item["systems"])}
    # Those ranges are read row by row to confirm the systems that left them out.
    verify_range_systems(statistics_root, inventory, [key for key in inventory if key not in planned_ranges],
                         budget_bytes=(budget_bytes - metadata) // 8)
    screened = partial(records_screened, statistics_root, budget_bytes=(budget_bytes - metadata) // 8)
    selection = select_figures(spec, planned_ranges, systems, screened=screened,
                               context=context if measurement_context is not None else None, paths=paths)
    requests = selection.saved
    counts = {}
    for measurement, _, _ in inventory:
        counts[measurement] = counts.get(measurement, 0) + 1
    references = sum(counts.get(req.measurement, 0) * max(1, len(req.slices)) for req in requests)
    category_plans = sum(counts.get(req.measurement, 0) for req in requests if req.family == "categorical")
    metadata += 384 * len(inventory) + 512 * references + 1536 * category_plans + 4096 * len(requests)
    if metadata >= budget_bytes:
        raise ValueError("Publication plans exceed the metadata budget; narrow figure selection or run with more memory")
    planned = []
    if compositions:
        # Named scalar groups keep members drawn as scalars; a member left out of
        # the forest (another figure, or a stale identity) is dropped, an unknown one refused.
        def aliases(keys):
            return set(keys) | {(key[0].estimator_id, key[0].run_id, *key[1]) for key in keys}
        drawn, known = aliases(selection.scalar), aliases(inventory)
        compositions = {name: tuple(member for member in members if member in drawn or member not in known)
                        for name, members in compositions.items()}
        compositions = {name: members for name, members in compositions.items() if members}
    if selection.scalar:
        planned.extend(plan_figures(selection.scalar, systems, compositions, mode))
    elif compositions:
        raise ValueError("publication.compositions names scalars, but no scalar forest is drawn")
    if selection.structural:
        planned.extend(plan_structural_figures(selection.structural, systems))
    planned.extend(plan_saved_figures(planned_ranges, systems, requests))
    planned = tuple(planned)
    destination.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=".publication-", dir=destination.parent) as temporary:
        stage = Path(temporary) / "generation"
        stage.mkdir()
        exact = stage / "records.jsonl"
        copyfile(statistics_root / "records.jsonl", exact)
        if file_digest(exact) != statistics_digest:
            raise ValueError("Saved statistical record digest differs from receipt")
        figures, outcomes = [], []
        job = _Drawing(statistics_root, inventory, systems, annotations, structural_annotations, records_drawn,
                       formats, style, stage, budget_bytes)
        alignments = {key[0]: item["alignment"] for key, item in inventory.items() if "alignment" in item}
        generated = [exact]
        map_scales = {}
        progress = Progress(_LOG, "publish: figure plans", len(planned))
        for done, plan in enumerate(planned, 1):
            entry = {"plan": asdict(plan), "artifacts": []}
            drawn = dict.fromkeys(key for key, _, _ in plan.record_keys if key in alignments)
            if drawn:
                entry["alignment"] = [alignments[key] for key in drawn]
            figures.append(entry)
            saved = isinstance(plan, SavedFigurePlan)
            if saved:
                description = interpret(plan, context, study)
                entry.update(title=description.heading.replace("\n", " · "),
                             request_context_verified=plan.measurement in context)
            if not plan.eligible:
                progress.update(done)
                continue
            # A figure over the memory allowance is skipped: its partial pages are removed and its receipt charge
            # returned. Any other refusal (integrity, compatibility) stops the whole publication.
            written, recorded = set(stage.rglob("*")), dict(entry)
            try:
                paths, metadata = _draw_plan(job, plan, description if saved else None, entry, metadata,
                                             planned, map_scales)
            except ResourceRefusal as exc:
                _discard(stage, written)
                entry.clear()
                entry.update(recorded, skipped_reason=str(exc), warning=warning(
                    _LOG, "figure_resource_limit", str(exc), stage="publish", figure=plan.id))
                paths = ()
            generated.extend(paths)
            entry["artifacts"] = [path.name for path in paths]
            progress.update(done)
        for plan, entry in zip(planned, figures):
            measurements = {key for key, _, _ in plan.record_keys} | (
                {plan.measurement} if getattr(plan, "measurement", None) is not None else set())
            reason = (plan.eligibility_reason if not plan.eligible
                      else entry.get("unavailable_reason") or entry.get("diagnostic_unavailable_reason"))
            outcomes.append((measurements, plan.composition, entry["artifacts"], reason, entry.get("skipped_reason")))
        decisions = dispositions(selection.decisions, outcomes)
        if (file_digest(statistics_root / "manifest.json") != manifest_digest
                or file_digest(statistics_root / "records.jsonl") != statistics_digest):
            raise ValueError("Saved statistics changed during publication")
        for path in generated:  # rendered artifacts reach stable storage before the manifest that names them
            sync_file(path)
        atomic_json(stage / "manifest.json", {
            "version": 3, "complete": True, "statistics_manifest_sha256": manifest_digest,
            "statistics_records_sha256": statistics_digest,
            # Version 3: one publication section; every saved measurement has a final figure disposition,
            # generated, skipped or unsupported, with its artifacts or reason (#406). A figure over the memory
            # allowance is skipped with its skipped_reason; the exact export is complete either way.
            "mode": mode, "style": asdict(style), "figures": figures, "decisions": list(decisions),
            "not_drawn": [decision for decision in decisions if decision["status"] != "generated"],
            "sequence_annotations": annotations,
            "systems": [{"system": key, "label": label, "color": color,
                         "replicas": {replica: name for (system, replica), name in
                                      getattr(systems, "replicas", {}).items() if system == key}}
                        for key, (label, color) in systems.items()],
            "contrasts": {name: {"reference": reference, "target": target}
                          for name, (reference, target) in contrasts.items()},
            "artifacts": {path.name: file_digest(path) for path in generated},
        })
        stage.rename(destination)
        sync_directory(destination.parent)
    return decisions
