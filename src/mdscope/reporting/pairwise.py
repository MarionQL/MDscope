"""Rectangular saved pair atlases and optional ordered connections."""

from dataclasses import dataclass
from gc import collect
from itertools import product
from math import isclose

from matplotlib import rc_context
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.patches import FancyArrowPatch
from matplotlib.ticker import PercentFormatter
import numpy as np

from ..contracts.measurements import estimator_definition
from ..contracts.reporting import NEUTRAL_INTERVAL_COLOR, SavedFigurePlan
from .interpretation import Interpretation, biological_label, group_label, quantity
from .prepare import DisplaySummary, admit_page, page_charge, saved_row_charge, sequence_annotation_charge, summarize_display
from .profiles import sequence_overlays
from .render import (
    POINTWISE_KEY, cell_mark, cell_palette, display_scales, draw_cell_marks, figure_key, interval_note,
    pages, panel_label, save_figure, visible,
)

_TILE = 24


@dataclass(frozen=True)
class Connection:
    source: str
    target: str
    magnitude: float
    difference: float
    has_interval: bool


@dataclass(frozen=True)
class PreparedAtlas:
    plan: SavedFigurePlan
    units: str
    kind: str
    scales: tuple
    axes: tuple
    facets: dict
    panels: tuple
    support: dict
    connections: tuple[Connection, ...]
    neutral_difference: float
    diagnostic_reason: str | None
    overlays: tuple
    annotation_artists: int
    summary: DisplaySummary
    axis_display: tuple
    interpretation: Interpretation | None = None


def _feature_label(endpoint):
    measurement, group = endpoint
    return f"{measurement.estimator_id}/{measurement.run_id}\n" + " / ".join(group)


def prepare_atlas(plan, inventory, load, systems, annotations, *, metadata_bytes, budget_bytes):
    """Join exact axis metadata and stream a shared scale and diagnostics pass."""
    facets = {}
    axis_values = (set(), set())
    selection = plan.connectivity
    tracks = {name for _, track in selection.tracks for name, _ in track} if selection else set()
    candidates = len(systems) == 2 and selection and len(tracks) <= 48
    reference, target = tuple(systems) if len(systems) == 2 else (None, None)
    edges = []
    labels = ({}, {})
    negative = False
    shared_nodes = (set(), set())
    definition = estimator_definition(plan.measurement.estimator_id)
    first = inventory[plan.record_keys[0]]
    units = first["units"].casefold()
    kind = ("occupancy" if units == "fraction" else "correlation"
            if units == "dimensionless" and definition.group_axes == ("feature_pair",) else "native")

    def global_rows():
        nonlocal negative
        for key in plan.record_keys:
            item = inventory[key]
            if (item["units"], item["window"]) != (first["units"], first["window"]):
                raise ValueError("Pair atlas requires compatible units and physical windows")
            _, group, coordinates = key
            if definition.group_axes == ("feature_pair",):
                pair = tuple(map(_feature_label, item["pair_features"]))
                for label, endpoint, axis in zip(pair, item["pair_features"], labels, strict=True):
                    if axis.setdefault(label, endpoint) != endpoint:
                        raise ValueError("Saved feature endpoints require distinct atlas display identities")
                facet = (), coordinates
            else:
                pair = group[:2]
                facet = group[2:], coordinates
            cells = facets.setdefault(facet, {})
            if pair in cells:
                raise ValueError("Competing saved identities for one directed atlas cell")
            cells[pair] = key
            for axis, value in zip(axis_values, pair, strict=True):
                axis.add(value)
            rows = load((key,))
            if all(any(r.system == system and r.reference_system is None and visible(r) for r in rows)
                   for system in systems):
                for nodes, identity in zip(shared_nodes, pair, strict=True):
                    nodes.add(identity)
            if candidates and pair[0] != pair[1] and all(node in tracks for node in pair):
                indexed = {(r.system, r.reference_system): r for r in rows}
                matched = [indexed.get(panel) for panel in ((reference, None), (target, None), (target, reference))]
                if all(row is not None and visible(row) for row in matched):
                    left, right, effect = matched
                    magnitude = max(left.value, right.value)
                    if magnitude > 0 and len(edges) <= 48:
                        edges.append(Connection(*pair, magnitude, effect.value, effect.confidence_interval is not None))
                del indexed, matched
            for row in rows:
                if row.reference_system is None and row.value is not None:
                    negative |= row.value < 0.
                    if kind in {"occupancy", "correlation"} and not (-1. if kind == "correlation" else 0.) <= row.value <= 1.:
                        raise ValueError("Saved pair estimate is outside its scientific display domain")
                yield row
            del rows
            row = None

    summary = summarize_display(global_rows(), systems)
    absolute = ((0., 1.) if kind == "occupancy" else (-1., 1.) if kind == "correlation"
                else (0., max(1., summary.absolute[1])) if units == "fold" else summary.absolute)
    axes = tuple(tuple(sorted(axis)) for axis in axis_values)
    if plan.pair_order:
        if any(set(configured) != existing for configured, existing in zip(plan.pair_order, axis_values, strict=True)):
            raise ValueError("Pair order must cover the complete exact saved identities on each axis")
        axes = plan.pair_order
    neutral = selection.neutral_difference if selection else None
    reason = None
    if selection:
        if len(systems) != 2:
            reason = "Connectivity needs exactly two compared systems"
        elif len(facets) != 1:
            reason = "Connectivity needs one unambiguous saved pair facet"
        elif kind == "correlation" or negative:
            reason = "Connectivity requires a nonnegative estimator"
        elif neutral is None and kind != "occupancy":
            reason = "Connectivity needs an explicit neutral difference in the estimator's units"
        elif not tracks <= axis_values[0] | axis_values[1]:
            reason = "A configured connectivity node has no exact saved identity"
        elif len(tracks) > 48 or len(edges) > min(48, 2 * len(tracks)):
            reason = "Connectivity is too dense for a legible ordered view"
        elif not edges:
            reason = "No supported positive pair has both estimates and the exact ordered contrast"
        elif len({frozenset((edge.source, edge.target)) for edge in edges}) != len(edges):
            reason = "Reciprocal directed pairs require a layout with distinct paths"
    contexts = {}
    boundaries = 0
    for axis, sequence in enumerate(plan.pair_sequence):
        boundaries += sum(first[1] != second[1] for first, second in zip(sequence, sequence[1:]))
        for identity, chain, position in sequence:
            if identity in shared_nodes[axis]:
                contexts.setdefault((axis, chain), {})[position] = identity
    charges = [sequence_annotation_charge(annotations, chain, positions)
               for (_, chain), positions in contexts.items()]
    if 256 * sum(count for count, _ in charges) > metadata_bytes:
        raise ValueError("Atlas annotation overlays exceed the metadata budget; reduce sequence annotations")
    artists = boundaries + sum(charge for _, charge in charges)
    panel_count = min(3, len(summary.panels))
    if artists and panel_count and page_charge(4. * panel_count, 3.8, artists * panel_count) > budget_bytes:
        raise ValueError("Atlas annotation artists exceed the presentation budget; reduce sequence annotations")
    overlays = tuple(
        (axis, positions[start], positions[end], annotation)
        for (axis, chain), positions in contexts.items()
        for annotation, start, end in sequence_overlays(annotations, chain, np.array(tuple(positions)))
    )
    return PreparedAtlas(plan, summary.units, kind, display_scales(absolute, summary.contrast), axes,
                         facets, summary.panels, summary.support, tuple(edges) if reason is None else (),
                         .10 if neutral is None else neutral, reason, overlays, artists, summary,
                         tuple({label: f"{quantity(key.estimator_id)}\n{group_label(key, group)}"
                                for label, (key, group) in side.items()} for side in labels))


@dataclass(frozen=True)
class AtlasPage:
    prefix: str
    yaxis: tuple
    xaxis: tuple
    panels: tuple
    dimensions: tuple
    values: tuple
    marks: tuple


def iter_atlas_pages(atlas, inventory, load, budget_bytes):
    """Admit and prepare one tile at a time, releasing records before drawing."""
    yaxis, xaxis = atlas.axes
    def tile(prefix, lookup, ys, xs, subset):
        dimensions = (max(4., .25 * len(xs) + 2.) * len(subset), max(3.8, .22 * len(ys) + 2.4))
        charge = page_charge(*dimensions, (len(xs) * len(ys) + atlas.annotation_artists) * len(subset))
        pair_by_key = {lookup[pair]: pair for pair in product(ys, xs) if pair in lookup}
        if charge + saved_row_charge(pair_by_key, inventory) > budget_bytes:
            if len(ys) >= len(xs) and len(ys) > 1:
                middle = len(ys) // 2
                yield from tile(prefix, lookup, ys[:middle], xs, subset)
                yield from tile(prefix, lookup, ys[middle:], xs, subset)
            elif len(xs) > 1:
                middle = len(xs) // 2
                yield from tile(prefix, lookup, ys, xs[:middle], subset)
                yield from tile(prefix, lookup, ys, xs[middle:], subset)
            else:
                raise ValueError("One atlas cell exceeds the presentation budget; raise budget_bytes")
            return
        rows = load(tuple(pair_by_key), budget_bytes - charge)
        indexed = {(*pair_by_key[(r.measurement, r.group, r.metric_coordinate)], r.system, r.reference_system): r
                   for r in rows}
        values, marks = [], []
        for panel in subset:
            matrix = np.full((len(ys), len(xs)), np.nan)
            cells = []
            for i, y in enumerate(ys):
                for j, x in enumerate(xs):
                    row = indexed.get((y, x, *panel))
                    if row is not None and visible(row):
                        matrix[i, j] = row.value
                    cells.append((j, i, cell_mark(row)))
            values.append(matrix)
            marks.append(tuple(cells))
        del rows, indexed, row
        yield AtlasPage(prefix, ys, xs, subset, dimensions, tuple(values), tuple(marks))

    for facet, lookup in sorted(atlas.facets.items(), key=lambda item: repr(item[0])):
        prefix = " / ".join(map(str, (*facet[0], *facet[1]))) or "Pairs"
        for ytile, xtile in product(pages(yaxis, _TILE), pages(xaxis, _TILE)):
            for subset in pages(atlas.panels, 3):
                yield from tile(prefix, lookup, ytile, xtile, subset)


def _draw_atlas_page(atlas, page, systems):
    fig = Figure(figsize=page.dimensions, layout="constrained")
    FigureCanvasAgg(fig)
    axes = fig.subplots(1, len(page.panels), squeeze=False)[0]
    for ax, panel, values, marks in zip(axes, page.panels, page.values, page.marks, strict=True):
        contrast = panel[1] is not None
        image = ax.imshow(np.ma.masked_invalid(values), norm=atlas.scales[contrast],
                          cmap=cell_palette(panel, systems, signed=atlas.kind == "correlation"), interpolation="none", aspect="auto")
        ax.set_facecolor("#e9ecee")
        draw_cell_marks(ax, marks)
        if atlas.kind == "correlation":
            ax.set_xticks(range(len(page.xaxis)), [atlas.axis_display[1][key] for key in page.xaxis],
                          fontsize=8, rotation=30 if len(page.xaxis) > 2 else 0)
            ax.set_yticks(range(len(page.yaxis)), [atlas.axis_display[0][key] for key in page.yaxis], fontsize=8)
        else:
            ax.set_xticks(range(len(page.xaxis)), [biological_label(key) for key in page.xaxis], rotation=48, ha="right", fontsize=8)
            ax.set_yticks(range(len(page.yaxis)), [biological_label(key) for key in page.yaxis], fontsize=8)
        for direction, sequence in enumerate(atlas.plan.pair_sequence):
            axis = page.yaxis if direction == 0 else page.xaxis
            chains = {identity: chain for identity, chain, _ in sequence}
            line = ax.axhline if direction == 0 else ax.axvline
            for i, (left, right) in enumerate(zip(axis, axis[1:])):
                if left in chains and right in chains and chains[left] != chains[right]:
                    line(i + .5, color="#49555a", lw=.8)
        for direction, start, end, annotation in atlas.overlays:
            axis = page.yaxis if direction == 0 else page.xaxis
            full_axis = atlas.axes[direction]
            first = max(full_axis.index(start), full_axis.index(axis[0]))
            last = min(full_axis.index(end), full_axis.index(axis[-1]))
            if first > last:
                continue
            begin, finish = first - full_axis.index(axis[0]), last - full_axis.index(axis[0])
            color = annotation.get("color", "#82949c")
            # Project the annotation just beyond the data axes.
            if direction == 0:
                ax.plot([1.015, 1.015], [begin - .15, finish + .15], transform=ax.get_yaxis_transform(),
                        clip_on=False, color=color, lw=2, label=annotation["label"])
            else:
                ax.plot([begin - .15, finish + .15], [1.015, 1.015], transform=ax.get_xaxis_transform(),
                        clip_on=False, color=color, lw=2, label=annotation["label"])
        facet = "" if page.prefix == "Pairs" else f"{page.prefix} · "
        label = panel_label(panel, systems)
        if len(label) > 28 and panel[1] is not None:
            label = label.replace(" − ", "\n− ", 1)
        ax.set(title=f"{facet}Pair panel · {label}",
               xlabel=atlas.plan.axes[1].replace("_", " ").capitalize(),
               ylabel=atlas.plan.axes[0].replace("_", " ").capitalize())
        fraction = atlas.kind == "occupancy"
        scale = fig.colorbar(image, ax=ax, format=PercentFormatter(1., symbol="" if contrast else "%")
                             if fraction else None)
        label = ("Difference in " if contrast else "") + atlas.units
        if fraction:
            time_occupancy = atlas.plan.measurement.estimator_id in {
                "contact_occupancy", "hydrogen_bond_occupancy", "shared_entity_bridge_occupancy",
            }
            label = "Percentage points" if contrast else "Eligible frames (%)" if time_occupancy else "Fraction (%)"
        elif atlas.kind == "correlation":
            label = "Difference in correlation" if contrast else "Correlation coefficient"
        elif atlas.units.casefold() == "entities":
            label = "Difference in entity counts" if contrast else "Unique coordinating entities"
        elif atlas.units == "ps":
            label = "Difference in duration (ps)" if contrast else "Duration (ps)"
        scale.set_label(label)
        if atlas.kind == "correlation" and values.size <= 4:
            for (row, column), value in np.ndenumerate(values):
                if np.isfinite(value):
                    ax.text(column, row - .22, f"{value:+.2f}", ha="center", va="center", color="#20252a",
                            bbox={"facecolor": "white", "alpha": .86, "edgecolor": "none", "pad": 2})
        if not contrast and atlas.units.casefold() == "fold":
            scale.ax.axhline(1., color="#222222", lw=.7)
    first_row, first_col = atlas.axes[0].index(page.yaxis[0]) + 1, atlas.axes[1].index(page.xaxis[0]) + 1
    coverage = (f"Rows {first_row}–{first_row + len(page.yaxis) - 1} of {len(atlas.axes[0])} · "
                f"columns {first_col}–{first_col + len(page.xaxis) - 1} of {len(atlas.axes[1])}")
    fig.suptitle(atlas.interpretation.heading + "\n" + coverage)
    tracks = " · Marginal marks: sequence landmarks" if atlas.overlays else ""
    fig.supxlabel("\n".join(filter(None, (figure_key(atlas.interpretation, atlas.summary),
                   interval_note(atlas.summary) + tracks, POINTWISE_KEY))), fontsize=8)
    return fig


def _connections(atlas, systems):
    selection = atlas.plan.connectivity
    fig = Figure(figsize=(10., 4.5), layout="constrained")
    FigureCanvasAgg(fig)
    ax, legend_ax = fig.subplots(2, 1, height_ratios=(4, 1))
    nodes = {}
    for i, (label, track) in enumerate(selection.tracks):
        y = 1. - i
        positions = [pos for _, pos in track]
        ax.hlines(y, positions[0], positions[-1], color="#69757b", lw=.7)
        for name, pos in track:
            nodes[name] = (pos, y)
            ax.annotate(biological_label(name), (pos, y), xytext=(0, 6), textcoords="offset points", ha="center", fontsize=8)
        ax.annotate(label, (positions[0], y), xytext=(-12, 0), textcoords="offset points",
                    ha="right", va="center", fontsize=9)
    scale = max(edge.magnitude for edge in atlas.connections)
    reference, target = tuple(systems)
    for edge in atlas.connections:
        first, second = nodes[edge.source], nodes[edge.target]
        bend = 0.
        if first[1] == second[1]:
            distance = abs(first[0] - second[0])
            bend = (.28 if distance <= selection.local_separation else -.28) * (1 if first[0] > second[0] else -1)
        difference = abs(edge.difference)
        neutral = difference <= atlas.neutral_difference or isclose(difference, atlas.neutral_difference, rel_tol=1e-12)
        color = NEUTRAL_INTERVAL_COLOR if neutral else systems[target if edge.difference > 0 else reference][1]
        ax.add_patch(FancyArrowPatch(first, second, connectionstyle=f"arc3,rad={bend}", arrowstyle="-|>",
                                    mutation_scale=8, color=color, lw=.6 + 3 * edge.magnitude / scale,
                                    linestyle="-" if edge.has_interval else "--"))
    ax.set_title(panel_label((target, reference), systems) + " · ordered connections")
    threshold = (f"{100 * atlas.neutral_difference:g} percentage points" if atlas.kind == "occupancy"
                 else f"{atlas.neutral_difference:g} {atlas.units}")
    handles = [
        Line2D([], [], color="#3c464b", lw=.8, label="Thinner: smaller maximum"),
        Line2D([], [], color="#3c464b", lw=3.6, label="Thicker: larger maximum"),
        Line2D([], [], color=systems[target][1], lw=2, label=f"Higher in {systems[target][0]}"),
        Line2D([], [], color=systems[reference][1], lw=2, label=f"Higher in {systems[reference][0]}"),
        Line2D([], [], color=NEUTRAL_INTERVAL_COLOR, lw=2, label=f"Neutral difference ≤ {threshold}"),
        Line2D([], [], color="#3c464b", ls="--", label="Interval unavailable"),
    ]
    legend_ax.set_axis_off()
    legend_ax.legend(handles=handles, loc="center", ncol=3, frameon=False, fontsize=8)
    fig.supxlabel("Track order is biological position · arrowheads show ordered pair direction", fontsize=8)
    ax.autoscale_view()
    ax.margins(.16, .4)
    ax.set_xticks([])
    ax.set_yticks([])
    return fig


def render_atlas(atlas, tiles, systems, *, formats, destination, budget_bytes):
    """Render bounded complete pages and the optional qualified connection view."""
    out = []
    identifier = atlas.plan.id
    with rc_context({"svg.hashsalt": "mdscope", "font.family": "sans-serif"}):
        i = 0
        for tile in tiles:
            i += 1
            fig = _draw_atlas_page(atlas, tile, systems)
            out.extend(save_figure(fig, f"{identifier}_p{i:02}", destination, formats))
            fig.clear()
            del tile, fig
            collect()
        if atlas.connections:
            nodes = sum(len(track) for _, track in atlas.plan.connectivity.tracks)
            admit_page(10., 4.5, len(atlas.connections) * 3 + 2 * nodes + 4, budget_bytes)
            fig = _connections(atlas, systems)
            fig.suptitle(atlas.interpretation.heading)
            out.extend(save_figure(fig, f"{identifier}_connections", destination, formats))
            fig.clear()
    return tuple(out)
