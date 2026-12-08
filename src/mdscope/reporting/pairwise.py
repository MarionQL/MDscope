"""Rectangular saved pair atlases and optional ordered connections."""

from dataclasses import dataclass
from gc import collect
from itertools import product
from math import isclose

from matplotlib import rc_context
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure
from matplotlib.patches import FancyArrowPatch
from matplotlib.ticker import PercentFormatter
import numpy as np

from ..contracts.measurements import estimator_definition
from ..contracts.reporting import NEUTRAL_INTERVAL_COLOR, SavedFigurePlan
from .prepare import admit_page, page_charge, saved_row_charge, sequence_annotation_charge, summarize_display
from .profiles import sequence_overlays
from .render import (
    POINTWISE_KEY, cell_mark, cell_palette, display_scales, draw_cell_marks, measurement_label,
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
                         .10 if neutral is None else neutral, reason, overlays, artists)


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
                          cmap=cell_palette(panel, systems), interpolation="none", aspect="auto")
        ax.set_facecolor("#e9ecee")
        draw_cell_marks(ax, marks)
        if atlas.kind == "correlation":
            ax.set_xticks(range(len(page.xaxis)), page.xaxis, fontsize=7)
            ax.set_yticks(range(len(page.yaxis)), page.yaxis, fontsize=7)
        else:
            ax.set_xticks(range(len(page.xaxis)), page.xaxis, rotation=60, ha="right")
            ax.set_yticks(range(len(page.yaxis)), page.yaxis)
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
            if annotation["kind"] == "line":
                line = ax.axhline if direction == 0 else ax.axvline
                line(begin, color=color, lw=.7, ls=":", label=annotation["label"])
            else:
                span = ax.axhspan if direction == 0 else ax.axvspan
                span(begin - .5, finish + .5, color=color, alpha=.12, linewidth=0, label=annotation["label"])
        handles, labels = ax.get_legend_handles_labels()
        if labels:
            by_label = dict(zip(labels, handles, strict=True))
            ax.legend(by_label.values(), by_label.keys(), loc="upper left", frameon=False, fontsize=7)
        ax.set(title=f"{page.prefix} · {panel_label(panel, systems)}",
               xlabel=atlas.plan.axes[1].replace("_", " "), ylabel=atlas.plan.axes[0].replace("_", " "))
        fraction = atlas.kind == "occupancy"
        scale = fig.colorbar(image, ax=ax, format=PercentFormatter(1., symbol="" if contrast else "%")
                             if fraction else None)
        scale.set_label("Percentage points" if contrast and fraction else atlas.units)
        if not contrast and atlas.units.casefold() == "fold":
            scale.ax.axhline(1., color="#222222", lw=.7)
    fig.suptitle(measurement_label(atlas.plan.measurement))
    fig.supxlabel(POINTWISE_KEY, fontsize=8)
    return fig


def _connections(atlas, systems):
    selection = atlas.plan.connectivity
    fig = Figure(figsize=(10., 4.5), layout="constrained")
    FigureCanvasAgg(fig)
    ax = fig.subplots()
    nodes = {}
    for i, (label, track) in enumerate(selection.tracks):
        y = 1. - i
        positions = [pos for _, pos in track]
        ax.hlines(y, positions[0], positions[-1], color="#69757b", lw=.7)
        for name, pos in track:
            nodes[name] = (pos, y)
            ax.annotate(name, (pos, y), xytext=(0, 6), textcoords="offset points", ha="center", fontsize=8)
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
    ax.set_xlabel("Width: larger system estimate · dashed: interval unavailable")
    ax.autoscale_view()
    ax.margins(.16, .4)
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
            fig.suptitle(measurement_label(atlas.plan.measurement))
            out.extend(save_figure(fig, f"{identifier}_connections", destination, formats))
            fig.clear()
    return tuple(out)
