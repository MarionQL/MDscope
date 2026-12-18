"""Prepare rectangular saved pair atlases and optional ordered connections.

Preparation only: exact axes, shared scales, support and bounded tiles.
``spatial.render_atlas`` draws them; nothing here imports a plotting library.
"""

from dataclasses import dataclass
from itertools import product

import numpy as np

from ..errors import ResourceRefusal, needs
from ..contracts.measurements import estimator_definition
from ..contracts.reporting import SavedFigurePlan
from .interpretation import Interpretation, group_label, quantity
from .layout import ATLAS_PANELS, ATLAS_TILE, DEFAULT_STYLE, atlas_tile, page_charge
from .saved_products import panel_windows_agree
from .prepare import (DisplaySummary, cell_mark, pages, saved_row_charge, sequence_annotation_charge,
                      sequence_overlays, summarize_display, visible)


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
    scales: tuple  # (absolute, contrast) color bounds shared by every tile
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


def _feature_pair(features, labels):
    """The display labels of a feature pair, each claimed by exactly one saved endpoint on its axis."""
    pair = tuple(map(_feature_label, features))
    for label, endpoint, axis in zip(pair, features, labels, strict=True):
        if axis.setdefault(label, endpoint) != endpoint:
            raise ValueError("Saved feature endpoints require distinct atlas display identities")
    return pair


def _connection(rows, pair, reference, target):
    """The pair's connectivity edge, when both systems and their direct contrast are visible and it is present."""
    indexed = {(r.system, r.reference_system): r for r in rows}
    matched = [indexed.get(panel) for panel in ((reference, None), (target, None), (target, reference))]
    if not all(row is not None and visible(row) for row in matched):
        return None
    left, right, effect = matched
    magnitude = max(left.value, right.value)
    return Connection(*pair, magnitude, effect.value, effect.confidence_interval is not None) if magnitude > 0 else None


def _negative_estimate(kind, row):
    """Whether ``row`` is a negative system estimate; one outside its scientific display domain is refused."""
    if row.reference_system is not None or row.value is None:
        return False
    if kind in {"occupancy", "correlation"} and not (-1. if kind == "correlation" else 0.) <= row.value <= 1.:
        raise ValueError("Saved pair estimate is outside its scientific display domain")
    return row.value < 0.


def prepare_atlas(plan, inventory, load, systems, annotations, *, metadata_bytes, budget_bytes, style=DEFAULT_STYLE):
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

    if not panel_windows_agree(inventory[key] for key in plan.record_keys):
        raise ValueError("Pair atlas requires compatible units and physical windows")

    def global_rows():
        nonlocal negative
        for key in plan.record_keys:
            item = inventory[key]
            if item["units"] != first["units"]:
                raise ValueError("Pair atlas requires compatible units and physical windows")
            _, group, coordinates = key
            if definition.group_axes == ("feature_pair",):
                pair = _feature_pair(item["pair_features"], labels)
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
                shared_nodes[0].add(pair[0])
                shared_nodes[1].add(pair[1])
            if (candidates and pair[0] != pair[1] and all(node in tracks for node in pair) and len(edges) <= 48
                    and (edge := _connection(rows, pair, reference, target)) is not None):
                edges.append(edge)
            for row in rows:
                negative |= _negative_estimate(kind, row)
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
    overlay_bytes = 256 * sum(count for count, _ in charges)
    if overlay_bytes > metadata_bytes:
        raise ResourceRefusal(needs("Atlas annotation overlays", overlay_bytes, metadata_bytes)
                              + "; reduce sequence annotations or run with more memory")
    artists = boundaries + sum(charge for _, charge in charges)
    panel_count = min(ATLAS_PANELS, len(summary.panels))
    artist_bytes = (page_charge(*atlas_tile(1, 1, panel_count, style), artists * panel_count, style)
                    if artists and panel_count else 0)
    if artist_bytes > budget_bytes:
        raise ResourceRefusal(needs("Atlas annotation artists", artist_bytes, budget_bytes)
                              + "; reduce sequence annotations or run with more memory")
    overlays = tuple(
        (axis, positions[start], positions[end], annotation)
        for (axis, chain), positions in contexts.items()
        for annotation, start, end in sequence_overlays(annotations, chain, np.array(tuple(positions)))
    )
    return PreparedAtlas(plan, summary.units, kind, (absolute, summary.contrast), axes,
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


def _panel_cells(indexed, ys, xs, panel):
    """One panel's tile: the visible values, and every cell's support mark."""
    matrix = np.full((len(ys), len(xs)), np.nan)
    cells = []
    for (i, y), (j, x) in product(enumerate(ys), enumerate(xs)):
        row = indexed.get((y, x, *panel))
        if row is not None and visible(row):
            matrix[i, j] = row.value
        cells.append((j, i, cell_mark(row)))
    return matrix, tuple(cells)


def iter_atlas_pages(atlas, inventory, load, budget_bytes, style=DEFAULT_STYLE):
    """Admit and prepare one tile at a time, releasing records before drawing."""
    yaxis, xaxis = atlas.axes
    def tile(prefix, lookup, ys, xs, subset):
        dimensions = atlas_tile(len(xs), len(ys), len(subset), style)
        charge = page_charge(*dimensions, (len(xs) * len(ys) + atlas.annotation_artists) * len(subset), style)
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
                raise ResourceRefusal(needs("One atlas cell's page and records", charge + saved_row_charge(pair_by_key, inventory),
                                            budget_bytes) + "; lower style.dpi or style.size_scale, "
                                      "or run with more memory")
            return
        rows = load(tuple(pair_by_key), budget_bytes - charge)
        indexed = {(*pair_by_key[(r.measurement, r.group, r.metric_coordinate)], r.system, r.reference_system): r
                   for r in rows}
        values, marks = [], []
        for panel in subset:
            matrix, cells = _panel_cells(indexed, ys, xs, panel)
            values.append(matrix)
            marks.append(cells)
        del rows, indexed
        yield AtlasPage(prefix, ys, xs, subset, dimensions, tuple(values), tuple(marks))

    for facet, lookup in sorted(atlas.facets.items(), key=lambda item: repr(item[0])):
        prefix = " / ".join(map(str, (*facet[0], *facet[1]))) or "Pairs"
        for ytile, xtile in product(pages(yaxis, ATLAS_TILE), pages(xaxis, ATLAS_TILE)):
            for subset in pages(atlas.panels, ATLAS_PANELS):
                yield from tile(prefix, lookup, ytile, xtile, subset)
