"""Rectangular saved pair atlases and optional ordered connections."""

from dataclasses import dataclass
from itertools import product
from math import isclose

from matplotlib import rc_context
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure
from matplotlib.patches import FancyArrowPatch
from matplotlib.ticker import PercentFormatter
import numpy as np

from ..contracts.measurements import estimator_definition
from ..contracts.reporting import NEUTRAL_INTERVAL_COLOR
from ..contracts.statistics import StatisticalRecord
from .prepare import PreparedSavedFigure
from .render import (
    POINTWISE_KEY, cell_palette, mark_cells, pages, panel_label, panels, save_figure, shared_scales, visible,
)

_TILE = 24


@dataclass(frozen=True)
class Connection:
    source: str
    target: str
    magnitude: float
    contrast: StatisticalRecord


@dataclass(frozen=True)
class PreparedAtlas:
    figure: PreparedSavedFigure
    connections: tuple[Connection, ...]
    neutral_difference: float
    diagnostic_reason: str | None


def _scale_kind(rows):
    units = rows[0].units.casefold()
    if units == "fraction":
        return "occupancy"
    definition = estimator_definition(rows[0].measurement.estimator_id)
    if units == "dimensionless" and definition.group_axes == ("feature_pair",):
        return "correlation"
    return "native"


def prepare_atlas(figure, systems, *, budget_bytes):
    """Qualify an optional exact, sparse comparison before creating panels."""
    rows, selection = figure.rows, figure.plan.connectivity
    # A tile holds its masked values, status marks and exact row pointers.
    nrows = len({row.group[0] for row in rows})
    ncols = len({row.group[1] for row in rows})
    if 256 * min(_TILE, nrows) * min(_TILE, ncols) * min(3, len(panels(rows, systems))) > budget_bytes:
        raise ValueError("Pair atlas tile exceeds the presentation budget")
    kind = _scale_kind(rows)
    if kind in {"occupancy", "correlation"}:
        low = 0. if kind == "occupancy" else -1.
        if any(not low <= r.value <= 1. for r in rows if r.reference_system is None and r.value is not None):
            raise ValueError("Saved pair estimate is outside its scientific display domain")
    if selection is None:
        return PreparedAtlas(figure, (), 0., None)

    def refuse(reason):
        return PreparedAtlas(figure, (), 0., reason)

    if len(systems) != 2:
        return refuse("Connectivity needs exactly two compared systems")
    if len({(r.group[2:], r.metric_coordinate) for r in rows}) != 1:
        return refuse("Connectivity needs one unambiguous saved pair facet")
    if kind == "correlation" or any(r.value < 0 for r in rows if r.reference_system is None and visible(r)):
        return refuse("Connectivity requires a nonnegative estimator")
    threshold = selection.neutral_difference
    if threshold is None:
        if kind != "occupancy":
            return refuse("Connectivity needs an explicit neutral difference in the estimator's units")
        threshold = .10
    names = {name for _, track in selection.tracks for name, _ in track}
    observed_nodes = {node for row in rows for node in row.group[:2]}
    if not names <= observed_nodes:
        return refuse("A configured connectivity node has no exact saved identity")
    reference, target = tuple(systems)
    indexed = {(r.group[0], r.group[1], r.system, r.reference_system): r for r in rows}
    edges = []
    for first, second in sorted({r.group[:2] for r in rows}):
        if first == second or first not in names or second not in names:
            continue
        matched = [indexed.get((first, second, s, ref)) for s, ref in (
            (reference, None), (target, None), (target, reference))]
        if any(row is None or not visible(row) for row in matched):
            continue
        left, right, effect = matched
        magnitude = max(left.value, right.value)
        if magnitude > 0:
            edges.append(Connection(first, second, magnitude, effect))
    if not edges:
        return refuse("No supported positive pair has both estimates and the exact ordered contrast")
    if len(edges) > min(48, 2 * len(names)):
        return refuse("Connectivity is too dense for a legible ordered view")
    return PreparedAtlas(figure, tuple(edges), threshold, None)


def _atlas_pages(atlas, systems):
    plan, rows = atlas.figure.plan, atlas.figure.rows
    facets = {}
    for row in rows:
        facet = row.group[2:], row.metric_coordinate
        indexed = facets.setdefault(facet, {})
        indexed[(row.group[0], row.group[1], row.system, row.reference_system)] = row
    kind = _scale_kind(rows)
    absolute = (0., 1.) if kind == "occupancy" else (-1., 1.) if kind == "correlation" else None
    if rows[0].units.casefold() == "fold":
        absolute = (0., max((1., *(r.value for r in rows if r.reference_system is None and visible(r)))))
    scales = shared_scales(rows, absolute=absolute)
    all_panels = panels(rows, systems)
    yaxis = sorted({row.group[0] for row in rows})
    xaxis = sorted({row.group[1] for row in rows})
    for facet, indexed in sorted(facets.items(), key=lambda item: repr(item[0])):
        prefix = " / ".join(map(str, (*facet[0], *facet[1]))) or "Pairs"
        for ytile, xtile in product(pages(yaxis, _TILE), pages(xaxis, _TILE)):
            for subset in pages(all_panels, 3):
                fig = Figure(figsize=(max(4., .25 * len(xtile) + 2.) * len(subset),
                                      max(3.8, .22 * len(ytile) + 2.4)), layout="constrained")
                FigureCanvasAgg(fig)
                for ax, panel in zip(fig.subplots(1, len(subset), squeeze=False)[0], subset, strict=True):
                    values = np.full((len(ytile), len(xtile)), np.nan)
                    cells = []
                    for i, y in enumerate(ytile):
                        for j, x in enumerate(xtile):
                            record = indexed.get((y, x, *panel))
                            if record is not None and visible(record):
                                values[i, j] = record.value
                            cells.append((j, i, record))
                    contrast = panel[1] is not None
                    image = ax.imshow(np.ma.masked_invalid(values), norm=scales[contrast],
                                      cmap=cell_palette(panel, systems), interpolation="none", aspect="auto")
                    ax.set_facecolor("#e9ecee")
                    mark_cells(ax, cells)
                    ax.set_xticks(range(len(xtile)), xtile, rotation=60, ha="right")
                    ax.set_yticks(range(len(ytile)), ytile)
                    ax.set(title=f"{prefix} · {panel_label(panel, systems)}",
                           xlabel=plan.axes[1].replace("_", " "), ylabel=plan.axes[0].replace("_", " "))
                    scale = fig.colorbar(image, ax=ax, format=PercentFormatter(1., symbol="" if contrast else "%")
                                         if kind == "occupancy" else None)
                    scale.set_label("Percentage points" if contrast and kind == "occupancy" else rows[0].units)
                    if not contrast and rows[0].units.casefold() == "fold":
                        scale.ax.axhline(1., color="#222222", lw=.7)
                fig.supxlabel(POINTWISE_KEY, fontsize=8)
                yield fig


def _connections(atlas, systems):
    selection = atlas.figure.plan.connectivity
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
    for edge in atlas.connections:
        first, second = nodes[edge.source], nodes[edge.target]
        bend = 0.
        if first[1] == second[1]:
            distance = abs(first[0] - second[0])
            bend = (.28 if distance <= selection.local_separation else -.28) * (1 if first[0] > second[0] else -1)
        row = edge.contrast
        neutral = abs(row.value) <= atlas.neutral_difference or isclose(abs(row.value), atlas.neutral_difference,
                                                                         rel_tol=1e-12)
        color = (NEUTRAL_INTERVAL_COLOR if neutral else systems[row.system if row.value > 0 else row.reference_system][1])
        ax.add_patch(FancyArrowPatch(first, second, connectionstyle=f"arc3,rad={bend}", arrowstyle="-|>",
                                    mutation_scale=8, color=color, lw=.6 + 3 * edge.magnitude / scale,
                                    linestyle="-" if row.confidence_interval is not None else "--"))
    ax.set_title(panel_label((atlas.connections[0].contrast.system, atlas.connections[0].contrast.reference_system),
                            systems) + " · ordered connections")
    ax.set_xlabel("Width: larger system estimate · dashed: interval unavailable")
    ax.autoscale_view()
    ax.margins(.16, .4)
    ax.set_yticks([])
    return fig


def render_atlas(atlas, systems, *, formats, destination):
    """Render bounded complete pages and the optional qualified connection view."""
    out = []
    identifier = atlas.figure.plan.id
    with rc_context({"svg.hashsalt": "mdscope", "font.family": "sans-serif"}):
        for i, fig in enumerate(_atlas_pages(atlas, systems), 1):
            out.extend(save_figure(fig, f"{identifier}_p{i:02}", destination, formats))
            fig.clear()
        if atlas.connections:
            out.extend(save_figure(_connections(atlas, systems), f"{identifier}_connections", destination, formats))
    return tuple(out)
