"""Render admitted saved categorical, ordered and spatial compositions."""

from collections import defaultdict
from itertools import islice

from matplotlib import rc_context
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.colors import LinearSegmentedColormap, Normalize, TwoSlopeNorm
from matplotlib.figure import Figure
import numpy as np

from ..contracts.outputs import ObservationState
from ..contracts.reporting import NEUTRAL_INTERVAL_COLOR
from .profiles import _category_panel, _profile_panel
from .render import interval_color, save_figure

POINTWISE_KEY = "○ no interval   · pointwise CI excludes zero   × missing   + absent   ▪ screened"
_SCREENED = {"screened", "unresolved", "unavailable"}


def pages(items, size):
    iterator = iter(items)
    while batch := tuple(islice(iterator, size)):
        yield batch


def panels(rows, systems):
    """Use system order and keep explicitly saved contrast directions."""
    return tuple(dict.fromkeys(
        sorted(((row.system, row.reference_system) for row in rows),
               key=lambda pair: (pair[1] is not None, tuple(systems).index(pair[0]),
                                 tuple(systems).index(pair[1]) if pair[1] else -1))
    ))


def panel_label(panel, systems):
    target, reference = panel
    return systems[target][0] if reference is None else f"{systems[target][0]} − {systems[reference][0]}"


def visible(row):
    return row.value is not None and row.screening_status not in _SCREENED


def shared_scales(rows, *, absolute=None):
    """One absolute normalization and one symmetric contrast normalization."""
    points = [r.value for r in rows if visible(r) and r.reference_system is None]
    low, high = absolute or (min(0., min(points, default=0.)), max(0., max(points, default=0.)))
    if low == high:
        high = low + 1.
    extent = max((abs(r.value) for r in rows if visible(r) and r.reference_system is not None), default=0.) or 1.
    return Normalize(low, high), TwoSlopeNorm(vcenter=0., vmin=-extent, vmax=extent)


def cell_palette(panel, systems):
    target, reference = panel
    if reference is None:
        return "viridis"
    return LinearSegmentedColormap.from_list("ordered_contrast",
                                             [systems[reference][1], "#FAF9F7", systems[target][1]])


def mark_cells(ax, cells):
    """Keep pointwise support independent of quantitative color."""
    marks = defaultdict(list)
    for x, y, row in cells:
        if row is None:
            mark = "x"
        elif row.screening_status in _SCREENED:
            mark = "s"
        elif row.observation_status == ObservationState.ABSENT_POPULATION:
            mark = "+"
        elif row.value is None:
            mark = "x"
        elif row.confidence_interval is None:
            mark = "o"
        elif row.reference_system and (row.confidence_interval[0] > 0 or row.confidence_interval[1] < 0):
            mark = "."
        else:
            continue
        marks[mark].append((x, y))
    for shape, coordinates in marks.items():
        style = {"edgecolors": "#222222", "facecolors": "none"} if shape == "o" else {"color": "#222222"}
        ax.scatter(*zip(*coordinates), marker=shape, s=16, zorder=4, **style)


def _runs(flags):
    good = np.flatnonzero(flags)
    if not good.size:
        return ()
    return np.split(good, np.flatnonzero(np.diff(good) != 1) + 1)


def _ordered_panel(ax, rows, systems, *, step, contrast):
    series = defaultdict(list)
    for row in rows:
        series[row.system, row.reference_system, row.replica].append(row)
    if contrast:
        ax.axhline(0, color=".55", lw=.8, ls="--")
    for (target, reference, replica), records in series.items():
        records.sort(key=lambda row: row.metric_coordinate)
        xs = np.array([r.metric_coordinate[0] for r in records])
        ys = np.array([r.value if visible(r) else np.nan for r in records])
        color = systems[target][1]
        label = panel_label((target, reference), systems) + (f" · {replica[-1]}" if replica else "")
        for index, segment in enumerate(_runs(np.isfinite(ys))):
            if step:
                ax.step(xs[segment], ys[segment], where="post", color=color, label=label if not index else None)
            else:
                ax.plot(xs[segment], ys[segment], color=color, label=label if not index else None)
        bounds = np.array([r.confidence_interval if visible(r) and r.confidence_interval else (np.nan, np.nan)
                           for r in records])
        for segment in _runs(np.isfinite(bounds).all(axis=1)):
            lo, hi = bounds[segment].T
            if not contrast and len(segment) > 1:
                ax.fill_between(xs[segment], lo, hi, alpha=.18, color=color, step="post" if step else None)
            else:
                for x, bottom, top in zip(xs[segment], lo, hi, strict=True):
                    edge = interval_color((bottom, top), color, systems[reference][1])[0] if contrast else color
                    ax.vlines(x, bottom, top, color=edge, lw=.9)
        for i in np.flatnonzero(np.isfinite(ys)):
            bounds = records[i].confidence_interval
            edge, fill = (interval_color(bounds, color, systems[reference][1]) if contrast else
                          (color, color) if bounds else (NEUTRAL_INTERVAL_COLOR, "white"))
            ax.scatter(xs[i], ys[i], edgecolors=edge, facecolors=fill, s=19, zorder=3)
    if ax.get_legend_handles_labels()[0]:
        ax.legend(frameon=False, fontsize=8)


def _sequence_key(row):
    if len(row.group) > 1 and ":" in row.group[1]:
        return (row.group[0], *row.group[2:])
    return (row.group[0].split(":", 1)[0], *row.group[1:])


def _line_pages(data, systems, annotations):
    plan, rows = data.plan, data.rows
    facets = defaultdict(list)
    for row in rows:
        key = _sequence_key(row) if plan.geometry == "sequence" else row.group
        facets[key].append(row)
    contrast = any(r.reference_system for r in rows)
    for group_page in pages(facets.items(), 5):
        fig = Figure(figsize=(5.6 * (1 + contrast), 3 * len(group_page)), layout="constrained")
        FigureCanvasAgg(fig)
        axes = fig.subplots(len(group_page), 1 + contrast, squeeze=False, sharey="col")
        for i, (key, group) in enumerate(group_page):
            for j, ax in enumerate(axes[i]):
                selected = sorted((r for r in group if bool(r.reference_system) == bool(j)),
                                  key=lambda r: r.metric_coordinate)
                if plan.geometry == "sequence":
                    _profile_panel(ax, selected, systems, annotations, key[0], bool(j))
                else:
                    _ordered_panel(ax, selected, systems, step=plan.geometry == "step", contrast=bool(j))
                ax.set_title(" / ".join(key) + (" · direct contrast" if j else ""))
                axis = {"position": "Position (Å)", "lag_ps": "Lag (ps)", "duration_ps": "Duration (ps)",
                        "radius": "Radius (Å)"}.get(plan.axes[0], plan.axes[0])
                ax.set(xlabel="Elapsed time (ps)" if plan.geometry == "history" else axis, ylabel=group[0].units)
        yield fig


def _categorical_pages(data, systems):
    rows = data.rows
    groups = tuple(dict.fromkeys(r.group for r in rows))
    ordered = tuple(g for g in data.plan.category_order if g in groups)
    order = (*ordered, *(g for g in groups if g not in ordered))
    contrast = any(r.reference_system for r in rows)
    for subset in pages(order, 24):
        fig = Figure(figsize=(6 * (1 + contrast), max(3., .45 * len(subset) + 1.7)), layout="constrained")
        FigureCanvasAgg(fig)
        labels = [" / ".join(group) for group in subset]
        if len(set(labels)) != len(labels):
            raise ValueError("Ambiguous display label for saved categories")
        for j, ax in enumerate(fig.subplots(1, 1 + contrast, squeeze=False)[0]):
            selected = [row for row in rows if row.group in subset and bool(row.reference_system) == bool(j)]
            if not j and rows[0].units.casefold() == "fold":
                ax.axvline(1, color=".55", lw=.8, ls="--")
            _category_panel(ax, selected, systems, labels, bool(j), group_label=" / ".join)
            ax.set(xlabel=rows[0].units, title="Direct contrast" if j else "System estimates")
        yield fig


def _map_pages(data, systems):
    plan, rows = data.plan, data.rows
    facets = defaultdict(list)
    for row in rows:
        xy = tuple(value for index, value in enumerate(row.metric_coordinate)
                   if plan.slice_at is None or index != plan.slice_at[0])
        facets[row.group, (row.system, row.reference_system)].append((*xy, row))
    all_x = [x for cells in facets.values() for x, _, _ in cells]
    all_y = [y for cells in facets.values() for _, y, _ in cells]
    extent = (min(all_x), max(all_x), min(all_y), max(all_y))
    scales = shared_scales(rows)
    ordered = [(group, panel) for group in sorted({row.group for row in rows}) for panel in panels(rows, systems)]
    for subset in pages(ordered, 6):
        fig = Figure(figsize=(5.2 * min(3, len(subset)), 4.6 * ((len(subset) + 2) // 3)), layout="constrained")
        FigureCanvasAgg(fig)
        axes = fig.subplots((len(subset) + 2) // 3, min(3, len(subset)), squeeze=False).flat
        for ax, (group, panel) in zip(axes, subset):
            cells = facets.get((group, panel), ())
            # Canonical records retain exact bin centers. Marks sit at those
            # coordinates without extrapolating unsaved physical bin edges.
            values = [(x, y, row.value) for x, y, row in cells if visible(row)]
            if values:
                x, y, z = zip(*values)
                colors = ax.scatter(x, y, c=z, marker="s", s=90, cmap=cell_palette(panel, systems),
                                    norm=scales[panel[1] is not None])
                fig.colorbar(colors, ax=ax, label=rows[0].units)
            mark_cells(ax, cells)
            if not cells:
                ax.text(.5, .5, "No matching saved rows", transform=ax.transAxes, ha="center")
            ax.set(title=f"{' / '.join(group)} · {panel_label(panel, systems)}",
                   xlabel=f"{plan.axes[0]} (Å)", ylabel=f"{plan.axes[1]} (Å)", aspect="equal")
            dx, dy = max((extent[1] - extent[0]) * .07, .05), max((extent[3] - extent[2]) * .07, .05)
            ax.set(xlim=(extent[0] - dx, extent[1] + dx), ylim=(extent[2] - dy, extent[3] + dy))
        for ax in axes:
            ax.set_visible(False)
        fig.supxlabel(POINTWISE_KEY, fontsize=8)
        yield fig


def render_spatial(data, systems, annotations, *, formats, destination):
    plan = data.plan
    figures = (_categorical_pages(data, systems) if plan.geometry == "categories"
               else _map_pages(data, systems) if plan.geometry == "map"
               else _line_pages(data, systems, annotations))
    paths = []
    with rc_context({"svg.hashsalt": "mdscope", "font.family": "sans-serif"}):
        for index, fig in enumerate(figures, 1):
            paths.extend(save_figure(fig, f"{plan.id}_p{index:02}", destination, formats))
    return tuple(paths)
