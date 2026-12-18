"""Draw the supported saved compositions from prepared, admitted data.

``PAGE_COMPOSITIONS`` maps every saved composition in
``contracts.reporting.COMPOSITIONS`` except the streamed ``pair_atlas`` to
its page generator. A generator receives prepared data only: it never reads
saved records, plans figures or infers anything.
"""

from gc import collect
from math import isclose
from textwrap import fill as wrap_text

from matplotlib import rc_context
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.patches import FancyArrowPatch
from matplotlib.ticker import MaxNLocator, PercentFormatter
import numpy as np

from ..errors import ResourceRefusal
from ..contracts.reporting import COMPOSITIONS, NEUTRAL_INTERVAL_COLOR, replica_label
from .interpretation import (POINTWISE_KEY, biological_label, figure_key, group_label, interval_note, panel_label,
                             quantity_axis, unavailable_reason)
from .layout import (DEFAULT_STYLE, LINE_ROWS, MAP_PANELS, admit_page, category_capacity,
                     category_heights, category_page,
                     connection_page, line_page, map_page)
from .prepare import pages, visible
from .profiles import _profile_panel, category_estimate
from .render import cell_palette, display_scales, draw_cell_marks, interval_color, panel_legend, save_figure, text_wrapper

def _runs(flags):
    good = np.flatnonzero(flags)
    if not good.size:
        return ()
    return np.split(good, np.flatnonzero(np.diff(good) != 1) + 1)


def _ordered_intervals(ax, xs, bounds, color, reference_color, *, step, lw):
    """Each run of supported intervals: a band for an estimate series, otherwise per-point bars (colored by
    the system a contrast favors when ``reference_color`` is given)."""
    for segment in _runs(np.isfinite(bounds).all(axis=1)):
        lo, hi = bounds[segment].T
        if reference_color is None and len(segment) > 1:
            ax.fill_between(xs[segment], lo, hi, alpha=.18, color=color, step="post" if step else None)
            continue
        for x, bottom, top in zip(xs[segment], lo, hi, strict=True):
            edge = interval_color((bottom, top), color, reference_color)[0] if reference_color is not None else color
            ax.vlines(x, bottom, top, color=edge, lw=.9 * lw)


def _ordered_panel(ax, series, systems, *, step, contrast, style):
    lw = style.line_scale
    if contrast:
        ax.axhline(0, color=".55", lw=.8 * lw, ls="--")
    for prepared in series:
        target, reference, replica = prepared.identity
        records = prepared.rows
        xs = np.asarray(prepared.coordinates)
        ys = np.asarray([r.value if r is not None and visible(r) else np.nan for r in records])
        color = systems[target][1]
        label = panel_label((target, reference), systems) + (f" · {replica_label(systems, replica)}"
                                                             if replica else "")
        if not np.isfinite(ys).any():
            ax.plot([], [], color=color, label=f"{label} (unavailable)")
        for index, segment in enumerate(_runs(np.isfinite(ys))):
            if step:
                ax.step(xs[segment], ys[segment], where="post", color=color, label=label if not index else None)
            else:
                ax.plot(xs[segment], ys[segment], color=color, label=label if not index else None)
        bounds = np.array([r.confidence_interval if r is not None and visible(r) and r.confidence_interval else (np.nan, np.nan)
                           for r in records])
        _ordered_intervals(ax, xs, bounds, color, systems[reference][1] if contrast else None, step=step, lw=lw)
        for i in np.flatnonzero(np.isfinite(ys)):
            bounds = records[i].confidence_interval
            edge, fill = (interval_color(bounds, color, systems[reference][1]) if contrast else
                          (color, color) if bounds else (color, "white"))
            if not bounds:
                edge = color
            ax.scatter(xs[i], ys[i], edgecolors=edge, facecolors=fill, s=19 * style.marker_scale, zorder=3)
    panel_legend(ax, style)


def _line_axis(ax, data, key, group, j, systems, annotations, style):
    """One facet's estimate (``j`` 0) or direct-contrast (``j`` 1) axis of a line page."""
    plan = data.plan
    selected = sorted((r for r in group if bool(r.reference_system) == bool(j)),
                      key=lambda r: r.metric_coordinate)
    if plan.geometry == "sequence":
        _profile_panel(ax, selected, systems, annotations, key[0], bool(j), saved=True, style=style)
        ax.xaxis.set_major_locator(MaxNLocator(integer=True))
    else:
        _ordered_panel(ax, (series for series in data.ordered[key] if bool(series.identity[1]) == bool(j)),
                       systems, step=plan.geometry == "step", contrast=bool(j), style=style)
    name = ("Chain " + key[0] + (" · " + " · ".join(key[1:]) if key[1:] else "")
            if plan.geometry == "sequence" else group_label(plan.measurement, key))
    ax.set_title(name + (" · direct contrast" if j else ""))
    axis = {"position": "Position (Å)", "lag_ps": "Lag (ps)", "duration_ps": "Duration (ps)",
            "radius": "Radius (Å)"}.get(plan.axes[0], plan.axes[0])
    ax.set(xlabel="Elapsed time (ps)" if plan.geometry == "history" else axis.replace("_", " "), ylabel=quantity_axis(plan, data.interpretation, data.summary.units, contrast=bool(j)),
           ylim=(0., 1.) if plan.geometry == "step" and not j else data.limits[j])
    if not any(visible(row) for row in selected):
        reasons = ", ".join(dict.fromkeys(unavailable_reason(row) or row.screening_status for row in selected))
        ax.text(.5, .52, reasons.capitalize() or "No saved estimates", ha="center", transform=ax.transAxes)
        ax.set_xticks([])
        ax.yaxis.set_visible(False)


def _line_pages(data, systems, annotations, style):
    plan = data.plan
    contrast = any(reference for _, reference in data.summary.panels)
    facets = data.facets
    if plan.geometry == "step":
        supported = tuple((key, rows) for key, rows in facets if any(visible(row) for row in rows))
        facets = supported or facets[:1]
    series = max(len(systems), sum(bool(ref) for _, ref in data.summary.panels))
    for group_page in pages(facets, LINE_ROWS):
        fig = Figure(figsize=line_page(len(group_page), contrast, style, series=series), layout="constrained")
        FigureCanvasAgg(fig)
        axes = fig.subplots(len(group_page), 1 + contrast, squeeze=False, sharey="col")
        for i, (key, group) in enumerate(group_page):
            for j, ax in enumerate(axes[i]):
                _line_axis(ax, data, key, group, j, systems, annotations, style)
        detail = " · Empty event groups remain in the export" if len(facets) < len(data.facets) else ""
        if plan.measurement.estimator_id == "dssp" and contrast:
            detail += " · Shading: ≥4 adjacent same-sign pointwise contrast intervals excluding zero"
        fig.supxlabel("\n".join(filter(None, (figure_key(data.interpretation, data.summary), interval_note(data.summary)
                          + " · Hollow: unavailable interval · gap: unavailable estimate" + detail))),
                      fontsize=style.small_font_size)
        yield fig


_STATUS = {
    "row omitted": "|", "missing observation": "×", "outcome missing": "×", "state labels missing": "×",
    "population absent": "+", "state never visited": "–", "screened": "□",
    "invalid denominator": "▽", "in-state outcome invalid": "▽",
}


def _fit_category_page(data, labels, columns, series, style):
    """The leading labels that fit one page, with its size and plot height: halve them until it is admitted."""
    while True:
        # Wrapped ticks share the same row pitch. Reserve space for the tallest one.
        lines = max(label.count("\n") + 1 for label in labels)
        row_height = (lines * 1.25 + .5) * style.font_size / (72 * style.size_scale)
        height = max(.45, .16 * series, row_height) * len(labels)
        size = category_page(columns, len(labels), style, series=series, height=height)
        try:
            if data.page_bytes is not None:
                admit_page(*size, 0, data.page_bytes, style)
            return labels, size, height
        except ResourceRefusal:
            if len(labels) == 1:
                raise
            labels = labels[:len(labels) // 2]


def _category_points(ax, points, offset, label, color, systems, keys, style, *, contrast, available, compact,
                     single):
    """One series' rows of a category page: its estimates, or a status mark (collected in ``keys``)."""
    for k, point in enumerate(points):
        y = k + offset
        if point.reason is None:
            category_estimate(ax, point.row, y, systems, contrast, saved=True, style=style)
            continue
        mark = _STATUS.get(point.reason, "◇")
        keys.setdefault(mark, set()).add(point.reason)
        text = mark if compact else f"{label}: {point.reason}"
        x, align = (1.015, "left") if compact else (.97, "right")
        if not compact and not available:
            x, align = .5, "center"
            text = wrap_text(point.reason if contrast and single else text, 35)
        ax.text(x, y, text, color=color, transform=ax.get_yaxis_transform(),
                fontsize=style.small_font_size, ha=align, va="center")


def _categorical_pages(data, systems, style, *, contrasts_only=False):
    """Estimates and direct contrasts, or the direct-contrast forest alone."""
    columns = tuple((contrast, tuple((panel, points) for panel, points in data.category_series
                                     if bool(panel[1]) == contrast))
                    for contrast in ((True,) if contrasts_only else (False, True)))
    columns = tuple((contrast, column) for contrast, column in columns if column)
    if not columns:
        return
    series = max(len(column) for _, column in columns)
    capacity = category_capacity(series)
    wrap = text_wrapper(style.font_size, 1.8 * style.size_scale)
    start = 0
    while start < len(data.categories):
        stop = min(start + capacity, len(data.categories))
        labels = [wrap(data.interpretation.population or group_label(data.plan.measurement, group))
                  for group in data.categories[start:stop]]
        labels, size, height = _fit_category_page(data, labels, len(columns), series, style)
        stop = start + len(labels)
        compact = len(labels) > 4 or series > 3
        keys = {}
        fig = Figure(figsize=size, layout="constrained")
        FigureCanvasAgg(fig)
        axes, legend_axes = fig.subplots(2, len(columns), squeeze=False,
                                        height_ratios=category_heights(len(labels), series, height))
        for j, (ax, (contrast, column)) in enumerate(zip(axes, columns, strict=True)):
            available = any(point.reason is None for _, points in column for point in points[start:stop])
            if available and (contrast or data.summary.units.casefold() == "fold"):
                ax.axvline(0 if contrast else 1, color=".55", lw=.8 * style.line_scale, ls="--")
            for index, (panel, points) in enumerate(column):
                offset = .6 * ((index + .5) / len(column) - .5)
                label = panel_label(panel, systems)
                color = systems[panel[0]][1]
                supported = next((point.row for point in points if point.reason is None), None)
                bounds = supported.confidence_interval if supported else None
                edge, fill = ((color, "white") if bounds is None else
                              interval_color(bounds, color, systems[panel[1]][1]) if contrast else (color, color))
                ax.plot([], [], ls="none", marker="o", markersize=5 * style.marker_scale ** .5, markeredgecolor=edge,
                        markerfacecolor=fill, label=label)
                _category_points(ax, points[start:stop], offset, label, color, systems, keys, style,
                                 contrast=contrast, available=available, compact=compact, single=len(column) == 1)
            ax.set_yticks(range(len(labels)), labels)
            ax.set(xlabel=quantity_axis(data.plan, data.interpretation, data.summary.units, contrast=contrast),
                   xlim=data.limits[contrast], ylim=(len(labels) - .5, -.5),
                   title="Direct contrasts" if contrast else "System estimates")
            if not available:
                ax.xaxis.set_visible(False)
                ax.set_title("No supported direct contrasts" if contrast else "No supported system estimates")
            legend_axes[j].set_axis_off()
            panel_legend(legend_axes[j], style, source=ax, width=5.)
        support_key = " · ".join(f"{mark} {' / '.join(sorted(reasons))}" for mark, reasons in keys.items())
        fig.supxlabel("\n".join(filter(None, (figure_key(data.interpretation, data.summary),
                       interval_note(data.summary) + " · Hollow: interval unavailable",
                       f"Status column: {support_key}" if compact and keys else ""))), fontsize=style.small_font_size)
        yield fig
        start = stop


def _map_pages(data, systems, style):
    plan, rows = data.plan, data.rows
    extent = data.extent
    scales = display_scales(*data.scales)
    for subset in pages(data.map_panels, MAP_PANELS):
        fig = Figure(figsize=map_page(len(subset), style), layout="constrained")
        FigureCanvasAgg(fig)
        axes = fig.subplots((len(subset) + 2) // 3, min(3, len(subset)), squeeze=False).flat
        for ax, (group, panel, values, marks) in zip(axes, subset):
            # Canonical records retain exact bin centers. Marks sit at those
            # coordinates without extrapolating unsaved physical bin edges.
            if values:
                x, y, z = zip(*values)
                colors = ax.scatter(x, y, c=z, marker="s", s=90 * style.marker_scale, cmap=cell_palette(panel, systems),
                                    norm=scales[panel[1] is not None])
                fig.colorbar(colors, ax=ax, label=rows[0].units)
            draw_cell_marks(ax, marks, style)
            ax.set(title=f"{group_label(plan.measurement, group)} · {panel_label(panel, systems)}",
                   xlabel=f"{plan.axes[0]} (Å)", ylabel=f"{plan.axes[1]} (Å)", aspect="equal")
            dx, dy = max((extent[1] - extent[0]) * .07, .05), max((extent[3] - extent[2]) * .07, .05)
            ax.set(xlim=(extent[0] - dx, extent[1] + dx), ylim=(extent[2] - dy, extent[3] + dy))
        for ax in axes:
            ax.set_visible(False)
        if plan.slice_at is not None:
            index, at = plan.slice_at
            fig.suptitle(f"{data.interpretation.heading} · fixed {'xyz'[index]} = {at:g} Å")
        fig.supxlabel("\n".join(filter(None, (figure_key(data.interpretation, data.summary), interval_note(data.summary), POINTWISE_KEY))),
                       fontsize=style.small_font_size)
        yield fig


# Each saved composition, by its canonical ID, and its page generator.
PAGE_COMPOSITIONS = {
    "category_estimates": lambda data, systems, annotations, style: _categorical_pages(data, systems, style),
    "category_contrasts": lambda data, systems, annotations, style: _categorical_pages(
        data, systems, style, contrasts_only=True),
    "ordered_profile": _line_pages,
    "sequence_profile": _line_pages,
    "spatial_map": lambda data, systems, annotations, style: _map_pages(data, systems, style),
}


def render_spatial(data, systems, annotations, *, formats, destination, style=DEFAULT_STYLE):
    """Draw the prepared figure with its selected composition."""
    plan = data.plan
    figures = PAGE_COMPOSITIONS[plan.composition](data, systems, annotations, style)
    paths = []
    with rc_context(style.rc()):
        for index, fig in enumerate(figures, 1):
            if plan.slice_at is None:
                fig.suptitle(data.interpretation.heading)
            paths.extend(save_figure(fig, f"{plan.id}_p{index:02}", destination, formats, style))
            fig.clear()
            fig.set_canvas(None)
            del fig
            collect()
    if not paths:
        key = plan.measurement
        raise ValueError(f"Composition {plan.composition} has nothing to draw for {key.estimator_id}/{key.run_id}: "
                         "the saved statistics hold no records it shows (category_contrasts needs saved direct "
                         "contrasts: set statistics.contrast)")
    return tuple(paths)


def _rotate_wide_ticks(ax, cells):
    """Long biological feature names need the full cell pitch: turn every x tick upright when one is wider."""
    slot = ax.get_window_extent().width / cells
    if any(tick.get_window_extent().width > slot for tick in ax.get_xticklabels()):
        for label in ax.get_xticklabels():
            label.set_rotation(90)
            label.set_ha("center")


def _chain_boundaries(ax, axis, sequence, line, lw):
    """A rule between adjacent cells of ``axis`` that belong to different chains."""
    chains = {identity: chain for identity, chain, _ in sequence}
    for i, (left, right) in enumerate(zip(axis, axis[1:])):
        if left in chains and right in chains and chains[left] != chains[right]:
            line(i + .5, color="#49555a", lw=.8 * lw)


def _draw_atlas_page(atlas, page, systems, style=DEFAULT_STYLE):
    fig = Figure(figsize=page.dimensions, layout="constrained")
    FigureCanvasAgg(fig)
    axes = fig.subplots(1, len(page.panels), squeeze=False)[0]
    scales = display_scales(*atlas.scales)
    small, lw = style.small_font_size, style.line_scale
    for ax, panel, values, marks in zip(axes, page.panels, page.values, page.marks, strict=True):
        contrast = panel[1] is not None
        image = ax.imshow(np.ma.masked_invalid(values), norm=scales[contrast],
                          cmap=cell_palette(panel, systems, signed=atlas.kind == "correlation"), interpolation="none", aspect="auto")
        ax.set_facecolor("#e9ecee")
        draw_cell_marks(ax, marks, style)
        if atlas.kind == "correlation":
            ax.set_xticks(range(len(page.xaxis)), [atlas.axis_display[1][key] for key in page.xaxis],
                          fontsize=small, rotation=30 if len(page.xaxis) > 2 else 0)
            ax.set_yticks(range(len(page.yaxis)), [atlas.axis_display[0][key] for key in page.yaxis], fontsize=small)
        else:
            ax.set_xticks(range(len(page.xaxis)), [biological_label(key) for key in page.xaxis], rotation=48, ha="right",
                          fontsize=small)
            ax.set_yticks(range(len(page.yaxis)), [biological_label(key) for key in page.yaxis], fontsize=small)
        if len(page.xaxis) > 1:
            _rotate_wide_ticks(ax, len(page.xaxis))
        for direction, sequence in enumerate(atlas.plan.pair_sequence):
            _chain_boundaries(ax, page.yaxis if direction == 0 else page.xaxis, sequence,
                              ax.axhline if direction == 0 else ax.axvline, lw)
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
                        clip_on=False, color=color, lw=2 * lw, label=annotation["label"])
            else:
                ax.plot([begin - .15, finish + .15], [1.015, 1.015], transform=ax.get_xaxis_transform(),
                        clip_on=False, color=color, lw=2 * lw, label=annotation["label"])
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
            for (row, column), value in ((cell, value) for cell, value in np.ndenumerate(values)
                                         if np.isfinite(value)):
                ax.text(column, row - .22, f"{value:+.2f}", ha="center", va="center", color="#20252a",
                        bbox={"facecolor": "white", "alpha": .86, "edgecolor": "none", "pad": 2})
        if not contrast and atlas.units.casefold() == "fold":
            scale.ax.axhline(1., color="#222222", lw=.7 * lw)
    first_row, first_col = atlas.axes[0].index(page.yaxis[0]) + 1, atlas.axes[1].index(page.xaxis[0]) + 1
    coverage = (f"Rows {first_row}–{first_row + len(page.yaxis) - 1} of {len(atlas.axes[0])} · "
                f"columns {first_col}–{first_col + len(page.xaxis) - 1} of {len(atlas.axes[1])}")
    fig.suptitle(atlas.interpretation.heading + "\n" + coverage)
    tracks = " · Marginal marks: sequence landmarks" if atlas.overlays else ""
    fig.supxlabel("\n".join(filter(None, (figure_key(atlas.interpretation, atlas.summary),
                   interval_note(atlas.summary) + tracks, POINTWISE_KEY))), fontsize=small)
    return fig


def _connections(atlas, systems, style=DEFAULT_STYLE):
    selection = atlas.plan.connectivity
    small, lw = style.small_font_size, style.line_scale
    fig = Figure(figsize=connection_page(style), layout="constrained")
    FigureCanvasAgg(fig)
    ax, legend_ax = fig.subplots(2, 1, height_ratios=(4, 1))
    nodes = {}
    for i, (label, track) in enumerate(selection.tracks):
        y = 1. - i
        positions = [pos for _, pos in track]
        ax.hlines(y, positions[0], positions[-1], color="#69757b", lw=.7 * lw)
        for name, pos in track:
            nodes[name] = (pos, y)
            ax.annotate(biological_label(name), (pos, y), xytext=(0, 6), textcoords="offset points", ha="center",
                        fontsize=small)
        ax.annotate(label, (positions[0], y), xytext=(-12, 0), textcoords="offset points",
                    ha="right", va="center", fontsize=.9 * style.font_size)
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
                                    mutation_scale=8, color=color, lw=(.6 + 3 * edge.magnitude / scale) * lw,
                                    linestyle="-" if edge.has_interval else "--"))
    ax.set_title(panel_label((target, reference), systems) + " · ordered connections")
    threshold = (f"{100 * atlas.neutral_difference:g} percentage points" if atlas.kind == "occupancy"
                 else f"{atlas.neutral_difference:g} {atlas.units}")
    handles = [
        Line2D([], [], color="#3c464b", lw=.8 * lw, label="Thinner: smaller maximum"),
        Line2D([], [], color="#3c464b", lw=3.6 * lw, label="Thicker: larger maximum"),
        Line2D([], [], color=systems[target][1], lw=2 * lw, label=f"Higher in {systems[target][0]}"),
        Line2D([], [], color=systems[reference][1], lw=2 * lw, label=f"Higher in {systems[reference][0]}"),
        Line2D([], [], color=NEUTRAL_INTERVAL_COLOR, lw=2 * lw, label=f"Neutral difference ≤ {threshold}"),
        Line2D([], [], color="#3c464b", ls="--", label="Interval unavailable"),
    ]
    legend_ax.set_axis_off()
    legend_ax.legend(handles=handles, loc="center", ncol=3, frameon=False, fontsize=small)
    fig.supxlabel("Track order is biological position · arrowheads show ordered pair direction", fontsize=small)
    ax.autoscale_view()
    ax.margins(.16, .4)
    ax.set_xticks([])
    ax.set_yticks([])
    return fig


def render_atlas(atlas, tiles, systems, *, formats, destination, budget_bytes, style=DEFAULT_STYLE):
    """Render bounded complete pages and the optional qualified connection view."""
    out = []
    identifier = atlas.plan.id
    with rc_context(style.rc()):
        i = 0
        for tile in tiles:
            i += 1
            fig = _draw_atlas_page(atlas, tile, systems, style)
            out.extend(save_figure(fig, f"{identifier}_p{i:02}", destination, formats, style))
            fig.clear()
            del tile, fig
            collect()
        if atlas.connections:
            nodes = sum(len(track) for _, track in atlas.plan.connectivity.tracks)
            admit_page(*connection_page(style), len(atlas.connections) * 3 + 2 * nodes + 4, budget_bytes, style)
            fig = _connections(atlas, systems, style)
            fig.suptitle(atlas.interpretation.heading)
            out.extend(save_figure(fig, f"{identifier}_connections", destination, formats, style))
            fig.clear()
    return tuple(out)


if set(PAGE_COMPOSITIONS) | {"pair_atlas"} != {item.id for item in COMPOSITIONS.values()
                                              if item.route == "saved"}:
    raise RuntimeError("Every saved composition needs exactly one renderer in reporting/spatial.py")
