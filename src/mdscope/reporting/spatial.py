"""Render admitted saved categorical, ordered and spatial compositions."""

from gc import collect
from textwrap import fill as wrap_text

from matplotlib import rc_context
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure
from matplotlib.ticker import MaxNLocator
import numpy as np

from .interpretation import group_label, quantity_axis, unavailable_reason
from .profiles import _profile_panel, category_estimate
from .render import (
    POINTWISE_KEY, cell_palette, draw_cell_marks, figure_key, interval_color, interval_note, pages, panel_label, save_figure, visible,
)

def _runs(flags):
    good = np.flatnonzero(flags)
    if not good.size:
        return ()
    return np.split(good, np.flatnonzero(np.diff(good) != 1) + 1)


def _ordered_panel(ax, series, systems, *, step, contrast):
    if contrast:
        ax.axhline(0, color=".55", lw=.8, ls="--")
    for prepared in series:
        target, reference, replica = prepared.identity
        records = prepared.rows
        xs = np.asarray(prepared.coordinates)
        ys = np.asarray([r.value if r is not None and visible(r) else np.nan for r in records])
        color = systems[target][1]
        label = panel_label((target, reference), systems) + (f" · {'/'.join(replica)}" if replica else "")
        if not np.isfinite(ys).any():
            ax.plot([], [], color=color, label=f"{label} (unavailable)")
        for index, segment in enumerate(_runs(np.isfinite(ys))):
            if step:
                ax.step(xs[segment], ys[segment], where="post", color=color, label=label if not index else None)
            else:
                ax.plot(xs[segment], ys[segment], color=color, label=label if not index else None)
        bounds = np.array([r.confidence_interval if r is not None and visible(r) and r.confidence_interval else (np.nan, np.nan)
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
                          (color, color) if bounds else (color, "white"))
            if not bounds:
                edge = color
            ax.scatter(xs[i], ys[i], edgecolors=edge, facecolors=fill, s=19, zorder=3)
    if ax.get_legend_handles_labels()[0]:
        ax.legend(frameon=False, fontsize=8)


def _line_pages(data, systems, annotations):
    plan = data.plan
    contrast = any(reference for _, reference in data.summary.panels)
    facets = data.facets
    if plan.geometry == "step":
        supported = tuple((key, rows) for key, rows in facets if any(visible(row) for row in rows))
        facets = supported or facets[:1]
    for group_page in pages(facets, 3):
        fig = Figure(figsize=(5.6 * (1 + contrast), 3 * len(group_page)), layout="constrained")
        FigureCanvasAgg(fig)
        axes = fig.subplots(len(group_page), 1 + contrast, squeeze=False, sharey="col")
        for i, (key, group) in enumerate(group_page):
            for j, ax in enumerate(axes[i]):
                selected = sorted((r for r in group if bool(r.reference_system) == bool(j)),
                                  key=lambda r: r.metric_coordinate)
                if plan.geometry == "sequence":
                    _profile_panel(ax, selected, systems, annotations, key[0], bool(j), saved=True)
                    ax.xaxis.set_major_locator(MaxNLocator(integer=True))
                else:
                    _ordered_panel(ax, (series for series in data.ordered[key] if bool(series.identity[1]) == bool(j)),
                                   systems, step=plan.geometry == "step", contrast=bool(j))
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
        detail = " · Empty event groups remain in the export" if len(facets) < len(data.facets) else ""
        fig.supxlabel("\n".join(filter(None, (figure_key(data.interpretation, data.summary), interval_note(data.summary)
                          + " · Hollow: unavailable interval · gap: unavailable estimate" + detail))), fontsize=8)
        yield fig


_STATUS = {
    "row omitted": "|", "missing observation": "×", "outcome missing": "×", "state labels missing": "×",
    "population absent": "+", "state never visited": "–", "screened": "□",
    "invalid denominator": "▽", "in-state outcome invalid": "▽",
}


def _categorical_pages(data, systems):
    columns = tuple(tuple((panel, points) for panel, points in data.category_series
                          if bool(panel[1]) == contrast) for contrast in (False, True))
    columns = tuple(column for column in columns if column)
    for start in range(0, len(data.categories), 24):
        stop = min(start + 24, len(data.categories))
        labels = [data.interpretation.population or group_label(data.plan.measurement, group)
                  for group in data.categories[start:stop]]
        compact = len(labels) > 4
        keys = {}
        fig = Figure(figsize=(6 * len(columns), max(3., .45 * len(labels) + 1.7)), layout="constrained")
        FigureCanvasAgg(fig)
        axes, legend_axes = fig.subplots(2, len(columns), squeeze=False,
                                        height_ratios=(max(2., .45 * len(labels)), .28))
        for j, (ax, column) in enumerate(zip(axes, columns, strict=True)):
            available = any(point.reason is None for _, points in column for point in points[start:stop])
            if available and (j or data.summary.units.casefold() == "fold"):
                ax.axvline(0 if j else 1, color=".55", lw=.8, ls="--")
            for index, (panel, points) in enumerate(column):
                offset = .6 * ((index + .5) / len(column) - .5)
                label = panel_label(panel, systems)
                color = systems[panel[0]][1]
                supported = next((point.row for point in points if point.reason is None), None)
                bounds = supported.confidence_interval if supported else None
                edge, fill = ((color, "white") if bounds is None else
                              interval_color(bounds, color, systems[panel[1]][1]) if j else (color, color))
                ax.plot([], [], ls="none", marker="o", markersize=5, markeredgecolor=edge,
                        markerfacecolor=fill, label=label)
                for k, point in enumerate(points[start:stop]):
                    y = k + offset
                    if point.reason is None:
                        category_estimate(ax, point.row, y, systems, bool(j), saved=True)
                    else:
                        mark = _STATUS.get(point.reason, "◇")
                        keys.setdefault(mark, set()).add(point.reason)
                        text = mark if compact else f"{label}: {point.reason}"
                        x, align = (1.015, "left") if compact else (.97, "right")
                        if not compact and not available:
                            x, align = .5, "center"
                            text = wrap_text(point.reason if j and len(column) == 1 else text, 35)
                        ax.text(x, y, text, color=color, transform=ax.get_yaxis_transform(),
                                fontsize=8, ha=align, va="center")
            ax.set_yticks(range(len(labels)), labels)
            ax.set(xlabel=quantity_axis(data.plan, data.interpretation, data.summary.units, contrast=bool(j)),
                   xlim=data.limits[j], ylim=(len(labels) - .5, -.5),
                   title="Direct contrasts" if j else "System estimates")
            if not available:
                ax.xaxis.set_visible(False)
                ax.set_title("No supported direct contrasts" if j else "No supported system estimates")
            handles, legend_labels = ax.get_legend_handles_labels()
            legend_axes[j].set_axis_off()
            legend_axes[j].legend(handles, legend_labels, frameon=False, fontsize=8, loc="center", ncol=3)
        support_key = " · ".join(f"{mark} {' / '.join(sorted(reasons))}" for mark, reasons in keys.items())
        fig.supxlabel("\n".join(filter(None, (figure_key(data.interpretation, data.summary),
                       interval_note(data.summary) + " · Hollow: interval unavailable",
                       f"Status column: {support_key}" if compact and keys else ""))), fontsize=8)
        yield fig


def _map_pages(data, systems):
    plan, rows = data.plan, data.rows
    extent = data.extent
    for subset in pages(data.map_panels, 6):
        fig = Figure(figsize=(5.2 * min(3, len(subset)), 4.6 * ((len(subset) + 2) // 3)), layout="constrained")
        FigureCanvasAgg(fig)
        axes = fig.subplots((len(subset) + 2) // 3, min(3, len(subset)), squeeze=False).flat
        for ax, (group, panel, values, marks) in zip(axes, subset):
            # Canonical records retain exact bin centers. Marks sit at those
            # coordinates without extrapolating unsaved physical bin edges.
            if values:
                x, y, z = zip(*values)
                colors = ax.scatter(x, y, c=z, marker="s", s=90, cmap=cell_palette(panel, systems),
                                    norm=data.scales[panel[1] is not None])
                fig.colorbar(colors, ax=ax, label=rows[0].units)
            draw_cell_marks(ax, marks)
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
                       fontsize=8)
        yield fig


def render_spatial(data, systems, annotations, *, formats, destination):
    plan = data.plan
    figures = (_categorical_pages(data, systems) if plan.geometry == "categories"
               else _map_pages(data, systems) if plan.geometry == "map"
               else _line_pages(data, systems, annotations))
    paths = []
    with rc_context({"svg.hashsalt": "mdscope", "font.family": "sans-serif"}):
        for index, fig in enumerate(figures, 1):
            if plan.slice_at is None:
                fig.suptitle(data.interpretation.heading)
            paths.extend(save_figure(fig, f"{plan.id}_p{index:02}", destination, formats))
            fig.clear()
            fig.set_canvas(None)
            del fig
            collect()
    return tuple(paths)
