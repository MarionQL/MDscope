"""Render admitted saved categorical, ordered and spatial compositions."""

from gc import collect

from matplotlib import rc_context
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure
import numpy as np

from ..contracts.reporting import NEUTRAL_INTERVAL_COLOR
from .profiles import _profile_panel, category_estimate
from .render import (
    POINTWISE_KEY, cell_palette, draw_cell_marks, interval_color, measurement_label, pages, panel_label, save_figure, visible,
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
                          (color, color) if bounds else (NEUTRAL_INTERVAL_COLOR, "white"))
            ax.scatter(xs[i], ys[i], edgecolors=edge, facecolors=fill, s=19, zorder=3)
    if ax.get_legend_handles_labels()[0]:
        ax.legend(frameon=False, fontsize=8)


def _line_pages(data, systems, annotations):
    plan = data.plan
    contrast = any(reference for _, reference in data.summary.panels)
    for group_page in pages(data.facets, 5):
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
                    _ordered_panel(ax, (series for series in data.ordered[key] if bool(series.identity[1]) == bool(j)),
                                   systems, step=plan.geometry == "step", contrast=bool(j))
                ax.set_title(" / ".join(key) + (" · direct contrast" if j else ""))
                axis = {"position": "Position (Å)", "lag_ps": "Lag (ps)", "duration_ps": "Duration (ps)",
                        "radius": "Radius (Å)"}.get(plan.axes[0], plan.axes[0])
                ax.set(xlabel="Elapsed time (ps)" if plan.geometry == "history" else axis.replace("_", " "), ylabel=data.summary.units,
                       ylim=data.limits[j])
        fig.supxlabel("Open circle: interval unavailable · gap: no visible estimate", fontsize=8)
        yield fig


def _categorical_pages(data, systems):
    columns = tuple(tuple((panel, points) for panel, points in data.category_series
                          if bool(panel[1]) == contrast) for contrast in (False, True))
    columns = tuple(column for column in columns if column)
    for start in range(0, len(data.categories), 24):
        stop = min(start + 24, len(data.categories))
        labels = [" / ".join(group) for group in data.categories[start:stop]]
        fig = Figure(figsize=(6 * len(columns), max(3., .45 * len(labels) + 1.7)), layout="constrained")
        FigureCanvasAgg(fig)
        for j, (ax, column) in enumerate(zip(fig.subplots(1, len(columns), squeeze=False)[0], columns, strict=True)):
            if j or data.summary.units.casefold() == "fold":
                ax.axvline(0 if j else 1, color=".55", lw=.8, ls="--")
            for index, (panel, points) in enumerate(column):
                offset = .6 * ((index + .5) / len(column) - .5)
                label = panel_label(panel, systems)
                color = systems[panel[0]][1]
                # A series remains identifiable even if this page has no observed point.
                ax.plot([], [], ls="none", marker="o", markersize=5, color=color, label=label)
                for k, point in enumerate(points[start:stop]):
                    y = k + offset
                    if point.reason is None:
                        category_estimate(ax, point.row, y, systems, bool(j))
                    else:
                        ax.text(.97, y, f"{label}: {point.reason}", color=color,
                                transform=ax.get_yaxis_transform(), fontsize=8, ha="right", va="center")
            ax.set_yticks(range(len(labels)), labels)
            ax.set(xlabel=data.summary.units, xlim=data.limits[j], ylim=(len(labels) - .5, -.5),
                   title="Direct contrast" if j else "System estimates")
            ax.legend(frameon=False, fontsize=8)
        yield fig


def _figure_title(plan):
    title = measurement_label(plan.measurement)
    if plan.geometry != "categories":
        return title
    if plan.measurement.estimator_id == "state_conditioned_mean":
        quantity = "State occupancy" if plan.axes == ("state_occupancy",) else "Conditional outcome"
        return f"{title} · {quantity}"
    if plan.axes != ("category",):
        return f"{title} · " + " / ".join(axis.replace("_", " ") for axis in plan.axes)
    return title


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
            ax.set(title=f"{' / '.join(group)} · {panel_label(panel, systems)}",
                   xlabel=f"{plan.axes[0]} (Å)", ylabel=f"{plan.axes[1]} (Å)", aspect="equal")
            dx, dy = max((extent[1] - extent[0]) * .07, .05), max((extent[3] - extent[2]) * .07, .05)
            ax.set(xlim=(extent[0] - dx, extent[1] + dx), ylim=(extent[2] - dy, extent[3] + dy))
        for ax in axes:
            ax.set_visible(False)
        if plan.slice_at is not None:
            index, at = plan.slice_at
            fig.suptitle(f"{measurement_label(plan.measurement)} · fixed {'xyz'[index]} = {at} Å")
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
            if plan.slice_at is None:
                fig.suptitle(_figure_title(plan))
            paths.extend(save_figure(fig, f"{plan.id}_p{index:02}", destination, formats))
            fig.clear()
            fig.set_canvas(None)
            del fig
            collect()
    return tuple(paths)
