"""Chain-aware RMSF, residue SASA and burial figures over saved records."""

from collections import defaultdict
from hashlib import sha256

from matplotlib import rc_context
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure
from matplotlib.ticker import MaxNLocator
import numpy as np

from ..contracts.outputs import ObservationState
from ..contracts.reporting import COMPOSITIONS, FigurePlan, NEUTRAL_INTERVAL_COLOR
from .layout import DEFAULT_STYLE, admit_page, structural_page
from .prepare import competing_residues, contiguous_segments, sequence_overlays
from .render import interval_color, save_figure


def plan_structural_figures(inventory, systems):
    """Plan one exact estimator/run per figure without decoding values."""
    profiles = defaultdict(list)
    for key in inventory:
        measurement, group, coordinate = key
        if measurement.estimator_id not in COMPOSITIONS["structural_profile"].estimators:
            raise ValueError("Structural publication supports RMSF, SASA and matched burial")
        if len(group) == 2:
            if len(coordinate) != 1 or type(coordinate[0]) is not int or coordinate[0] < 1:
                raise ValueError("A residue profile needs an explicit positive sequence position")
            family = "profile"
        elif len(group) == 1 and not coordinate and measurement.estimator_id != "rmsf":
            family = "categorical"
        else:
            raise ValueError("Incompatible saved structural grouping")
        profiles[measurement, family].append(key)
    for (measurement, family), keys in sorted(profiles.items(), key=lambda entry: repr(entry[0])):
        units = {inventory[key]["units"] for key in keys}
        windows = {(item["start_ps"], item["stop_ps"])
                   for item in (inventory[key]["window"] for key in keys)}
        axes = {}
        for key in keys:
            other = axes.setdefault((key[1][0], key[2]), key[1])
            if other != key[1]:
                raise ValueError(competing_residues(other, key[1], key[2][0] if key[2] else None))
        if len(units) != 1 or len(windows) != 1:
            raise ValueError("Structural figure requires exact unique axes and compatible units and windows")
        keys.sort(key=lambda key: (key[1][0], key[2]))
        identifier = family + "_" + sha256(repr(measurement).encode()).hexdigest()[:16]
        yield FigurePlan(identifier, family, tuple(keys), tuple(systems), ("system", "contrast"), True, None,
                         composition="structural_profile")


def _series(rows):
    output = defaultdict(list)
    for row in rows:
        output[row.system, row.reference_system].append(row)
    return output


def _profile_panel(ax, rows, systems, annotations, chain, contrast, *, saved=False, style=DEFAULT_STYLE):
    lw = style.line_scale
    if contrast:
        ax.axhline(0, color=".55", lw=.8 * lw, ls="--")
    supported = []
    for (target, reference), records in _series(rows).items():
        x = np.array([row.metric_coordinate[0] for row in records])
        values = np.array([np.nan if row.value is None else row.value for row in records])
        intervals = np.array([row.confidence_interval or (np.nan, np.nan) for row in records])
        color = systems[target][1]
        name = systems[target][0] + (f" − {systems[reference][0]}" if reference else "")
        for index, segment in enumerate(contiguous_segments(x, np.isfinite(values))):
            ax.plot(x[segment], values[segment], color=color, lw=1. * lw, label=name if index == 0 else None)
        has_interval = np.isfinite(intervals).all(axis=1)
        for segment in contiguous_segments(x, has_interval):
            lo, hi = intervals[segment].T
            if contrast:
                for point, bottom, top in zip(x[segment], lo, hi):
                    edge, _ = interval_color((bottom, top), color, systems[reference][1])
                    ax.vlines(point, bottom, top, color=edge, lw=.9 * lw)
            elif len(segment) > 1:
                ax.fill_between(x[segment], lo, hi, color=color, alpha=.18, linewidth=0)
            else:
                ax.vlines(x[segment], lo, hi, color=color, lw=.9 * lw)
        if contrast and records[0].measurement.estimator_id == "dssp":
            for band, band_color in ((intervals[:, 0] > 0, color),
                                     (intervals[:, 1] < 0, systems[reference][1])):
                for segment in contiguous_segments(x, band):
                    if len(segment) >= 4:
                        ax.axvspan(x[segment[0]] - .5, x[segment[-1]] + .5,
                                   color=band_color, alpha=.12, linewidth=0)
        for i in np.flatnonzero(np.isfinite(values)):
            edge, fill = (interval_color(records[i].confidence_interval, color, systems[reference][1])
                          if contrast else (color, color) if has_interval[i] else (color if saved else NEUTRAL_INTERVAL_COLOR, "white"))
            if saved and contrast and not has_interval[i]:
                edge = color
            ax.scatter(x[i], values[i], s=23 * style.marker_scale, edgecolors=edge, facecolors=fill, zorder=3)
        supported.append(set(x[np.isfinite(values)]))
    shared = set.intersection(*supported) if supported else set()
    points = np.array(sorted(shared), dtype=int)
    for annotation, start, end in sequence_overlays(annotations, chain, points):
        color = annotation.get("color", "#82949c")
        if annotation["kind"] == "line":
            ax.axvline(start, color=color, lw=.7 * lw, ls=":")
        else:
            ax.axvspan(start, end, color=color, alpha=.12, linewidth=0)
            ax.text(start, .98, annotation["label"], color=color, fontsize=style.small_font_size,
                    va="top", transform=ax.get_xaxis_transform())
    if ax.get_legend_handles_labels()[0]:
        ax.legend(frameon=False, fontsize=style.small_font_size)


def category_estimate(ax, row, y, systems, contrast, *, label=None, saved=False, style=DEFAULT_STYLE):
    """Draw the saved categorical point and its supported interval."""
    color = systems[row.system][1]
    bounds = row.confidence_interval
    edge, fill = (interval_color(bounds, color, systems[row.reference_system][1]) if contrast else
                  (color, color) if bounds else (NEUTRAL_INTERVAL_COLOR, "white"))
    if saved and bounds is None:
        edge = color
    if bounds:
        ax.hlines(y, *bounds, color=edge, lw=1.5 * style.line_scale)
    ax.scatter(row.value, y, s=36. * style.marker_scale, edgecolors=edge, facecolors=fill, label=label)


def _category_panel(ax, rows, systems, categories, contrast, style):
    if contrast:
        ax.axvline(0, color=".55", lw=.8 * style.line_scale, ls="--")
    series = _series(rows)
    for index, ((target, reference), records) in enumerate(series.items()):
        color = systems[target][1]
        offset = .6 * ((index + .5) / len(series) - .5)
        label = systems[target][0] + (f" − {systems[reference][0]}" if reference else "")
        for i, row in enumerate(records):
            y = categories.index(row.group[0]) + offset
            if row.value is None:
                reason = "absent population" if row.observation_status == ObservationState.ABSENT_POPULATION else "missing"
                ax.text(.97, y, f"{label}: {reason}", color=color,
                        transform=ax.get_yaxis_transform(), fontsize=style.small_font_size, ha="right", va="center")
                continue
            category_estimate(ax, row, y, systems, contrast, label=label if i == 0 else None, style=style)
    ax.set_yticks(range(len(categories)), categories)
    ax.set_ylim(len(categories) - .5, -.5)
    if ax.get_legend_handles_labels()[0]:
        ax.legend(frameon=False, fontsize=style.small_font_size)


def render_structural(plan, rows, systems, annotations, *, formats, destination, budget_bytes, style=DEFAULT_STYLE):
    """Render validated numerical rows with independent chain panels.

    The page is admitted from the same ``structural_page`` size it is drawn
    at before any figure is allocated.
    """
    contrast = any(row.record_kind == "contrast" for row in rows)
    chains = tuple(dict.fromkeys(row.group[0] for row in rows)) if plan.family == "profile" else (None,)
    size = structural_page(contrast, len(chains), style)
    admit_page(*size, 3 * len(rows) + 4 * len(annotations) + 24 * len(chains) * (1 + contrast), budget_bytes, style)
    # Axes take their tick and label sizes from the style when they are created.
    with rc_context(style.rc()):
        figure = Figure(figsize=size, layout="constrained")
        FigureCanvasAgg(figure)
        axes = figure.subplots(len(chains), 1 + contrast, squeeze=False,
                               sharey="col" if plan.family == "profile" else False)
    with rc_context(style.rc()):
        for index, chain in enumerate(chains):
            current = [row for row in rows if chain is None or row.group[0] == chain]
            for side, mode in enumerate(("system", "contrast") if contrast else ("system",)):
                ax = axes[index, side]
                selected = [row for row in current if row.record_kind == mode]
                if chain is None:
                    categories = list(dict.fromkeys(row.group[0] for row in current))
                    _category_panel(ax, selected, systems, categories, side == 1, style)
                    ax.set_xlabel(current[0].units)
                else:
                    _profile_panel(ax, selected, systems, annotations, chain, side == 1, style=style)
                    ax.set_xlabel("Sequence position")
                    ax.xaxis.set_major_locator(MaxNLocator(integer=True))
                    ax.set_ylabel(current[0].units)
                title = "Direct contrast" if side else current[0].measurement.estimator_id.replace("_", " ").upper()
                ax.set_title(f"{title} · Chain {chain}" if chain else title)
        return save_figure(figure, plan.id, destination, formats, style)
