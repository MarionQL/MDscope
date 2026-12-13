"""Scalar point estimates and direct contrast forest panels."""

from collections import defaultdict
from textwrap import fill as wrap_label

from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure
from matplotlib.colors import LinearSegmentedColormap, Normalize, TwoSlopeNorm
from matplotlib import rc_context
from matplotlib.ticker import MaxNLocator

from ..contracts.reporting import NEUTRAL_INTERVAL_COLOR
from .layout import DEFAULT_STYLE, admit_page, scalar_page


def interval_color(bounds, target_color, reference_color):
    """Encode the entire ordered interval, including contact with zero."""
    if bounds is None:
        return NEUTRAL_INTERVAL_COLOR, "white"
    low, high = bounds
    color = target_color if low > 0 else reference_color if high < 0 else NEUTRAL_INTERVAL_COLOR
    return color, color


def interval_segments(row):
    """Project a canonical confidence arc onto the closed display range at the seam."""
    bounds = row.confidence_interval
    if bounds is None:
        return ()
    if row.circular_period is None:
        return (bounds,)
    half = row.circular_period / 2
    low, high = (row.value + offset for offset in bounds)
    if high < -half:
        low, high = low + row.circular_period, high + row.circular_period
    elif low >= half:
        low, high = low - row.circular_period, high - row.circular_period
    if low < -half:
        return ((low + row.circular_period, half), (-half, high))
    if high > half:
        return ((low, half), (-half, high - row.circular_period))
    return ((low, high),)


def scalar_artists(rows, columns, forests):
    """Artists of one scalar page: three marks per record and a fixed set per panel."""
    return 3 * rows + 24 * (columns + forests)


def render_figure(plan, rows, systems, *, formats, destination, budget_bytes, style=DEFAULT_STYLE):
    """Render already prepared scalar records and their supported intervals.

    The page is admitted from the same ``scalar_page`` size it is drawn at
    before any figure is allocated.
    """
    by_metric = defaultdict(list)
    forests = defaultdict(list)
    for row in rows:
        key = (row.measurement, row.group, row.metric_coordinate)
        if row.record_kind == "system":
            by_metric[key].append(row)
        else:
            forests[row.units, row.circular_period].append(row)
    columns = len(plan.record_keys)
    size, heights = scalar_page(columns, [len(values) for values in forests.values()], style)
    # Leave room for ticks beside estimate titles and for the data area beside forest labels.
    title_width = max(12, int(95 * size[0] / (columns * style.font_size)))
    forest_width = max(12, int(60 * size[0] / style.font_size))
    admit_page(*size, scalar_artists(len(rows), columns, len(forests))
               + sum(row.circular_period is not None for row in rows), budget_bytes, style)
    # Axes take their tick and label sizes from the style when they are created.
    with rc_context(style.rc()):
        figure = Figure(figsize=size, layout="constrained")
        FigureCanvasAgg(figure)
        sections = figure.subfigures(1 + len(forests), 1, squeeze=False, height_ratios=heights)
        absolute = sections[0, 0].subplots(1, columns, squeeze=False)[0]
    marker = 36. * style.marker_scale
    with rc_context(style.rc()):
        for index, key in enumerate(plan.record_keys):
            ax = absolute[index]
            records = by_metric[key]
            for position, row in enumerate(records):
                _, color = systems[row.system]
                if row.value is None:
                    ax.text(position, .04, "Missing", transform=ax.get_xaxis_transform(),
                            ha="center", fontsize=style.small_font_size)
                    continue
                bounds = row.confidence_interval
                if bounds is None:
                    color = NEUTRAL_INTERVAL_COLOR
                for segment in interval_segments(row):
                    ax.vlines(position, *segment, color=color, lw=1.5 * style.line_scale)
                ax.scatter(position, row.value, s=marker, edgecolors=color,
                           facecolors="white" if bounds is None else color)
            ax.set_xticks(range(len(records)), [systems[row.system][0] for row in records])
            ax.set_ylabel(records[0].units)
            if records[0].circular_period:
                ax.set_ylim(-180, 180)
            title = _label(records[0])
            ax.set_title(wrap_label(f"A  {title}" if index == 0 else title, width=title_width),
                         fontsize=style.font_size)
            ax.margins(x=.25)
            if all(row.value is None for row in records):
                # No estimate sets the data limits: keep one slot per system for its "Missing" mark.
                ax.set_xlim(-.5, len(records) - .5)
            ax.yaxis.set_major_locator(MaxNLocator(nbins=5))
            ax.grid(axis="y", alpha=.2)
            ax.set_axisbelow(True)
        for index, ((unit, period), records) in enumerate(forests.items(), 1):
            ax = sections[index, 0].subplots()
            ax.axvline(0, color=".55", lw=.8 * style.line_scale, linestyle="--")
            labels = []
            pairs = {(row.system, row.reference_system) for row in records}
            for position, row in enumerate(records):
                target, target_color = systems[row.system]
                reference, reference_color = systems[row.reference_system]
                labels.append(_label(row) if len(pairs) == 1 else f"{_label(row)} · {target} − {reference}")
                if row.value is None:
                    ax.text(.98, position, "Missing", transform=ax.get_yaxis_transform(),
                            ha="right", va="center", fontsize=style.small_font_size)
                    continue
                segments = interval_segments(row)
                color, fill = interval_color(segments[0] if len(segments) == 1 else None,
                                             target_color, reference_color)
                if len(segments) == 2:
                    fill = color
                for segment in segments:
                    ax.hlines(position, *segment, color=color, lw=1.5 * style.line_scale)
                ax.scatter(row.value, position, s=marker, edgecolors=color, facecolors=fill)
            ax.set_yticks(range(len(records)), [wrap_label(label, width=forest_width) for label in labels])
            ax.set_ylim(len(records) - .5, -.5)
            direction = ""
            if len(pairs) == 1:
                target, reference = next(iter(pairs))
                direction = f"\n{systems[target][0]} − {systems[reference][0]}"
            ax.set_xlabel(f"Direct contrast ({unit}){direction}")
            if period:
                ax.set_xlim(-180, 180)
            ax.xaxis.set_major_locator(MaxNLocator(nbins=6))
            if index == 1:
                ax.set_title("B", loc="left", fontweight="bold", fontsize=style.font_size)
            ax.grid(axis="x", alpha=.2)
            ax.set_axisbelow(True)
        return save_figure(figure, plan.id, destination, formats, style)


def save_figure(figure, identifier, destination, formats, style=DEFAULT_STYLE):
    """Encode one prepared figure in the configured formats at the admitted resolution."""
    outputs = []
    for format in formats:
        path = destination / f"{identifier}.{format}"
        metadata = {"Date": None} if format == "svg" else {"CreationDate": None} if format == "pdf" else {}
        figure.savefig(path, format=format, dpi=style.dpi, metadata=metadata)
        outputs.append(path)
    return tuple(outputs)


def _label(row):
    label = row.measurement.estimator_id.replace("_", " ").capitalize()
    group = " / ".join(row.group)
    run = "" if row.measurement.run_id == "default" else f" ({row.measurement.run_id})"
    return f"{label}{run} · {group}" if group else f"{label}{run}"


def cell_palette(panel, systems, *, signed=False):
    target, reference = panel
    if reference is None:
        colors = ["#F7F8F9", systems[target][1]]
        if signed:
            colors = ["#79527c", "#FAF9F7", systems[target][1]]
        return LinearSegmentedColormap.from_list("system", colors)
    return LinearSegmentedColormap.from_list("ordered_contrast",
                                             [systems[reference][1], "#FAF9F7", systems[target][1]])


def display_scales(absolute, contrast):
    return Normalize(*absolute), TwoSlopeNorm(vcenter=0., vmin=contrast[0], vmax=contrast[1])


def draw_cell_marks(ax, cells, style=DEFAULT_STYLE):
    """Keep pointwise support independent of quantitative color."""
    marks = defaultdict(list)
    for x, y, mark in cells:
        if mark:
            marks[mark].append((x, y))
    for shape, coordinates in marks.items():
        colors = {"edgecolors": "#222222", "facecolors": "none"} if shape == "o" else {"color": "#222222"}
        ax.scatter(*zip(*coordinates), marker=shape, s=16 * style.marker_scale, zorder=4, **colors)
