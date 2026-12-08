"""Scalar point estimates and direct contrast forest panels."""

from collections import defaultdict
from itertools import islice

from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure
from matplotlib.colors import LinearSegmentedColormap, Normalize, TwoSlopeNorm
from matplotlib import rc_context
from matplotlib.ticker import MaxNLocator

from ..contracts.outputs import ObservationState
from ..contracts.reporting import NEUTRAL_INTERVAL_COLOR


def interval_color(bounds, target_color, reference_color):
    """Encode the entire ordered interval, including contact with zero."""
    if bounds is None:
        return NEUTRAL_INTERVAL_COLOR, "white"
    low, high = bounds
    color = target_color if low > 0 else reference_color if high < 0 else NEUTRAL_INTERVAL_COLOR
    return color, color


def render_figure(plan, rows, systems, *, formats, destination):
    """Render already prepared scalar records and their supported intervals."""
    by_metric = defaultdict(list)
    forests = defaultdict(list)
    for row in rows:
        key = (row.measurement, row.group, row.metric_coordinate)
        if row.record_kind == "system":
            by_metric[key].append(row)
        else:
            forests[row.units].append(row)
    columns = len(plan.record_keys)
    height = 2.6 + sum(max(1.8, .45 * len(values)) for values in forests.values())
    figure = Figure(figsize=(max(4.4, 3.2 * columns), height), layout="constrained")
    FigureCanvasAgg(figure)
    sections = figure.subfigures(1 + len(forests), 1, squeeze=False,
                                 height_ratios=[2.6, *(max(1.8, .45 * len(v)) for v in forests.values())])
    absolute = sections[0, 0].subplots(1, columns, squeeze=False)[0]
    with rc_context({"svg.hashsalt": "mdscope", "font.family": "sans-serif"}):
        for index, key in enumerate(plan.record_keys):
            ax = absolute[index]
            records = by_metric[key]
            for position, row in enumerate(records):
                _, color = systems[row.system]
                if row.value is None:
                    ax.text(position, .04, "Missing", transform=ax.get_xaxis_transform(),
                            ha="center", fontsize=8)
                    continue
                bounds = row.confidence_interval
                if bounds is None:
                    color = NEUTRAL_INTERVAL_COLOR
                else:
                    ax.vlines(position, *bounds, color=color)
                ax.scatter(position, row.value, edgecolors=color, facecolors="white" if bounds is None else color)
            ax.set_xticks(range(len(records)), [systems[row.system][0] for row in records])
            ax.set_ylabel(records[0].units)
            title = _label(records[0])
            ax.set_title(f"A  {title}" if index == 0 else title, fontsize=10)
            ax.margins(x=.25)
            ax.yaxis.set_major_locator(MaxNLocator(nbins=5))
            ax.grid(axis="y", alpha=.2)
            ax.set_axisbelow(True)
        for index, (unit, records) in enumerate(forests.items(), 1):
            ax = sections[index, 0].subplots()
            ax.axvline(0, color=".55", lw=.8, linestyle="--")
            labels = []
            pairs = {(row.system, row.reference_system) for row in records}
            for position, row in enumerate(records):
                target, target_color = systems[row.system]
                reference, reference_color = systems[row.reference_system]
                labels.append(_label(row) if len(pairs) == 1 else f"{_label(row)} · {target} − {reference}")
                if row.value is None:
                    ax.text(.98, position, "Missing", transform=ax.get_yaxis_transform(),
                            ha="right", va="center", fontsize=8)
                    continue
                bounds = row.confidence_interval
                color, fill = interval_color(bounds, target_color, reference_color)
                if bounds is not None:
                    ax.hlines(position, *bounds, color=color)
                ax.scatter(row.value, position, edgecolors=color, facecolors=fill)
            ax.set_yticks(range(len(records)), labels)
            ax.set_ylim(len(records) - .5, -.5)
            direction = ""
            if len(pairs) == 1:
                target, reference = next(iter(pairs))
                direction = f"\n{systems[target][0]} − {systems[reference][0]}"
            ax.set_xlabel(f"Direct contrast ({unit}){direction}")
            ax.xaxis.set_major_locator(MaxNLocator(nbins=6))
            if index == 1:
                ax.set_title("B", loc="left", fontweight="bold", fontsize=10)
            ax.grid(axis="x", alpha=.2)
            ax.set_axisbelow(True)
        return save_figure(figure, plan.id, destination, formats)


def save_figure(figure, identifier, destination, formats):
    """Encode one prepared figure in the configured formats."""
    outputs = []
    for format in formats:
        path = destination / f"{identifier}.{format}"
        metadata = {"Date": None} if format == "svg" else {"CreationDate": None} if format == "pdf" else {}
        figure.savefig(path, format=format, dpi=160, metadata=metadata)
        outputs.append(path)
    return tuple(outputs)


def _label(row):
    label = row.measurement.estimator_id.replace("_", " ").capitalize()
    group = " / ".join(row.group)
    run = "" if row.measurement.run_id == "default" else f" ({row.measurement.run_id})"
    return f"{label}{run} · {group}" if group else f"{label}{run}"


POINTWISE_KEY = "○ no interval   · pointwise CI excludes zero   × missing   + absent   ▪ screened   ◇ unresolved"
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
        elif row.observation_status == ObservationState.ABSENT_POPULATION:
            mark = "+"
        elif row.value is None:
            mark = "x"
        elif row.screening_status == "screened":
            mark = "s"
        elif row.screening_status in _SCREENED:
            mark = "D"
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
