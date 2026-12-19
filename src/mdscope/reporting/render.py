"""Scalar point estimates and direct contrast forest panels."""

from collections import defaultdict
from functools import lru_cache

from matplotlib.backends.backend_agg import FigureCanvasAgg, RendererAgg
from matplotlib.font_manager import FontProperties
from matplotlib.figure import Figure
from matplotlib.colors import LinearSegmentedColormap, Normalize, TwoSlopeNorm
from matplotlib import rc_context
from matplotlib.ticker import MaxNLocator

from ..contracts.reporting import NEUTRAL_INTERVAL_COLOR
from .interpretation import group_label, panel_label, quantity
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


def _wrap_words(paragraph, fits):
    """Greedy lines of one paragraph's words; a word that fits no line alone is split between characters."""
    lines, line = [], ""
    for word in paragraph.split():
        candidate = f"{line} {word}" if line else word
        if fits(candidate):
            line = candidate
            continue
        if line:
            lines.append(line)
        line = ""
        for char in word:
            if line and not fits(line + char):
                lines.append(line)
                line = ""
            line += char
    lines.append(line)
    return lines


def text_wrapper(points, inches):
    """Wrap at measured glyph widths, splitting even unbroken identifiers if necessary."""
    renderer = RendererAgg(1, 1, 100)
    font = FontProperties(size=points)

    @lru_cache(maxsize=512)
    def fits(text):
        return renderer.get_text_width_height_descent(text, font, False)[0] <= inches * 95

    def wrap(text):
        lines = []
        for paragraph in text.split("\n"):
            if fits(paragraph):
                lines.append(paragraph)
                continue
            # Prefer the existing semantic boundary over splitting system names.
            if " · " in paragraph:
                lines.extend(wrap(part) for part in paragraph.split(" · "))
                continue
            lines.extend(_wrap_words(paragraph, fits))
        return "\n".join(lines)
    return wrap


def panel_legend(ax, style, *, source=None, width=4.2):
    """Fit a legend to one panel, independently of neighboring legends."""
    handles, labels = (source if source is not None else ax).get_legend_handles_labels()
    if not handles:
        return
    outside = source is None and len(labels) > 3
    available = (3.1 if outside else width) * style.size_scale
    for columns in range(min(3, len(labels)), 0, -1):
        wrap = text_wrapper(style.small_font_size, max(.3, available / columns - .65 * style.small_font_size / 8))
        wrapped = [wrap(label) for label in labels]
        if not any("\n" in label for label in wrapped):
            break
    position = ({"loc": "center left", "bbox_to_anchor": (1., .5)} if outside else
                {"loc": "center" if source is not None else "best"})
    ax.legend(handles, wrapped, frameon=False, fontsize=style.small_font_size,
              ncols=columns, columnspacing=1., **position)


def scalar_artists(rows, columns, forests):
    """Artists of one scalar page: three marks per record and a fixed set per panel."""
    return 3 * rows + 24 * (columns + forests)


def _draw_estimates(ax, records, systems, missing, marker, style):
    """Each system estimate at its position with its interval; ``missing`` marks one without a value."""
    for position, row in enumerate(records):
        _, color = systems[row.system]
        if row.value is None:
            ax.text(position, .04, missing, transform=ax.get_xaxis_transform(),
                    ha="center", fontsize=style.small_font_size)
            continue
        bounds = row.confidence_interval
        if bounds is None:
            color = NEUTRAL_INTERVAL_COLOR
        for segment in interval_segments(row):
            ax.vlines(position, *segment, color=color, lw=1.5 * style.line_scale)
        ax.scatter(position, row.value, s=marker, edgecolors=color,
                   facecolors="white" if bounds is None else color)


def _draw_contrasts(ax, records, systems, marker, style):
    """Each direct contrast as a forest row, colored by the system its interval favors."""
    for position, row in enumerate(records):
        target_color = systems[row.system][1]
        reference_color = systems[row.reference_system][1]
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


def _draw_key(section, key_rows, key_columns, lines, style):
    """The system key: each row's labels centered in its columns, rows sized by their wrapped lines."""
    height = sum(lines(row) for row in key_rows)
    offset = 0
    for row in key_rows:
        for i, label in enumerate(row):
            section.text((i + .5) / key_columns, 1 - (offset + lines(row) / 2) / height,
                         label, ha="center", va="center", fontsize=style.small_font_size)
        offset += lines(row)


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
    count = len(systems)
    width = scalar_page(columns, [], style, systems=count)[0][0]
    slot = (width / columns - .95 * style.size_scale) / count
    tick = text_wrapper(style.font_size, slot)
    ticks = {key: tick(label) for key, (label, _) in systems.items()}
    key_rows = []
    display = systems
    if any("\n" in label for label in ticks.values()):
        # The same short identity names both the estimate and its ordered contrasts.
        ticks = {key: f"S{i}" for i, key in enumerate(systems, 1)}
        display = {key: (ticks[key], color) for key, (_, color) in systems.items()}
        key_columns = min(count, max(1, int(width / (3.4 * style.size_scale))))
        key_wrap = text_wrapper(style.small_font_size, width / key_columns - .2)
        key_labels = [key_wrap(f"{ticks[key]}  {label}") for key, (label, _) in systems.items()]
        key_rows = [key_labels[i:i + key_columns] for i in range(0, count, key_columns)]
    heading = text_wrapper(style.font_size, width / columns - .85 * style.size_scale)
    same_request = len({key[0] for key in plan.record_keys}) == 1
    shared_heading = same_request and columns > 1 and all(key[1] for key in plan.record_keys)
    if shared_heading:
        titles = [heading(group_label(key, group)) for key, group, _ in plan.record_keys]
    else:
        titles = [heading(("A  " if i == 0 else "") + _label(by_metric[key][0]))
                  for i, key in enumerate(plan.record_keys)]
    wrap = text_wrapper(style.font_size, min(width * .5, 4.5 * style.size_scale))
    labels_by_unit = {}
    for unit, records in forests.items():
        pairs = {(r.system, r.reference_system) for r in records}
        labels = []
        for row in records:
            name = group_label(row.measurement, row.group) if same_request else _label(row)
            parts = [name] if columns > 1 and name else []
            if len(pairs) > 1 or columns == 1:
                parts.append(panel_label((row.system, row.reference_system), display))
            labels.append(wrap(" · ".join(parts)))
        labels_by_unit[unit] = labels

    def lines(values):
        return max(text.count("\n") + 1 for text in values)

    size, heights = scalar_page(columns, [len(labels) * lines(labels) for labels in labels_by_unit.values()],
                                style, systems=count, tick_lines=lines(ticks.values()), title_lines=lines(titles) + shared_heading,
                                key_lines=sum(lines(row) for row in key_rows))
    admit_page(*size, scalar_artists(len(rows), columns, len(forests)) + sum(map(len, key_rows))
               + sum(row.circular_period is not None for row in rows), budget_bytes, style)
    # Axes take their tick and label sizes from the style when they are created.
    with rc_context(style.rc()):
        figure = Figure(figsize=size, layout="constrained")
        FigureCanvasAgg(figure)
        sections = figure.subfigures(len(heights), 1, squeeze=False, height_ratios=heights)
        if shared_heading:
            sections[0, 0].suptitle("A  " + _measurement_label(plan.record_keys[0][0]))
        absolute = sections[0, 0].subplots(1, columns, squeeze=False)[0]
    marker = 36. * style.marker_scale
    with rc_context(style.rc()):
        for index, key in enumerate(plan.record_keys):
            ax = absolute[index]
            records = by_metric[key]
            _draw_estimates(ax, records, systems, "×" if slot < .65 else "Missing", marker, style)
            ax.set_xticks(range(len(records)), [ticks[row.system] for row in records])
            ax.set_xlim(-.5, len(records) - .5)
            ax.set_ylabel(records[0].units)
            if records[0].circular_period:
                ax.set_ylim(-180, 180)
            ax.set_title(titles[index], fontsize=style.font_size)
            if all(row.value is None for row in records):
                ax.yaxis.set_visible(False)
                ax.set_title(titles[index] + "\nNo supported estimates", fontsize=style.font_size)
            ax.yaxis.set_major_locator(MaxNLocator(nbins=5))
            ax.grid(axis="y", alpha=.2)
            ax.set_axisbelow(True)
        for index, ((unit, period), records) in enumerate(forests.items(), 1):
            ax = sections[index, 0].subplots()
            supported = any(row.value is not None for row in records)
            if supported:
                ax.axvline(0, color=".55", lw=.8 * style.line_scale, linestyle="--")
            labels = labels_by_unit[unit, period]
            pairs = {(row.system, row.reference_system) for row in records}
            _draw_contrasts(ax, records, systems, marker, style)
            ax.set_yticks(range(len(records)), labels)
            ax.set_ylim(len(records) - .5, -.5)
            direction = ""
            if len(pairs) == 1 and columns > 1:
                direction = "\n" + heading(panel_label(next(iter(pairs)), display))
            if not supported:
                ax.set_xticks([])
            ax.set_xlabel(f"Direct contrast ({unit}){direction}")
            if period:
                ax.set_xlim(-180, 180)
            if supported:
                ax.xaxis.set_major_locator(MaxNLocator(nbins=6))
            if index == 1:
                ax.set_title("B", loc="left", fontweight="bold", fontsize=style.font_size)
            ax.grid(axis="x", alpha=.2)
            ax.set_axisbelow(True)
        if key_rows:
            _draw_key(sections[-1, 0], key_rows, key_columns, lines, style)
        return save_figure(figure, plan.id, destination, formats, style)


def save_figure(figure, identifier, destination, formats, style=DEFAULT_STYLE):
    """Encode one prepared figure in the configured formats at the admitted resolution."""
    # Figure-wide headings and keys are outside the axes' constrained layout.
    for text in figure.texts:
        wrap = text_wrapper(text.get_fontsize(), figure.get_figwidth() - .25)
        text.set_text(wrap(text.get_text()))
    for ax in figure.axes:
        if ax.get_title() and ax.get_figure() is figure:
            wrap = text_wrapper(ax.title.get_fontsize(), ax.get_window_extent().width / figure.dpi)
            ax.set_title(wrap(ax.get_title()), fontsize=ax.title.get_fontsize())
    outputs = []
    for format in formats:
        path = destination / f"{identifier}.{format}"
        metadata = {"Date": None} if format == "svg" else {"CreationDate": None} if format == "pdf" else {}
        figure.savefig(path, format=format, dpi=style.dpi, metadata=metadata)
        outputs.append(path)
    return tuple(outputs)


def _measurement_label(key):
    run = "" if key.run_id == "default" else f" ({key.run_id.replace('_', ' ')})"
    return quantity(key.estimator_id) + run


def _label(row):
    label = _measurement_label(row.measurement)
    group = group_label(row.measurement, row.group)
    return f"{label} · {group}" if group else label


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
