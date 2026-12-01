"""Fixed-canvas rendering for the three saved-data review compositions."""

import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle
import numpy as np

from .prototype_data import STATES

TEAL, RUST, GREY, MISSING = "#006971", "#AA4B26", "#9eafb6", "#d9dddf"
STYLE = {
    "font.size": 11, "font.family": "DejaVu Sans", "axes.titlesize": 12,
    "axes.labelsize": 11, "xtick.labelsize": 10, "ytick.labelsize": 10,
    "legend.fontsize": 10, "text.color": "black", "axes.labelcolor": "black",
    "xtick.color": "black", "ytick.color": "black", "figure.facecolor": "white",
    "axes.facecolor": "white", "axes.spines.top": False, "axes.spines.right": False,
    "svg.fonttype": "none", "svg.hashsalt": "mdscope-review", "savefig.bbox": None,
}


def _bound(table, columns, minimum):
    values = table[columns].to_numpy(float)
    return max(minimum, np.max(abs(values[np.isfinite(values)]), initial=0) * 1.08)


def _ci_definitions(table):
    """Retain saved CI level and method, including unspecified method."""
    present = table.loc[table.evidence_status.isin(["positive", "negative", "includes_zero"])]
    methods = present["ci_method"].fillna("method not saved") if "ci_method" in present else ["method not saved"] * len(present)
    return sorted(set(zip(present.ci_level, methods)))


def _ci_label(table):
    definitions = _ci_definitions(table)
    if len(definitions) > 1:
        return "Pointwise CIs · definition codes in panels"
    if not definitions:
        return "Pointwise CI unavailable"
    level, method = definitions[0]
    return f"{level * 100:g}% pointwise CI · {method}"


def _ci_codes(table):
    return {definition: str(i + 1) for i, definition in enumerate(_ci_definitions(table))}


def _ci_code(row, codes):
    method = getattr(row, "ci_method", None)
    if not isinstance(method, str):
        method = "method not saved"
    return codes.get((row.ci_level, method), "")


def _ci_key(codes):
    return "CI definitions: " + "; ".join(
        f"{code} = {level * 100:g}% · {method}" for (level, method), code in codes.items())


def draw_profile_intervals(ax, x, rows, *, codes, color=GREY, alpha=.27):
    """Show saved pointwise bounds; never label every bin or bridge CI methods.

    Incompatible interval levels/methods are separately hatched on contiguous
    spans. A single isolated bin uses a vertical interval instead of a
    zero-area fill polygon. Definitions remain explicit in the panel key.
    """
    x = np.asarray(x)
    if len(codes) <= 1:
        ax.fill_between(x, rows.low.to_numpy(float), rows.high.to_numpy(float),
                        color=color, alpha=alpha)
        return
    methods = (rows["ci_method"].fillna("method not saved") if "ci_method" in rows
               else np.full(len(rows), "method not saved", dtype=object))
    for (level, method), code in codes.items():
        mask = (rows.ci_level.eq(level).to_numpy(bool)
                & np.asarray(methods == method, dtype=bool)
                & np.isfinite(rows.low.to_numpy(float))
                & np.isfinite(rows.high.to_numpy(float)))
        low = rows.low.where(mask).to_numpy(float)
        high = rows.high.where(mask).to_numpy(float)
        ax.fill_between(x, low, high, color=color, alpha=alpha,
                        edgecolor=GREY, lw=.25, hatch="/" * min(int(code), 3))
        isolated = mask.copy()
        isolated[1:] &= ~mask[:-1]
        isolated[:-1] &= ~mask[1:]
        if isolated.any():
            ax.vlines(x[isolated], low[isolated], high[isolated],
                      color=color, linewidth=1)


def draw_profile_evidence(ax, x, rows, colors, *, directional=True):
    """Distinguish saved pointwise support, absent uncertainty and adjusted tests."""
    statuses = [("no_ci", "white", "o")]
    if directional:
        statuses += [("negative", colors[0], "v"), ("positive", colors[1], "^")]
    for status, color, mark in statuses:
        hit = rows.evidence_status.eq(status)
        ax.scatter(x[hit], rows.effect[hit], s=17, color=color, marker=mark,
                   edgecolors="black" if status == "no_ci" else color, lw=.6, zorder=3)
    hit = rows.adjusted.eq(True) & rows.effect.notna()
    ax.scatter(x[hit], rows.effect[hit], s=42, marker="D", facecolors="none",
               edgecolors="black", lw=.8, zorder=4)


def _marker(label, color="black", marker="o", open_marker=False):
    return Line2D([], [], marker=marker, color=color, ls="none", label=label,
                  markerfacecolor="white" if open_marker else color)


def _adjusted_legend(rows):
    return [_marker("Adjusted finding", marker="D", open_marker=True)] if rows.adjusted.any() else []


def _heading(fig, title, subtitle, y):
    fig.suptitle(title, x=.07, ha="left", fontsize=17, fontweight="bold")
    fig.text(.07, y, subtitle, fontsize=10)


def _direction(labels):
    return f"{labels[1]} − {labels[0]}"


def forest_pages(table, labels, colors=(TEAL, RUST)):
    if table.empty:
        raise ValueError("No saved bilayer-normal angle comparison for selected conditions")
    panels = [table.loc[table.panel.eq(panel)] for panel in ("Overall", "Lipid-specific")]
    bound = _bound(table, ["effect", "low", "high"], 3.3)
    codes = _ci_codes(table)
    for page, offset in enumerate(range(0, max(map(len, panels)), 8), 1):
        fig, axes = plt.subplots(1, 2, figsize=(10, 4.25), gridspec_kw={"width_ratios": [1, 1.15]})
        for ax, rows, panel, letter in zip(axes, panels, ("overall", "lipid-specific"), "AB"):
            rows = rows.iloc[offset:offset + 8]
            for y, row in enumerate(rows.itertuples()):
                if row.evidence_status == "missing":
                    continue
                color = {"negative": colors[0], "positive": colors[1]}.get(row.evidence_status, GREY)
                if row.evidence_status == "no_ci":
                    ax.scatter(row.effect, y, s=55, facecolors="white", edgecolors="black", zorder=3)
                else:
                    ax.hlines(y, row.low, row.high, color=color, lw=2.2)
                    ax.vlines([row.low, row.high], y - .09, y + .09, color=color, lw=1)
                    ax.scatter(row.effect, y, color=color, s=45, zorder=3,
                               marker={"negative": "v", "positive": "^"}.get(row.evidence_status, "o"))
                if row.adjusted:
                    ax.scatter(row.effect, y, marker="D", facecolors="none",
                               edgecolors="black", s=100, zorder=4)
            ax.axvline(0, ls="--", lw=.8, color=GREY)
            row_labels = rows.label
            if len(codes) > 1:
                row_labels = [f"{row.label} [{_ci_code(row, codes)}]" if np.isfinite(row.low) else row.label
                              for row in rows.itertuples()]
            ax.set_yticks(range(len(rows)), row_labels)
            ax.set(ylim=(max(len(rows), 1) - .5, -.5), xlim=(-bound, bound), xlabel="Angle contrast (°)")
            ax.spines["left"].set_visible(False)
            ax.tick_params(axis="y", length=0)
            ax.grid(axis="x", alpha=.19)
            ax.set_title(f"{letter}  Condition contrast · {panel}", loc="left", fontweight="bold", pad=12)
        _heading(fig, "Local bilayer-normal orientation", f"Condition contrast · {_direction(labels)}", .87)
        handles = [_marker("Negative, excludes 0", colors[0], "v"), _marker("Positive, excludes 0", colors[1], "^"),
                   _marker("Includes 0", GREY), _marker("CI unavailable", open_marker=True),
                   Line2D([], [], ls="none", label="Blank row: estimate unavailable"),
                   Line2D([], [], ls="none", label=_ci_label(table)), *_adjusted_legend(table)]
        fig.legend(handles=handles, ncol=3, loc="lower center", bbox_to_anchor=(.5, .022), frameon=False)
        if len(codes) > 1:
            fig.text(.5, .20, _ci_key(codes), ha="center", fontsize=10, wrap=True)
        fig.subplots_adjust(left=.19, right=.97, top=.73, bottom=.36 if len(codes) > 1 else .32, wspace=.64)
        yield f"bilayer_normal_{page:02d}", fig


def _annotation(ax, item):
    color = item.get("color", "#82949c")
    if item["kind"] == "line":
        ax.axvline(item["position"], color=color, ls=":", lw=1.2, zorder=0)
        return Line2D([], [], color=color, ls=":", label=item["label"])
    ax.axvspan(item["start"] - .5, item["end"] + .5, color=color, alpha=.18, zorder=0)
    return Patch(facecolor=color, alpha=.18, label=item["label"])


def dssp_pages(means, comparisons, axis, regions, systems, labels, colors, annotations, replicas=None):
    bound = _bound(comparisons, ["effect", "low", "high"], .3)
    codes = _ci_codes(comparisons)
    for chain_index, (chain, sequence) in enumerate(axis.groupby("chain", sort=True), 1):
        max_position = sequence.sequence_position.max()
        # Bound the density of residue positions while retaining identical y axes.
        for page, start in enumerate(range(1, max_position + 1, 200), 1):
            end = min(start + 199, max_position)
            grid = np.arange(start, end + 1)
            overlays = [item for item in annotations if item["chain"] == chain
                        and item.get("position", item.get("start")) <= end
                        and item.get("position", item.get("end")) >= start]
            fig, axes = plt.subplots(3, 2, figsize=(11, 6.8), sharex=True)
            legend = {}
            for i, state in enumerate(STATES):
                profile = f"dssp_{state}_occupancy"
                abs_rows = means.loc[means.chain.eq(chain) & means.profile.eq(profile)]
                comp_rows = comparisons.loc[comparisons.chain.eq(chain) & comparisons.profile.eq(profile)]
                q = comp_rows.set_index("sequence_position").reindex(grid)
                left, right = axes[i]
                for j, ax in enumerate(axes[i]):
                    for item in overlays:
                        legend[item["label"]] = _annotation(ax, item)
                    ax.grid(axis="y", alpha=.17)
                    ax.set_xlim(start - .5, end + .5)
                    heading = ("Condition means", "Condition contrast")[j]
                    ax.set_title(f"{chr(65 + i * 2 + j)}  {state.title()} · {heading}",
                                 loc="left", fontweight="bold")
                for system, color in zip(systems, colors):
                    curve = abs_rows.loc[abs_rows.system.eq(system)].set_index("sequence_position")
                    if replicas is not None:
                        traces = replicas.loc[replicas.chain.eq(chain) & replicas.system.eq(system)
                                              & replicas.profile.eq(profile)]
                        for _, replica in traces.groupby("replicate", sort=True):
                            values = replica.set_index("sequence_position").display_value.reindex(grid)
                            left.plot(grid, values, color=color, alpha=.28, lw=.8)
                    left.plot(grid, curve.display_mean.reindex(grid), color=color, lw=2.2)
                left.set(ylim=(-.03, 1.03), ylabel="Occupancy")
                right.axhline(0, color=GREY, lw=.8, ls="--")
                draw_profile_intervals(right, grid, q, codes=codes)
                right.plot(grid, q.effect, color="#657982", lw=.8)
                draw_profile_evidence(right, grid, q, colors)
                for row in regions.loc[regions.chain.eq(chain) & regions.profile.eq(profile)
                                       & regions.start.le(end) & regions.end.ge(start)].itertuples():
                    right.axvspan(max(start, row.start) - .5, min(end, row.end) + .5,
                                  color=colors[0] if row.direction < 0 else colors[1], alpha=.075, zorder=0)
                    right.text((max(start, row.start) + min(end, row.end)) / 2, bound * .94,
                               f"{row.start}–{row.end}", ha="center", va="top", fontsize=10)
                right.set(ylim=(-bound, bound), ylabel="Δ occupancy")
            for ax in axes[-1]:
                ax.set_xlabel("Sequence position")
            _heading(fig, f"Secondary-structure occupancy | Chain {chain}",
                     f"Condition means and condition contrast · {_direction(labels)}", .91)
            handles = [Line2D([], [], color=color, label=label) for color, label in zip(colors, labels)]
            handles += [Patch(facecolor=GREY, alpha=.27, label=_ci_label(comparisons)),
                        _marker("CI unavailable", open_marker=True), _marker("Negative, CI excludes 0", colors[0], "v"),
                        _marker("Positive, CI excludes 0", colors[1], "^"), *_adjusted_legend(comparisons),
                        *legend.values()]
            if replicas is not None:
                handles.append(Line2D([], [], color="black", alpha=.28, lw=.8, label="Replica profiles"))
            fig.legend(handles=handles, ncol=3, loc="upper center", bbox_to_anchor=(.5, .875), frameon=False)
            if len(codes) > 1:
                fig.text(.5, .015, _ci_key(codes), ha="center", fontsize=10, wrap=True)
            fig.subplots_adjust(top=.71 - .033 * ((len(handles) - 1) // 3 - 1),
                                bottom=.10, left=.09, right=.98, hspace=.60, wspace=.28)
            yield chain_index, page, fig


def _matrix(ax, rows, species_rows, species_cols, field, cmap, norm, order, show_labels, codes=None, symmetric=True):
    indexed = rows.set_index(["species_a", "species_b"])
    values = indexed[field].unstack().reindex(index=species_rows, columns=species_cols).to_numpy(float)
    ax.imshow(np.ma.masked_invalid(values), cmap=cmap, norm=norm)
    for i, j in np.ndindex(values.shape):
        a, b = species_rows[i], species_cols[j]
        if symmetric and order[a] < order[b]:
            ax.add_patch(Rectangle((j - .5, i - .5), 1, 1, facecolor="white", edgecolor="none"))
        elif not np.isfinite(values[i, j]):
            ax.add_patch(Rectangle((j - .5, i - .5), 1, 1, facecolor=MISSING,
                                   edgecolor="#b4c0c5", hatch="///", lw=.2))
        elif field == "effect":
            status = indexed.at[(a, b), "evidence_status"]
            if status in ("positive", "negative"):
                ax.scatter(j, i, c="black", s=24, edgecolors="white", lw=.4)
            elif status == "no_ci":
                ax.scatter(j, i, facecolors="none", edgecolors="black", s=29, lw=.9)
            if codes and len(codes) > 1 and status in ("positive", "negative", "includes_zero"):
                method = indexed.at[(a, b), "ci_method"] if "ci_method" in indexed else None
                method = method if isinstance(method, str) else "method not saved"
                code = codes[(indexed.at[(a, b), "ci_level"], method)]
                ax.text(j + .28, i - .28, code, ha="center", va="center", fontsize=8)
            if indexed.at[(a, b), "adjusted"]:
                ax.scatter(j, i, marker="D", facecolors="none", edgecolors="black", s=47, lw=.9)
    ax.set_xticks(range(len(species_cols)), species_cols, rotation=45, ha="right")
    ax.set_yticks(range(len(species_rows)), species_rows if show_labels else [""] * len(species_rows))
    ax.tick_params(length=0)
    ax.spines[:].set_visible(False)


def _tiles(species, species_order, *, symmetric=True):
    order = list(dict.fromkeys([s for s in species_order if s in species] + sorted(species)))
    blocks = [order[start:start + 10] for start in range(0, len(order), 10)]
    return [(rows, cols) for r, rows in enumerate(blocks) for cols in (blocks[:r + 1] if symmetric else blocks)], {
        species: index for index, species in enumerate(order)
    }


def lipid_pages(means, comparisons, systems, labels, colors, species_order, *, absolute_norm=None,
                metric="enrichment", level="species"):
    metric_labels = {"enrichment": "Enrichment", "neighbors_per_molecule": "Neighbors per molecule",
                     "pair_count_undirected": "Unique molecular pairs"}
    quantity = metric_labels[metric]
    symmetric = metric != "neighbors_per_molecule"
    species = set(means.species_a) | set(means.species_b) | set(comparisons.species_a) | set(comparisons.species_b)
    if not species:
        raise ValueError("No saved lipid-contact enrichment matrix for selected conditions")
    tiles, order = _tiles(species, species_order, symmetric=symmetric)
    leaflets = sorted(set(means.leaflet) | set(comparisons.leaflet), key=lambda leaf: (leaf != "upper", leaf))
    cmaps = [LinearSegmentedColormap.from_list("condition", ["white", color]) for color in colors]
    cmaps.append(LinearSegmentedColormap.from_list("contrast", [colors[0], "#faf9f7", colors[1]]))
    cmaps = [cmap.with_extremes(bad=MISSING) for cmap in cmaps]
    maximum = means["mean"].replace([np.inf, -np.inf], np.nan).max()
    absolute = absolute_norm if absolute_norm is not None else (
        enrichment_norm(means) if metric == "enrichment" else Normalize(0, maximum if maximum > 0 else 1))
    bound = _bound(comparisons, ["effect"], .01) / 1.08
    norms = [absolute, absolute, Normalize(-bound, bound)]
    codes = _ci_codes(comparisons)
    page = 0
    for offset in range(0, len(leaflets), 2):
        for rows, cols in tiles:
            page += 1
            fig, axes = plt.subplots(2, 3, figsize=(12.5, 8.7))
            for i, panel in enumerate(axes):
                if offset + i >= len(leaflets):
                    for ax in panel:
                        ax.set_visible(False)
                    continue
                leaf = leaflets[offset + i]
                for j, ax in enumerate(panel):
                    if j < 2:
                        data = means.loc[means.leaflet.eq(leaf) & means.system.eq(systems[j])]
                        field = "mean"
                    else:
                        data = comparisons.loc[comparisons.leaflet.eq(leaf)]
                        field = "effect"
                    _matrix(ax, data, rows, cols, field, cmaps[j], norms[j],
                            order, j == 0, codes=codes if j == 2 else None, symmetric=symmetric)
                    if not symmetric:
                        ax.set_xlabel("Neighbor")
                    if i == 0:
                        title = f"Condition means ·\n{labels[j]}" if j < 2 else "Condition contrast"
                        ax.set_title(title, fontweight="bold", pad=10)
                    if j == 0:
                        ax.set_ylabel(f"{leaf.title()} leaflet" + ("" if symmetric else " · Reference"), fontweight="bold")
            _heading(fig, "Lipid-contact enrichment atlas" if metric == "enrichment" and level == "species"
                     else f"Lipid contacts · {quantity} ({level})",
                     f"Condition means and condition contrast · {_direction(labels)}", .92)
            fig.subplots_adjust(top=.83, bottom=.24, left=.10, right=.98, hspace=.40, wspace=.10)
            for j, left in enumerate((.12, .415, .71)):
                cax = fig.add_axes([left, .125, .23, .018])
                label = (quantity + (" (random mixing = 1)" if metric == "enrichment" else "")
                         if j < 2 else f"{quantity} contrast")
                cb = fig.colorbar(plt.cm.ScalarMappable(norm=norms[j], cmap=cmaps[j]),
                                  cax=cax, orientation="horizontal", label=label)
                if j < 2 and metric == "enrichment":
                    cb.ax.axvline(1, color="black", ls="--", lw=1.1)
            handles = [Patch(facecolor=MISSING, edgecolor="#b4c0c5", hatch="///", label="Unavailable")]
            if comparisons.evidence_status.isin(["positive", "negative"]).any():
                handles.append(_marker(_ci_label(comparisons) + " excludes 0"))
            if comparisons.evidence_status.eq("no_ci").any():
                handles.append(_marker("CI unavailable", open_marker=True))
            handles.extend(_adjusted_legend(comparisons))
            fig.legend(handles=handles, ncol=3, loc="lower center", bbox_to_anchor=(.5, .028), frameon=False)
            if len(codes) > 1:
                fig.text(.5, .075, _ci_key(codes), ha="center", fontsize=10, wrap=True)
            stem = ("lipid_enrichment_atlas" if metric == "enrichment" and level == "species"
                    else f"lipid_contacts.{'enrichment_atlas' if metric == 'enrichment' else 'neighbor_count_atlas'}__{level}__{metric}")
            yield f"{stem}_{page:02d}", fig


def replica_angle_pages(table, systems, labels, colors):
    """Show saved replica mean angles and within-frame SD as separate panels."""
    for statistic in ("mean", "sd"):
        rows = table.loc[table.metric.str.endswith(f"_{statistic}_deg")]
        identities = rows.label.drop_duplicates().tolist()
        values = rows["mean"].dropna()
        for page, start in enumerate(range(0, len(identities), 8), 1):
            visible = identities[start:start + 8]
            fig, ax = plt.subplots(figsize=(10, 4.25))
            for system, label, color in zip(systems, labels, colors):
                points = rows.loc[rows.label.isin(visible) & rows.system.eq(system)]
                ax.scatter(points["mean"], points.label.map(visible.index), label=label,
                           color=color, alpha=.7)
            ax.set_yticks(range(len(visible)), visible)
            ax.set_ylim(len(visible) - .5, -.5)
            if len(values):
                margin = max(.1, (values.max() - values.min()) * .05)
                ax.set_xlim(values.min() - margin, values.max() + margin)
            ax.set_xlabel("Angle (°)" if statistic == "mean" else "Within-frame angle SD (°)")
            ax.legend(loc="upper center", bbox_to_anchor=(.5, -.17), ncol=2, frameon=False)
            ax.grid(axis="x", alpha=.19)
            _heading(fig, "Local bilayer-normal orientation", "Replica distributions · saved replica means", .87)
            fig.subplots_adjust(top=.76, bottom=.27, left=.22, right=.97)
            yield f"bilayer_normal_replicas_{statistic}_{page:02d}", fig


def enrichment_norm(*tables):
    """Shared absolute enrichment scale for compatible condition and replica views."""
    return Normalize(0, max([2.] + [float(table["mean"].max()) for table in tables if not table.empty]))


def replica_lipid_pages(table, systems, labels, colors, species_order, *, absolute_norm=None):
    """Show saved replica enrichment with fixed compatible scales across pages."""
    tiles, order = _tiles(set(table.species_a), species_order)
    norm = absolute_norm if absolute_norm is not None else enrichment_norm(table)
    page = 0
    for system, label, color in zip(systems, labels, colors):
        cmap = LinearSegmentedColormap.from_list("replica", ["white", color]).with_extremes(bad=MISSING)
        for (replica, leaflet), panel in table.loc[table.system.eq(system)].groupby(["replicate", "leaflet"]):
            for rows, cols in tiles:
                page += 1
                fig, ax = plt.subplots(figsize=(8, 6.5))
                _matrix(ax, panel, rows, cols, "mean", cmap, norm, order, True)
                _heading(fig, "Lipid-contact enrichment",
                         f"Replica distributions · {label} · {replica} · {leaflet}", .91)
                fig.subplots_adjust(left=.18, right=.83, top=.83, bottom=.2)
                bar = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap), ax=ax,
                                   label="Enrichment (random mixing = 1)")
                bar.ax.axhline(1, color="black", ls="--", lw=1.1)
                fig.legend(handles=[Patch(facecolor=MISSING, edgecolor="#b4c0c5", hatch="///",
                                          label="Unavailable")], loc="lower center", frameon=False)
                yield f"lipid_enrichment_replicas_{page:02d}", fig
