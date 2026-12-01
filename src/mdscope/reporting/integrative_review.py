"""Saved integrative effect matrices and sampling diagnostics."""

import json

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.patches import Rectangle
import numpy as np
import pandas as pd

from . import prototype_data as data
from . import prototype_draw as draw
from . import prototype_review


def response_pages(rows, systems, labels, colors):
    """Retain raw effects in exports and show saved standardized effects without clipping."""
    finite = rows.display_standardized_effect.dropna()
    bound = max(.01, finite.abs().max()) if len(finite) else 1.
    cmap = LinearSegmentedColormap.from_list("contrast", [colors[0], "white", colors[1]]).with_extremes(bad=draw.MISSING)
    for chain, frame in rows.groupby("chain", sort=True):
        profiles = sorted(frame.profile.unique())
        positions = sorted(frame.resid.unique())
        page = 0
        for r in range(0, len(profiles), 10):
            for c in range(0, len(positions), 35):
                page += 1
                row_names, columns = profiles[r:r + 10], positions[c:c + 35]
                values = frame.pivot(index="profile", columns="resid", values="display_standardized_effect").reindex(
                    index=row_names, columns=columns)
                adjusted = frame.pivot(index="profile", columns="resid", values="adjusted").reindex(
                    index=row_names, columns=columns).fillna(False).to_numpy(bool)
                support = frame.pivot(index="profile", columns="resid", values="ci_excludes_zero").reindex(
                    index=row_names, columns=columns).fillna(False).to_numpy(bool)
                fig, ax = plt.subplots(figsize=(11, 6.8), layout="constrained")
                fig.get_layout_engine().set(rect=(0, .07, 1, .93))
                matrix = values.to_numpy(float)
                im = ax.imshow(np.ma.masked_invalid(matrix), cmap=cmap, norm=Normalize(-bound, bound), aspect="auto")
                for i, j in np.ndindex(matrix.shape):
                    if not np.isfinite(matrix[i, j]):
                        ax.add_patch(Rectangle((j - .5, i - .5), 1, 1, facecolor=draw.MISSING,
                                               hatch="///", edgecolor=draw.GREY, lw=.2))
                    else:
                        if support[i, j]:
                            ax.scatter(j, i, color="black", s=15)
                        if adjusted[i, j]:
                            ax.scatter(j, i, marker="D", facecolors="none", edgecolors="black", s=42)
                for region_id in frame.region_id.dropna().unique():
                    members = frame.loc[frame.region_id.eq(region_id), "resid"]
                    present = [j for j, column in enumerate(columns) if column in set(members)]
                    if present:
                        ax.add_patch(Rectangle((min(present) - .5, -.5), len(present), len(row_names),
                                               fill=False, edgecolor="black", lw=1.1))
                ax.set_xticks(range(len(columns)), columns, rotation=45, ha="right")
                ax.set_yticks(range(len(row_names)), row_names)
                ax.set(xlabel="Saved residue number", ylabel="Observable")
                fig.colorbar(im, ax=ax, orientation="horizontal", label="Saved standardized effect")
                fig.suptitle(f"Multimetric residue response · {chain}\n{draw._direction(labels)}",
                             fontweight="bold")
                fig.text(.5, .025, "Dot: saved pointwise CI excludes 0 · Diamond: adjusted finding · Outline: exploratory region",
                         ha="center", fontsize=10)
                yield f"integrative.residue_response__chain-{chain}__page-{page}", fig


def publish_response_review(cfg, statistics, destination, systems, *, synthetic=False):
    systems, labels, colors, products, manifest = prototype_review.review_inputs(
        cfg, statistics, systems, synthetic=synthetic, families=("profiles",))
    rows = products.read("profiles/residue_response_matrix.parquet")
    direct = rows.system_1.eq(systems[0]) & rows.system_2.eq(systems[1])
    reverse = rows.system_1.eq(systems[1]) & rows.system_2.eq(systems[0])
    rows = rows.loc[direct | reverse].copy()
    if rows.empty or rows.duplicated(["chain", "profile", "resid"]).any():
        raise ValueError("Missing or ambiguous saved residue response matrix")
    rows["display_standardized_effect"] = rows.standardized_effect.where(rows.system_1.eq(systems[0]),
                                                                          -rows.standardized_effect)
    evidence = products.read("evidence/findings.parquet", optional=True)
    patterns = products.read("evidence/patterns.parquet", optional=True)
    rows["adjusted"] = False
    if not evidence.empty:
        flags = evidence.loc[evidence.record_type.eq("contrast") & evidence.estimator.eq("saved")
                             & evidence.family.eq("profiles") & evidence.adjusted_supported.eq(True)].copy()
        flags["position_label"] = flags.observable.map(json.loads).map(lambda identity: identity.get("position_label"))
        flags = flags.loc[flags.system_1.isin(systems) & flags.system_2.isin(systems)]
        supported = set(zip(flags.metric, flags.position_label))
        rows["adjusted"] = [(profile, position) in supported for profile, position in zip(rows.profile, rows.position_label)]
    regions = products.read("profiles/residue_response_regions.parquet", optional=True)
    return prototype_review.publish_pages(destination, products, {"response_values": rows, "regions": regions, "findings": evidence, "patterns": patterns},
        [response_pages(rows, systems, labels, colors)], {
            "systems": systems, "labels": labels, "colors": colors, "synthetic": synthetic,
        }, manifest.state, code=(__file__, data.__file__, draw.__file__, prototype_review.__file__))


def qc_pages(rows, systems, labels, colors, *, figure_id="quality_control.replica_sampling"):
    """Compare the same saved measurement/replica identities across conditions.

    Never use input row positions as scientific x coordinates: row orders
    can differ between conditions and overlap when measurements agree.
    """
    columns = [column for column in (
        "n_frames", "effective_sample_size", "block_length_frames",
        "duration_ps", "n_blocks", "n_replicates_observed") if column in rows]
    if not columns:
        raise ValueError("No saved numeric sampling diagnostics")
    identity = [column for column in ("metric", "group", "replicate") if column in rows]
    if not identity:
        raise ValueError("Sampling diagnostics lack named measurement or replica identities")
    frame = rows.loc[rows.system.isin(systems)].copy()
    def key(row):
        return tuple("" if pd.isna(value) else str(value) for value in row)
    frame["_identity"] = [key(row) for row in frame[identity].itertuples(index=False, name=None)]
    if frame.duplicated(["system", "_identity"]).any():
        raise ValueError("Duplicate saved sampling diagnostic identity")
    identities = sorted(set(frame["_identity"]))
    for start in range(0, len(identities), 12):
        batch = identities[start:start + 12]
        for cstart in range(0, len(columns), 3):
            metrics = columns[cstart:cstart + 3]
            fig, axes = plt.subplots(1, len(metrics),
                                     figsize=(max(6, len(metrics) * 4.5),
                                              max(3.5, 2.5 + .37 * len(batch))),
                                     sharey=True, squeeze=False, layout="constrained")
            fig.get_layout_engine().set(rect=(0, .09, 1, .91))
            ypos = np.arange(len(batch))
            for ax, column in zip(axes.flat, metrics):
                for index, (system, color) in enumerate(zip(systems, colors)):
                    selected = frame.loc[frame.system.eq(system)].set_index("_identity")
                    values = selected[column].reindex(batch)
                    ax.scatter(values.to_numpy(float), ypos + (.12 if index else -.12),
                               color=color, label=labels[index], s=32)
                ax.set_title(column.replace("_", " ").title(), loc="left", fontweight="bold")
                ax.set_xlabel("Time (ps)" if column == "duration_ps" else "Count")
                ax.grid(axis="x", alpha=.2)
                ax.set_yticks(ypos, [" · ".join(value for value in row if value) for row in batch])
                ax.set_ylim(len(batch) - .5, -.5)
            fig.suptitle("Quality control · Replica sampling", fontweight="bold")
            fig.legend(handles=[Line2D([], [], marker="o", ls="none", color=color, label=label)
                                for color, label in zip(colors, labels)],
                       frameon=False, ncol=len(labels), loc="lower center", bbox_to_anchor=(.5, .02))
            yield f"{figure_id}__page-{start // 12 + 1}_{cstart // 3 + 1}", fig


def publish_qc_review(cfg, statistics, destination, systems, *, synthetic=False):
    systems, labels, colors, products, manifest = prototype_review.review_inputs(
        cfg, statistics, systems, synthetic=synthetic, families=())
    rows = products.read("time_series/replicate_statistics.parquet")
    rows = rows.loc[rows.system.isin(systems)]
    coverage = products.read("coverage/contrast_coverage.parquet", optional=True)
    if rows.empty:
        raise ValueError("No saved replica sampling diagnostics")
    return prototype_review.publish_pages(destination, products, {"sampling_values": rows, "measurement_coverage": coverage},
        [qc_pages(rows, systems, labels, colors)], {
            "systems": systems, "labels": labels, "colors": colors, "synthetic": synthetic,
        }, manifest.state, code=(__file__, data.__file__, draw.__file__, prototype_review.__file__))
