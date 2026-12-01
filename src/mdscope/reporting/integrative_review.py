"""Saved integrative effect matrices and sampling diagnostics."""

import json

import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.patches import Rectangle
import numpy as np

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


def qc_pages(rows, systems, labels, colors):
    """Show saved sampling diagnostics per metric without calculating convergence."""
    columns = [column for column in ("n_frames", "effective_sample_size", "block_length_frames",
                                      "duration_ps", "n_blocks", "n_replicates_observed") if column in rows]
    if not columns:
        raise ValueError("No saved numeric sampling diagnostics")
    for start in range(0, len(columns), 4):
        selected = columns[start:start + 4]
        fig, axes = plt.subplots(2, 2, figsize=(11, 7), layout="constrained")
        fig.get_layout_engine().set(rect=(0, .06, 1, .94))
        for ax, column in zip(axes.flat, selected):
            for system, color, label in zip(systems, colors, labels):
                curve = rows.loc[rows.system.eq(system)]
                ax.scatter(np.arange(len(curve)), curve[column], color=color, label=label, s=15, alpha=.7)
            ax.set_title(column.replace("_", " "), loc="left", fontweight="bold")
            ax.set_xlabel("Saved measurement row")
            ax.grid(axis="y", alpha=.2)
        for ax in list(axes.flat)[len(selected):]:
            ax.set_visible(False)
        axes.flat[0].legend(frameon=False)
        fig.suptitle("Quality control · Replica sampling", fontweight="bold")
        yield f"quality_control.replica_sampling__page-{start // 4 + 1}", fig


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
