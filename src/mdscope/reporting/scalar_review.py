"""Saved scalar effects and replica distributions for registry-owned measurements."""

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

from ..registry import statistical_variable_owner
from . import prototype_data as data
from . import prototype_draw as draw
from . import prototype_review


def prepare_scalars(cfg, products, systems, owner, *, bridges=False):
    """Select exact metric and group identities using canonical producer ownership."""
    rep = products.read("time_series/replicate_statistics.parquet")
    raw = products.read("time_series/system_comparisons.parquet", optional=True)
    keys = ["metric", "group"]
    rep["group"] = rep.group.astype("string")
    if not raw.empty:
        raw["group"] = raw.group.astype("string")
    identities = pd.concat([table[keys] for table in (rep, raw) if not table.empty]).drop_duplicates()
    owned = []
    for metric, group in identities.itertuples(index=False, name=None):
        analysis, unit = statistical_variable_owner(cfg, "time_series", {
            "metric": metric, "group": group if pd.notna(group) else None,
        })
        bridge_group = isinstance(group, str) and group.startswith("solvation_bridges/")
        if owner == "solvation" and bridge_group != bridges:
            continue
        qc = metric in {"bilayer_normal_valid_fraction", "bilayer_normal_leaflet_changes"}
        if analysis == owner and (owner != "bilayer_normal" or qc):
            owned.append((metric, group, unit))
    if not owned:
        raise ValueError(f"No saved scalar identities for {owner}")
    index = pd.DataFrame(owned, columns=[*keys, "units"])
    index["group"] = index.group.astype("string")
    replica = rep.loc[rep.system.isin(systems)].merge(index, on=keys, validate="many_to_one")
    differences = raw
    if not raw.empty:
        rows = raw.merge(index, on=keys, validate="many_to_one")
        differences = data.contrast(rows, systems, keys, "mean_")
        differences = data.attach_adjusted(differences,
            products.read(f"evidence/families/{owner}.parquet", optional=True), keys, "mean")
    if replica.duplicated(["system", "replicate", *keys]).any():
        raise ValueError(f"Duplicate replica scalar identity for {owner}")
    return replica, differences, index


def _slice(table, metric, group):
    groups = table.group.isna() if pd.isna(group) else table.group.eq(group)
    return table.loc[table.metric.eq(metric) & groups]


def scalar_pages(replica, differences, identities, systems, labels, colors, figure_id):
    """Show one estimand per row and independent native scales for unrelated units."""
    ordered = identities.sort_values(["metric", "group"], na_position="first")
    for offset in range(0, len(ordered), 3):
        batch = ordered.iloc[offset:offset + 3]
        fig, axes = plt.subplots(len(batch), 2, figsize=(11, 2.1 * len(batch) + 1.1),
                                 layout="constrained", squeeze=False)
        fig.get_layout_engine().set(rect=(0, .15 if len(batch) == 1 else .095, 1, .85 if len(batch) == 1 else .905))
        for (left, right), (metric, group, unit) in zip(axes, batch.itertuples(index=False, name=None)):
            visible = _slice(replica, metric, group)
            for index, (system, color) in enumerate(zip(systems, colors)):
                sample = visible.loc[visible.system.eq(system)].sort_values("replicate")
                finite = sample["mean"].replace([np.inf, -np.inf], np.nan).dropna()
                offsets = np.linspace(-.12, .12, len(finite)) if len(finite) > 1 else np.zeros(len(finite))
                left.scatter(finite, index + offsets, color=color, s=23)
            left.set_yticks(range(len(labels)), labels)
            left.set_ylim(-.5, 1.5)
            metric_label = {"rmsd_A": "RMSD", "radius_of_gyration_A": "Radius of gyration",
                            "membrane_thickness_A": "Membrane thickness",
                            "area_per_lipid_A2": "Area per lipid",
                            "area_per_lipid_upper_A2": "Upper leaflet area per lipid",
                            "area_per_lipid_lower_A2": "Lower leaflet area per lipid"}.get(metric, metric)
            display_unit = {"angstrom": "Å", "angstrom^2": "Å²"}.get(unit, unit)
            label = metric_label if pd.isna(group) else f"{metric_label} · {group}"
            left.set_title(label, loc="left", fontweight="bold", wrap=True)
            left.set_xlabel(display_unit)
            right.axvline(0, ls="--", color=draw.GREY, lw=.8)
            match = _slice(differences, metric, group) if not differences.empty else differences
            if not match.empty:
                row = match.iloc[0]
                if np.isfinite(row.effect):
                    if row.evidence_status == "no_ci":
                        right.scatter(row.effect, 0, edgecolors="black", facecolors="white", zorder=3)
                    else:
                        shade = dict(negative=colors[0], positive=colors[1]).get(row.evidence_status, draw.GREY)
                        right.hlines(0, row.low, row.high, color=shade, lw=2)
                        marker = dict(negative="v", positive="^").get(row.evidence_status, "o")
                        right.scatter(row.effect, 0, color=shade, marker=marker, zorder=3)
                    if row.adjusted:
                        right.scatter(row.effect, 0, facecolors="none", edgecolors="black", marker="D", zorder=4)
                if row.evidence_status != "missing":
                    right.set_title(draw._ci_label(match), fontsize=10, loc="right")
            if match.empty or match.iloc[0].evidence_status == "missing":
                right.set_xticks([])
            right.set_yticks([])
            right.set_ylim(-.5, .5)
            right.set_xlabel(f"Δ {display_unit}")
        title = {"rmsd": "RMSD", "radius_of_gyration": "Radius of gyration",
                 "membrane": "Membrane diffusion" if figure_id == "membrane.diffusion" else "Membrane geometry"}.get(figure_id.split(".", 1)[0], figure_id.split(".", 1)[0].replace("_", " ").title())
        fig.suptitle(f"{title}\n"
                     f"Replica distributions | Condition contrast · {draw._direction(labels)}",
                     fontweight="bold")
        fig.legend(handles=[draw._marker("CI unavailable", open_marker=True),
                            Line2D([], [], ls="none", label="Blank contrast: estimate unavailable"),
                            draw._marker("Adjusted finding", marker="D", open_marker=True)],
                   loc="lower center", bbox_to_anchor=(.5, .023), ncol=3, frameon=False)
        yield f"{figure_id}__page-{offset // 3 + 1}", fig


def publish_scalar_review(cfg, statistics, destination, systems, *, figure_id, synthetic=False):
    """Render saved scalar effects without recomputing condition or replica statistics."""
    systems, labels, colors, products, manifest = prototype_review.review_inputs(
        cfg, statistics, systems, synthetic=synthetic, families=("time_series",))
    owner = figure_id.split(".", 1)[0]
    replica, differences, identities = prepare_scalars(cfg, products, systems, owner, bridges=figure_id == "solvation.bridges")
    pages = scalar_pages(replica, differences, identities, systems, labels, colors, figure_id)
    return prototype_review.publish_pages(destination, products, {
        "replica_values": replica, "contrast_values": differences, "scalar_identities": identities,
    }, [pages], {"systems": systems, "labels": labels, "colors": colors,
                "synthetic": synthetic, "figure_id": figure_id}, manifest.state,
        code=(__file__, data.__file__, draw.__file__, prototype_review.__file__))
