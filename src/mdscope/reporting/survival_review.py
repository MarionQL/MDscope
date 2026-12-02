"""Censoring-aware saved contact survival curves."""

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

from . import prototype_data as data
from . import prototype_draw as draw
from . import prototype_review
from .replica_products import read_replica, replica_paths, replica_source


def survival_pages(rows, systems, labels, colors):
    keys = ["system", "replicate", "solvent", "target_id"]
    groups = list(rows.groupby(keys, sort=True, dropna=False))
    for start in range(0, len(groups), 6):
        fig, axes = plt.subplots(3, 2, figsize=(11, 8), layout="constrained")
        fig.get_layout_engine().set(rect=(0, .06, 1, .94))
        for ax, (identity, curve) in zip(axes.flat, groups[start:start + 6]):
            curve = curve.sort_values("duration_ps")
            ax.step(curve.duration_ps, curve.survival_probability, where="post",
                    color=colors[systems.index(identity[0])], lw=1.4)
            ax.set_title(" · ".join(map(str, identity)), fontsize=10, loc="left")
            ax.set(xlabel="Observed contact duration (ps)", ylabel="Survival probability", ylim=(0, 1.03))
        for ax in list(axes.flat)[len(groups[start:start + 6]):]:
            ax.set_visible(False)
        fig.suptitle("Contact survival · Saved censored estimates", fontweight="bold")
        yield f"solvation.residence_survival__page-{start // 6 + 1}", fig


def publish_survival_review(cfg, statistics, destination, systems, *, synthetic=False):
    systems, labels, colors, products, manifest = prototype_review.review_inputs(
        cfg, statistics, systems, synthetic=synthetic, families=())
    tables = []
    for system, replica, path in replica_paths(products, manifest, systems):
        source = path / "extensions/solvation/survival.parquet"
        if replica_source(products, source):
            table = read_replica(products, source)
            if "duration_ps" not in table and "time_ps" in table:
                table = table.rename(columns={"time_ps": "duration_ps"})
            if not {"solvent", "target_id", "duration_ps", "survival_probability"} <= set(table):
                raise ValueError("Saved survival identity is incomplete")
            tables.append(table.assign(system=system, replicate=replica))
    if not tables:
        raise ValueError("No saved survival estimates")
    rows = pd.concat(tables, ignore_index=True)
    if (rows.survival_probability.dropna().between(0, 1).eq(False).any()
            or rows.duration_ps.dropna().lt(0).any()
            or rows.duration_ps.notna().eq(False).any()):
        raise ValueError("Invalid saved survival estimate")
    keys = ["system", "replicate", "solvent", "target_id"]
    for identity, curve in rows.groupby(keys, sort=False, dropna=False):
        valid = curve.loc[curve.survival_probability.notna()].sort_values("duration_ps")
        if (valid.duration_ps.duplicated().any()
                or valid.survival_probability.diff().dropna().gt(1e-10).any()):
            raise ValueError(f"Nonmonotonic or duplicate saved survival estimate: {identity}")
    return prototype_review.publish_pages(destination, products, {"survival_values": rows},
        [survival_pages(rows, systems, labels, colors)], {
            "systems": systems, "labels": labels, "colors": colors, "synthetic": synthetic,
        }, manifest.state, code=(__file__, data.__file__, draw.__file__, prototype_review.__file__))


def solvation_count_pages(rows, systems, labels, colors):
    """Plot observed solvent counts with independent replica/time identity."""
    labels_by_target = ["solvent", "target_class", "site_class"]
    groups = list(rows.groupby(labels_by_target, sort=True, dropna=False))
    for offset in range(0, len(groups), 4):
        chosen = groups[offset:offset + 4]
        fig, axes = plt.subplots(len(chosen), 1,
                                 figsize=(11, 2.45 * len(chosen) + 1.2),
                                 layout="constrained", squeeze=False)
        fig.get_layout_engine().set(rect=(0, .12, 1, .88))
        for ax, (identity, cohort) in zip(axes.flat, chosen):
            for system, color in zip(systems, colors):
                for replica, curve in cohort.loc[cohort.system.eq(system)].groupby(
                        "replicate", sort=True):
                    curve = curve.sort_values("time_ps")
                    ax.plot(curve.time_ps / 1000., curve.mean_n_solvent, color=color,
                            alpha=.65, lw=1.)
            ax.set_title(" · ".join(map(str, identity)), fontweight="bold", loc="left")
            ax.set(xlabel="Simulation time (ns)", ylabel="Mean solvent count",
                   ylim=(0, None))
            ax.grid(axis="y", alpha=.17)
        fig.suptitle("Solvation · Water and ion count time series\n"
                     "Saved independent replica traces · descriptive, no frame-level CI",
                     fontweight="bold")
        fig.legend(handles=[Line2D([], [], color=color, label=label)
                            for color, label in zip(colors, labels)],
                   frameon=False, ncol=len(systems), loc="lower center",
                   bbox_to_anchor=(.5, .02))
        yield f"solvation.count_traces__page-{offset // 4 + 1}", fig


def publish_solvation_traces(cfg, statistics, destination, systems, *, synthetic=False):
    systems, labels, colors, products, manifest = prototype_review.review_inputs(
        cfg, statistics, systems, synthetic=synthetic, families=())
    tables = []
    for system, replicate, folder in replica_paths(products, manifest, systems):
        source = folder / "extensions/solvation/species_timeseries.parquet"
        if not replica_source(products, source):
            continue
        table = read_replica(products, source)
        required = {"time_ps", "solvent", "target_class", "site_class", "mean_n_solvent"}
        if not required <= set(table):
            raise ValueError("Saved solvent-count trace identity incomplete")
        table = table.copy().assign(system=system, replicate=replicate)
        if table.duplicated(["time_ps", "solvent", "target_class", "site_class"]).any():
            raise ValueError("Duplicate saved solvent-count frame identity")
        if (not np.isfinite(table.time_ps).all()
                or table.mean_n_solvent.dropna().lt(0).any()
                or np.isinf(table.mean_n_solvent.to_numpy(float)).any()):
            raise ValueError("Invalid saved solvent-count physical value")
        tables.append(table)
    if not tables:
        raise ValueError("No saved solvent-count time series")
    rows = pd.concat(tables, ignore_index=True)
    return prototype_review.publish_pages(destination, products,
        {"solvation_replica_count_traces": rows},
        [solvation_count_pages(rows, systems, labels, colors)], {
            "systems": systems, "labels": labels, "colors": colors,
            "synthetic": synthetic, "figure_id": "solvation.count_traces",
            "uncertainty": "descriptive time series; no inferred frame independence",
        }, manifest.state, code=(__file__, draw.__file__, prototype_review.__file__))
