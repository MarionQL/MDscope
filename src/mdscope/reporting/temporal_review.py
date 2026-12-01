"""Optional saved RMSD/radius time traces; never infer from pooled MD frames."""

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

from ..registry import statistical_variable_owner
from . import prototype_draw as draw
from . import prototype_review
from .replica_products import read_replica, replica_paths, replica_source


def prepare_temporal(cfg, products, manifest, systems, owner):
    """Admit only producer-owned columns at their saved replica time grids."""
    tables = []
    sources = ["summary/timeseries.parquet", "summary/group_timeseries.parquet"]
    if owner in {"bilayer_normal", "lipid_contacts", "molecular_distributions"}:
        sources.append(f"extensions/{owner}/timeseries.parquet")
    for system, replicate, folder in replica_paths(products, manifest, systems):
        for source_name in sources:
            source = folder / source_name
            if not replica_source(products, source):
                continue
            source_rows = read_replica(products, source)
            if "time_ps" not in source_rows:
                raise ValueError(f"Saved replica trace lacks physical time: {source}")
            times = pd.to_numeric(source_rows.time_ps, errors="coerce")
            if not np.isfinite(times).all():
                raise ValueError(f"Nonfinite saved replica time: {source}")
            groups = source_rows.groupby("group", sort=True, dropna=False) if "group" in source_rows else [(None, source_rows)]
            for group, frame in groups:
                named_group = None if pd.isna(group) else str(group)
                if frame.time_ps.duplicated().any() or not frame.time_ps.is_monotonic_increasing:
                    raise ValueError(f"Duplicate or nonmonotonic saved replica time: {source}")
                for metric in frame.columns.difference(["time_ps", "group", "source_path", "source_row"]):
                    analysis, unit = statistical_variable_owner(
                        cfg, "time_series", {"metric": metric, "group": named_group})
                    if analysis != owner:
                        continue
                    values = pd.to_numeric(frame[metric], errors="coerce")
                    if np.isinf(values.to_numpy(float)).any():
                        raise ValueError(f"Infinite saved temporal values: {source} / {metric}")
                    tables.append(pd.DataFrame({
                        "system": system, "replicate": replicate, "metric": metric,
                        "group": named_group, "time_ps": frame.time_ps.to_numpy(float),
                        "value": values.to_numpy(float), "units": unit,
                        "source_path": str(source_name),
                    }))
    if not tables:
        raise ValueError(f"No saved descriptive {owner} temporal traces")
    values = pd.concat(tables, ignore_index=True)
    identity = ["system", "replicate", "metric", "group", "time_ps"]
    if values.duplicated(identity).any():
        raise ValueError("Ambiguous saved temporal identity across source tables")
    return values


def temporal_pages(rows, systems, labels, colors, figure_id):
    """Consolidate raw replica time curves and descriptive frame distributions."""
    measurements = list(rows.groupby(["metric", "group", "units"], sort=True, dropna=False))
    for offset in range(0, len(measurements), 3):
        batch = measurements[offset:offset + 3]
        fig, axes = plt.subplots(len(batch), 2, figsize=(12.5, 3.25 * len(batch) + 1.3),
                                 squeeze=False, layout="constrained")
        fig.get_layout_engine().set(rect=(0, .11, 1, .89))
        for (trace_ax, dist_ax), ((metric, group, unit), data_rows) in zip(axes, batch):
            samples = []
            labels_by_replica = []
            colors_by_replica = []
            for system, color, label in zip(systems, colors, labels):
                condition = data_rows.loc[data_rows.system.eq(system)]
                for replicate, trace in condition.groupby("replicate", sort=True):
                    trace = trace.sort_values("time_ps")
                    trace_ax.plot(trace.time_ps / 1000., trace.value, color=color,
                                  lw=1.0, alpha=.65)
                    finite = trace.value.replace([np.inf, -np.inf], np.nan).dropna().to_numpy(float)
                    if len(finite):
                        samples.append(finite)
                        labels_by_replica.append(f"{label} / {replicate}")
                        colors_by_replica.append(color)
            for index, (values, color) in enumerate(zip(samples, colors_by_replica), 1):
                if len(values) < 2:
                    dist_ax.scatter(values, [index] * len(values), color=color, s=20)
                else:
                    artist = dist_ax.violinplot([values], positions=[index], vert=False,
                                                showmedians=True, showextrema=False)
                    for body in artist["bodies"]:
                        body.set_facecolor(color)
                        body.set_alpha(.28)
                    artist["cmedians"].set_color(color)
            suffix = "" if pd.isna(group) else f" · {group}"
            trace_ax.set_title(f"{metric}{suffix} · replica traces", loc="left", fontweight="bold")
            trace_ax.set_ylabel(str(unit))
            trace_ax.set_xlabel("Simulation time (ns)")
            trace_ax.grid(axis="y", alpha=.18)
            dist_ax.set_title("Within-replica frame distributions", loc="left", fontweight="bold")
            dist_ax.set_yticks(range(1, len(samples) + 1), labels_by_replica)
            dist_ax.set_ylim(.5, max(1.5, len(samples) + .5))
            dist_ax.set_xlabel(str(unit))
            dist_ax.grid(axis="x", alpha=.16)
        fig.suptitle(f"{figure_id.replace('_', ' ').replace('.', ' · ')}\n"
                     "Saved frames are correlated · descriptive curves and violins, no inferred CI",
                     fontweight="bold")
        handles = [Line2D([], [], color=color, lw=1.7, label=label)
                   for color, label in zip(colors, labels)]
        fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(.5, .018),
                   frameon=False, ncol=len(handles))
        yield f"{figure_id}__page-{offset // 3 + 1}", fig


def publish_temporal_review(cfg, statistics, destination, systems, *, figure_id, synthetic=False):
    """Export exact saved traces and render optional scientific dynamics diagnostics."""
    systems, labels, colors, products, manifest = prototype_review.review_inputs(
        cfg, statistics, systems, synthetic=synthetic, families=())
    owner = figure_id.split(".", 1)[0]
    if owner not in {"rmsd", "radius_of_gyration", "membrane", "bilayer_normal",
                     "dssp", "lipid_contacts", "molecular_distributions"}:
        raise ValueError(f"Unsupported temporal analysis owner: {owner}")
    values = prepare_temporal(cfg, products, manifest, systems, owner)
    return prototype_review.publish_pages(destination, products, {
        "saved_replica_traces": values,
    }, [temporal_pages(values, systems, labels, colors, figure_id)], {
        "systems": systems, "labels": labels, "colors": colors,
        "figure_id": figure_id, "synthetic": synthetic,
        "uncertainty": "descriptive only; no time-frame independent inference",
    }, manifest.state, code=(__file__, draw.__file__, prototype_review.__file__))
