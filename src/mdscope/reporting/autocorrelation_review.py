"""Persisted replica autocorrelation curves, consolidated by exact metric/group."""

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

from . import prototype_data as data
from . import prototype_draw as draw
from . import prototype_review


def acf_pages(rows, systems, labels, colors):
    """Display precomputed lag curves without deriving any new estimator."""
    series = list(rows.groupby(["metric", "group"], dropna=False, sort=True))
    for offset in range(0, len(series), 3):
        batch = series[offset:offset + 3]
        fig, axes = plt.subplots(len(batch), 1, figsize=(11, 2.3 * len(batch) + 1.2),
                                 squeeze=False, layout="constrained")
        fig.get_layout_engine().set(rect=(0, .12, 1, .88))
        for ax, ((metric, group), frame) in zip(axes.flat, batch):
            for system, color in zip(systems, colors):
                subset = frame.loc[frame.system.eq(system)]
                for replicate, trace in subset.groupby("replicate", sort=True):
                    trace = trace.sort_values("lag_ps")
                    ax.plot(trace.lag_ps / 1000., trace.autocorrelation,
                            lw=1., alpha=.67, color=color)
            title = str(metric) if pd.isna(group) else f"{metric} · {group}"
            ax.set_title(title, loc="left", fontweight="bold")
            ax.axhline(0, color=draw.GREY, lw=.8, ls="--")
            ax.set(xlabel="Saved lag (ns)", ylabel="Autocorrelation",
                   ylim=(-1.05, 1.05))
            ax.grid(axis="y", alpha=.17)
        fig.suptitle("Sampling quality · Saved replica autocorrelation\n"
                     "Descriptive lag profiles; no recomputed ACF or pointwise CI",
                     fontweight="bold")
        fig.legend(handles=[Line2D([], [], color=color, lw=1.5, label=label)
                            for color, label in zip(colors, labels)],
                   ncol=len(systems), frameon=False, loc="lower center",
                   bbox_to_anchor=(.5, .02))
        yield f"quality_control.autocorrelation__page-{offset // 3 + 1}", fig


def publish_autocorrelation_review(cfg, statistics, destination, systems, *, synthetic=False):
    systems, labels, colors, products, manifest = prototype_review.review_inputs(
        cfg, statistics, systems, synthetic=synthetic, families=("time_series",))
    rows = products.read("time_series/autocorrelation.parquet")
    required = {"system", "replicate", "metric", "group", "lag_ps", "autocorrelation"}
    if not required <= set(rows):
        raise ValueError("Saved ACF lacks required replica and metric identities")
    rows = rows.loc[rows.system.isin(systems)].copy()
    if rows.empty or rows.duplicated(
            ["system", "replicate", "metric", "group", "lag_ps"]).any():
        raise ValueError("Duplicate saved autocorrelation lag or missing source")
    if (not np.isfinite(rows.lag_ps).all() or rows.lag_ps.lt(0).any()
            or rows.autocorrelation.dropna().abs().gt(1.00001).any()):
        raise ValueError("Invalid saved autocorrelation lag or physical range")
    return prototype_review.publish_pages(destination, products, {
        "saved_acf": rows,
    }, [acf_pages(rows, systems, labels, colors)], {
        "systems": systems, "labels": labels, "colors": colors,
        "synthetic": synthetic, "figure_id": "quality_control.autocorrelation",
        "uncertainty": "descriptive; saved autocorrelation only",
    }, manifest.state, code=(__file__, data.__file__, draw.__file__, prototype_review.__file__))
