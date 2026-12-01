"""Saved single-origin diffusion coefficients, independent of common-lag fits."""

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

from . import prototype_data as data
from . import prototype_draw as draw
from . import prototype_review
from .replica_products import read_replica


def single_origin_pages(rows, systems, labels, colors):
    """Display independent replica coefficients without performing inference."""
    for offset in range(0, rows.metric.nunique(), 3):
        metrics = sorted(rows.metric.unique())[offset:offset + 3]
        fig, axes = plt.subplots(len(metrics), 1,
                                 figsize=(11, 2.25 * len(metrics) + 1.25),
                                 layout="constrained", squeeze=False)
        fig.get_layout_engine().set(rect=(0, .13, 1, .87))
        for ax, metric in zip(axes.flat, metrics):
            for i, (system, color) in enumerate(zip(systems, colors)):
                group = rows.loc[rows.system.eq(system) & rows.metric.eq(metric)]
                group = group.sort_values("replicate")
                scatter_y = i + (np.linspace(-.12, .12, len(group))
                                 if len(group) > 1 else np.zeros(len(group)))
                ax.scatter(group.diffusion_nm2_ns, scatter_y, color=color, s=32)
            ax.axvline(0., ls="--", color=draw.GREY, lw=.8)
            ax.set_title(str(metric), loc="left", fontweight="bold")
            ax.set_yticks(range(len(systems)), labels)
            ax.set_ylim(-.5, len(systems) - .5)
            ax.set_xlabel("Diffusion coefficient (nm²/ns)")
            ax.grid(axis="x", alpha=.2)
        fig.suptitle("Membrane diffusion · Single-origin MSD coefficients\n"
                     "Saved independent replicas · descriptive, no inferred contrast",
                     fontweight="bold")
        fig.legend(handles=[Line2D([], [], color=c, marker="o", ls="none", label=label)
                            for c, label in zip(colors, labels)],
                   loc="lower center", bbox_to_anchor=(.5, .02), ncol=len(systems),
                   frameon=False)
        yield f"membrane.single_origin_diffusion__page-{offset // 3 + 1}", fig


def publish_single_origin_review(cfg, statistics, destination, systems, *, synthetic=False):
    systems, labels, colors, products, manifest = prototype_review.review_inputs(
        cfg, statistics, systems, synthetic=synthetic, families=())
    source = products.folder.parent / "diffusion/replicate_coefficients.parquet"
    saved = read_replica(products, source)
    required = {"system", "replicate", "metric", "diffusion_nm2_ns"}
    if not required <= set(saved):
        raise ValueError("Single-origin diffusion products lack required identity columns")
    rows = saved.loc[saved.system.isin(systems)].copy()
    if rows.empty or rows.duplicated(["system", "replicate", "metric"]).any():
        raise ValueError("Absent or duplicate single-origin diffusion replica identity")
    if np.isinf(pd.to_numeric(rows.diffusion_nm2_ns, errors="coerce")).any():
        raise ValueError("Infinite saved single-origin diffusion coefficient")
    return prototype_review.publish_pages(destination, products, {
        "single_origin_values": rows,
    }, [single_origin_pages(rows, systems, labels, colors)], {
        "systems": systems, "labels": labels, "colors": colors, "synthetic": synthetic,
        "figure_id": "membrane.single_origin_diffusion",
        "estimator": "single-origin; descriptive independent replica values",
    }, manifest.state, code=(__file__, data.__file__, draw.__file__, prototype_review.__file__))
