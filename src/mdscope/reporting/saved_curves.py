"""Saved descriptive curves with explicit uncertainty semantics."""

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np

from . import prototype_data as data
from . import prototype_draw as draw
from . import prototype_review


def rdf_pages(table, systems, labels, colors):
    """Display saved RDF mean and replica SD as descriptive curves."""
    keys = ["solvent", "target_class", "site_class"]
    groups = list(table.groupby(keys, sort=True, dropna=False))
    maximum = np.nanmax(table[["mean_g_bulk"]].to_numpy()) if table.mean_g_bulk.notna().any() else 1.
    for start in range(0, len(groups), 3):
        selected = groups[start:start + 3]
        fig, axes = plt.subplots(len(selected), 1, figsize=(10, 2.1 * len(selected) + 1.2),
                                 layout="constrained", squeeze=False)
        fig.get_layout_engine().set(rect=(0, .18, 1, .82))
        for ax, (identity, frame) in zip(axes.flat, selected):
            for system, color in zip(systems, colors):
                curve = frame.loc[frame.system.eq(system)].sort_values("r_inner_A")
                x = (curve.r_inner_A + curve.r_outer_A) / 2
                ax.plot(x, curve.mean_g_bulk, color=color, lw=1.4)
                eligible = curve.complete_replica_coverage.eq(True)
                sd = curve.sd_g_bulk.where(eligible)
                ax.fill_between(x, curve.mean_g_bulk - sd, curve.mean_g_bulk + sd, color=color, alpha=.2)
                missing = ~eligible
                ax.scatter(x[missing], curve.mean_g_bulk[missing], marker="x", color=color, s=20)
            ax.set_title(" · ".join(map(str, identity)), loc="left", fontweight="bold")
            ax.axhline(1, color=draw.GREY, ls="--", lw=.8)
            ax.set(xlabel="Distance (Å)", ylabel="g(r), full-cell reference", ylim=(0, max(1, maximum * 1.4)))
        fig.suptitle("Radial distribution functions · Condition means", fontweight="bold")
        handles = [Line2D([], [], color=c, label=l) for c, l in zip(colors, labels)]
        handles.append(Line2D([], [], color=draw.GREY, lw=5, alpha=.4, label="Replica SD (descriptive)"))
        handles.append(draw._marker("Incomplete replica coverage", marker="x"))
        fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(.5, .025), ncol=4, frameon=False)
        yield f"solvation.rdf_profiles__page-{start // 3 + 1}", fig


def publish_rdf_review(cfg, statistics, destination, systems, *, synthetic=False):
    systems, labels, colors, products, manifest = prototype_review.review_inputs(
        cfg, statistics, systems, synthetic=synthetic, families=("solvation_rdfs",))
    rows = products.read("solvation/system_rdf.parquet")
    rows = rows.loc[rows.system.isin(systems)]
    keys = ["system", "solvent", "target_class", "site_class", "r_inner_A", "r_outer_A"]
    if rows.empty or rows.duplicated(keys).any() or rows.r_outer_A.le(rows.r_inner_A).any():
        raise ValueError("Invalid or empty saved RDF bin identities")
    if (rows.r_inner_A.lt(0).any() or not np.isfinite(rows[["r_inner_A", "r_outer_A"]]).all().all()
            or rows.mean_g_bulk.dropna().lt(0).any() or rows.sd_g_bulk.dropna().lt(0).any()):
        raise ValueError("Unphysical saved RDF radius or nonnegative moment")
    for identity, curve in rows.groupby(["system", "solvent", "target_class", "site_class"], sort=False):
        sorted_bins = curve.sort_values("r_inner_A")
        if (sorted_bins.r_inner_A.to_numpy()[1:] <
                sorted_bins.r_outer_A.to_numpy()[:-1] - 1e-8).any():
            raise ValueError(f"Overlapping saved RDF bins: {identity}")
    replicas = products.read("solvation/replicate_rdf.parquet")
    replicas = replicas.loc[replicas.system.isin(systems)]
    return prototype_review.publish_pages(destination, products, {
        "rdf_condition_values": rows, "rdf_replica_values": replicas,
    }, [rdf_pages(rows, systems, labels, colors)], {
        "systems": systems, "labels": labels, "colors": colors, "synthetic": synthetic,
        "uncertainty": "descriptive replica SD",
    }, manifest.state, code=(__file__, data.__file__, draw.__file__, prototype_review.__file__))
