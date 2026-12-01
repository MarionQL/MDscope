"""Censoring-aware saved contact survival curves."""

import matplotlib.pyplot as plt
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
