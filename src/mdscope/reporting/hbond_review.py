"""Sparse descriptive protein H-bond connectivity and participation."""

import json

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np

from . import prototype_data as data
from . import prototype_draw as draw
from . import prototype_review


def prepare_hbonds(products, systems, composition):
    """Use only saved denominators, eligibility and complete-replica estimates."""
    products.validate_figure_inputs("hydrogen_bonds")
    names = ("pairs", "pair_chemistry") if composition == "connectivity" else ("participation", "alpha")
    tables = {}
    for name in names:
        absolute = products.read(f"figure_inputs/hydrogen_bonds/condition_{name}.parquet")
        absolute = absolute.loc[absolute.system.isin(systems)].copy()
        contrast = products.read(f"figure_inputs/hydrogen_bonds/{name}_contrasts.parquet")
        forward = contrast.system_1.eq(systems[0]) & contrast.system_2.eq(systems[1])
        reverse = contrast.system_1.eq(systems[1]) & contrast.system_2.eq(systems[0])
        contrast = contrast.loc[forward | reverse].copy()
        measures = {"occupancy", "mean_bonds", "system", "n_replicates_observed", "n_replicates_expected",
                    "source_path", "source_row"}
        keys = [key for key in absolute if key not in measures]
        if absolute.duplicated(["system", *keys]).any() or contrast.duplicated(keys).any():
            raise ValueError("Ambiguous saved H-bond descriptive identity")
        absolute["identity"] = absolute[keys].apply(lambda r: json.dumps(r.to_dict(), sort_keys=True), axis=1)
        contrast["identity"] = contrast[keys].apply(lambda r: json.dumps(r.to_dict(), sort_keys=True), axis=1)
        contrast["display_system_1"], contrast["display_system_2"] = systems
        for metric in ("occupancy", "mean_bonds"):
            field = metric + "_system2_minus_system1"
            contrast["display_" + metric] = contrast[field].where(contrast.system_1.eq(systems[0]), -contrast[field])
        tables[name + "_condition"] = absolute
        tables[name + "_contrasts"] = contrast
    tables["replica_coverage"] = products.read("figure_inputs/hydrogen_bonds/replica_coverage.parquet")
    return tables


def hbond_pages(tables, systems, labels, colors, figure_id):
    """Paginate sparse identities as paired occupancy and multiplicity fingerprints."""
    for name in [key.removesuffix("_condition") for key in tables if key.endswith("_condition")]:
        absolute = tables[name + "_condition"]
        contrast = tables[name + "_contrasts"]
        identities = sorted(set(absolute.identity) | set(contrast.identity))
        for offset in range(0, len(identities), 10):
            selected = identities[offset:offset + 10]
            fig, axes = plt.subplots(1, 4, figsize=(12.5, 6.5), sharey=True, layout="constrained")
            fig.get_layout_engine().set(rect=(0, .09, 1, .91))
            for column, metric in enumerate(("occupancy", "mean_bonds")):
                left, right = axes[column * 2:column * 2 + 2]
                for system, color in zip(systems, colors):
                    values = absolute.loc[absolute.system.eq(system)].set_index("identity")[metric].reindex(selected)
                    left.scatter(values, np.arange(len(selected)), color=color, s=22)
                values = contrast.set_index("identity")["display_" + metric].reindex(selected)
                right.scatter(values, np.arange(len(selected)), color="black", s=22)
                right.axvline(0, color=draw.GREY, ls="--", lw=.8)
                unit = "Fraction of sampled frames" if metric == "occupancy" else "Mean atomic bonds"
                left.set_title("Condition means", fontsize=12)
                right.set_title("Descriptive contrast", fontsize=12)
                left.set_xlabel(unit)
                right.set_xlabel("Δ " + unit)
            displayed = []
            for identity in selected:
                parsed = json.loads(identity)
                displayed.append(" · ".join(str(value) for value in parsed.values()))
            axes[0].set_yticks(range(len(selected)), displayed)
            axes[0].invert_yaxis()
            fig.suptitle(f"Hydrogen bonds · {name.replace('_', ' ')}\n{draw._direction(labels)}",
                         fontweight="bold")
            handles = [Line2D([], [], marker="o", ls="none", color=c, label=l) for c, l in zip(colors, labels)]
            handles.append(Line2D([], [], ls="none", label="Blank row: unavailable estimate; descriptive values"))
            fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(.5, .025), ncol=3, frameon=False)
            yield f"{figure_id}__{name}__page-{offset // 10 + 1}", fig


def publish_hbond_review(cfg, statistics, destination, systems, *, figure_id, synthetic=False):
    systems, labels, colors, products, manifest = prototype_review.review_inputs(
        cfg, statistics, systems, synthetic=synthetic, families=())
    if (not synthetic and manifest.payload.get("derived", {}).get("figure_inputs", {}).get("hydrogen_bonds")
            != "complete"):
        raise ValueError("Hydrogen-bond figure-input generation is not complete")
    tables = prepare_hbonds(products, systems, figure_id.split(".", 1)[1])
    if not any(len(table) for name, table in tables.items() if name.endswith("_condition")):
        raise ValueError("No saved descriptive H-bond measurements")
    return prototype_review.publish_pages(destination, products, tables,
        [hbond_pages(tables, systems, labels, colors, figure_id)], {
            "systems": systems, "labels": labels, "colors": colors,
            "figure_id": figure_id, "synthetic": synthetic,
        }, manifest.state, code=(__file__, data.__file__, draw.__file__, prototype_review.__file__))
