"""Descriptive DSSP diversity and persistence from the saved figure inputs."""

from urllib.parse import quote

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import numpy as np

from ..contracts.sequence_annotations import sequence_annotations
from ..statistics.secondary_structure import METRICS
from . import prototype_data as data
from . import prototype_draw as draw
from . import prototype_review

LABELS = dict(zip(METRICS, ("Within-replica entropy", "Pooled-state entropy",
                           "Replica disagreement", "Dominant-state occupancy")))


def prepare_diversity(products, systems, plots):
    """Align exact saved residues and orient descriptive differences without inference."""
    folder = "figure_inputs/dssp/"
    conditions = products.read(folder + "condition_diversity.parquet")
    conditions = conditions.loc[conditions.system.isin(systems)]
    axis, shared = data.dssp_axis(conditions, plots)
    conditions = conditions.merge(axis[["system", "residue", "sequence_position"]],
                                  on=["system", "residue"], validate="one_to_one")
    comparisons = products.read(folder + "diversity_contrasts.parquet")
    direct = comparisons.system_1.eq(systems[0]) & comparisons.system_2.eq(systems[1])
    reverse = comparisons.system_1.eq(systems[1]) & comparisons.system_2.eq(systems[0])
    comparisons = comparisons.loc[direct | reverse].merge(shared, on="residue", validate="one_to_one", how="left")
    if comparisons.chain.isna().any():
        raise ValueError("Unmapped saved DSSP diversity contrast residue")
    comparisons["display_system_1"], comparisons["display_system_2"] = systems
    for metric in METRICS:
        comparisons["display_" + metric] = comparisons[metric].where(comparisons.system_1.eq(systems[0]),
                                                                    -comparisons[metric])
    regions = products.read(folder + "state_regions.parquet")
    regions = regions.loc[regions.system.isin(systems)].copy()
    residue_positions = axis.set_index(["system", "chain", "topology_residue_index"]).sequence_position
    for endpoint in ("start", "end"):
        regions[f"display_{endpoint}"] = residue_positions.reindex(
            regions[["system", "chain", endpoint + "_index"]].itertuples(index=False, name=None)).to_numpy()
    if regions[["display_start", "display_end"]].isna().any(axis=None):
        raise ValueError("Unmapped saved DSSP diversity region endpoints")
    return conditions, comparisons, regions


def diversity_pages(conditions, comparisons, regions, systems, labels, colors, annotations):
    """Draw each metric and signed difference against the saved sequence axis."""
    for chain, chain_values in conditions.groupby("chain", sort=True):
        maximum = int(chain_values.sequence_position.max())
        by_chain = comparisons.loc[comparisons.chain.eq(chain)].set_index("sequence_position")
        for page, start in enumerate(range(1, maximum + 1, 180), 1):
            end = min(start + 179, maximum)
            grid = np.arange(start, end + 1)
            fig, axes = plt.subplots(4, 2, figsize=(11, 8.6), layout="constrained", sharex=True)
            fig.get_layout_engine().set(rect=(0, .09, 1, .91))
            annotation_keys = {}
            region_descriptions = set()
            for metric, (left, right) in zip(METRICS, axes):
                for system, color in zip(systems, colors):
                    curve = chain_values.loc[chain_values.system.eq(system)].set_index("sequence_position")
                    left.plot(grid, curve[metric].reindex(grid), color=color, lw=1.25)
                    selected = regions.loc[regions.system.eq(system) & regions.chain.eq(chain)
                                           & regions.metric.eq(metric) & regions.display_start.le(end)
                                           & regions.display_end.ge(start)]
                    for row in selected.itertuples(index=False):
                        y = 1.12 if system == systems[0] else 1.05
                        x = (max(start, row.display_start), min(end, row.display_end))
                        left.hlines(y, *x, color=color, lw=2)
                        state = {"H": "Helix", "E": "Sheet", "C": "Coil"}.get(row.state, "entropy")
                        description = f"{state} ≥ {row.threshold:g}"
                        region_descriptions.add(description)
                        left.text(sum(x) / 2, y, description, ha="center", va="bottom", fontsize=8)
                right.plot(grid, by_chain["display_" + metric].reindex(grid), color="black", lw=1.15)
                right.axhline(0, ls="--", color=draw.GREY, lw=.8)
                left.set_ylim(-.03, 1.22)
                right.set_ylim(-1.04, 1.04)
                left.set_title(LABELS[metric], loc="left", fontweight="bold")
                right.set_title("Δ " + LABELS[metric], loc="left", fontweight="bold")
                for ax in (left, right):
                    ax.set_xlim(start - .5, end + .5)
                    ax.grid(axis="y", alpha=.18)
                    for item in annotations:
                        if (item["chain"] == chain and item.get("end", item.get("position")) >= start
                                and item.get("start", item.get("position")) <= end):
                            annotation_keys[item["label"]] = draw._annotation(ax, item)
            for ax in axes[-1]:
                ax.set_xlabel("Sequence position")
            fig.suptitle(f"DSSP diversity and persistence · {chain}\n"
                         f"Condition means | Descriptive contrast · {draw._direction(labels)}",
                         fontweight="bold")
            handles = [Line2D([], [], color=c, label=l) for c, l in zip(colors, labels)]
            if region_descriptions:
                handles.append(Patch(facecolor="none", edgecolor="none", label="Lines above profiles: descriptive regions"))
            handles.extend(annotation_keys.values())
            fig.legend(handles=handles, frameon=False, loc="lower center", bbox_to_anchor=(.5, .028), ncol=min(len(handles), 4))
            yield f"dssp.diversity_regions__{quote(chain, safe='')}__page-{page}", fig


def publish_diversity_review(cfg, statistics, destination, systems, *, synthetic=False):
    """Render the optional diversity and persistence composition for selected conditions."""
    systems, labels, colors, products, manifest = prototype_review.review_inputs(
        cfg, statistics, systems, synthetic=synthetic, families=())
    plots = cfg.get("plots", {})
    annotations = sequence_annotations(plots)
    if not synthetic and manifest.payload.get("derived", {}).get("figure_inputs", {}).get("dssp") != "complete":
        raise ValueError("DSSP figure-input generation is not complete")
    conditions, comparisons, regions = prepare_diversity(products, systems, plots)
    return prototype_review.publish_pages(destination, products, {
        "dssp_diversity_absolute_values": conditions, "dssp_diversity_contrasts": comparisons,
        "dssp_state_regions": regions,
    }, [diversity_pages(conditions, comparisons, regions, systems, labels, colors, annotations)],
        {"systems": systems, "labels": labels, "colors": colors, "synthetic": synthetic,
         "sequence_annotations": annotations}, manifest.state,
        code=(__file__, data.__file__, draw.__file__, prototype_review.__file__))
