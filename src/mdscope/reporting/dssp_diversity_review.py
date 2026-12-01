"""Descriptive DSSP diversity and persistence from the saved figure inputs."""

from urllib.parse import quote

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import numpy as np

from ..contracts.sequence_annotations import sequence_annotations
from ..statistics.secondary_structure import METRICS
from .prototype_data import STATES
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


def dssp_replica_distribution_pages(rows, systems, labels, colors):
    """Show residue-occupancy distributions independently by replicate and state."""
    fig, axes = plt.subplots(3, 1, figsize=(11, 8.8), layout="constrained")
    fig.get_layout_engine().set(rect=(0, .11, 1, .89))
    for state, ax in zip(STATES, axes):
        profile = f"dssp_{state}_occupancy"
        data = rows.loc[rows.profile.eq(profile)]
        ticks = []
        for system, color, label in zip(systems, colors, labels):
            for replica, values in data.loc[data.system.eq(system)].groupby("replicate", sort=True):
                valid = values.display_value.dropna().to_numpy(float)
                ticks.append((f"{label} / {replica}", valid, color))
        for index, (label, values, color) in enumerate(ticks, 1):
            if len(values) < 2:
                ax.scatter(values, [index] * len(values), s=18, color=color)
            else:
                artist = ax.violinplot([values], positions=[index], vert=False,
                                       showmedians=True, showextrema=False)
                for body in artist["bodies"]:
                    body.set_facecolor(color)
                    body.set_alpha(.28)
                artist["cmedians"].set_color(color)
        ax.set(xlim=(-.025, 1.025), xlabel="Occupancy fraction across saved positions")
        ax.set_yticks(range(1, len(ticks) + 1), [name for name, _, _ in ticks])
        ax.set_ylim(.5, max(len(ticks) + .5, 1.5))
        ax.set_title(state.title(), loc="left", fontweight="bold")
        ax.grid(axis="x", alpha=.15)
    fig.suptitle("Secondary structure · Independent replica occupancy distributions\n"
                 "Spatial positions are correlated; descriptive, no new confidence interval",
                 fontweight="bold")
    yield "dssp.replica_distributions__page-1", fig


def publish_dssp_replicas(cfg, statistics, destination, systems, *, synthetic=False):
    systems, labels, colors, products, manifest = prototype_review.review_inputs(
        cfg, statistics, systems, synthetic=synthetic, families=("profiles",))
    rows = products.read("profiles/replicate_profiles.parquet")
    required = {"system", "replicate", "profile", "position_label", "value"}
    if not required <= set(rows):
        raise ValueError("Saved DSSP replica occupancy identity incomplete")
    rows = rows.loc[rows.system.isin(systems)
                    & rows.profile.isin([f"dssp_{state}_occupancy" for state in STATES])].copy()
    if rows.empty or rows.duplicated(
            ["system", "replicate", "profile", "position_label"]).any():
        raise ValueError("Missing or duplicate saved DSSP replica occupancy identity")
    if (rows.value.dropna().lt(0).any() or rows.value.dropna().gt(1).any()):
        raise ValueError("Saved DSSP occupancy fraction outside [0,1]")
    coverage = products.read("figure_inputs/dssp/replica_diversity.parquet", optional=True)
    if coverage.empty and not synthetic:
        raise ValueError("Missing saved DSSP replica frame coverage")
    rows["display_value"] = rows.value
    if not coverage.empty:
        key = ["system", "replicate", "residue"]
        if not set(key + ["n_frames", "n_frames_observed"]) <= set(coverage):
            raise ValueError("Saved DSSP replica coverage identity incomplete")
        if coverage.duplicated(key).any():
            raise ValueError("Duplicate saved DSSP replica frame coverage")
        valid = coverage.assign(complete=(coverage.n_frames.gt(0)
                                          & coverage.n_frames_observed.eq(coverage.n_frames)))
        rows = rows.merge(valid[key + ["complete"]],
                          left_on=["system", "replicate", "position_label"],
                          right_on=key, how="left", validate="many_to_one")
        if rows.complete.isna().any() and not synthetic:
            raise ValueError("Saved DSSP replica position missing frame coverage")
        rows["display_value"] = rows.value.where(rows.complete.eq(True))
    return prototype_review.publish_pages(
        destination, products, {"dssp_replica_values": rows},
        [dssp_replica_distribution_pages(rows, systems, labels, colors)],
        {"systems": systems, "labels": labels, "colors": colors, "synthetic": synthetic,
         "figure_id": "dssp.replica_distributions",
         "uncertainty": "descriptive spatial occupancy; no new interval"},
        manifest.state, code=(__file__, data.__file__, draw.__file__, prototype_review.__file__))
