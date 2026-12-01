"""Saved frame-resolved region contact and enrichment fingerprints."""

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import pandas as pd

from . import prototype_data as data
from . import prototype_draw as draw
from . import prototype_review
from .replica_products import read_replica, replica_paths, replica_source


def contact_pages(rows, systems, labels, colors):
    keys = ["system", "replicate", "region", "species", "leaflet", "moiety"]
    fields = [field for field in ("contact_fraction", "local_composition_enrichment",
                                  "matched_local_contact_fraction",
                                  "matched_local_composition_enrichment") if field in rows]
    if not fields:
        raise ValueError("No saved contact-fraction or matched-enrichment product")
    groups = list(rows.groupby(keys, sort=True, dropna=False))
    for offset in range(0, len(groups), 4):
        selected = groups[offset:offset + 4]
        fig, axes = plt.subplots(len(selected), len(fields), figsize=(12, 2 * len(selected) + 1.3),
                                 layout="constrained", squeeze=False)
        fig.get_layout_engine().set(rect=(0, .07, 1, .93))
        for panel, (identity, group) in zip(axes, selected):
            curve = group.sort_values("time_ps")
            for ax, field in zip(panel, fields):
                ax.plot(curve.time_ps / 1000, curve[field], color=colors[systems.index(identity[0])], lw=1)
                ax.set_title(" · ".join(map(str, identity[1:])), fontsize=10, loc="left")
                ax.set(xlabel="Time (ns)", ylabel=field.replace("_", " "))
                if "enrichment" in field:
                    ax.axhline(1, color=draw.GREY, ls="--", lw=.8)
        fig.suptitle("Molecular contacts · Replica region fingerprints", fontweight="bold")
        yield f"molecular_contacts.region_cohort_atlas__page-{offset // 4 + 1}", fig


def prepare_contact_rows(products, manifest, systems):
    """Read exact saved per-replica contact frames once for both compositions."""
    tables = []
    for system, replica, path in replica_paths(products, manifest, systems):
        source = path / "extensions/molecular_contacts/lipid_region_specificity.parquet"
        if replica_source(products, source):
            tables.append(read_replica(products, source).assign(system=system, replicate=replica))
    if not tables:
        raise ValueError("No saved molecular contact region products")
    rows = pd.concat(tables, ignore_index=True)
    keys = ["system", "replicate", "time_ps", "region", "species", "leaflet", "moiety"]
    if rows.duplicated(keys).any():
        raise ValueError("Duplicate saved molecular contact population")
    return rows


def publish_contact_review(cfg, statistics, destination, systems, *, synthetic=False):
    systems, labels, colors, products, manifest = prototype_review.review_inputs(
        cfg, statistics, systems, synthetic=synthetic, families=())
    rows = prepare_contact_rows(products, manifest, systems)
    return prototype_review.publish_pages(destination, products, {"region_values": rows},
        [contact_pages(rows, systems, labels, colors)], {
            "systems": systems, "labels": labels, "colors": colors, "synthetic": synthetic,
        }, manifest.state, code=(__file__, data.__file__, draw.__file__, prototype_review.__file__))


SUMMARY_FIELDS = (
    "contact_fraction", "local_composition_enrichment",
    "matched_local_contact_fraction", "matched_local_composition_enrichment",
)


def summary_pages(rows, systems, labels, colors):
    """Replica means only; do not pool trajectories or invent confidence bounds."""
    values = rows.groupby(["region", "species", "leaflet", "moiety", "system", "replicate"],
                          sort=True, dropna=False)
    metrics = [field for field in SUMMARY_FIELDS if field in rows]
    for metric in metrics:
        for moiety, group in rows.groupby("moiety", sort=True, dropna=False):
            selected = group.groupby(["region", "species", "leaflet"], sort=True).ngroups
            if not selected:
                continue
            summary = (values[metric].agg(["mean", "count"]).reset_index()
                       .rename(columns={"mean": "saved_frame_mean", "count": "n_finite_frames"}))
            summary = summary.loc[summary.moiety.eq(moiety)]
            if summary.saved_frame_mean.notna().sum() == 0:
                continue
            identity = summary[["region", "species", "leaflet"]].drop_duplicates().sort_values(
                ["region", "species", "leaflet"])
            tuples = list(identity.itertuples(index=False, name=None))
            for start in range(0, len(tuples), 18):
                chunk = tuples[start:start + 18]
                labels_by_row = [" · ".join(map(str, key)) for key in chunk]
                fig, ax = plt.subplots(figsize=(11, max(5, 2.4 + .35 * len(chunk))),
                                       layout="constrained")
                fig.get_layout_engine().set(rect=(0, .10, 1, .90))
                for i, key in enumerate(chunk):
                    region, species, leaflet = key
                    subset = summary.loc[summary.region.eq(region)
                                         & summary.species.eq(species)
                                         & summary.leaflet.eq(leaflet)]
                    for index, (system, color) in enumerate(zip(systems, colors)):
                        replica_values = subset.loc[subset.system.eq(system)]
                        offsets = np.linspace(-.08, .08, len(replica_values)) if len(replica_values) > 1 else [0]
                        ax.scatter(replica_values.saved_frame_mean,
                                   i + (.13 if index else -.13) + offsets,
                                   color=color, s=22)
                ax.set_yticks(range(len(chunk)), labels_by_row)
                ax.set_ylim(len(chunk) - .5, -.5)
                ax.set_xlabel(f"{metric.replace('_', ' ')} (saved per-replica frame mean)")
                if "enrichment" in metric:
                    ax.axvline(1, color=draw.GREY, lw=.8, ls="--")
                ax.grid(axis="x", alpha=.17)
                fig.suptitle(f"Molecular contacts · {str(moiety)} · {metric}\n"
                             "Each dot: one saved independent replica; no inferred CI",
                             fontweight="bold")
                fig.legend(handles=[
                    Line2D([], [], marker="o", ls="none", color=color, label=label)
                    for color, label in zip(colors, labels)],
                    ncol=len(labels), frameon=False, loc="lower center",
                    bbox_to_anchor=(.5, .02))
                yield (f"molecular_contacts.region_summary__{metric}__"
                       f"{str(moiety)}__page-{start // 18 + 1}"), fig


def publish_contact_summary(cfg, statistics, destination, systems, *, synthetic=False):
    systems, labels, colors, products, manifest = prototype_review.review_inputs(
        cfg, statistics, systems, synthetic=synthetic, families=())
    raw = prepare_contact_rows(products, manifest, systems)
    metrics = [field for field in SUMMARY_FIELDS if field in raw]
    if not metrics or not raw[metrics].notna().any().any():
        raise ValueError("No finite saved regional contact values for descriptive summary")
    group = ["system", "replicate", "region", "species", "leaflet", "moiety"]
    # Keep zero-valued observations and frame support explicit.
    summary = raw.groupby(group, sort=True, dropna=False)[metrics].mean().reset_index()
    counts = raw.groupby(group, sort=True, dropna=False)[metrics].count().add_prefix("n_finite_").reset_index()
    summary = summary.merge(counts, on=group, validate="one_to_one")
    return prototype_review.publish_pages(destination, products,
        {"region_replica_descriptive_means": summary, "region_raw_values": raw},
        [summary_pages(raw, systems, labels, colors)],
        {"systems": systems, "labels": labels, "colors": colors, "synthetic": synthetic,
         "figure_id": "molecular_contacts.region_summary",
         "uncertainty": "descriptive saved frame means; no replica inference"},
        manifest.state, code=(__file__, data.__file__, draw.__file__, prototype_review.__file__))
