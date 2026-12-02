"""Saved ion coordination RDF diagnostics with exact chemical site identities."""

import matplotlib.pyplot as plt
import pandas as pd

from . import prototype_data as data
from . import prototype_draw as draw
from . import prototype_review
from .replica_products import read_replica, replica_paths, replica_source, read_json_product


def potassium_pages(rows, systems, labels, colors):
    groups = list(rows.groupby(["system", "replicate", "kind"], sort=True))
    for offset in range(0, len(groups), 4):
        selected = groups[offset:offset + 4]
        fig, axes = plt.subplots(2, 2, figsize=(11, 7), layout="constrained")
        fig.get_layout_engine().set(rect=(0, .07, 1, .93))
        for ax, (key, curve) in zip(axes.flat, selected):
            curve = curve.sort_values("r_inner_A")
            ax.plot((curve.r_inner_A + curve.r_outer_A) / 2, curve.g_box,
                    color=colors[systems.index(key[0])], lw=1.4)
            ax.axhline(1, ls="--", color=draw.GREY, lw=.8)
            ax.set_title(" · ".join(map(str, key)), loc="left", fontsize=10)
            ax.set(xlabel="Distance (Å)", ylabel="g(r), box reference")
        for ax in list(axes.flat)[len(selected):]:
            ax.set_visible(False)
        fig.suptitle("Potassium coordination RDF · Replica diagnostics", fontweight="bold")
        yield f"potassium_bridge_audit.coordination_rdf__page-{offset // 4 + 1}", fig


def publish_potassium_review(cfg, statistics, destination, systems, *, synthetic=False):
    systems, labels, colors, products, manifest = prototype_review.review_inputs(
        cfg, statistics, systems, synthetic=synthetic, families=())
    rdf, summaries, sites, frames, peaks = [], [], [], [], []
    for system, replica, path in replica_paths(products, manifest, systems):
        folder = path / "extensions/potassium_bridge_audit"
        if replica_source(products, folder / "rdf.parquet"):
            rdf.append(read_replica(products, folder / "rdf.parquet").assign(system=system, replicate=replica))
            read_json_product(products, folder / "topology_audit.json")
            sites.append(read_replica(products, folder / "chemical_sites.parquet").assign(system=system, replicate=replica))
            frames.append(read_replica(products, folder / "bridge_frames.parquet").assign(system=system, replicate=replica))
            peaks.append(read_replica(products, folder / "rdf_peak_candidates.parquet").assign(system=system, replicate=replica))
            summaries.append(read_replica(products, folder / "bridge_summary.parquet").assign(
                system=system, replicate=replica))
    if not rdf:
        raise ValueError("No saved potassium coordination RDF")
    rows = pd.concat(rdf, ignore_index=True)
    if rows.duplicated(["system", "replicate", "kind", "r_inner_A", "r_outer_A"]).any():
        raise ValueError("Duplicate saved potassium RDF bin")
    summary = pd.concat(summaries, ignore_index=True)
    return prototype_review.publish_pages(destination, products,
        {"rdf_values": rows, "coordination_values": summary,
         "chemical_sites": pd.concat(sites, ignore_index=True),
         "same_ion_frame_values": pd.concat(frames, ignore_index=True),
         "peak_candidates": pd.concat(peaks, ignore_index=True)},
        [potassium_pages(rows, systems, labels, colors), bridge_pages(summary, systems, colors)], {
            "systems": systems, "labels": labels, "colors": colors, "synthetic": synthetic,
        }, manifest.state, code=(__file__, data.__file__, draw.__file__, prototype_review.__file__))


def bridge_pages(rows, systems, colors):
    """Display saved same-ion bridge occupancy alongside its chemical identities."""
    for offset in range(0, len(rows), 12):
        chunk = rows.iloc[offset:offset + 12]
        fig, ax = plt.subplots(figsize=(11, 6.5), layout="constrained")
        fig.get_layout_engine().set(rect=(0, .07, 1, .93))
        ax.scatter(chunk.occupancy, range(len(chunk)),
                   color=[colors[systems.index(system)] for system in chunk.system], s=28)
        labels = chunk.apply(lambda row: " · ".join(
            str(row[key]) for key in ("system", "replicate", "acid_patch", "hs_chain") if key in row), axis=1)
        ax.set_yticks(range(len(chunk)), labels)
        ax.set(xlim=(-.02, 1.02), xlabel="Saved same-ion bridge frame occupancy")
        ax.invert_yaxis()
        fig.suptitle("Potassium coordination · Chemical-site bridge fingerprint", fontweight="bold")
        yield f"potassium_bridge_audit.coordination_rdf__bridges-{offset // 12 + 1}", fig
