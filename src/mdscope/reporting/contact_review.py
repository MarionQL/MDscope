"""Saved frame-resolved region contact and enrichment fingerprints."""

import matplotlib.pyplot as plt
import pandas as pd

from . import prototype_data as data
from . import prototype_draw as draw
from . import prototype_review
from .replica_products import read_replica, replica_paths, replica_source


def contact_pages(rows, systems, labels, colors):
    keys = ["system", "replicate", "region", "species", "leaflet", "moiety"]
    fields = [field for field in ("contact_fraction", "matched_local_contact_fraction",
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


def publish_contact_review(cfg, statistics, destination, systems, *, synthetic=False):
    systems, labels, colors, products, manifest = prototype_review.review_inputs(
        cfg, statistics, systems, synthetic=synthetic, families=())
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
    return prototype_review.publish_pages(destination, products, {"region_values": rows},
        [contact_pages(rows, systems, labels, colors)], {
            "systems": systems, "labels": labels, "colors": colors, "synthetic": synthetic,
        }, manifest.state, code=(__file__, data.__file__, draw.__file__, prototype_review.__file__))
