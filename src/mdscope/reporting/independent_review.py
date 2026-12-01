"""Saved independent-replica estimands for diffusion and coupling."""

import json

import pandas as pd

from ..contracts.statistics import CONTRAST_SOURCES
from . import prototype_data as data
from . import prototype_draw as draw
from . import prototype_review
from .scalar_review import scalar_pages


def publish_independent_review(cfg, statistics, destination, systems, *, figure_id, synthetic=False):
    """Retain fit and pair provenance while displaying saved replicate estimands."""
    family = "diffusion" if figure_id == "membrane.diffusion" else "coupling"
    _, folder, replica_file, comparison_file, keys, _ = next(
        item for item in CONTRAST_SOURCES if item[0] == family)
    systems, labels, colors, products, manifest = prototype_review.review_inputs(
        cfg, statistics, systems, synthetic=synthetic, families=(family,))
    replicas = products.read(f"{folder}/{replica_file}.parquet")
    replicas = replicas.loc[replicas.system.isin(systems)].copy()
    raw = products.read(f"{folder}/{comparison_file}.parquet")
    differences = data.contrast(raw, systems, list(keys))
    if family == "coupling":
        replicas["mean"] = replicas.pearson_block_r
    else:
        replicas["mean"] = replicas.value
    if replicas.empty or replicas.duplicated(["system", "replicate", *keys]).any():
        raise ValueError(f"Invalid saved {family} replica identities")
    for table in (replicas, differences):
        table["group"] = table[list(keys)].apply(
            lambda row: json.dumps(row.to_dict(), sort_keys=True), axis=1)
        table["metric"] = family
        table["units"] = "nm²/ns" if family == "diffusion" else "Pearson r"
    differences["adjusted"] = False
    identities = pd.concat([table[["metric", "group", "units"]] for table in (replicas, differences)]).drop_duplicates()
    return prototype_review.publish_pages(destination, products, {
        "replica_values": replicas, "contrast_values": differences,
    }, [scalar_pages(replicas, differences, identities, systems, labels, colors, figure_id)], {
        "systems": systems, "labels": labels, "colors": colors, "synthetic": synthetic,
        "figure_id": figure_id,
    }, manifest.state, code=(__file__, data.__file__, draw.__file__, prototype_review.__file__))
