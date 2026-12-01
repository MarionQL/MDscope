"""Saved interaction effects with exact row grains and metric units."""

import pandas as pd

from ..contracts.statistics import INTERACTION_METRICS
from ..registry import statistical_variable_owner
from . import prototype_data as data
from . import prototype_draw as draw
from . import prototype_review
from .scalar_review import scalar_pages


def prepare_interactions(cfg, products, systems, figure_id):
    """Keep atomic, residue, and molecule interaction identities distinct."""
    owner, composition = figure_id.split(".", 1)
    kinds = {
        "salt_bridges": ("salt_bridges",),
        "lipid_hydrogen_bonds": ("lipid_hydrogen_bonds",),
        "hydrogen_bonds": ("hydrogen_bonds",),
        "ligand_contacts": (("ligand_residue",) if composition == "residue_atlas"
                            else ("ligand_atom_residue", "ligand_atom_atom")),
    }[owner]
    replicas = products.read("interactions/replicate_interaction_metrics.parquet")
    comparisons = products.read("interactions/system_interaction_comparisons.parquet")
    keys = ["interaction_type", "interaction", "metric"]
    replicas = replicas.loc[replicas.system.isin(systems) & replicas.interaction_type.isin(kinds)].copy()
    comparisons = comparisons.loc[comparisons.interaction_type.isin(kinds)].copy()
    unknown = (set(replicas.metric) | set(comparisons.metric)) - set(INTERACTION_METRICS)
    if unknown:
        raise ValueError(f"Unknown saved interaction metrics: {sorted(unknown)}")
    if replicas.empty:
        raise ValueError(f"No saved interactions for {figure_id}")
    if replicas.duplicated(["system", "replicate", *keys]).any():
        raise ValueError("Duplicate saved replica interaction")
    differences = data.contrast(comparisons, systems, keys)
    evidence = products.read(f"evidence/families/{owner}.parquet", optional=True)
    differences = data.attach_adjusted(differences, evidence, keys, "saved")
    for table in (replicas, differences):
        table["units"] = [
            statistical_variable_owner(cfg, "interactions", {
                "interaction_type": kind, "metric": metric})[1]
            for kind, metric in zip(table.interaction_type, table.metric)
        ]
        table["group"] = table.interaction_type + " · " + table.interaction
    replicas["mean"] = replicas.value
    identities = pd.concat([t[["metric", "group", "units"]] for t in (replicas, differences)]).drop_duplicates()
    return replicas, differences, identities


def publish_interaction_review(cfg, statistics, destination, systems, *, figure_id, synthetic=False):
    """Show saved replica values and atomic or molecular intervals without aggregation."""
    systems, labels, colors, products, manifest = prototype_review.review_inputs(
        cfg, statistics, systems, synthetic=synthetic, families=("interactions",))
    replicas, differences, identities = prepare_interactions(cfg, products, systems, figure_id)
    return prototype_review.publish_pages(destination, products, {
        "replica_values": replicas, "contrast_values": differences, "interaction_identities": identities,
    }, [scalar_pages(replicas, differences, identities, systems, labels, colors, figure_id)],
        {"systems": systems, "labels": labels, "colors": colors, "synthetic": synthetic,
         "figure_id": figure_id}, manifest.state,
        code=(__file__, data.__file__, draw.__file__, prototype_review.__file__))
