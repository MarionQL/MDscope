"""Shared-model state populations and diagnostics from saved products."""

import os

from . import prototype_data as data
from . import prototype_draw as draw
from . import prototype_review
from .replica_products import read_replica
from .scalar_review import scalar_pages
from .integrative_review import qc_pages


def publish_state_review(cfg, statistics, destination, systems, *, synthetic=False, figure_id="shared_states.populations"):
    systems, labels, colors, products, manifest = prototype_review.review_inputs(
        cfg, statistics, systems, synthetic=synthetic, families=())
    folder = products.folder.parent / "shared_states"
    replicas = read_replica(products, folder / "replicate_populations.parquet")
    conditions = read_replica(products, folder / "system_populations.parquet")
    centroids = read_replica(products, folder / "state_centroids.parquet")
    diagnostics = read_replica(products, folder / "sampling_diagnostics.parquet")
    replicas = replicas.loc[replicas.system.isin(systems)].copy()
    if figure_id == "shared_states.sampling":
        diagnostics = diagnostics.loc[diagnostics.system.isin(systems)].copy()
        diagnostics["n_frames"] = diagnostics.frames
        if "block_frames" in diagnostics:
            diagnostics["block_length_frames"] = diagnostics.block_frames
        return prototype_review.publish_pages(destination, products, {
            "state_sampling_values": diagnostics, "shared_centroids": centroids,
        }, [qc_pages(diagnostics, systems, labels, colors, figure_id=figure_id)], {
            "systems": systems, "labels": labels, "colors": colors, "synthetic": synthetic,
        }, manifest.state, code=(__file__, data.__file__, draw.__file__, prototype_review.__file__))
    comparisons_path = folder / "full_population_comparisons.parquet"
    if not comparisons_path.is_file():
        raise ValueError("No saved full-window state population contrasts")
    raw = read_replica(products, comparisons_path).assign(
        source_path=os.path.relpath(comparisons_path, products.folder))
    differences = data.contrast(raw, systems, ["state"]).assign(adjusted=False)
    for table in (replicas, differences):
        table["metric"] = "state population"
        table["group"] = table.state.astype(str)
        table["units"] = "fraction"
    replicas["mean"] = replicas.fraction
    identities = replicas[["metric", "group", "units"]].drop_duplicates()
    return prototype_review.publish_pages(destination, products, {
        "state_replica_values": replicas, "state_condition_values": conditions,
        "state_contrast_values": differences, "shared_centroids": centroids, "sampling_diagnostics": diagnostics,
    }, [scalar_pages(replicas, differences, identities, systems, labels, colors, "shared_states.populations")], {
        "systems": systems, "labels": labels, "colors": colors, "synthetic": synthetic,
    }, manifest.state, code=(__file__, data.__file__, draw.__file__, prototype_review.__file__))
