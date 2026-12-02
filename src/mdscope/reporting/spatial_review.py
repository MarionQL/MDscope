"""Replica spatial density/enrichment from saved molecule anchor histograms."""

import json

import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize
import numpy as np
import pandas as pd

from . import prototype_data as data
from . import prototype_draw as draw
from . import prototype_review
from .replica_products import replica_paths, read_replica, replica_source, read_json_product


def spatial_pages(maps, systems, labels, colors):
    """Keep every replica map and share compatible absolute scales."""
    limits = {
        (group, field): max((np.nanmax(item[field]) for _, _, item in maps
                            if item["_scale_group"] == group and np.isfinite(item[field]).any()), default=1.)
        for group in {item["_scale_group"] for _, _, item in maps}
        for field in ("density_per_nm2", "enrichment_fold")
    }
    for number, (system, replicate, item) in enumerate(maps, 1):
        n = len(item["species"])
        for start in range(0, n, 3):
            fig, axes = plt.subplots(2, min(3, n - start), figsize=(11, 7.2), squeeze=False,
                                     layout="constrained")
            fig.get_layout_engine().set(rect=(0, .06, 1, .94))
            color = colors[systems.index(system)]
            cmap = LinearSegmentedColormap.from_list("condition", ["white", color]).with_extremes(bad=draw.MISSING)
            for j, index in enumerate(range(start, min(start + 3, n))):
                for i, field in enumerate(("density_per_nm2", "enrichment_fold")):
                    ax = axes[i, j]
                    mesh = ax.pcolormesh(item["x_edges_A"], item["y_edges_A"],
                                         np.ma.masked_invalid(item[field][index].T), cmap=cmap,
                                         norm=Normalize(0, max(1, limits[item["_scale_group"], field])), shading="flat")
                    ax.set_title(f"{item['species'][index]} · {item['leaflet'][index]}", fontweight="bold")
                    ax.set(xlabel="Local x (Å)", ylabel="Local y (Å)", aspect="equal")
                    label = "Lipids/nm²" if i == 0 else "Enrichment (random mixing = 1)"
                    cb = fig.colorbar(mesh, ax=ax, orientation="horizontal", label=label)
                    if i == 1:
                        cb.ax.axvline(1, color="black", lw=.8, ls="--")
            fig.suptitle(f"Molecular distributions · {labels[systems.index(system)]} · {replicate}\n"
                         "Replica density and enrichment · descriptive", fontweight="bold")
            yield f"molecular_distributions.spatial_atlas__replica-{number}__page-{start // 3 + 1}", fig


def publish_spatial_review(cfg, statistics, destination, systems, *, synthetic=False):
    systems, labels, colors, products, manifest = prototype_review.review_inputs(
        cfg, statistics, systems, synthetic=synthetic, families=())
    maps, rows = [], []
    for system, replicate, path in replica_paths(products, manifest, systems):
        source = path / "extensions/molecular_distributions/lipid_density_maps.npz"
        if not replica_source(products, source):
            continue
        item = read_replica(products, source, arrays=True)
        audit = read_json_product(products, source.parent / "selection_audit.json")
        if not audit.get("map_rotation") or not audit.get("map_density_units"):
            raise ValueError("Spatial map coordinate basis or units missing")
        settings = audit.get("settings", {})
        item["_scale_group"] = json.dumps({
            "basis": audit["map_rotation"], "units": audit["map_density_units"],
            "direction": settings.get("map_reference_direction"),
            "x_edges_A": item["x_edges_A"].tolist(), "y_edges_A": item["y_edges_A"].tolist(),
        }, sort_keys=True)
        for axis in ("x", "y"):
            edges = item[f"{axis}_edges_A"]
            if not np.isfinite(edges).all() or np.any(np.diff(edges) <= 0):
                raise ValueError("Invalid saved spatial bin edges")
        expected = (len(item["species"]), len(item["x_edges_A"]) - 1, len(item["y_edges_A"]) - 1)
        if any(item[field].shape != expected for field in ("density_per_nm2", "enrichment_fold")):
            raise ValueError("Saved spatial array/identity mismatch")
        if len(set(zip(item["species"], item["leaflet"]))) != expected[0]:
            raise ValueError("Duplicate saved spatial species/leaflet")
        maps.append((system, replicate, item))
        for index, (species, leaflet) in enumerate(zip(item["species"], item["leaflet"])):
            for x, y in np.ndindex(expected[1:]):
                rows.append((system, replicate, species, leaflet, x, y,
                             item["x_edges_A"][x], item["x_edges_A"][x + 1],
                             item["y_edges_A"][y], item["y_edges_A"][y + 1],
                             item["density_per_nm2"][index, x, y], item["enrichment_fold"][index, x, y]))
    if not maps:
        raise ValueError("No saved molecular spatial maps")
    values = pd.DataFrame(rows, columns=["system", "replicate", "species", "leaflet", "x_bin", "y_bin",
                                        "x_low_A", "x_high_A", "y_low_A", "y_high_A", "density_per_nm2", "enrichment_fold"])
    return prototype_review.publish_pages(destination, products, {"spatial_values": values},
        [spatial_pages(maps, systems, labels, colors)], {
            "systems": systems, "labels": labels, "colors": colors, "synthetic": synthetic,
        }, manifest.state, code=(__file__, data.__file__, draw.__file__, prototype_review.__file__))
