"""Explicit review-only entry point for the three #321 saved-data compositions."""

from pathlib import Path
from tempfile import TemporaryDirectory

import matplotlib.pyplot as plt

from ..config import system_label
from ..contracts.sequence_annotations import sequence_annotations
from ..core.persistence import atomic_json, publish_directory
from ..statistics.dependencies import output_receipt
from ..statistics.evidence import file_digest
from ..statistics.manifest import read_statistics_manifest
from . import prototype_data as data
from . import prototype_draw as draw


def publish_review(cfg, statistics, destination, systems, *, synthetic=False, replica_views=False):
    """Render and transactionally publish review figures, CSVs and a source receipt."""
    statistics = Path(statistics).resolve()
    destination = Path(destination).resolve()
    if (statistics == destination or destination in statistics.parents
            or statistics in destination.parents):
        raise ValueError("Review destination must be outside the saved statistics generation")
    systems = tuple(systems)
    order = tuple(cfg["systems"])
    if len(systems) != 2 or len(set(systems)) != 2 or not set(systems) <= set(order):
        raise ValueError("Select two distinct configured systems in subtraction order")
    manifest_path = statistics / "manifest.json"
    manifest_digest = file_digest(manifest_path) if manifest_path.is_file() else None
    manifest = read_statistics_manifest(manifest_path)
    if (not synthetic and not manifest.complete) or manifest.state in {"invalid", "incomplete"} or any(
            manifest.family_disabled(family) for family in ("time_series", "profiles", "lipid_contacts")):
        raise ValueError("Review requires a complete, available statistics generation")

    # Presentation settings are intentionally absent from all numerical dependencies.
    plots = cfg.get("plots", {})
    annotations = sequence_annotations(plots)
    labels = [system_label(cfg, system) for system in systems]
    colors = tuple(cfg["systems"][system].get("color") or (draw.TEAL, draw.RUST)[order.index(system) % 2]
                   for system in systems)
    species_order = list(cfg.get("analyses", {}).get("lipid_contacts", {}).get("species_selections", {}))
    products = data.SavedProducts(statistics, synthetic=synthetic)
    products.digests["manifest.json"] = manifest_digest
    products.validate_evidence()
    forest_species = list(cfg.get("analyses", {}).get("bilayer_normal", {}).get("species_selections", {}))
    forest = data.bilayer(products, systems, forest_species)
    means, comparisons, axis, regions = data.dssp(products, systems, plots)
    absolute, enrichment = data.lipid(products, systems)
    replica_angles, replica_dssp, replica_lipids = (data.replicas(products, systems, forest, axis)
                                                   if replica_views else (None, None, None))
    lipid_norm = draw.enrichment_norm(absolute, replica_lipids) if replica_views else draw.enrichment_norm(absolute)
    destination.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=".composition-review-", dir=destination.parent) as temp:
        staging = Path(temp) / "review"
        staging.mkdir()
        tables = {
            "bilayer_normal_values": forest, "dssp_absolute_values": means,
            "dssp_contrast_values": comparisons, "dssp_sequence_axis": axis,
            "dssp_regions": regions, "lipid_absolute_values": absolute,
            "lipid_contrast_values": enrichment,
        }
        if replica_views:
            tables.update(bilayer_normal_replica_values=replica_angles, dssp_replica_values=replica_dssp,
                          lipid_replica_values=replica_lipids)
        for name, table in tables.items():
            table.to_csv(staging / f"{name}.csv", index=False)
        with plt.rc_context(draw.STYLE):
            pages = [
                draw.forest_pages(forest, labels, colors),
                ((f"dssp_chain_{index:02d}_{page:02d}", fig)
                 for index, page, fig in draw.dssp_pages(
                     means, comparisons, axis, regions, systems, labels, colors, annotations, replica_dssp)),
                draw.lipid_pages(absolute, enrichment, systems, labels, colors, species_order,
                                 absolute_norm=lipid_norm),
            ]
            if replica_views:
                pages.extend([draw.replica_angle_pages(replica_angles, systems, labels, colors),
                              draw.replica_lipid_pages(replica_lipids, systems, labels, colors, species_order,
                                                      absolute_norm=lipid_norm)])
            for composition in pages:
                for name, fig in composition:
                    try:
                        if synthetic:
                            fig.text(.99, .006, "SYNTHETIC FIXTURE · SIMULATION RESULTS UNAVAILABLE",
                                     ha="right", fontsize=8)
                        # Agg versions differ in truncating a floating-point canvas extent.
                        # Round to the intended raster size, then nudge the inch conversion
                        # upward by one ULP so truncation cannot drop a pixel.
                        import numpy as np

                        original_size = fig.get_size_inches().copy()
                        pixels = np.rint(original_size * 200)
                        try:
                            fig.set_size_inches(np.nextafter(pixels / 200, np.inf))
                            fig.savefig(staging / f"{name}.png", dpi=200)
                        finally:
                            fig.set_size_inches(original_size)
                        fig.savefig(staging / f"{name}.svg", metadata={"Date": None})
                    finally:
                        plt.close(fig)
        for source, digest in products.digests.items():
            path = statistics / source
            if (file_digest(path) if path.is_file() else None) != digest:
                raise ValueError(f"Saved product changed during publication: {source}")
        atomic_json(staging / "dependencies.json", {
            "dependencies": {
                "inputs": products.digests, "statistics_state": manifest.state,
                "presentation": {
                    "systems": systems, "labels": labels, "colors": colors,
                    "species_order": species_order, "bilayer_species_order": forest_species,
                    "sequence_annotations": annotations, "synthetic": synthetic, "replica_views": replica_views,
                },
                "code": {module.name: file_digest(module) for module in
                         [Path(__file__), Path(data.__file__), Path(draw.__file__)]},
            },
            "outputs": output_receipt(staging),
        })
        with publish_directory(staging, destination, destination.parent / ".archives", destination.name):
            pass
    return destination
