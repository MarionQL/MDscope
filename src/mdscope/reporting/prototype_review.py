"""Explicit review-only entry point for the three #321 saved-data compositions."""

from pathlib import Path
from tempfile import TemporaryDirectory

import matplotlib.pyplot as plt
import numpy as np

from ..config import system_label
from ..contracts.sequence_annotations import sequence_annotations
from ..core.persistence import atomic_json, publish_directory
from ..statistics.dependencies import output_receipt
from ..statistics.evidence import file_digest
from ..statistics.manifest import read_statistics_manifest
from . import prototype_data as data
from . import prototype_draw as draw


def review_inputs(cfg, statistics, systems, *, synthetic, families):
    """Open the saved generation and resolve configured condition presentation."""
    statistics = Path(statistics).resolve()
    systems = tuple(systems)
    order = tuple(cfg["systems"])
    if len(systems) != 2 or len(set(systems)) != 2 or not set(systems) <= set(order):
        raise ValueError("Select two distinct configured systems in subtraction order")
    manifest_path = statistics / "manifest.json"
    manifest_digest = file_digest(manifest_path) if manifest_path.is_file() else None
    manifest = read_statistics_manifest(manifest_path)
    if (not synthetic and not manifest.complete) or manifest.state in {"invalid", "incomplete"} or any(
            manifest.family_disabled(family) for family in families):
        raise ValueError("Review requires a complete, available statistics generation")

    labels = [system_label(cfg, system) for system in systems]
    colors = tuple(cfg["systems"][system].get("color") or (draw.TEAL, draw.RUST)[order.index(system) % 2]
                   for system in systems)
    products = data.SavedProducts(statistics, synthetic=synthetic)
    products.digests["manifest.json"] = manifest_digest
    products.validate_evidence()
    return systems, labels, colors, products, manifest


def publish_review(cfg, statistics, destination, systems, *, synthetic=False, replica_views=False):
    """Render and transactionally publish review figures, CSVs and a source receipt."""
    systems, labels, colors, products, manifest = review_inputs(
        cfg, statistics, systems, synthetic=synthetic, families=("time_series", "profiles", "lipid_contacts"))
    # Presentation settings are intentionally absent from all numerical dependencies.
    plots = cfg.get("plots", {})
    annotations = sequence_annotations(plots)
    species_order = list(cfg.get("analyses", {}).get("lipid_contacts", {}).get("species_selections", {}))
    forest_species = list(cfg.get("analyses", {}).get("bilayer_normal", {}).get("species_selections", {}))
    forest = data.bilayer(products, systems, forest_species)
    means, comparisons, axis, regions = data.dssp(products, systems, plots)
    absolute, enrichment = data.lipid(products, systems)
    replica_angles, replica_dssp, replica_lipids = (data.replicas(products, systems, forest, axis)
                                                   if replica_views else (None, None, None))
    lipid_norm = draw.enrichment_norm(absolute, replica_lipids) if replica_views else draw.enrichment_norm(absolute)
    tables = {
        "bilayer_normal_values": forest, "dssp_absolute_values": means,
        "dssp_contrast_values": comparisons, "dssp_sequence_axis": axis,
        "dssp_regions": regions, "lipid_absolute_values": absolute,
        "lipid_contrast_values": enrichment,
    }
    if replica_views:
        tables.update(bilayer_normal_replica_values=replica_angles, dssp_replica_values=replica_dssp,
                      lipid_replica_values=replica_lipids)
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
    return publish_pages(destination, products, tables, pages, {
        "systems": systems, "labels": labels, "colors": colors,
        "species_order": species_order, "bilayer_species_order": forest_species,
        "sequence_annotations": annotations, "synthetic": synthetic, "replica_views": replica_views,
    }, manifest.state, code=(__file__, data.__file__, draw.__file__))


def publish_reference(cfg, statistics, destination, systems, *, figure_id, synthetic=False):
    """Run only the saved-product prerequisites for one reference composition."""
    family = {"bilayer_normal.angle_effects": "time_series", "dssp.state_profiles": "profiles"}[figure_id]
    systems, labels, colors, products, manifest = review_inputs(
        cfg, statistics, systems, synthetic=synthetic, families=(family,))
    plots = cfg.get("plots", {})
    if family == "time_series":
        order = list(cfg.get("analyses", {}).get("bilayer_normal", {}).get("species_selections", {}))
        forest = data.bilayer(products, systems, order)
        tables = {"bilayer_normal_values": forest}
        pages = draw.forest_pages(forest, labels, colors)
        details = {"species_order": order}
    else:
        annotations = sequence_annotations(plots)
        means, contrasts, axis, regions = data.dssp(products, systems, plots)
        tables = {"dssp_absolute_values": means, "dssp_contrast_values": contrasts,
                  "dssp_sequence_axis": axis, "dssp_regions": regions}
        pages = ((f"dssp_chain_{index:02d}_{page:02d}", fig)
                 for index, page, fig in draw.dssp_pages(
                     means, contrasts, axis, regions, systems, labels, colors, annotations))
        details = {"sequence_annotations": annotations}
    return publish_pages(destination, products, tables, [pages], {
        "figure_id": figure_id, "systems": systems, "labels": labels, "colors": colors,
        "synthetic": synthetic, **details,
    }, manifest.state, code=(__file__, data.__file__, draw.__file__))


def publish_pages(destination, products, tables, pages, presentation, statistics_state, *, code):
    """Publish a fixed-canvas review and its exact saved-input dependencies."""
    destination = Path(destination).resolve()
    if (products.folder == destination or destination in products.folder.parents
            or products.folder in destination.parents):
        raise ValueError("Review destination must be outside the saved statistics generation")
    destination.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=".composition-review-", dir=destination.parent) as temp:
        staging = Path(temp) / "review"
        staging.mkdir()
        from . import replica_products, scalar_review
        modules = set(code) | {__file__, data.__file__, draw.__file__,
                               replica_products.__file__, scalar_review.__file__}
        missing_sources = [source for source, digest in products.digests.items()
                           if digest is None and source.startswith("../")]
        if missing_sources:
            import pandas as pd
            tables = {**tables, "missing_expected_sources": pd.DataFrame({"source": missing_sources, "status": "missing"})}
        for name, table in tables.items():
            table.to_csv(staging / f"{name}.csv", index=False)
        with plt.rc_context(draw.STYLE):
            for composition in pages:
                for name, fig in composition:
                    try:
                        if missing_sources:
                            fig.text(.01, .006, f"Missing expected replica products: {len(missing_sources)}; see coverage export",
                                     fontsize=8, ha="left")
                        if presentation["synthetic"]:
                            fig.text(.99, .006, "SYNTHETIC FIXTURE · SIMULATION RESULTS UNAVAILABLE",
                                     ha="right", fontsize=8)
                        # Agg versions differ in truncating a floating-point canvas extent.
                        # Round to the intended raster size, then nudge the inch conversion
                        # upward by one ULP so truncation cannot drop a pixel.
                        original_size = fig.get_size_inches().copy()
                        pixels = np.rint(original_size * 200)
                        try:
                            fig.set_size_inches(np.nextafter(pixels / 200, np.inf))
                            fig.savefig(staging / f"{name}.png", dpi=200)
                        finally:
                            fig.set_size_inches(original_size)
                        fig.savefig(staging / f"{name}.svg", metadata={"Date": None})
                        # The source vector PDF is the publication page. Report
                        # books concatenate these pages without image scraping or
                        # lossy raster recomposition.
                        fig.savefig(staging / f"{name}.pdf", metadata={
                            "CreationDate": None, "ModDate": None,
                        })
                    finally:
                        plt.close(fig)
        for source, digest in products.digests.items():
            path = products.folder / source
            if (file_digest(path) if path.is_file() else None) != digest:
                raise ValueError(f"Saved product changed during publication: {source}")
        # Cross-composition snapshots are checked again just before the
        # catalog transaction commits; standalone reviews need no session.
        data.register_catalog_sources(products)
        atomic_json(staging / "dependencies.json", {
            "dependencies": {
                "inputs": products.digests, "statistics_state": statistics_state,
                "presentation": presentation,
                "code": {Path(module).name: file_digest(Path(module)) for module in modules},
            },
            "outputs": output_receipt(staging),
        })
        with publish_directory(staging, destination, destination.parent / ".archives", destination.name):
            pass
    return destination


def publish_lipid_review(cfg, statistics, destination, systems, *, synthetic=False, figure_id=None):
    """Render all available lipid metric/level panels from the same saved reads."""
    systems, labels, colors, products, manifest = review_inputs(
        cfg, statistics, systems, synthetic=synthetic, families=("lipid_contacts",))
    raw = products.read("lipid_contacts/system_statistics.parquet")
    differences = products.read("lipid_contacts/system_comparisons.parquet")
    evidence = products.read("evidence/families/lipid_contacts.parquet", optional=True)
    from ..statistics.lipid_contacts import METRICS

    species_order = list(cfg.get("analyses", {}).get("lipid_contacts", {}).get("species_selections", {}))
    tables, pages = {}, []
    for level, metric in sorted(set(zip(raw.level, raw.metric))):
        if level not in {"species", "class"} or metric not in METRICS:
            raise ValueError(f"Unknown saved lipid-contact identity: {level}, {metric}")
        composition = ("lipid_contacts.enrichment_atlas" if metric == "enrichment"
                       else "lipid_contacts.neighbor_count_atlas")
        if figure_id is not None and figure_id != composition:
            continue
        means, comparisons = data.lipid_rows(raw, differences, evidence, systems, level, metric)
        if means.empty and comparisons.empty:
            continue
        tables[f"{level}_{metric}_absolute_values"] = means
        tables[f"{level}_{metric}_contrast_values"] = comparisons
        pages.append(draw.lipid_pages(means, comparisons, systems, labels, colors, species_order,
                                     metric=metric, level=level))
    if not pages:
        raise ValueError("No saved lipid-contact panels for the selected conditions")
    return publish_pages(destination, products, tables, pages, {
        "systems": systems, "labels": labels, "colors": colors, "synthetic": synthetic,
        "species_order": species_order, "figure_id": figure_id,
    }, manifest.state, code=(__file__, data.__file__, draw.__file__))
