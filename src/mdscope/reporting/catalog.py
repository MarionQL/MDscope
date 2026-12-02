"""Canonical selection and rendering bindings for the replacement catalog."""

from functools import partial
from pathlib import Path
from tempfile import TemporaryDirectory

from ..core.persistence import atomic_json, publish_directory
from .density_review import publish_density_review
from .dssp_diversity_review import publish_diversity_review, publish_dssp_replicas
from .prototype_review import publish_lipid_review, publish_reference
from .scalar_review import publish_scalar_review
from .sequence_review import publish_sequence_review
from .interaction_review import publish_interaction_review
from .saved_curves import publish_rdf_review
from .temporal_review import publish_temporal_review
from .spatial_review import publish_spatial_review
from .survival_review import publish_survival_review, publish_solvation_traces
from .hbond_review import publish_hbond_review
from .independent_review import publish_independent_review
from .single_origin_review import publish_single_origin_review
from .integrative_review import publish_qc_review, publish_response_review
from .state_review import publish_state_review
from .potassium_review import publish_potassium_review
from .contact_review import publish_contact_review, publish_contact_summary
from .snapshot_review import publish_snapshot_review
from .autocorrelation_review import publish_autocorrelation_review
from .distance_matrix_review import publish_distance_matrix_review
from .interaction_episode_review import publish_episode_review
from .motif_joint_review import publish_ramachandran_review, publish_height_occlusion_review
from .prototype_data import (SavedProducts, register_catalog_sources, saved_read_session,
                             verify_catalog_sources)

# The owner is part of the stable ID. Keep the legacy production registry live
# until cutover; the replacement dispatcher and its clients use this catalog.
COMPOSITIONS = {
    "density_1d.snapshot": publish_snapshot_review,
    "quality_control.autocorrelation": publish_autocorrelation_review,
    "residue_membrane_distance.temporal_matrix": publish_distance_matrix_review,
    "motif_environment.ramachandran": publish_ramachandran_review,
    "motif_environment.height_occlusion_joint": publish_height_occlusion_review,
    **{name: partial(publish_episode_review, figure_id=name)
       for name in ("salt_bridges.occupancy_heatmap", "salt_bridges.lifetime_distribution",
                    "hydrogen_bonds.occupancy_heatmap", "hydrogen_bonds.lifetime_distribution",
                    "lipid_hydrogen_bonds.occupancy_heatmap",
                    "lipid_hydrogen_bonds.lifetime_distribution")},
    "membrane.single_origin_diffusion": publish_single_origin_review,
    **{name: partial(publish_temporal_review, figure_id=name)
       for name in ("rmsd.temporal", "radius_of_gyration.temporal",
                    "membrane.temporal", "bilayer_normal.temporal",
                    "dssp.temporal", "lipid_contacts.temporal",
                    "molecular_distributions.temporal")},
    "molecular_contacts.region_cohort_atlas": publish_contact_review,
    "molecular_contacts.region_summary": publish_contact_summary,
    "potassium_bridge_audit.coordination_rdf": publish_potassium_review,
    "integrative.residue_response": publish_response_review,
    "quality_control.replica_sampling": publish_qc_review,
    "shared_states.populations": publish_state_review,
    "shared_states.sampling": partial(publish_state_review, figure_id="shared_states.sampling"),
    "molecular_distributions.spatial_atlas": publish_spatial_review,
    "solvation.residence_survival": publish_survival_review,
    "solvation.count_traces": publish_solvation_traces,
    **{identifier: partial(publish_hbond_review, figure_id=identifier)
       for identifier in ("hydrogen_bonds.connectivity", "hydrogen_bonds.participation")},
    "solvation.rdf_profiles": publish_rdf_review,
    **{identifier: partial(publish_independent_review, figure_id=identifier)
       for identifier in ("membrane.diffusion", "coupling_screen.associations")},
    "bilayer_normal.angle_effects": partial(publish_reference, figure_id="bilayer_normal.angle_effects"),
    "density_1d.profiles": publish_density_review,
    "dssp.state_profiles": partial(publish_reference, figure_id="dssp.state_profiles"),
    "dssp.diversity_regions": publish_diversity_review,
    "dssp.replica_distributions": publish_dssp_replicas,
    "lipid_contacts.enrichment_atlas": partial(publish_lipid_review, figure_id="lipid_contacts.enrichment_atlas"),
    "lipid_contacts.neighbor_count_atlas": partial(publish_lipid_review, figure_id="lipid_contacts.neighbor_count_atlas"),
    **{identifier: partial(publish_scalar_review, figure_id=identifier) for identifier in (
        "lipid_contacts.scalar_effects", "molecular_distributions.scalar_effects",
        "rmsd.distribution_effects", "radius_of_gyration.distribution_effects", "membrane.geometry",
        "bilayer_normal.diagnostics", "helix_geometry.orientation", "protein_interface.geometry_effects",
        "glycan_conformation.shape_association", "motif_environment.fingerprint", "local_membrane.local_bulk",
        "local_environment.composition_fingerprint", "lipid_enrichment.shell_atlas",
        "solvation.coordination", "solvation.bridges", "hydration.compartment_site_profiles",
    )},
    **{identifier: partial(publish_sequence_review, figure_id=identifier) for identifier in (
        "rmsf.residue_profile", "sasa.residue_accessibility", "sasa.burial", "membrane_order.tail_profiles",
        "residue_membrane_distance.sequence_profile", "residue_environment.occlusion_hydration",
        "protein_interface.contact_atlas",
    )},
    **{identifier: partial(publish_interaction_review, figure_id=identifier) for identifier in (
        "salt_bridges.interaction_atlas", "lipid_hydrogen_bonds.interaction_atlas",
        "hydrogen_bonds.atomic_effects", "ligand_contacts.residue_atlas", "ligand_contacts.atom_atlas",
    )},
}


def assemble_pdf_reports(staging, figure_ids, table_results=None):
    """Build selected scientific/QC PDF books from the completed vector page files.

    A source page retains the exact composition identity and byte digest. These
    are assembled inside the outer catalog staging directory, so any failure
    leaves the previously published generation intact.
    """
    import re

    from pypdf import PdfReader, PdfWriter

    from .table_reports import file_digest, pdf_digest

    groups = {}
    for identifier in figure_ids:
        owner = identifier.split(".", 1)[0]
        folder = staging / owner / identifier
        pages = sorted(folder.glob("*.pdf"), key=lambda path: [
            int(part) if part.isdigit() else part for part in re.split(r"(\d+)", path.name)
        ])
        if not pages:
            raise ValueError(f"Selected composition has no source vector PDF: {identifier}")
        report_type = ("quality_control" if owner == "quality_control"
                       or identifier in {"shared_states.sampling", "bilayer_normal.diagnostics"}
                       else "scientific")
        for page in pages:
            groups.setdefault(report_type, []).append({
                "figure_id": identifier,
                "source": page.relative_to(staging).as_posix(),
                "sha256": pdf_digest(page), "page_count": 1,
            })

    # Full-precision analysis tables are already published PDFs. Append their
    # pages as native vectors, retaining the source IDs and distinct table
    # identity in the report receipt, never rerendering exported CSVs.
    for analysis, record in sorted((table_results or {}).items()):
        if record["status"] != "complete":
            continue
        source = staging / "tables" / analysis / record["pdf"]
        count = len(PdfReader(source, strict=True).pages)
        if count != record["page_count"]:
            raise ValueError(f"Saved table PDF page count changed: {analysis}")
        groups.setdefault("scientific", []).append({
            "table_analysis": analysis, "source_ids": record["source_ids"],
            "source": source.relative_to(staging).as_posix(),
            "sha256": pdf_digest(source), "page_count": count,
        })

    reports = {}
    for name, pages in groups.items():
        directory = staging / "reports"
        directory.mkdir(exist_ok=True)
        output = directory / f"{name}.pdf"
        writer = PdfWriter()
        try:
            for page in pages:
                path = staging / page["source"]
                if file_digest(path) != page["sha256"]:
                    raise ValueError(f"Source PDF changed during assembly: {path}")
                writer.append(str(path))
            writer.add_metadata({"/Title": f"MDscope {name.replace('_', ' ')} figures",
                                 "/Creator": "MDscope"})
            with output.open("wb") as stream:
                writer.write(stream)
        finally:
            writer.close()
        reports[name] = {"path": output.relative_to(staging).as_posix(),
                         "page_count": sum(page["page_count"] for page in pages),
                         "sha256": pdf_digest(output), "source_pages": pages}
    return reports


def publish_catalog(cfg, statistics, destination, systems, figure_ids, *,
                    synthetic=False, table_analyses=()):
    """Resolve exact IDs and publish the selected compositions as one review."""
    figure_ids = tuple(figure_ids)
    table_analyses = tuple(table_analyses)
    if len(set(table_analyses)) != len(table_analyses):
        raise ValueError("Duplicate selected statistical table analysis")
    if len(set(figure_ids)) != len(figure_ids):
        raise ValueError("Duplicate composition ID")
    unknown = set(figure_ids) - COMPOSITIONS.keys()
    if unknown:
        raise ValueError(f"Unknown composition IDs: {sorted(unknown)}")
    destination = Path(destination).resolve()
    statistics = Path(statistics).resolve()
    if (destination == statistics or destination in statistics.parents
            or statistics in destination.parents):
        raise ValueError("Review destination must be outside the saved statistics generation")
    destination.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=".catalog-review-", dir=destination.parent) as temporary:
        staging = Path(temporary) / "figures"
        staging.mkdir()
        with saved_read_session() as reads:
            for identifier in figure_ids:
                owner, _ = identifier.split(".", 1)
                COMPOSITIONS[identifier](cfg, statistics, staging / owner / identifier,
                                         systems, synthetic=synthetic)
            table_results = {}
            if table_analyses:
                from ..statistics.evidence import file_digest
                from ..statistics.manifest import read_statistics_manifest
                from .statistical_tables import render_statistical_reports

                # Tables consume canonical saved products through the same
                # single-generation reader used by scientific figure pages.
                if statistics.parent.name != "project_summary":
                    raise ValueError("Analysis tables need project_summary/statistics")
                facts = read_statistics_manifest(statistics / "manifest.json")
                if not synthetic and facts.state != "complete":
                    raise ValueError("Analysis tables require completed saved statistics")
                products = SavedProducts(statistics, synthetic=synthetic)
                if not synthetic:
                    products.validate_evidence()
                manifest_path = statistics / "manifest.json"
                products.digests["manifest.json"] = (
                    file_digest(manifest_path) if manifest_path.is_file() else None)
                table_results = render_statistical_reports(
                    cfg, statistics.parent.parent,
                    destination=staging / "tables", analysis_filter=table_analyses,
                    read_saved=products.read)
                register_catalog_sources(products)
            verify_catalog_sources(reads)
            reports = assemble_pdf_reports(staging, figure_ids, table_results)
            atomic_json(staging / "catalog.json", {
                "figure_ids": figure_ids, "table_analyses": table_analyses,
                "table_results": table_results, "saved_table_reads": reads["reads"],
                "saved_table_cache_hits": reads["hits"], "cache_limit_bytes": reads["max_bytes"],
                "tracked_saved_sources": len(reads["sources"]),
                "reports": reports,
            })
        with publish_directory(staging, destination, destination.parent / ".archives", destination.name):
            pass
    return destination
