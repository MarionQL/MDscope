"""Replacement analysis tables reuse established statistics collection and PDF pagination."""

import json

import numpy as np
import pandas as pd
import pytest
from pypdf import PdfReader

from mdscope.reporting.catalog import publish_catalog
from tests.reporting.test_analysis_table_reports import small_fixture


def test_table_only_selection_preserves_exact_rows_and_pdf(tmp_path):
    cfg, source = small_fixture(tmp_path)
    before = {p.name: p.read_bytes() for p in source.iterdir()}
    result = publish_catalog(
        cfg, source.parent, tmp_path / "table-only", ("A", "B"), [],
        synthetic=True, table_analyses=["rmsd"])
    receipt = json.loads((result / "catalog.json").read_text())
    assert receipt["figure_ids"] == []
    assert receipt["table_analyses"] == ["rmsd"]
    assert set(receipt["reports"]) == {"scientific"}
    assert receipt["reports"]["scientific"]["source_pages"][0]["table_analysis"] == "rmsd"
    assert receipt["table_results"]["rmsd"]["status"] == "complete"
    folder = result / "tables/rmsd"
    export = pd.read_csv(folder / "statistics.csv")
    assert len(export) == 6  # Two contrasts and four exact condition/group rows.
    assert set(export.group) == {"chain_A", "chain_B"}
    assert export.loc[export.section.eq("comparison"), "ci_excludes_zero"].eq(False).all()
    assert export.loc[export.section.eq("comparison"), "median_difference_ci_excludes_zero"].all()
    assert set(export.source_id.str.split(":").str[-1]) == {
        "bootstrap_table", "comparison_table"}
    pdf = folder / "statistics.pdf"
    assert len(PdfReader(pdf).pages) >= 2
    assert float(PdfReader(pdf).pages[0].mediabox.height) < 7.5 * 72
    book = PdfReader(result / "reports/scientific.pdf")
    assert len(book.pages) == len(PdfReader(pdf).pages)
    manifest = json.loads((folder / "manifest.json").read_text())
    assert manifest["row_count"] == len(export)
    assert manifest["pdf_sha256"] == receipt["table_results"]["rmsd"]["pdf_sha256"]
    assert {p.name: p.read_bytes() for p in source.iterdir()} == before


def test_unavailable_table_owner_creates_no_empty_directory(tmp_path):
    cfg, source = small_fixture(tmp_path)
    result = publish_catalog(
        cfg, source.parent, tmp_path / "none", ("A", "B"), [],
        synthetic=True, table_analyses=["unknown_owner"])
    receipt = json.loads((result / "catalog.json").read_text())
    assert receipt["table_results"]["unknown_owner"]["status"] == (
        "unavailable_no_selected_saved_rows")
    assert not (result / "tables").exists()


def test_table_source_change_or_bad_pdf_writer_rolls_back(tmp_path, monkeypatch):
    from mdscope.reporting import statistical_tables

    cfg, source = small_fixture(tmp_path)
    destination = tmp_path / "persistent"
    publish_catalog(cfg, source.parent, destination, ("A", "B"), [], synthetic=True,
                    table_analyses=["rmsd"])
    saved = {p.relative_to(destination): p.read_bytes()
             for p in destination.rglob("*") if p.is_file()}
    # Force a new valid generation; identical input is correctly reused.
    rows = pd.read_parquet(source / "system_statistics.parquet")
    rows.loc[0, "mean"] += 1
    from mdscope.core.persistence import atomic_parquet
    atomic_parquet(source / "system_statistics.parquet", rows)

    def broken(*args, **kwargs):
        raise RuntimeError("Injected PDF table failure")

    with monkeypatch.context() as patch:
        patch.setattr(statistical_tables, "_render_analysis_pages", broken)
        with pytest.raises(RuntimeError, match="Injected PDF table failure"):
            publish_catalog(cfg, source.parent, destination, ("A", "B"), [],
                            synthetic=True, table_analyses=["rmsd"])
    assert saved == {p.relative_to(destination): p.read_bytes()
                     for p in destination.rglob("*") if p.is_file()}
    assert not list(tmp_path.glob(".catalog-review-*"))


def test_lipid_order_table_native_tail_leaflet_and_two_contrasts(tmp_path):
    from mdscope.core.persistence import atomic_parquet, atomic_json

    source = tmp_path / "project_summary/statistics"
    atomic_json(source / "manifest.json", {"status": "complete", "methods": {}})
    keys = ["lipid_order__POPC__sn1__lower", "lipid_order__POPC__sn2__upper",
            "lipid_order__PSM__n_acyl", "lipid_order__PSM__sphingosine"]
    contrasts = []
    for name in keys:
        for other in ("B", "C"):
            contrasts.append(dict(profile=name, position=1, position_label="1",
                                  system_1="A", system_2=other,
                                  difference_system2_minus_system1=.1,
                                  difference_ci_low=0. if other == "B" else .001,
                                  difference_ci_high=.15, ci_level=.95,
                                  p_value=.04, q_value=np.nan if other == "B" else .03))
    atom = source / "profiles"
    atomic_parquet(atom / "system_comparisons.parquet", pd.DataFrame(contrasts))
    atomic_parquet(atom / "system_profiles.parquet", pd.DataFrame([
        dict(profile=name, position=1, position_label="1", system=s,
             mean=.2, mean_ci_low=.1, mean_ci_high=.3,
             n_replicates=2 if s == "C" else 3)
        for name in keys for s in ("A", "B", "C")
    ]))
    cfg = {"plots": {"enabled": True}, "statistics": {"enabled": True},
           "analyses": {"membrane_order": {"enabled": True}}}
    out = publish_catalog(
        cfg, source, tmp_path / "lipid", ("A", "B", "C"), [],
        synthetic=True, table_analyses=["membrane_order"])
    folder = out / "tables/membrane_order"
    rows = pd.read_csv(folder / "statistics.csv")
    assert set(rows['tail']) == {"sn1", "sn2", "n_acyl", "sphingosine"}
    assert set(rows.leaflet) == {"upper", "lower", "combined"}
    assert set(rows.loc[rows.section.eq("comparison"), "system_2"]) == {"B", "C"}
    assert set(rows.loc[rows.section.eq("comparison"), "condition_2_n_replicates"]) == {2, 3}
    assert not rows.loc[rows.system_2.eq("B"), "ci_excludes_zero"].fillna(False).any()
    assert rows.loc[rows.system_2.eq("C"), "ci_excludes_zero"].all()
    pdf = PdfReader(folder / "statistics.pdf")
    assert len(pdf.pages) >= 2
    text = "\\n".join(page.extract_text() for page in pdf.pages)
    assert "Lower sn1" in text and "Upper sn2" in text
    assert "n_acyl" in text and "sphingosine" in text


def test_additional_registered_family_tables_remain_exact(tmp_path):
    from mdscope.core.persistence import atomic_json, atomic_parquet

    folder = tmp_path / "project_summary/statistics"
    atomic_json(folder / "manifest.json", {
        "status": "complete", "methods": {},
        "families": {family: "enabled" for family in
                     ("diffusion", "coupling", "solvation_rdfs", "lipid_contacts")},
    })
    families = (
        ("diffusion", "diffusion", "metric", "D_xy", "replicate_common_lag_slopes",
         "common_lag_comparisons"),
        ("coupling", "coupling", "mechanism", "helix_contact", "replicate_correlations",
         "system_comparisons"),
        ("solvation_rdfs", "solvation", "solvent", "water", "replicate_rdf_shells",
         "rdf_shell_comparisons"),
        ("lipid_contacts", "lipid_contacts", "metric", "enrichment",
         "replicate_statistics", "system_comparisons"),
    )
    keys = {
        "diffusion": dict(metric="D_xy"),
        "coupling": dict(mechanism="helix_contact", x="height", y="contacts"),
        "solvation_rdfs": dict(solvent="water", target_class="protein",
                               site_class="polar", normalization="full_cell",
                               shell_cutoff_A=4.5),
        "lipid_contacts": dict(level="species", leaflet="upper",
                               species_a="GM1a", species_b="POPC", metric="enrichment"),
    }
    for family, directory, _, _, replica_name, compare_name in families:
        identity = keys[family]
        source = folder / directory
        rep = pd.DataFrame([dict(**identity, system=s, replicate=r, value=1.,
                                 **({"pearson_block_r": .45} if family == "coupling" else {}))
                            for s in ("A", "B", "C") for r in ("r1", "r2")])
        atomic_parquet(source / f"{replica_name}.parquet", rep)
        atomic_parquet(source / "system_statistics.parquet",
                       pd.DataFrame([dict(**identity, system=s, mean=2., n_replicates=2)
                                     for s in ("A", "B", "C")]))
        atomic_parquet(source / f"{compare_name}.parquet",
                       pd.DataFrame([
                           dict(**identity, system_1="A", system_2=s,
                                difference_system2_minus_system1=.05,
                                difference_ci_low=0. if s == "B" else .001,
                                difference_ci_high=.2, q_value=.04,
                                ci_level=.95)
                           for s in ("B", "C")]))
    cfg = {"plots": {"enabled": True},
           "statistics": {"enabled": True, "hypothesis_tests": {"alpha": .05}},
           "analyses": {}}
    owners = ["membrane", "coupling_screen", "solvation", "lipid_contacts"]
    out = publish_catalog(cfg, folder, tmp_path / "extra-tables", ("A", "B", "C"), [],
                          synthetic=True, table_analyses=owners)
    receipts = json.loads((out / "catalog.json").read_text())
    assert set(receipts["table_results"]) == set(owners)
    assert set(receipts["reports"]) == {"scientific"}
    for family, owner in zip((x[0] for x in families), owners):
        table = pd.read_csv(out / "tables" / owner / "statistics.csv")
        assert set(table.section) == {"replica", "condition", "comparison"}
        assert len(table.loc[table.section.eq("comparison")]) == 2
        assert set(table.loc[table.section.eq("comparison"), "system_2"]) == {"B", "C"}
        assert table.loc[table.system_2.eq("B"), "ci_excludes_zero"].fillna(False).eq(False).all()
        assert table.loc[table.system_2.eq("C"), "ci_excludes_zero"].fillna(False).all()
        assert set(table.units) == ({
            "diffusion": "nm²/ns", "coupling": "Pearson r",
            "solvation_rdfs": "dimensionless RDF ratio",
            "lipid_contacts": "ratio"}[family],)
        assert len(PdfReader(out / "tables" / owner / "statistics.pdf").pages) >= 1
    assert not list((tmp_path / "extra-tables").rglob("*.png"))


def test_catalog_publication_single_writer_and_lock_cleanup(tmp_path):
    from mdscope.reporting.catalog import _catalog_lock
    cfg, source = small_fixture(tmp_path)
    target = tmp_path / "locked"
    with _catalog_lock(target):
        with pytest.raises(RuntimeError, match="already active"):
            publish_catalog(cfg, source.parent, target, ("A", "B"), [],
                            synthetic=True, table_analyses=["rmsd"])
        assert (tmp_path / ".locked.catalog.lock").is_file()
    assert not (tmp_path / ".locked.catalog.lock").exists()
    result = publish_catalog(cfg, source.parent, target, ("A", "B"), [],
                             synthetic=True, table_analyses=["rmsd"])
    assert (result / "tables/rmsd/statistics.pdf").is_file()


def test_complete_saved_evidence_and_coverage_are_not_ranked_or_recomputed(tmp_path):
    from mdscope.core.persistence import atomic_json, atomic_parquet

    statistics = tmp_path / "project_summary/statistics"
    atomic_json(statistics / "manifest.json", {"status": "complete", "methods": {}})
    atomic_parquet(statistics / "evidence/findings.parquet", pd.DataFrame([
        dict(evidence_id=f"id-{index}", analysis="rmsd", family="time_series",
             record_type="contrast", observable=f"metric_{index}",
             system_1="A", system_2="B", estimate=float(index) / 4,
             ci_low=-.05 if index % 2 else .01,
             ci_high=.10, ci_level=.95,
             p_value=.04, q_value=np.nan if index == 2 else .03,
             support_status="complete", pointwise_result=(
                 "includes_reference" if index % 2 else "excludes_reference"),
             adjusted_supported=(index != 2), evidence_category=(
                 "descriptive" if index == 2 else "adjusted_finding"))
        for index in range(5)
    ]))
    atomic_parquet(statistics / "coverage/contrast_coverage.parquet",
                   pd.DataFrame([
                       dict(family="time_series", observable="missing_metric",
                            system_1="A", system_2="B",
                            status="missing_uncertainty", ci_low=np.nan,
                            ci_high=np.nan, p_value=np.nan, q_value=np.nan),
                   ]))
    cfg = {"plots": {"enabled": True}, "statistics": {"enabled": True},
           "analyses": {}}
    out = publish_catalog(cfg, statistics, tmp_path / "evidence-publication",
                          ("A", "B"), [], synthetic=True, table_analyses=["evidence"])
    folder = out / "tables/evidence"
    data = pd.read_csv(folder / "statistics.csv")
    assert len(data) == 6
    assert set(data.table_kind) == {"findings", "coverage"}
    assert set(data.loc[data.table_kind.eq("findings"), "evidence_id"]) == {
        f"id-{i}" for i in range(5)}
    assert (data.loc[data.table_kind.eq("coverage"), "status"]
            == "missing_uncertainty").all()
    assert data.loc[data.evidence_id.eq("id-2"), "q_value"].isna().all()
    manifest = json.loads((folder / "manifest.json").read_text())
    assert manifest["row_count"] == 6
    assert set(manifest["source_ids"]) == {"evidence:findings", "evidence:coverage"}
    assert len(PdfReader(folder / "statistics.pdf").pages) >= 2
    assert len(PdfReader(out / "reports/scientific.pdf").pages) == manifest["page_count"]
