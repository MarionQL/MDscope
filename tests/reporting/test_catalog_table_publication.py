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
