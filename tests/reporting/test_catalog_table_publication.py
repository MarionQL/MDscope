"""Replacement analysis tables reuse established statistics collection and PDF pagination."""

import json

import numpy as np
import pandas as pd
import pytest
from pypdf import PdfReader

from mdscope.reporting.catalog import publish_catalog
from tests.oracles.table_fixtures import small_fixture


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
    assert "SYNTHETIC FIXTURE" in PdfReader(pdf).pages[0].extract_text()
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


def test_family_tables_basic(tmp_path):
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
        assert set(table.units) == {{
            "diffusion": "nm²/ns", "coupling": "Pearson r",
            "solvation_rdfs": "dimensionless RDF ratio",
            "lipid_contacts": "ratio"}[family]}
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
    assert (tmp_path / ".locked.catalog.lock").is_file()
    with _catalog_lock(target):
        pass  # released OS lock can be reacquired despite its stable inode
    result = publish_catalog(cfg, source.parent, target, ("A", "B"), [],
                             synthetic=True, table_analyses=["rmsd"])
    assert (result / "tables/rmsd/statistics.pdf").is_file()


def test_evidence_basic(tmp_path):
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


def test_exact_legacy_table_ids(tmp_path):
    """Exercise every transferred authoring ID with producer-declared identities."""
    from pathlib import Path

    from mdscope.config import load_config
    from mdscope.contracts.reporting import saved_identity_stem as safe_plot_stem
    from mdscope.core.persistence import atomic_parquet
    from mdscope.planning import authoring_catalog

    cfg = load_config(Path(__file__).resolve().parents[2] /
                      "synd4_full_mechanisms.yaml", check_paths=False)
    catalog = authoring_catalog(cfg, include_inactive=True)
    expected = {row["legacy_id"]: row["analysis"] for row in json.loads(
        (Path(__file__).parents[1] / "oracles/legacy_figure_dispositions.json").read_text())
        if row["disposition"] == "publication_pending"}
    assert len(expected) == 158
    statistics = tmp_path / "project_summary/statistics"
    systems = tuple(cfg["systems"])[:2]
    assert len(systems) == 2
    expected_values = {}
    for family, descriptors, condition_file in (
        ("time_series", catalog["scalars"], "system_statistics"),
        ("profiles", catalog["profiles"], "system_profiles"),
    ):
        conditions, contrasts = [], []
        seen = set()
        for item in descriptors:
            if family == "profiles":
                identity = dict(profile=item["profile"], position=1.,
                                position_label="1")
                stem = safe_plot_stem(item["profile"])
                prefix = "difference"
            else:
                metric, group = item["metric"], item["group"]
                identity = dict(metric=metric, group=group)
                stem = safe_plot_stem(metric + (f"__group_{group}" if group else ""))
                prefix = "mean_difference"
            bootstrap = f"{family}:{stem}:bootstrap_table"
            comparison = f"{family}:{stem}:comparison_table"
            if bootstrap not in expected:
                continue
            assert comparison in expected
            assert expected[bootstrap] == expected[comparison] == item["analysis"]
            assert bootstrap not in seen
            seen.add(bootstrap)
            # Distinct values make cross-identity joins and accidental deduplication visible.
            value = (len(expected_values) + 1) / 1024
            conditions.extend(dict(**identity, system=system, mean=value + offset,
                                   mean_ci_low=value + offset - .125,
                                   mean_ci_high=value + offset + .125,
                                   n_replicates=3 - i)
                              for i, (system, offset) in enumerate(zip(systems, (0., .25))))
            contrasts.append(dict(**identity, system_1=systems[0], system_2=systems[1],
                                  **{f"{prefix}_system2_minus_system1": .25,
                                     f"{prefix}_ci_low": .125,
                                     f"{prefix}_ci_high": .375},
                                  ci_level=.95))
            expected_values[bootstrap] = value
            expected_values[comparison] = value
        assert len(seen) == {"time_series": 22, "profiles": 57}[family]
        atomic_parquet(statistics / family / f"{condition_file}.parquet",
                       pd.DataFrame(conditions))
        atomic_parquet(statistics / family / "system_comparisons.parquet",
                       pd.DataFrame(contrasts))
    assert set(expected_values) == set(expected)

    # The old authoring inventory includes supported inactive options.
    # Enable their eligibility only in this synthetic publication.
    cfg["statistics"] = {"enabled": True}
    for spec in cfg["analyses"].values():
        spec["enabled"] = True
        for run in (spec.get("runs") or {}).values():
            if isinstance(run, dict):
                run["enabled"] = True
    # The inactive authoring catalog also expands optional grouped density
    # targets. Match the synthetic producer configuration to those exact rows.
    density = cfg["analyses"]["density_1d"]
    for spec in (density, *(density.get("runs") or {}).values()):
        if isinstance(spec, dict):
            for key, target in (spec.get("selections") or {}).items():
                spec["selections"][key] = {
                    **({"selection": target} if isinstance(target, str) else target),
                    "groups": True,
                }
    out = publish_catalog(cfg, statistics, tmp_path / "exact-legacy-tables",
                          systems, [], synthetic=True,
                          table_analyses=sorted(set(expected.values())))
    receipts = json.loads((out / "catalog.json").read_text())["table_results"]
    exported = []
    for owner in sorted(set(expected.values())):
        folder = out / "tables" / owner
        rows = pd.read_csv(folder / "statistics.csv")
        assert set(rows.analysis) == {owner}
        assert set(rows.source_id) == set(receipts[owner]["source_ids"])
        assert len(rows) == receipts[owner]["row_count"]
        exported.append(rows)
    data = pd.concat(exported, ignore_index=True)
    assert set(data.source_id) == set(expected)
    assert len(data) == 237
    for identifier, rows in data.groupby("source_id"):
        assert set(rows.analysis) == {expected[identifier]}
        value = expected_values[identifier]
        if identifier.endswith(":bootstrap_table"):
            assert len(rows) == 2
            assert set(rows.system) == set(systems)
            np.testing.assert_allclose(sorted(rows["mean"]), [value, value + .25])
        else:
            assert len(rows) == 1
            assert rows.system_1.iloc[0] == systems[0]
            assert rows.system_2.iloc[0] == systems[1]
            assert rows.condition_1_mean.iloc[0] == pytest.approx(value)
            assert rows.condition_2_mean.iloc[0] == pytest.approx(value + .25)
            assert bool(rows.ci_excludes_zero.iloc[0])
    # Execute the same exhaustive numerical identity oracle through the actual
    # production report command with normal receipt validation and no inputs.
    import shutil
    import subprocess
    import sys
    from scripts.production_reporting_review import prepare_fixture
    strict = tmp_path / "production-exact"
    shutil.copytree(statistics, strict / "project/project_summary/statistics")
    (strict / "request.json").write_text(json.dumps({
        "config": cfg, "systems": systems, "figure_ids": [],
        "table_analyses": sorted(set(expected.values()))}))
    config, production_root = prepare_fixture(strict)
    completed = subprocess.run([sys.executable, "-m", "mdscope.cli", "report", str(config),
                                "--results-dir", str(production_root)], capture_output=True, text=True)
    assert completed.returncode == 0, completed.stdout + completed.stderr
    production = production_root / "project_summary/figures/statistics"
    native = pd.concat([pd.read_csv(path) for path in (production / "tables").glob("*/statistics.csv")], ignore_index=True)
    assert set(native.source_id) == set(expected)
    assert len(native) == len(data) == 237
    for owner in expected.values():
        assert (production / "tables" / owner / "statistics.pdf").is_file()
    # Explicit missingness: removing the selected owner's only saved source
    # must not create a fabricated table or an empty output directory.
    missing = tmp_path / "missing/project_summary/statistics"
    missing.mkdir(parents=True)
    empty = publish_catalog(cfg, missing, tmp_path / "missing-tables",
                            systems, [], synthetic=True, table_analyses=["rmsd"])
    result = json.loads((empty / "catalog.json").read_text())["table_results"]["rmsd"]
    assert result["status"] == "unavailable_no_selected_saved_rows"
    assert not (empty / "tables/rmsd").exists()
