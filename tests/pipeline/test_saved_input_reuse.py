"""Tests for saved input reuse."""
from copy import deepcopy
import numpy as np
import pandas as pd
import pytest
import yaml
from mdscope.config import iter_replicates, resolve_config
from mdscope.pipeline.runner import _replicate_state_prefix, finalize_project
from mdscope.registry import analysis_output_plan
from mdscope.pipeline.persisted_inputs import inspect_results_directory
from tests.config_support import disabled_document
from tests.pipeline.saved_input_support import _row, saved_project


@pytest.mark.parametrize("section,key,value", [("trajectory", "stride", 2),
                                              ("time", "origin_ps", 100.)])
def test_actual_sampling_settings_invalidate_inventory(tmp_path, section, key, value):
    doc, _, root, _, _ = saved_project(tmp_path)
    changed = deepcopy(doc)
    changed.setdefault(section, {})[key] = value
    row = _row(changed, tmp_path, root)
    assert row["status"] == "incompatible"
    assert "configuration differs" in row["reason"]


def test_reporting_changes_and_saved_only_products_remain_reusable(tmp_path):
    doc, cfg, root, _, _ = saved_project(tmp_path)
    doc["analyses"]["sasa"]["enabled"] = False
    doc["statistics"]["bootstrap_draws"] = 300
    doc["plots"]["reports"] = []
    row = _row(doc, tmp_path, root)
    assert row["status"] == "verified_existing"
    assert row["scheduled"] is False


def test_saved_only_source_can_feed_offline_statistics_without_changing_yaml(tmp_path, monkeypatch):
    from mdscope.pipeline import runner
    doc, cfg, root, rep, summary = saved_project(tmp_path)
    doc["analyses"]["sasa"]["enabled"] = False
    doc["statistics"] = {"enabled": True, "families": {"profiles": True}}
    current = resolve_config(doc, base=tmp_path)
    before = deepcopy(current)
    seen = {}
    def consume(effective, *args, **kwargs):
        seen["sasa"] = effective["analyses"]["sasa"]["enabled"]
    monkeypatch.setattr(runner, "analyze_project", consume)
    monkeypatch.setattr("mdscope.statistics.evidence.write_evidence", lambda *args: None)
    monkeypatch.setattr(runner, "fit_shared_states", lambda *a: None)
    monkeypatch.setattr("mdscope.reporting.report.generate_report", lambda path, **kwargs: path / "Findings.md")
    runner.finalize_project(tmp_path / "analysis.yaml", cfg=current, results_dir=root)
    assert seen["sasa"] is True
    assert current == before
    assert yaml.safe_load((root / "resolved_config.yaml").read_text()) == cfg


def test_verified_sibling_run_survives_unrelated_run_settings_change(tmp_path):
    doc, cfg, root, rep, summary = saved_project(tmp_path)
    # Named runs use their own paths/markers and must be compared independently.
    doc["analyses"]["sasa"]["runs"] = {"A": {}, "B": {"probe_radius_A": 1.8}}
    saved = resolve_config(doc, base=tmp_path)
    repout = summary.parent.parent
    for entry in analysis_output_plan(saved, repout):
        entry.path.parent.mkdir(parents=True, exist_ok=True)
        pd.DataFrame({"time_ps": [0., 1., 2.], "topology_residue_index": [0, 0, 0], "residue": ["A:ALA1"] * 3,
                      "sasa_nm2": [1., 2., 3.]}).to_parquet(entry.path)
        (root / ".state" / (_replicate_state_prefix(rep) + "-" + entry.checkpoint_key + ".json")).write_text('{"status":"complete"}')
    (root / "resolved_config.yaml").write_text(yaml.safe_dump(saved))
    doc["analyses"]["sasa"]["runs"]["B"]["probe_radius_A"] = 2.0
    by_run = {r["run_id"]: r for r in inspect_results_directory(doc, tmp_path, root)}
    assert by_run["A"]["status"] == "verified_existing"
    assert by_run["B"]["status"] == "incompatible"


def test_saved_catalog_and_exact_export_keep_source_disabled(tmp_path):
    from tests.config_support import document_plan
    from mdscope.authoring import saved_source_catalog
    doc, cfg, root, rep, summary = saved_project(tmp_path)
    doc["analyses"]["sasa"]["enabled"] = False
    doc["statistics"]["enabled"] = True
    doc["statistics"]["metric_selection"] = {"profiles": [{"profile": "sasa_mean"}]}
    rows = inspect_results_directory(doc, tmp_path, root)
    catalog = saved_source_catalog(resolve_config(doc, base=tmp_path), rows)
    ids = {f["id"] for f in catalog["figures"]["sasa"]}
    assert "sasa.residue_accessibility" in ids
    doc["plots"] = {"enabled": True, "include": ["sasa.residue_accessibility"]}
    text, _ = document_plan(doc, tmp_path)
    exported = yaml.safe_load(text)
    assert exported["plots"]["include"] == ["sasa.residue_accessibility"]
    assert exported["analyses"]["sasa"]["enabled"] is False


def test_streamed_scalar_reuse_tracks_alignment_provenance(tmp_path, project):
    from mdscope.pipeline.runner import run_one
    path, root = project("saved_scalar")
    run_one(path, 0)
    doc = yaml.safe_load(path.read_text())
    rows = inspect_results_directory(doc, path.parent, root)
    assert next(r for r in rows if r["analysis"] == "rmsd")["status"] == "verified_existing"
    changed = deepcopy(doc)
    changed["analyses"]["alignment"] = {"enabled": False}
    row = next(r for r in inspect_results_directory(changed, path.parent, root)
               if r["analysis"] == "rmsd")
    assert row["status"] == "incompatible"
    assert "alignment" in row["reason"]
    doc["analyses"]["rmsd"] = {"enabled": False}
    assert next(r for r in inspect_results_directory(doc, path.parent, root)
                if r["analysis"] == "rmsd")["status"] == "verified_existing"


@pytest.mark.parametrize("names", [("A", "Z"), ("Z", "A")])
@pytest.mark.parametrize("enabled", [True, False])
def test_saved_only_sibling_retains_its_effective_settings_regardless_of_order(tmp_path, names, enabled):
    from mdscope.config import analysis_runs
    from mdscope.pipeline.persisted_inputs import configuration_with_saved_sources
    saved_only, current_name = names
    doc, cfg, root, rep, summary = saved_project(tmp_path)
    doc["analyses"]["sasa"] = {"enabled": True, "probe_radius_A": 1.4,
                               "runs": {saved_only: {}, current_name: {"probe_radius_A": 2.0}}}
    saved = resolve_config(doc, base=tmp_path)
    for entry in analysis_output_plan(saved, summary.parent.parent):
        entry.path.parent.mkdir(parents=True, exist_ok=True)
        pd.DataFrame({"time_ps": [0., 1., 2.], "topology_residue_index": [0, 0, 0], "residue": ["A:ALA1"] * 3,
                      "sasa_nm2": [1., 2., 3.]}).to_parquet(entry.path)
        (root / ".state" / (_replicate_state_prefix(rep) + "-" + entry.checkpoint_key + ".json")).write_text('{"status":"complete"}')
    (root / "resolved_config.yaml").write_text(yaml.safe_dump(saved))
    doc["analyses"]["sasa"] = {"enabled": enabled, "probe_radius_A": 2.0,
                               "runs": {current_name: {}}}
    current = resolve_config(doc, base=tmp_path)
    before = deepcopy(current)
    rows = inspect_results_directory(doc, tmp_path, root)
    effective = configuration_with_saved_sources(current, rows)
    runs = {r.run_id: r.spec for r in analysis_runs(effective, "sasa")}
    assert set(runs) == set(names)
    assert runs[saved_only]["probe_radius_A"] == 1.4
    assert runs[current_name]["probe_radius_A"] == 2.0
    assert current == before


def test_saved_rmsf_static_readiness_is_separate_from_temporal_statistics(tmp_path, monkeypatch):
    from mdscope.pipeline.persisted_inputs import unavailable_saved_statistics
    from tests.config_support import document_plan
    from mdscope.authoring import saved_source_catalog, unavailable_exact_statistics
    doc = disabled_document()
    doc["analyses"]["rmsf"]["enabled"] = True
    cfg = resolve_config(doc, base=tmp_path)
    rep = next(iter(iter_replicates(cfg, tmp_path / "analysis.yaml")))
    root = tmp_path / "saved"
    repout = root / rep.system / rep.label
    (repout / "summary").mkdir(parents=True)
    (repout / "raw").mkdir()
    pd.DataFrame({"time_ps": [0., 1., 2.]}).to_parquet(repout / "summary/timeseries.parquet")
    atoms = pd.DataFrame({"atom_index": [0], "topology_residue_index": [0],
                          "residue": ["A:ALA1"], "atom_name": ["CA"], "rmsf_A": [1.],
                          "equivalent_bfactor_A2": [1.]})
    atoms.to_parquet(repout / "raw/rmsf.parquet")
    (root / "resolved_config.yaml").write_text(yaml.safe_dump(cfg))
    (root / ".state").mkdir()
    (root / ".state" / (_replicate_state_prefix(rep) + "-summary.json")).write_text('{"status":"complete"}')
    doc["analyses"]["rmsf"]["enabled"] = False
    doc["statistics"].update(enabled=True, metric_selection={"profiles": [{"profile": "rmsf"}]})
    rows = inspect_results_directory(doc, tmp_path, root)
    row = next(r for r in rows if r["analysis"] == "rmsf")
    assert row["status"] == "verified_existing"
    assert not row["statistics_ready"]
    assert "cache" in row["statistics_reason"]
    _, plan = document_plan(doc, tmp_path)
    assert unavailable_exact_statistics(doc, plan, rows) == ["profiles"]
    assert "rmsf" not in {p["profile"] for p in saved_source_catalog(resolve_config(doc, base=tmp_path), rows)["profiles"]}
    before = {p: p.read_bytes() for p in root.rglob("*") if p.is_file()}
    with pytest.raises(RuntimeError, match="temporal RMSF"):
        finalize_project(tmp_path / "analysis.yaml", cfg=resolve_config(doc), results_dir=root)
    assert {p: p.read_bytes() for p in root.rglob("*") if p.is_file()} == before
    default_root = resolve_config(doc)
    default_root["project"]["output"] = str(root)
    with pytest.raises(RuntimeError, match="Temporal RMSF"):
        finalize_project(tmp_path / "analysis.yaml", cfg=default_root)
    assert {p: p.read_bytes() for p in root.rglob("*") if p.is_file()} == before
    disabled = resolve_config(doc)
    disabled["statistics"].setdefault("families", {})["profiles"] = False
    assert unavailable_saved_statistics(disabled, rows, allow_scheduled=False) == []
    cache = repout / "cache"
    cache.mkdir()
    atoms.to_parquet(cache / "feature_atoms.parquet")
    np.savez(cache / "aligned-part-00000.npz", time_ps=[0., 1., 2.], xyz=np.zeros((3, 1, 3)))
    with np.load(cache / "aligned-part-00000.npz") as part:
        archive_type = type(part)
    original_getitem = archive_type.__getitem__
    def bounded_read(archive, key):
        assert key != "xyz", "Browsing must inspect coordinate headers, not load coordinates"
        return original_getitem(archive, key)
    with monkeypatch.context() as bounded:
        bounded.setattr(archive_type, "__getitem__", bounded_read)
        ready = inspect_results_directory(doc, tmp_path, root)
    assert next(r for r in ready if r["analysis"] == "rmsf")["statistics_ready"]
    assert unavailable_exact_statistics(doc, plan, ready) == []
    assert "rmsf" in {p["profile"] for p in saved_source_catalog(resolve_config(doc, base=tmp_path), ready)["profiles"]}
    np.savez(cache / "aligned-part-00000.npz", time_ps=[0., 1., 9.], xyz=np.zeros((3, 1, 3)))
    stale = inspect_results_directory(doc, tmp_path, root)
    assert next(r for r in stale if r["analysis"] == "rmsf")["status"] == "verified_existing"
    assert unavailable_saved_statistics(resolve_config(doc), stale, allow_scheduled=False) == ["profiles"]


def test_integrity_reuse_is_scoped_to_unchanged_files(tmp_path, monkeypatch):
    from zipfile import ZipFile

    import numpy as np

    from mdscope.pipeline.persisted_inputs import check_artifact

    path = tmp_path / 'profile.npz'
    np.savez_compressed(path, values=np.arange(128))
    verified, scans = {}, []
    original = ZipFile.testzip

    def scan(archive):
        scans.append(1)
        return original(archive)

    monkeypatch.setattr(ZipFile, 'testzip', scan)
    check_artifact(path, verified=verified)
    check_artifact(path, verified=verified)
    assert len(scans) == 1
    np.savez_compressed(path, values=np.arange(128) + 1)
    check_artifact(path, verified=verified)
    assert len(scans) == 2
    path.write_bytes(b'broken')
    import pytest
    with pytest.raises(Exception):
        check_artifact(path, verified=verified)


def test_missing_diffusion_does_not_invalidate_independent_saved_sasa(tmp_path):
    doc, _, root, _, _ = saved_project(tmp_path)
    doc["analyses"]["membrane"] = {
        "enabled": True, "axis": "z", "headgroup_selection": "name P",
        "msd": {"enabled": True, "multi_origin": True},
    }
    rows = inspect_results_directory(doc, tmp_path, root)
    sasa = next(row for row in rows if row["analysis"] == "sasa")
    assert sasa["status"] == "verified_existing"
    assert sasa["summary_valid"]
    membrane = next(row for row in rows if row["analysis"] == "membrane")
    assert membrane["status"] != "verified_existing"
    with pytest.raises(RuntimeError, match="persisted|verified"):
        finalize_project(tmp_path / "analysis.yaml", cfg=resolve_config(doc, base=tmp_path), results_dir=root)
    assert not (root / "project_summary").exists()
