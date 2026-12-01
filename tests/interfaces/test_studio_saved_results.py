"""Tests for studio saved results."""
from copy import deepcopy
import pytest
import yaml
from mdscope.config import resolve_config
from mdscope.studio.model import new_document, review
from tests.interfaces.studio_support import rmsd_document


def test_results_inventory_requires_registered_companions_and_is_read_only(tmp_path):
    from mdscope.studio.model import inspect_results_directory
    doc = rmsd_document()
    doc["analyses"]["sasa"] = {"enabled": True}
    root = tmp_path / "results"
    root.mkdir()
    before = deepcopy(doc)
    inventory = inspect_results_directory(doc, tmp_path, root)
    sasa = [item for item in inventory if item["analysis"] == "sasa"]
    assert sasa
    assert all(item["status"] == "missing" for item in sasa)
    assert doc == before
    artifact = root / "condition1" / "rep1" / "profiles" / "sasa" / "residue_sasa.parquet"
    artifact.parent.mkdir(parents=True)
    artifact.write_bytes(b"placeholder")
    inventory = inspect_results_directory(doc, tmp_path, root)
    sasa = [item for item in inventory if item["analysis"] == "sasa"]
    assert any(item["status"] == "incompatible" for item in sasa)
    assert not (root / "project_summary").exists()


def test_results_inventory_rejects_missing_directory(tmp_path):
    from mdscope.studio.model import inspect_results_directory
    with pytest.raises(ValueError, match="does not exist"):
        inspect_results_directory(rmsd_document(), tmp_path, tmp_path / "missing")


def test_statistics_source_status_requires_scheduled_producer(tmp_path):
    from mdscope.studio.model import statistics_source_status
    doc = rmsd_document()
    doc["statistics"]["enabled"] = True
    _, plan = review(doc, tmp_path)
    status = statistics_source_status(plan)
    assert status["time_series"]["status"] == "scheduled"
    assert "rmsd:default" in status["time_series"]["scheduled_sources"]
    assert status["interactions"]["status"] == "unavailable"
    assert status["coupling"]["status"] == "unavailable"
    doc["analyses"]["rmsd"]["enabled"] = False
    _, plan = review(doc, tmp_path)
    assert statistics_source_status(plan)["time_series"]["status"] == "unavailable"


def test_exact_statistics_without_producer_blocks_export_but_unrestricted_does_not(tmp_path):
    from mdscope.studio.model import unavailable_exact_statistics
    doc = rmsd_document()
    doc["statistics"]["enabled"] = True
    doc["statistics"]["metric_selection"] = None
    _, plan = review(doc, tmp_path)
    assert unavailable_exact_statistics(doc, plan) == []
    doc["statistics"]["metric_selection"] = {
        "interactions": [{"kind": "hydrogen_bonds"}]}
    assert unavailable_exact_statistics(doc, plan) == ["interactions"]
    doc["analyses"]["hydrogen_bonds"]["enabled"] = True
    _, plan = review(doc, tmp_path)
    assert unavailable_exact_statistics(doc, plan) == []


def test_app_exports_exact_saved_only_statistics_until_inventory_is_stale(tmp_path, monkeypatch):
    pytest.importorskip("streamlit")
    from streamlit.testing.v1 import AppTest

    from mdscope.studio import app
    monkeypatch.chdir(tmp_path)
    doc = new_document()
    doc["statistics"]["enabled"] = True
    doc["statistics"]["metric_selection"] = {"profiles": [{"profile": "sasa_mean"}]}
    results_dir = str(tmp_path / doc["project"]["output"])
    at = AppTest.from_file(app.__file__)
    at.session_state["document"] = deepcopy(doc)
    at.run()
    at.session_state["studio:results_inventory"] = [{
        "analysis": "sasa", "run_id": "default", "condition": "condition1",
        "replica": "rep1", "status": "verified_existing", "expected_replicates": ["rep1"],
        "source_spec": {"enabled": True},
    }]
    at.session_state["studio:results_inventory_path"] = results_dir
    at.session_state["studio:results_inventory_config"] = yaml.safe_dump(
        at.session_state["document"], sort_keys=True)
    at.run()
    assert not at.exception
    assert not at.get("download_button")[0].proto.disabled
    exported = yaml.safe_load(next(item.value for item in at.code if "analyses:" in item.value))
    assert not exported["analyses"]["sasa"]["enabled"]
    at.text_input(key="studio:results_dir").set_value(str(tmp_path / "different")).run()
    assert not at.exception
    assert at.get("download_button")[0].proto.disabled


def test_results_coverage_does_not_collapse_named_runs_or_replicas():
    from mdscope.studio.model import results_coverage
    rows = [
        {"analysis": "sasa", "run_id": "A", "condition": "control",
         "replica": "rep1", "status": "verified_existing"},
        {"analysis": "sasa", "run_id": "A", "condition": "control",
         "replica": "rep2", "status": "incompatible"},
        {"analysis": "sasa", "run_id": "B", "condition": "control",
         "replica": "rep1", "status": "verified_existing"},
        {"analysis": "sasa", "run_id": "A", "condition": "treated",
         "replica": "rep1", "status": "verified_existing"},
    ]
    coverage = results_coverage(rows)
    assert len(coverage) == 3
    a = next(row for row in coverage
             if row["run_id"] == "A" and row["condition"] == "control")
    assert a["status"] == "partial"
    assert a["verified"] == 1 and a["total"] == 2
    assert a["replicas"] == {"rep1": "verified_existing", "rep2": "incompatible"}


def test_results_inventory_requires_marker_matching_config_and_valid_schema(tmp_path):
    import json

    import pandas as pd

    from mdscope.config import iter_replicates, resolve_config
    from mdscope.pipeline.runner import _replicate_state_prefix
    from mdscope.registry import analysis_output_plan
    from mdscope.studio.model import inspect_results_directory

    doc = rmsd_document()
    doc["analyses"]["sasa"] = {"enabled": True}
    root = tmp_path / "results"
    root.mkdir()
    cfg = resolve_config(doc, base=tmp_path)
    rep = next(iter(iter_replicates(cfg, tmp_path / "analysis.yaml")))
    entry = next(item for item in analysis_output_plan(cfg, root / rep.system / rep.label)
                 if item.name == "sasa")
    entry.path.parent.mkdir(parents=True)
    pd.DataFrame({"time_ps": [0.], "topology_residue_index": [0], "residue": ["A:ALA1"],
                  "sasa_nm2": [1.]}).to_parquet(entry.path)
    summary = root / rep.system / rep.label / "summary" / "timeseries.parquet"
    summary.parent.mkdir(parents=True)
    pd.DataFrame({"time_ps": [0.], "rmsd_A": [1.]}).to_parquet(summary)
    (root / "resolved_config.yaml").write_text(yaml.safe_dump(cfg))
    def status():
        return next(item for item in inspect_results_directory(doc, tmp_path, root)
                    if item["analysis"] == "sasa")["status"]
    assert status() == "incompatible"
    marker = root / ".state" / (
        _replicate_state_prefix(rep) + "-" + entry.checkpoint_key + ".json")
    marker.parent.mkdir()
    marker.write_text(json.dumps({"status": "complete"}))
    assert status() == "verified_existing"
    unscheduled = deepcopy(doc)
    unscheduled["analyses"]["sasa"]["enabled"] = False
    saved_only = next(item for item in inspect_results_directory(
        unscheduled, tmp_path, root) if item["analysis"] == "sasa")
    assert saved_only["status"] == "verified_existing"
    assert saved_only["scheduled"] is False
    entry.path.write_bytes(b"not a parquet file")
    assert status() == "incompatible"
    pd.DataFrame({"time_ps": [0.], "topology_residue_index": [0], "residue": ["A:ALA1"],
                  "sasa_nm2": [1.]}).to_parquet(entry.path)
    changed = deepcopy(doc)
    changed["analyses"]["sasa"]["probe_radius_A"] = 1.8
    changed_status = next(item for item in inspect_results_directory(
        changed, tmp_path, root) if item["analysis"] == "sasa")["status"]
    assert changed_status == "incompatible"


def test_statistics_source_status_reports_verified_coverage_without_inventing_inputs(tmp_path):
    from mdscope.studio.model import statistics_source_status
    doc = rmsd_document()
    _, plan = review(doc, tmp_path)
    rows = [
        {"analysis": "sasa", "run_id": "A", "condition": "control",
         "replica": "rep1", "status": "verified_existing"},
        {"analysis": "sasa", "run_id": "A", "condition": "control",
         "replica": "rep2", "status": "missing"},
    ]
    status = statistics_source_status(plan, rows)
    assert status["profiles"]["status"] == "partial_existing"
    coverage = status["profiles"]["existing_coverage"]
    assert len(coverage) == 1
    assert coverage[0]["run_id"] == "A"
    assert coverage[0]["verified"] == 1
    assert coverage[0]["status"] == "partial"


def test_explicit_results_root_rejects_missing_without_initialization(tmp_path):
    from mdscope.pipeline.runner import finalize_project
    doc = rmsd_document()
    with pytest.raises(FileNotFoundError, match="Existing results directory"):
        finalize_project(tmp_path / "analysis.yaml", cfg=resolve_config(doc, base=tmp_path),
                         phase="statistics", results_dir=tmp_path / "absent")
    assert not (tmp_path / "absent").exists()


def test_explicit_results_root_rejects_unverified_before_mutating_saved_provenance(tmp_path):
    from mdscope.pipeline.runner import finalize_project
    doc = rmsd_document()
    root = tmp_path / "saved"
    root.mkdir()
    original = "persisted scientific provenance"
    (root / "resolved_config.yaml").write_text(original)
    with pytest.raises(RuntimeError, match="required persisted replica data are missing or invalid"):
        finalize_project(tmp_path / "analysis.yaml", cfg=resolve_config(doc, base=tmp_path),
                         phase="statistics", results_dir=root)
    assert (root / "resolved_config.yaml").read_text() == original
    assert not (root / "project_summary").exists()


def test_explicit_results_root_refuses_conflicting_roots(tmp_path):
    from mdscope.pipeline.runner import finalize_project
    with pytest.raises(ValueError, match="either root or results_dir"):
        finalize_project(tmp_path / "analysis.yaml",
                         cfg=resolve_config(rmsd_document(), base=tmp_path),
                         root=tmp_path, results_dir=tmp_path)


def test_explicit_results_root_uses_saved_only_inventory_before_statistics(tmp_path, monkeypatch):
    from mdscope.pipeline import runner
    root = tmp_path / "saved"
    root.mkdir()
    doc = rmsd_document()
    doc["analyses"]["sasa"] = {"enabled": True, "runs": {"A": {}}}
    cfg = resolve_config(doc, base=tmp_path)
    seen = {}
    def inventory(document, base, directory):
        seen["root"] = directory
        return [{"analysis": "sasa", "run_id": "A", "condition": "condition1",
                 "replica": "rep1", "status": "partial"}]
    monkeypatch.setattr(runner, "inspect_results_directory", inventory)
    with pytest.raises(RuntimeError, match="sasa/A/condition1/rep1/partial"):
        runner.finalize_project(tmp_path / "analysis.yaml", cfg=cfg,
                                phase="statistics", results_dir=root)
    assert seen["root"] == root
    assert not (root / "resolved_config.yaml").exists()
    assert not (root / "project_summary").exists()


def test_offline_finalization_fails_closed_when_inventory_omits_required_run(tmp_path, monkeypatch):
    from mdscope.config import resolve_config
    from mdscope.pipeline import runner

    doc = rmsd_document()
    doc["analyses"]["sasa"] = {"enabled": True}
    cfg = resolve_config(doc, base=tmp_path)
    config_path = tmp_path / "analysis.yaml"
    config_path.write_text(yaml.safe_dump(doc))
    root = tmp_path / "results"
    root.mkdir()
    # A missing row is not a successful verification. The preflight must
    # enumerate expected producer/run/condition/replica keys independently.
    monkeypatch.setattr(runner, "inspect_results_directory",
                        lambda *_args, **_kwargs: [])
    with pytest.raises(RuntimeError, match="sasa/default/condition1/rep1/missing"):
        runner.finalize_project(config_path, cfg=cfg, phase="statistics", results_dir=root)
    assert not (root / "project_summary").exists()


def test_statistics_eligibility_only_scheduled_or_verified():
    from mdscope.studio.app import eligible_statistics_families

    families = ("time_series", "profiles", "interactions", "solvation_rdfs")
    status = {
        "time_series": {"scheduled_sources": ["rmsd"], "status": "scheduled"},
        "profiles": {"scheduled_sources": [], "status": "verified_existing"},
        "interactions": {"scheduled_sources": [], "status": "partial_existing"},
        "solvation_rdfs": {"scheduled_sources": [], "status": "unavailable"},
    }
    assert eligible_statistics_families(status, families) == ("time_series", "profiles")
    assert eligible_statistics_families({}, families) == ()
