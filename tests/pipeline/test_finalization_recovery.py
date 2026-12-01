"""Tests for finalization recovery."""
import json
import pandas as pd
import pytest
from mdscope.pipeline.runner import finalize_project
from tests.pipeline.saved_input_support import saved_project


def test_default_finalization_failure_does_not_rewrite_saved_configuration(tmp_path):
    doc, cfg, root, rep, summary = saved_project(tmp_path)
    cfg["project"]["output"] = str(root)
    pd.DataFrame({"time_ps": [0., 0., 1.]}).to_parquet(summary)
    saved = (root / "resolved_config.yaml").read_bytes()
    with pytest.raises(RuntimeError, match="time_ps"):
        finalize_project(tmp_path / "analysis.yaml", cfg=cfg)
    assert (root / "resolved_config.yaml").read_bytes() == saved
    assert not (root / "project_summary").exists()


@pytest.mark.parametrize("failing_stage", ["statistics", "shared_states", "diffusion_summary", "multi_origin_summary", "evidence", "findings"])
def test_failed_finalization_keeps_previous_project_summary(tmp_path, monkeypatch, failing_stage):
    from mdscope.pipeline import runner

    doc, cfg, root, _, _ = saved_project(tmp_path)
    cfg["statistics"]["enabled"] = True
    summary = root / "project_summary"
    summary.mkdir()
    previous = summary / "previous-result.txt"
    previous.write_bytes(b"complete previous generation")
    stages = {
        "statistics": "analyze_project", "shared_states": "publish_shared_states",
        "diffusion_summary": "summarize_project_diffusion",
        "multi_origin_summary": "summarize_project_multi_origin",
    }

    def check_previous(*args, **kwargs):
        assert previous.read_bytes() == b"complete previous generation"

    def fail(*args, **kwargs):
        check_previous()
        raise RuntimeError("injected finalization failure")

    for stage, name in stages.items():
        monkeypatch.setattr(runner, name, fail if stage == failing_stage else check_previous)
    monkeypatch.setattr("mdscope.statistics.evidence.write_evidence",
                        fail if failing_stage == "evidence" else check_previous)
    monkeypatch.setattr("mdscope.reporting.report.generate_report",
                        fail if failing_stage == "findings" else check_previous)
    with pytest.raises(RuntimeError, match="injected finalization failure"):
        runner.finalize_project(tmp_path / "analysis.yaml", cfg=cfg, root=root)
    assert previous.read_bytes() == b"complete previous generation"
    assert list(summary.iterdir()) == [previous]
    assert not (root / ".archives").exists()
    assert not list(root.glob(".finalization-*"))


def test_published_generation_retains_real_replica_paths(tmp_path):
    doc, cfg, root, _, _ = saved_project(tmp_path)
    cfg["statistics"]["enabled"] = True
    cfg["progress"] = {"enabled": False}
    old = root / "project_summary"
    old.mkdir()
    (old / "previous.txt").write_text("previous complete generation")
    finalize_project(tmp_path / "analysis.yaml", cfg=cfg, root=root)
    assert not (old / "previous.txt").exists()
    assert len(list((root / ".archives/project_summary").rglob("previous.txt"))) == 1
    statistics = old / "statistics"
    manifest = json.loads((statistics / "manifest.json").read_text())
    assert manifest["status"] == "complete"
    assert manifest["replicate_paths"] == ["condition1/rep1"]
    inventory = pd.read_parquet(statistics / "output_inventory.parquet")
    assert inventory.path.str.contains("residue_sasa.parquet", regex=False).any()
    assert not inventory.path.str.contains(".finalization-", regex=False).any()
    assert all((statistics / path).is_file() for path in inventory.path)
    assert not list(root.glob(".finalization-*"))


def test_finalization_restores_previous_summary_when_publication_fails(tmp_path, monkeypatch):
    from pathlib import Path

    doc, cfg, root, _, _ = saved_project(tmp_path)
    cfg["statistics"]["enabled"] = False
    old = root / "project_summary"
    old.mkdir()
    (old / "previous.txt").write_bytes(b"previous complete generation")
    rename = Path.rename

    def fail_publication(source, destination):
        if source.name == "project_summary" and source.parent.name.startswith(".finalization-"):
            raise OSError("injected publication failure")
        return rename(source, destination)

    monkeypatch.setattr(Path, "rename", fail_publication)
    with pytest.raises(OSError, match="injected publication failure"):
        finalize_project(tmp_path / "analysis.yaml", cfg=cfg, root=root)
    assert (old / "previous.txt").read_bytes() == b"previous complete generation"
    assert not list(root.glob(".finalization-*"))


def test_failed_shared_state_preparation_invalidates_latest_publication(tmp_path, monkeypatch):
    from mdscope.pipeline import runner
    from mdscope.statistics.manifest import read_statistics_manifest

    doc, cfg, root, _, _ = saved_project(tmp_path)
    manifest = root / "project_summary/statistics/manifest.json"
    manifest.parent.mkdir(parents=True)
    previous = '{"status":"complete","methods":{}}'
    manifest.write_text(previous)
    cfg["analyses"]["shared_states"]["enabled"] = True

    def fail(*args):
        raise ValueError("injected model preparation failure")

    monkeypatch.setattr(runner, "fit_shared_states", fail)
    with pytest.raises(ValueError, match="injected model preparation failure"):
        runner.finalize_project(tmp_path / "analysis.yaml", cfg=cfg, root=root)
    assert manifest.read_text() == previous
    assert not read_statistics_manifest(manifest).complete


@pytest.mark.parametrize("identifier", ["diffusion:diffusion_coefficients", "shared_states:state_populations"])
def test_derived_descriptive_plot_rejects_unfinished_generation(tmp_path, identifier):
    from mdscope.core.persistence import atomic_json
    from mdscope.pipeline import runner

    doc, cfg, root, _, _ = saved_project(tmp_path)
    cfg["plots"] = {"enabled": True, "include": [identifier]}
    atomic_json(root / ".state/finalization.json", {"status": "running"})
    with pytest.raises(RuntimeError, match="finalization did not complete"):
        runner.finalize_project(tmp_path / "analysis.yaml", cfg=cfg, root=root, phase="plotting")
    assert not list(root.rglob("*.png"))


def test_finalization_restores_previous_summary_when_completion_record_fails(tmp_path, monkeypatch):
    from mdscope.pipeline import runner

    doc, cfg, root, _, _ = saved_project(tmp_path)
    cfg["statistics"]["enabled"] = False
    old = root / "project_summary"
    old.mkdir()
    (old / "previous.txt").write_bytes(b"previous complete generation")
    write = runner.atomic_json

    def fail_commit(path, payload):
        if path == root / ".state/finalization.json" and payload["status"] == "complete":
            raise OSError("injected completion record failure")
        return write(path, payload)

    monkeypatch.setattr(runner, "atomic_json", fail_commit)
    with pytest.raises(OSError, match="injected completion record failure"):
        runner.finalize_project(tmp_path / "analysis.yaml", cfg=cfg, root=root)
    assert (old / "previous.txt").read_bytes() == b"previous complete generation"
    assert not list(root.glob(".finalization-*"))


def test_correlation_failure_preserves_publication_then_offline_retry_succeeds(tmp_path, monkeypatch):
    from mdscope.pipeline import runner
    from mdscope.statistics.manifest import read_statistics_manifest
    _, cfg, root, rep, summary = saved_project(tmp_path)
    cfg["statistics"]["enabled"] = True
    cfg["progress"] = {"enabled": False}
    cfg["statistics"]["bootstrap_draws"] = 32
    cfg["statistics"]["residue_correlations"] = {
        "enabled": True, "pairs": [["sasa_isolated", "helix_state"]], "min_frames": 3,
    }
    repout = summary.parent.parent
    dssp = repout / "profiles/dssp/assignments.parquet"
    dssp.parent.mkdir()
    table = pd.DataFrame({"time_ps": [0., 1., 2.], "topology_residue_index": [0]*3,
                          "residue": ["wrong:ALA1"]*3, "dssp": ["H", "C", "H"]})
    table.to_parquet(dssp)
    # Keep required analysis configuration unchanged; the raw consumer also
    # consumes the saved isolated SASA run.
    isolated = repout / "profiles/sasa/isolated/residue_sasa.parquet"
    isolated.parent.mkdir()
    isolated.write_bytes((repout / "profiles/sasa/residue_sasa.parquet").read_bytes())
    previous = root / "project_summary/previous.txt"
    previous.parent.mkdir()
    previous.write_text("published generation")
    products = {p: p.read_bytes() for p in repout.rglob("*") if p.is_file()}
    def forbidden(*args, **kwargs):
        raise AssertionError("finalization opened a trajectory")
    monkeypatch.setattr("MDAnalysis.Universe", forbidden)
    with pytest.raises(ValueError, match="residue identity differs"):
        runner.finalize_project(tmp_path / "analysis.yaml", cfg=cfg, root=root)
    assert previous.read_text() == "published generation"
    assert all(p.read_bytes() == data for p, data in products.items())
    assert json.loads((root / ".state/finalization.json").read_text())["status"] != "complete"
    assert not read_statistics_manifest(root / "project_summary/statistics/manifest.json").complete
    table["residue"] = "A:ALA1"
    table.to_parquet(dssp)
    products[dssp] = dssp.read_bytes()
    runner.finalize_project(tmp_path / "analysis.yaml", cfg=cfg, root=root)
    assert not previous.exists()
    assert all(p.read_bytes() == data for p, data in products.items())
    manifest = json.loads((root / "project_summary/statistics/manifest.json").read_text())
    assert manifest["status"] == "complete"
    assert manifest["derived"]["residue_correlations"] == "complete"
    corr = pd.read_parquet(root / "project_summary/statistics/residue_correlations/replicate_correlations.parquet")
    assert set(corr.status) == {"ok"}
