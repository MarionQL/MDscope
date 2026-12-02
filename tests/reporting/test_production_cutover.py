"""Production publication requests preserve exact empty and condition order."""

from mdscope.reporting.production import publication_plan, publish_project
from tests.reporting.test_reporting_replacement import saved as saved


def test_disabled_and_empty_requests_require_no_saved_inputs(tmp_path):
    cfg = {"systems": {"film": {}, "solution": {}}, "plots": {"enabled": False}}
    assert publish_project(cfg, tmp_path) == tmp_path / "project_summary/figures"
    cfg["plots"] = {"enabled": True, "include": [], "tables": []}
    assert publish_project(cfg, tmp_path) == tmp_path / "project_summary/figures"
    assert not (tmp_path / "project_summary").exists()


def test_planning_and_execution_use_exact_selection_order():
    cfg = {"systems": {"film": {}, "solution": {}, "third": {}},
           "analyses": {"rmsd": {}},
           "plots": {"enabled": True, "include": ["rmsd.temporal", "rmsd.distribution_effects"],
                     "tables": ["rmsd"]}}
    plan = publication_plan(cfg)
    assert plan["figure_ids"] == cfg["plots"]["include"]
    assert plan["comparisons"] == [["film", "solution"], ["film", "third"], ["solution", "third"]]
    assert plan["table_analyses"] == ["rmsd"]


def test_production_pipeline_saved_only_reuse_selection_and_rollback(tmp_path, monkeypatch, saved):
    import json
    import shutil
    import MDAnalysis
    import pytest
    from mdscope.config import load_config
    from mdscope.pipeline import runner
    from mdscope.reporting import catalog
    from scripts.production_reporting_review import prepare_fixture

    folder = tmp_path / "production"
    shutil.copytree(saved, folder / "project/project_summary/statistics")
    folder.joinpath("request.json").write_text(json.dumps({
        "config": {}, "systems": ["alpha", "beta"], "figure_id": "bilayer_normal.angle_effects"}))
    config, root = prepare_fixture(folder)
    cfg = load_config(config, check_paths=False)
    statistics = root / "project_summary/statistics"
    numerical = {p.relative_to(statistics): p.read_bytes() for p in statistics.rglob("*") if p.is_file()}
    def forbidden(*args, **kwargs):
        pytest.fail("Reporting triggered topology, trajectory or inference work")
    monkeypatch.setattr(MDAnalysis, "Universe", forbidden)
    monkeypatch.setattr(runner, "analyze_project", forbidden)
    monkeypatch.setattr(runner, "inspect_results_directory", forbidden)
    runner.finalize_project(config, cfg=cfg, results_dir=root, phase="plotting")
    output = root / "project_summary/figures/alpha__beta"
    first = {p.relative_to(output): p.read_bytes() for p in output.rglob("*") if p.is_file()}
    with monkeypatch.context() as patch:
        patch.setitem(catalog.COMPOSITIONS, "bilayer_normal.angle_effects", forbidden)
        from mdscope.reporting import production
        archive = output.parent.parent / ".archives/figures"
        before_archives = sorted(archive.rglob("*"))
        with monkeypatch.context() as no_copy:
            no_copy.setattr(production.shutil, "copytree", forbidden)
            no_copy.setattr(production, "publish_directory", forbidden)
            runner.finalize_project(config, cfg=cfg, results_dir=root, phase="plotting")
        assert sorted(archive.rglob("*")) == before_archives
        assert {p.relative_to(output): p.read_bytes() for p in output.rglob("*") if p.is_file()} == first
        cfg["plots"]["include"].append("dssp.state_profiles")
        runner.finalize_project(config, cfg=cfg, results_dir=root, phase="plotting")
        receipt = json.loads((output / "catalog.json").read_text())
        assert receipt["reused_figure_ids"] == ["bilayer_normal.angle_effects"]
        cfg["plots"]["reports"] = []
        patch.setitem(catalog.COMPOSITIONS, "dssp.state_profiles", forbidden)
        runner.finalize_project(config, cfg=cfg, results_dir=root, phase="plotting")
        assert not (output / "reports").exists()
    exports_before = {p.name: p.read_bytes() for p in (output / "dssp/dssp.state_profiles").glob("*.csv")}
    cfg["plots"]["annotations"] = {"sequence": [{"kind": "line", "chain": "P", "run": "dssp",
                                                "position": 2, "label": "Synthetic site"}]}
    runner.finalize_project(config, cfg=cfg, results_dir=root, phase="plotting")
    assert {p.name: p.read_bytes() for p in (output / "dssp/dssp.state_profiles").glob("*.csv")} == exports_before
    assert any("Synthetic site" in p.read_text() for p in (output / "dssp/dssp.state_profiles").glob("*.svg"))
    before = {p.relative_to(output.parent): p.read_bytes() for p in output.parent.rglob("*") if p.is_file()}
    cfg["plots"]["include"].append("density_1d.profiles")
    with pytest.raises(ValueError, match="Composition density_1d.profiles unavailable"):
        runner.finalize_project(config, cfg=cfg, results_dir=root, phase="plotting")
    assert {p.relative_to(output.parent): p.read_bytes() for p in output.parent.rglob("*") if p.is_file()} == before
    assert {p.relative_to(statistics): p.read_bytes() for p in statistics.rglob("*") if p.is_file()} == numerical
    cfg["plots"]["include"] = []
    runner.finalize_project(config, cfg=cfg, results_dir=root, phase="plotting")
    assert list(output.parent.iterdir()) == [output.parent / "publication.json"]
    assert json.loads((output.parent / "publication.json").read_text())["reports"] == []


def test_publication_lock_recovers_after_process_termination(tmp_path):
    import subprocess
    import sys
    import pytest
    from mdscope.reporting.catalog import _catalog_lock

    destination = tmp_path / "published"
    code = ("from pathlib import Path; from mdscope.reporting.catalog import _catalog_lock; "
            "import sys; "
            "\nwith _catalog_lock(Path(sys.argv[1])):\n print('ready',flush=True)\n sys.stdin.read()")
    process = subprocess.Popen([sys.executable, "-c", code, str(destination)],
                               stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True)
    try:
        assert process.stdout.readline().strip() == "ready"
        with pytest.raises(RuntimeError, match="already active"):
            with _catalog_lock(destination):
                pass
        process.kill()
        process.wait(timeout=10)
        with _catalog_lock(destination):
            pass
    finally:
        if process.poll() is None:
            process.kill()
        process.wait(timeout=10)


def test_all_disabled_named_runs_are_excluded_from_default_selection():
    from mdscope.config.reporting import publication_plan
    cfg = {"analyses": {"sasa": {"enabled": True, "runs": {"paused": {"enabled": False}}}},
           "plots": {"enabled": True, "subjects": ["sasa"], "reports": []}}
    plan = publication_plan(cfg)
    assert plan["figure_ids"] == []
    assert plan["reports"] == []


def test_project_rejects_source_generation_change_between_comparisons(tmp_path, monkeypatch):
    import json
    import pandas as pd
    import pytest
    from mdscope.reporting import catalog
    from mdscope.statistics.evidence import file_digest
    statistics = tmp_path / "project_summary/statistics"
    statistics.mkdir(parents=True)
    (statistics / "manifest.json").write_text('{"status":"complete"}')
    source = statistics / "input.parquet"
    pd.DataFrame({"value": [0.]}).to_parquet(source)
    previous = tmp_path / "project_summary/figures"
    previous.mkdir()
    (previous / "previous.txt").write_text("complete previous generation")
    calls = []
    def publish(cfg, saved, destination, systems, figures, **kwargs):
        destination.mkdir(parents=True)
        (destination / "catalog.json").write_text(json.dumps({"sources": {"input.parquet": file_digest(source)}}))
        calls.append(systems)
        if len(calls) == 1:
            pd.DataFrame({"value": [1.]}).to_parquet(source)
    monkeypatch.setattr(catalog, "publish_catalog", publish)
    cfg = {"systems": {"one": {}, "two": {}, "three": {}},
           "plots": {"enabled": True, "include": ["rmsd.temporal"]}}
    with pytest.raises(ValueError, match="changed between condition comparisons"):
        publish_project(cfg, tmp_path)
    assert (previous / "previous.txt").read_text() == "complete previous generation"
    assert not list(previous.glob("*/catalog.json"))
