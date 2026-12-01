"""Tests for studio authoring."""
from copy import deepcopy
import pytest
import yaml
from mdscope.config import load_config, resolve_config
from mdscope.studio.model import import_document, new_document, review
from tests.interfaces.studio_support import rmsd_document


def test_new_document_rmsd_without_files_and_opt_in_figures(tmp_path):
    doc = rmsd_document()
    text, plan = review(doc, tmp_path)
    raw = yaml.safe_load(text)
    assert raw["plots"] == {"enabled": False, "include": []}
    assert not raw["statistics"]["enabled"]
    variable, = plan["observable_contracts"]
    assert variable["columns"] == ["time_ps", "rmsd_A"]
    assert variable["units"]["rmsd_A"] == "angstrom"
    assert variable["path_within_replica"] == "summary/timeseries.parquet"
    assert len([fig for fig in variable["figures"] if not fig["requires_statistics"]]) == 2
    choices = {"rmsd": ["time_series:rmsd_A:timeseries"]}
    text, _ = review(doc, tmp_path, choices)
    raw = yaml.safe_load(text)
    assert raw["plots"]["include"] == choices["rmsd"]
    assert raw["plots"]["enabled"]
    doc["analyses"]["rmsd"]["enabled"] = False
    text, _ = review(doc, tmp_path, choices)
    assert yaml.safe_load(text)["plots"]["include"] == []
    doc["analyses"]["rmsd"]["enabled"] = True
    assert yaml.safe_load(review(doc, tmp_path, choices)[0])["plots"]["include"] == choices["rmsd"]
    assert list(tmp_path.iterdir()) == []


def test_resolver_identical_to_yaml_entrypoint(tmp_path):
    doc = rmsd_document()
    path = tmp_path / "analysis.yaml"
    path.write_text(yaml.safe_dump(doc))
    assert resolve_config(doc, base=tmp_path) == load_config(path, check_paths=False)
    with pytest.raises(ValueError, match="mapping"):
        import_document("- unexpected list")


def test_exported_distribution_runs_through_production(project):
    from mdscope.pipeline.runner import finalize_project, run_one
    path, root = project("studio_export")
    doc = rmsd_document()
    fixture = yaml.safe_load(path.read_text())
    doc["systems"] = fixture["systems"]
    doc["project"] = fixture["project"]
    doc["time"] = fixture.get("time", {})
    doc["cache"] = {"aligned_coordinates": False}
    doc["analyses"]["rmsf"]["enabled"] = True
    text, plan = review(doc, path.parent, {"rmsd": ["time_series:rmsd_A:distribution"]})
    path.write_text(text)
    cfg = load_config(path)
    assert cfg["plots"]["distributions"]
    run_one(path, 0)
    import pandas as pd
    for item in plan["structural_profile_outputs"]:
        for replica in plan["replicates"]:
            saved = root / replica["system"] / replica["id"] / item["path_within_replica"]
            assert list(pd.read_parquet(saved).columns) == item["columns"]
    finalize_project(path, phase="plotting")
    assert [file.name for file in root.rglob("*.png")] == ["time_series@rmsd_A@distribution.png"]


def test_stale_group_figures_and_unrelated_statistics_are_removed(tmp_path):
    doc = rmsd_document()
    doc["statistics"]["enabled"] = True
    choices = {"rmsd": ["time_series:rmsd_A__group_deleted:timeseries"],
               "statistics": ["time_series:rmsd_A:comparison_table"]}
    raw = yaml.safe_load(review(doc, tmp_path, choices)[0])
    assert raw["plots"]["include"] == []


def test_disabled_imported_figures_do_not_get_enabled_by_authoring(tmp_path):
    doc = rmsd_document()
    doc["plots"] = {"enabled": False, "include": ["solvation:water_and_ions"]}
    raw = yaml.safe_load(review(doc, tmp_path, {"rmsd": []})[0])
    assert not raw["plots"]["enabled"]


def test_exact_figures_override_conflicting_imported_plot_switches(tmp_path):
    from mdscope.config import figure_enabled, plot_enabled

    doc = rmsd_document()
    doc["analyses"]["hydrogen_bonds"]["enabled"] = True
    doc["statistics"]["enabled"] = True
    doc["statistics"]["metric_selection"]["time_series"] = [
        {"metric": "rmsd_A", "group": None}]
    doc["plots"] = {
        "enabled": True, "include": None, "time_series": False,
        "interactions": False, "distributions": False,
        "autocorrelation": False, "bootstrap_tables": False,
        "families": {"time_series": False, "interactions": False, "profiles": False},
    }
    before = deepcopy(doc)
    choices = {
        "rmsd": ["time_series:rmsd_A:distribution"],
        "hydrogen_bonds": ["interactions:hydrogen_bonds:occupancy_heatmap"],
        "statistics": ["time_series:rmsd_A:autocorrelation",
                       "time_series:rmsd_A:bootstrap_table"],
    }
    text, _ = review(doc, tmp_path, choices)
    raw = yaml.safe_load(text)
    plots = raw["plots"]
    selected = [identifier for ids in choices.values() for identifier in ids]
    assert plots["enabled"] is True
    assert plots["include"] == selected
    assert all(plots[key] is True for key in (
        "time_series", "interactions", "distributions",
        "autocorrelation", "bootstrap_tables"))
    assert plots["families"] == {
        "time_series": True, "interactions": True, "profiles": False}
    exported = tmp_path / "analysis.yaml"
    exported.write_text(text)
    cfg = load_config(exported, check_paths=False)
    assert all(figure_enabled(cfg, identifier) for identifier in selected)
    assert not plot_enabled(cfg, "profiles")
    assert doc == before  # Exact export must not rewrite imported legacy mode.
    assert yaml.safe_load(review(doc, tmp_path)[0])["plots"] == before["plots"]


def test_exact_figure_export_reaches_production_renderer(tmp_path):
    import pandas as pd

    from mdscope.reporting.plotting import plot_time_series

    doc = rmsd_document()
    doc["plots"] = {
        "enabled": True, "include": None, "time_series": False,
        "distributions": False, "families": {"time_series": False},
    }
    selected = "time_series:rmsd_A:distribution"
    text, _ = review(doc, tmp_path, {"rmsd": [selected]})
    cfg = resolve_config(yaml.safe_load(text))
    root = tmp_path / "results"
    rep = root / "condition1" / "rep1"
    (rep / "summary").mkdir(parents=True)
    pd.DataFrame({"time_ps": [0., 1., 2., 3., 4.],
                  "rmsd_A": [1., 1.2, 1.5, 1.3, 1.4]}).to_parquet(
                      rep / "summary" / "timeseries.parquet")
    plot_time_series(cfg, root, {"condition1": [rep]})
    assert (root / "project_summary/figures/rmsd/secondary/time_series@rmsd_A@distribution.png").is_file()
    assert not (root / "project_summary/figures/rmsd/secondary/time_series@rmsd_A@timeseries.png").exists()


def test_imported_inactive_interaction_figures_cannot_leak_through_exact_mode(tmp_path):
    doc = new_document()
    doc["plots"] = {"enabled": True, "include": ["interactions:hydrogen_bonds:occupancy_heatmap"]}
    assert yaml.safe_load(review(doc, tmp_path, {})[0])["plots"]["include"] == []
    assert yaml.safe_load(review(doc, tmp_path)[0])["plots"]["include"] == doc["plots"]["include"]


def test_exact_mode_blocks_unowned_imported_ids_without_rewriting_legacy(tmp_path):
    doc = new_document()
    doc["plots"] = {"enabled": True, "include": ["time_series:custom_observable:timeseries"]}
    with pytest.raises(ValueError, match="ownership contracts"):
        review(doc, tmp_path, {})
    assert yaml.safe_load(review(doc, tmp_path)[0])["plots"] == doc["plots"]


def test_imported_category_switches_remain_backend_compatible():
    from mdscope.config import figure_enabled
    doc = rmsd_document()
    doc["plots"] = {"enabled": True, "include": None, "time_series": True}
    identifier = "time_series:rmsd_A:timeseries"
    assert figure_enabled(resolve_config(doc), identifier)
    doc["plots"]["time_series"] = False
    assert not figure_enabled(resolve_config(doc), identifier)
    doc["plots"]["time_series"] = True
    doc["plots"]["include"] = []
    assert not figure_enabled(resolve_config(doc), identifier)


def test_exact_figures_override_legacy_false_in_production_resolver(tmp_path):
    from mdscope.config import figure_enabled
    doc = rmsd_document()
    doc['plots'] = {'enabled': True, 'include': None,
                    'time_series': False, 'families': {'time_series': False}}
    figure = 'time_series:rmsd_A:timeseries'
    assert not figure_enabled(resolve_config(doc), figure)
    exported, _ = review(doc, tmp_path, {'rmsd': [figure]})
    cfg = resolve_config(yaml.safe_load(exported))
    assert figure_enabled(cfg, figure)
    assert cfg['plots']['include'] == [figure]
    assert cfg['plots']['time_series'] is True
    assert cfg['plots']['families']['time_series'] is True
    assert doc['plots']['time_series'] is False
