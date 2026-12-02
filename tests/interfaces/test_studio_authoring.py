"""Tests for studio authoring."""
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
    assert len(variable["figures"]) == 2
    choices = {"rmsd": ["rmsd.temporal"]}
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






def test_disabled_imported_figures_do_not_get_enabled_by_authoring(tmp_path):
    doc = rmsd_document()
    doc["plots"] = {"enabled": False, "include": ["solvation.count_traces"]}
    raw = yaml.safe_load(review(doc, tmp_path, {"rmsd": []})[0])
    assert not raw["plots"]["enabled"]






def test_imported_inactive_interaction_figures_cannot_leak_through_exact_mode(tmp_path):
    doc = new_document()
    doc["plots"] = {"enabled": True, "include": ["hydrogen_bonds.occupancy_heatmap"]}
    assert yaml.safe_load(review(doc, tmp_path, {})[0])["plots"]["include"] == []
    assert yaml.safe_load(review(doc, tmp_path)[0])["plots"]["include"] == doc["plots"]["include"]






