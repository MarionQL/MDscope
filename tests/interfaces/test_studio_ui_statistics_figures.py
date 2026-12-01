"""Tests for studio ui statistics figures."""
from copy import deepcopy
import pytest
import yaml
from mdscope.config import resolve_config
from mdscope.studio.model import new_document
from tests.interfaces.studio_support import rmsd_document


def test_app_rmsd_slice_and_statistics(tmp_path, monkeypatch):
    pytest.importorskip("streamlit")
    from streamlit.testing.v1 import AppTest

    from mdscope.studio import app
    monkeypatch.chdir(tmp_path)
    at = AppTest.from_file(app.__file__).run()
    assert not at.exception
    at.checkbox(key="enable:rmsd").check().run()
    assert not at.exception
    assert any("ILLUSTRATIVE" in item.value for item in at.caption)
    assert not at.checkbox(key="figure:tree:time_series:rmsd_A:timeseries").value
    at.checkbox(key="figure:tree:time_series:rmsd_A:timeseries").check().run()
    text = next(item.value for item in at.code if "analyses:" in item.value)
    assert yaml.safe_load(text)["plots"]["include"] == ["time_series:rmsd_A:timeseries"]
    at.checkbox(key="stats:master").check().run()
    at.checkbox(key="stats:rmsd_A:None").check().run()
    assert not at.exception
    text = next(item.value for item in at.code if "analyses:" in item.value)
    raw = yaml.safe_load(text)
    assert raw["statistics"]["metric_selection"]["time_series"] == [
        {"metric": "rmsd_A", "group": None, "ci": True, "hypothesis_tests": True}]
    assert all(value == [] for key, value in raw["statistics"]["metric_selection"].items() if key != "time_series")
    at.checkbox(key="enable:rmsd").uncheck().run()
    assert not at.exception
    assert list(tmp_path.iterdir()) == []


def test_app_exact_figures_override_imported_disabled_family(tmp_path, monkeypatch):
    pytest.importorskip("streamlit")
    from streamlit.testing.v1 import AppTest

    from mdscope.studio import app

    monkeypatch.chdir(tmp_path)
    doc = rmsd_document()
    doc["plots"] = {
        "enabled": True, "include": None, "time_series": False,
        "families": {"time_series": False},
    }
    at = AppTest.from_file(app.__file__)
    at.session_state["document"] = deepcopy(doc)
    at.run()
    assert not at.exception
    exported = lambda: yaml.safe_load(
        next(item.value for item in at.code if "analyses:" in item.value))
    assert exported()["plots"] == doc["plots"]
    at.checkbox(key="figure:tree:time_series:rmsd_A:timeseries").check().run()
    assert not at.exception
    selected = "time_series:rmsd_A:timeseries"
    assert exported()["plots"]["include"] == [selected]
    assert exported()["plots"]["families"]["time_series"] is True
    assert exported()["plots"]["time_series"] is True
    from mdscope.config import figure_enabled
    assert figure_enabled(resolve_config(exported()), selected)


def test_app_preserves_legacy_inference_and_plot_switches(tmp_path, monkeypatch):
    pytest.importorskip("streamlit")
    from streamlit.testing.v1 import AppTest

    from mdscope.studio import app
    monkeypatch.chdir(tmp_path)
    document = {"systems": new_document()["systems"],
                "plots": {"enabled": True}, "statistics": {"bootstrap_draws": 100, "metric_selection": None}}
    at = AppTest.from_file(app.__file__)
    at.session_state["document"] = deepcopy(document)
    at.run()
    assert not at.exception
    raw = yaml.safe_load(next(item.value for item in at.code if "analyses:" in item.value))
    assert raw["plots"] == document["plots"]
    assert raw["statistics"]["bootstrap_draws"] == 100
    assert raw["statistics"]["enabled"]
    assert raw["statistics"]["metric_selection"] is None
    assert raw["analyses"]["alignment"]["enabled"]
    assert raw["analyses"]["rmsf"]["enabled"]
    at.checkbox(key="stats:tree:family:time_series").uncheck().run()
    assert not at.exception
    raw = yaml.safe_load(next(item.value for item in at.code if "analyses:" in item.value))
    assert raw["statistics"]["metric_selection"]["time_series"] == []
    assert "profiles" not in raw["statistics"]["metric_selection"]


def test_app_guided_rmsf_statistics_are_opt_in(tmp_path, monkeypatch):
    pytest.importorskip("streamlit")
    from streamlit.testing.v1 import AppTest

    from mdscope.studio import app
    monkeypatch.chdir(tmp_path)
    at = AppTest.from_file(app.__file__).run()
    at.checkbox(key="enable:rmsf").check().run()
    at.checkbox(key="stats:master").check().run()
    assert not at.checkbox(key="stats:profile:rmsf").value
    at.checkbox(key="stats:profile:rmsf").check().run()
    assert not at.exception
    raw = yaml.safe_load(next(item.value for item in at.code if "analyses:" in item.value))
    assert raw["statistics"]["metric_selection"]["profiles"] == [{"profile": "rmsf", "ci": True, "hypothesis_tests": True}]
    assert not raw["plots"]["include"]
    assert raw["statistics"]["metric_selection"]["time_series"] == []


def test_app_named_sasa_runs_update_output_and_statistic_identity(tmp_path, monkeypatch):
    pytest.importorskip("streamlit")
    from streamlit.testing.v1 import AppTest

    from mdscope.studio import app
    monkeypatch.chdir(tmp_path)
    at = AppTest.from_file(app.__file__).run()
    at.checkbox(key="enable:sasa").check().run()
    at.checkbox(key="edit:runs:sasa:enabled").check().run()
    at.text_input(key="edit:runs:sasa:new").set_value("isolated").run()
    at.button(key="edit:runs:sasa:add").click().run()
    assert not at.exception
    raw = yaml.safe_load(next(item.value for item in at.code if "analyses:" in item.value))
    assert raw["analyses"]["sasa"]["runs"] == {"isolated": {}}
    # Studio displays native absolute paths.
    assert any("sasa/isolated/residue_sasa.parquet" in item.value.replace("\\", "/")
               for item in at.code)
    at.checkbox(key="stats:master").check().run()
    assert not at.checkbox(key="stats:profile:sasa_mean__isolated").value
    at.checkbox(key="stats:profile:sasa_mean__isolated").check().run()
    raw = yaml.safe_load(next(item.value for item in at.code if "analyses:" in item.value))
    assert raw["statistics"]["metric_selection"]["profiles"][0]["profile"] == "sasa_mean__isolated"
    assert not raw["plots"]["include"]


def test_app_statistics_tree_preserves_dynamic_all_and_exact_choices(tmp_path, monkeypatch):
    pytest.importorskip("streamlit")
    from streamlit.testing.v1 import AppTest

    from mdscope.studio import app

    monkeypatch.chdir(tmp_path)
    doc = rmsd_document()
    doc["statistics"]["enabled"] = True
    doc["statistics"]["metric_selection"] = None
    at = AppTest.from_file(app.__file__)
    at.session_state["document"] = deepcopy(doc)
    at.run()
    assert not at.exception
    exported = lambda: yaml.safe_load(
        next(item.value for item in at.code if "analyses:" in item.value))
    assert exported()["statistics"]["metric_selection"] is None
    at.checkbox(key="stats:tree:family:time_series").uncheck().run()
    assert not at.exception
    assert exported()["statistics"]["metric_selection"]["time_series"] == []
    at.checkbox(key="stats:rmsd_A:None").check().run()
    assert not at.exception
    assert exported()["statistics"]["metric_selection"]["time_series"]
    at.checkbox(key="stats:tree:family:time_series").check().run()
    assert not at.exception
    assert "time_series" not in exported()["statistics"]["metric_selection"]


def test_app_legacy_import_preserves_all_metric_selection_on_noop(tmp_path, monkeypatch):
    pytest.importorskip("streamlit")
    from streamlit.testing.v1 import AppTest

    from mdscope.studio import app

    monkeypatch.chdir(tmp_path)
    doc = rmsd_document()
    doc["statistics"]["enabled"] = True
    doc["statistics"]["metric_selection"] = None
    at = AppTest.from_file(app.__file__)
    at.session_state["document"] = deepcopy(doc)
    at.run()
    assert not at.exception
    assert at.checkbox(key="stats:tree:family:time_series").value
    exported = yaml.safe_load(next(item.value for item in at.code if "analyses:" in item.value))
    assert exported["statistics"]["metric_selection"] is None


def test_app_imported_figure_categories_preserved_until_tree_edit(tmp_path, monkeypatch):
    pytest.importorskip("streamlit")
    from streamlit.testing.v1 import AppTest

    from mdscope.studio import app

    monkeypatch.chdir(tmp_path)
    doc = rmsd_document()
    doc["plots"] = {"enabled": True, "include": None, "time_series": True,
                    "profiles": False, "interactions": False}
    at = AppTest.from_file(app.__file__)
    at.session_state["document"] = deepcopy(doc)
    at.run()
    assert not at.exception
    exported = lambda: yaml.safe_load(
        next(item.value for item in at.code if "analyses:" in item.value))
    assert exported()["plots"] == doc["plots"]
    assert at.checkbox(key="figure:tree:time_series:rmsd_A:timeseries").value
    at.checkbox(key="figure:tree:time_series:rmsd_A:timeseries").uncheck().run()
    assert not at.exception
    assert exported()["plots"]["include"] == ["time_series:rmsd_A:distribution"]
    assert exported()["plots"]["enabled"] is True


def test_app_hierarchical_figures_support_category_and_individual_override(tmp_path, monkeypatch):
    pytest.importorskip("streamlit")
    from streamlit.testing.v1 import AppTest

    from mdscope.studio import app

    monkeypatch.chdir(tmp_path)
    doc = rmsd_document()
    doc["plots"] = {"enabled": False, "include": []}
    at = AppTest.from_file(app.__file__)
    at.session_state["document"] = deepcopy(doc)
    at.run()
    assert not at.exception
    category = at.checkbox(key="figure:tree:family:time_series")
    category.check().run()
    assert not at.exception
    leaf = at.checkbox(key="figure:tree:time_series:rmsd_A:timeseries")
    assert leaf.value
    leaf.uncheck().run()
    assert not at.exception
    assert not at.checkbox(key="figure:tree:family:time_series").value
    at.checkbox(key="figure:tree:all").check().run()
    assert not at.exception
    assert at.checkbox(key="figure:tree:time_series:rmsd_A:timeseries").value


def test_app_interaction_occupancy_cutoff_round_trip(tmp_path, monkeypatch):
    pytest.importorskip("streamlit")
    from streamlit.testing.v1 import AppTest

    from mdscope.studio import app

    monkeypatch.chdir(tmp_path)
    doc = rmsd_document()
    doc["statistics"]["enabled"] = True
    doc["statistics"]["interaction_min_occupancy"] = 0.20
    at = AppTest.from_file(app.__file__)
    at.session_state["document"] = deepcopy(doc)
    at.run()
    assert not at.exception
    assert at.slider(key="stats:interaction_min_occupancy").value == 0.20
    at.slider(key="stats:interaction_min_occupancy").set_value(0.35).run()
    assert not at.exception
    exported = yaml.safe_load(next(item.value for item in at.code if "analyses:" in item.value))
    assert exported["statistics"]["interaction_min_occupancy"] == pytest.approx(0.35)


def test_app_statistics_preview_uses_current_hierarchy_selection(tmp_path, monkeypatch):
    import json
    pytest.importorskip("streamlit")
    from streamlit.testing.v1 import AppTest

    from mdscope.studio import app

    monkeypatch.chdir(tmp_path)
    doc = rmsd_document()
    doc["statistics"]["enabled"] = True
    at = AppTest.from_file(app.__file__)
    at.session_state["document"] = deepcopy(doc)
    at.run()
    assert not at.exception

    def selected_metrics():
        payloads = [
            json.loads(item.value) if isinstance(item.value, str) else item.value
            for item in at.json
        ]
        return [
            item["metric"] for obj in payloads
            if isinstance(obj, dict) and obj.get("family") == "time_series"
            for item in obj.get("metric_selection") or []
        ]

    assert "rmsd_A" not in selected_metrics()
    at.checkbox(key="stats:rmsd_A:None").check().run()
    assert not at.exception
    assert "rmsd_A" in selected_metrics()
    at.checkbox(key="stats:rmsd_A:None").uncheck().run()
    assert not at.exception
    assert "rmsd_A" not in selected_metrics()
