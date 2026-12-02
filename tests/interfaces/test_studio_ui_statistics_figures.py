"""Canonical composition, table and report controls in the real Studio app."""
import pytest
import yaml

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
    assert not at.checkbox(key="figure:catalog:rmsd.temporal").value
    at.checkbox(key="figure:catalog:rmsd.temporal").check().run()
    next(item for item in at.checkbox if item.label == "Enable saved-data publication").check().run()
    text = next(item.value for item in at.code if "analyses:" in item.value)
    assert yaml.safe_load(text)["plots"]["include"] == ["rmsd.temporal"]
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



def test_app_tables_reports_and_exact_empty_selection(tmp_path, monkeypatch):
    pytest.importorskip("streamlit")
    from streamlit.testing.v1 import AppTest
    from mdscope.studio import app
    monkeypatch.chdir(tmp_path)
    at = AppTest.from_file(app.__file__).run()
    assert not at.exception
    next(item for item in at.multiselect if item.label == "Statistical tables").set_value(["evidence"]).run()
    next(item for item in at.multiselect if item.label == "PDF reports").set_value([]).run()
    next(item for item in at.checkbox if item.label == "Enable saved-data publication").check().run()
    assert not at.exception
    raw = yaml.safe_load(next(item.value for item in at.code if "analyses:" in item.value))
    assert raw["plots"] == {"enabled": True, "include": [], "tables": ["evidence"], "reports": []}
    assert not list(tmp_path.iterdir())


@pytest.mark.parametrize("plots", [
    {"enabled": False, "include": ["rmsd.temporal"]},
    {"enabled": True, "include": None, "subjects": ["rmsd"], "tables": [], "reports": []},
])
def test_app_open_preserves_disabled_exact_and_subject_defaults(tmp_path, monkeypatch, plots):
    pytest.importorskip("streamlit")
    from streamlit.testing.v1 import AppTest
    from mdscope.studio import app
    from tests.interfaces.studio_support import rmsd_document
    monkeypatch.chdir(tmp_path)
    document = rmsd_document()
    document["plots"] = plots
    at = AppTest.from_file(app.__file__)
    at.session_state["document"] = document
    at.run()
    assert not at.exception
    exported = yaml.safe_load(next(item.value for item in at.code if "analyses:" in item.value))
    assert exported["plots"] == plots
