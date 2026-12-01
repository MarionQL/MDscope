"""Tests for studio ui authoring."""
from copy import deepcopy
import pytest
import yaml
from tests.interfaces.studio_support import rmsd_document


def test_app_group_editor_auto_ids_and_duplicate(tmp_path, monkeypatch):
    pytest.importorskip("streamlit")
    from streamlit.testing.v1 import AppTest

    from mdscope.studio import app
    monkeypatch.chdir(tmp_path)
    at = AppTest.from_file(app.__file__).run()
    at.button(key="edit:new_group:add").click().run()
    at.text_input(key="edit:group:group_1:selection").set_value("resid 10:60 and backbone").run()
    
    at.checkbox(key="enable:rmsd").check().run()
    at.multiselect(key="edit:groups:rmsd").set_value(["group_1"]).run()
    at.text_input(key="edit:rmsd:alignment:group_1").set_value("name CA").run()
    at.button(key="edit:group:group_1:Duplicate").click().run()
    assert not at.exception
    raw = yaml.safe_load(next(item.value for item in at.code if "analyses:" in item.value))
    assert list(raw["selections"]["groups"]) == ["group_1", "group_2"]
    assert raw["selections"]["groups"]["group_2"]["selection"] == "resid 10:60 and backbone"
    assert raw["selections"]["groups"]["group_2"]["alignment_selection"] == "name CA"
    assert raw["analyses"]["rmsd"]["groups"] == ["group_1"]


def test_studio_five_step_layout_and_group_default(tmp_path, monkeypatch):
    pytest.importorskip("streamlit")
    from streamlit.testing.v1 import AppTest

    from mdscope.studio import app
    from mdscope.studio.model import add_group, new_document
    doc = new_document()
    add_group(doc, "my_group")
    assert doc["selections"]["groups"]["my_group"]["selection"] == ""
    monkeypatch.chdir(tmp_path)
    at = AppTest.from_file(app.__file__).run()
    assert not at.exception
    assert len(at.tabs) == 5
    assert all("Selections & alignment" not in tab.label for tab in at.tabs)


def test_app_global_selection_yaml_deletion_preserves_named_groups(tmp_path, monkeypatch):
    pytest.importorskip("streamlit")
    from streamlit.testing.v1 import AppTest

    from mdscope.studio import app

    monkeypatch.chdir(tmp_path)
    doc = rmsd_document()
    doc["selections"]["features"] = "protein"
    doc["selections"]["groups"] = {"patch": {"selection": "resid 10:20"}}
    at = AppTest.from_file(app.__file__)
    at.session_state["document"] = deepcopy(doc)
    at.run()
    assert not at.exception
    editor = at.text_area(key="edit:selections")
    edited = yaml.safe_load(editor.value)
    edited.pop("features")
    editor.set_value(yaml.safe_dump(edited, sort_keys=False)).run()
    assert not at.exception
    exported = yaml.safe_load(next(item.value for item in at.code if "analyses:" in item.value))
    assert "features" not in exported["selections"]
    assert exported["selections"]["groups"] == doc["selections"]["groups"]


def test_app_group_duplicate_preserves_existing_group_and_choices(tmp_path, monkeypatch):
    pytest.importorskip("streamlit")
    from streamlit.testing.v1 import AppTest

    from mdscope.studio import app

    monkeypatch.chdir(tmp_path)
    doc = rmsd_document()
    doc["selections"]["groups"] = {
        "patch": {"selection": "protein"},
        "existing": {"selection": "resid 1:5"},
    }
    at = AppTest.from_file(app.__file__)
    at.session_state["document"] = deepcopy(doc)
    at.session_state["choices"] = {"rmsd": ["time_series:rmsd_A:timeseries"]}
    at.run()
    assert not at.exception
    at.button(key="edit:group:patch:Duplicate").click().run()
    assert not at.exception
    groups = at.session_state["document"]["selections"]["groups"]
    assert "patch" in groups and "existing" in groups and "group_1" in groups
    assert groups["group_1"]["selection"] == "protein"


def test_app_rejected_condition_removal_preserves_committed_state(tmp_path, monkeypatch):
    pytest.importorskip("streamlit")
    from streamlit.testing.v1 import AppTest

    from mdscope.studio import app, model

    monkeypatch.chdir(tmp_path)
    doc = rmsd_document()
    doc["systems"]["condition2"] = deepcopy(doc["systems"]["condition1"])
    at = AppTest.from_file(app.__file__)
    at.session_state["document"] = deepcopy(doc)
    at.session_state["choices"] = {"rmsd": ["time_series:rmsd_A:timeseries"]}
    at.run()
    before_doc = deepcopy(at.session_state["document"])
    before_choices = deepcopy(at.session_state["choices"])

    def reject(*args, **kwargs):
        raise ValueError("injected condition failure")

    monkeypatch.setattr(model, "delete_system", reject)
    # The project editor imports the operation into its own module.
    monkeypatch.setattr("mdscope.studio.project_editor.delete_system", reject)
    at.button(key="edit:system:condition2:remove").click().run()
    assert not at.exception
    assert any("injected condition failure" in error.value for error in at.error)
    assert at.session_state["document"] == before_doc
    assert at.session_state["choices"] == before_choices


def test_app_rejected_global_selection_yaml_preserves_export(tmp_path, monkeypatch):
    pytest.importorskip("streamlit")
    from streamlit.testing.v1 import AppTest

    from mdscope.studio import app

    monkeypatch.chdir(tmp_path)
    doc = rmsd_document()
    doc["selections"]["groups"] = {"patch": {"selection": "resid 10:20"}}
    at = AppTest.from_file(app.__file__)
    at.session_state["document"] = deepcopy(doc)
    at.run()
    before = deepcopy(at.session_state["document"])
    at.text_area(key="edit:selections").set_value("groups:\n  patch: anything").run()
    assert not at.exception
    assert any("named group editor" in item.value for item in at.error)
    assert at.session_state["document"] == before
    assert at.session_state["document"]["selections"]["groups"] == before["selections"]["groups"]
    at.text_area(key="edit:selections").set_value(
        yaml.safe_dump({key: value for key, value in before["selections"].items() if key != "groups"})
    ).run()
    assert not at.exception
    assert at.session_state["document"]["selections"] == before["selections"]


def test_app_global_selection_key_deletion_preserves_named_groups(tmp_path, monkeypatch):
    pytest.importorskip('streamlit')
    from streamlit.testing.v1 import AppTest

    from mdscope.studio import app
    monkeypatch.chdir(tmp_path)
    doc = rmsd_document()
    doc['selections']['protein'] = 'protein'
    doc['selections']['alignment'] = 'backbone'
    doc['selections']['groups'] = {'patch': {'label': 'Patch', 'selection': 'resid 1:5'}}
    at = AppTest.from_file(app.__file__)
    at.session_state['document'] = deepcopy(doc)
    at.run()
    assert not at.exception
    at.text_area(key='edit:selections').set_value('protein: protein\n').run()
    assert not at.exception
    exported = yaml.safe_load(next(item.value for item in at.code if 'analyses:' in item.value))
    assert 'alignment' not in exported['selections']
    assert exported['selections']['groups']['patch']['selection'] == 'resid 1:5'
    assert exported['selections']['groups']['patch']['label'] == 'Patch'


def test_app_invalid_global_selections_yaml_does_not_commit_partial_draft(tmp_path, monkeypatch):
    pytest.importorskip('streamlit')
    from streamlit.testing.v1 import AppTest

    from mdscope.studio import app
    monkeypatch.chdir(tmp_path)
    doc = rmsd_document()
    doc['selections']['groups'] = {'patch': {'selection': 'resid 1:10'}}
    doc['statistics']['metric_selection'] = {'time_series': [{'metric': 'rmsd_A'}]}
    at = AppTest.from_file(app.__file__)
    at.session_state['document'] = deepcopy(doc)
    at.run()
    assert not at.exception
    before = deepcopy(at.session_state['document'])
    at.text_area(key='edit:selections').set_value('groups:\n  patch: invalid\n').run()
    assert not at.exception
    assert at.session_state['document'] == before
    at.text_area(key='edit:selections').set_value('protein: protein\n').run()
    assert not at.exception
    assert at.session_state['document']['selections']['groups'] == before['selections']['groups']
