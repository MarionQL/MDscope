"""Tests for studio topology."""
import pytest
import yaml
from mdscope.studio.model import new_document, topology_preflight
from tests.interfaces.studio_support import rmsd_document


def test_topology_preflight_real_counts_no_trajectory_read(project):
    path, root = project("studio_topology")
    doc = yaml.safe_load(path.read_text())
    doc["systems"]["tiny"]["replicates"][0]["trajectory"] = "missing.xtc"
    doc["selections"]["groups"] = {"ca": {"selection": "protein and name CA"}}
    counts = topology_preflight(doc, path.parent)
    details = counts["tiny"]["groups"]["ca"]["measurement"]
    assert details["atoms"] > 0
    assert details["residues"] == details["atoms"]
    assert details["first_atoms"][0]["name"] == "CA"
    assert details["residue_labels"]
    assert not root.exists()
    for selection in ("resname NOTHING", "this is invalid syntax"):
        doc["selections"]["groups"]["ca"]["selection"] = selection
        with pytest.raises(ValueError):
            topology_preflight(doc, path.parent)


def test_group_edit_does_not_restart_completed_topology(tmp_path, monkeypatch):
    """A group addition may revalidate groups, never erase loaded identifiers."""
    pytest.importorskip("streamlit")
    from concurrent.futures import Future

    from streamlit.testing.v1 import AppTest

    from mdscope.studio import app, topology_preview

    monkeypatch.chdir(tmp_path)
    counters = {"topology": 0, "groups": 0}

    def done(value):
        future = Future()
        future.set_result(value)
        return future

    def fake_topologies(systems, base):
        counters["topology"] += 1
        return done({
            system_id: {"atoms": 3, "residues": 2, "segments": 1,
                        "identifiers": {"SegIDs": ["PROA"],
                                        "Chain IDs": ["A"],
                                        "Residue names": ["ALA"]}}
            for system_id in systems
        })

    def fake_groups(systems, base, groups):
        counters["groups"] += 1
        return done({system_id: {
            group_id: {"error": "Enter an atom selection"}
            for group_id in groups
        } for system_id in systems})

    monkeypatch.setattr(topology_preview, "submit_topologies", fake_topologies)
    monkeypatch.setattr(topology_preview, "submit_groups", fake_groups)
    at = AppTest.from_file(app.__file__).run()
    assert not at.exception
    assert counters["topology"] == 1
    at.button(key="edit:new_group:add").click().run()
    assert not at.exception
    assert counters["topology"] == 1
    assert counters["groups"] >= 2
    assert at.session_state["studio:topology_future"].result()


def test_combined_topology_preview_reads_once_and_matches_groups(tmp_path, monkeypatch):
    import numpy as np

    from mdscope.studio import topology_preview as preview

    calls = []
    class FakeAtoms:
        segids = np.array(["PROA", "PROA", "SOLV"])
        chainIDs = np.array(["A", "A", ""])
        resnames = np.array(["ALA", "ALA", "HOH"])
        def __len__(self):
            return 3

    class FakeUniverse:
        def __init__(self, path):
            calls.append(path)
            self.atoms = FakeAtoms()
            self.residues = [object(), object()]
            self.segments = [object(), object()]
        def select_atoms(self, expression):
            assert expression == "segid PROA"
            class Match:
                residues = [object()]
                def __len__(self):
                    return 2
            return Match()

    topology = tmp_path / "topology.pdb"
    topology.touch()
    monkeypatch.setattr(preview, "Universe", FakeUniverse)
    result = preview.inspect_preview(
        {"one": {"topology": topology.name}}, tmp_path,
        {"protein_a": {"selection": "segid PROA"}})
    assert len(calls) == 1
    assert result["metadata"]["one"]["atoms"] == 3
    assert result["metadata"]["one"]["identifiers"]["SegIDs"] == ["PROA", "SOLV"]
    assert result["groups"]["one"]["protein_a"] == {"atoms": 2, "residues": 1}


def test_background_topology_missing_file_and_group_independence(tmp_path):
    from mdscope.studio.topology_preview import (
        inspect_groups,
        inspect_topologies,
        topology_signature,
    )
    systems = {"one": {"topology": "not_here.tpr"}}
    signature = topology_signature(systems, tmp_path)
    assert signature == topology_signature(systems, tmp_path)
    assert "not found" in inspect_topologies(systems, tmp_path)["one"]["error"]
    assert "error" in inspect_groups(systems, tmp_path, {"patch": {"selection": "name CA"}})["one"]


def test_topology_required_export_invalidates_after_selection_edit(project, monkeypatch):
    pytest.importorskip("streamlit")
    from streamlit.testing.v1 import AppTest

    from mdscope.studio import app
    path, root = project("studio_guard")
    monkeypatch.chdir(path.parent)
    doc = rmsd_document()
    doc["systems"] = yaml.safe_load(path.read_text())["systems"]
    doc["selections"]["groups"] = {"ca": {"selection": "name CA"}}
    at = AppTest.from_file(app.__file__)
    at.session_state["document"] = doc
    at.run()
    next(item for item in at.checkbox if item.label == "Require topology preflight before export").check().run()
    assert at.get("download_button")[0].proto.disabled
    next(item for item in at.button if item.label == "Validate topology selections (no XTC)").click().run()
    assert not at.exception
    assert not at.get("download_button")[0].proto.disabled
    at.text_input(key="edit:group:ca:selection").set_value("resname NOTHING").run()
    assert at.get("download_button")[0].proto.disabled
    next(item for item in at.button if item.label == "Validate topology selections (no XTC)").click().run()
    assert any("zero" in item.value for item in at.error)
    assert not at.get("download_button")
    assert not root.exists()


def test_automatic_topology_preview_uses_real_parser(project, monkeypatch):
    pytest.importorskip("streamlit")
    from concurrent.futures import Future

    from streamlit.testing.v1 import AppTest

    from mdscope.studio import app, topology_preview
    path, root = project("studio_selection_preview")
    monkeypatch.chdir(path.parent)
    doc = new_document()
    doc["systems"] = yaml.safe_load(path.read_text())["systems"]
    doc["selections"]["groups"] = {"ca": {"selection": "protein and name CA"}}
    # Execute the actual topology parsing deterministically for AppTest rather
    # than depending on a background worker finishing during a UI rerun.
    def completed(function, *args):
        future = Future()
        try:
            future.set_result(function(*args))
        except Exception as exc:
            future.set_exception(exc)
        return future

    monkeypatch.setattr(topology_preview, "submit_topologies",
                        lambda systems, base: completed(
                            topology_preview.inspect_topologies, systems, base))
    monkeypatch.setattr(topology_preview, "submit_groups",
                        lambda systems, base, groups: completed(
                            topology_preview.inspect_groups, systems, base, groups))
    at = AppTest.from_file(app.__file__)
    at.session_state["document"] = doc
    at.run()
    assert not at.exception
    assert any("ca:" in item.value and "atoms" in item.value
               for item in at.caption)
    assert not root.exists()

    at.text_input(key="edit:group:ca:selection").set_value("resname NOTHING").run()
    assert not at.exception
    assert any("matches zero atoms" in item.value for item in at.warning)
    assert not root.exists()
