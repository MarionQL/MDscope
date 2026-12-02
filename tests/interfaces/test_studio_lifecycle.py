"""Tests for studio lifecycle."""
from copy import deepcopy
import pytest
import yaml
from mdscope.config import resolve_config
from mdscope.studio.model import change_group, import_document, new_document, review
from tests.interfaces.studio_support import rmsd_document


def test_groups_preserve_expressions_order_roundtrip_and_supported_keys(tmp_path):
    doc = rmsd_document()
    groups = {"patch": {"label": "Patch", "selection": "  resid 10:60 and backbone  ",
                         "alignment_selection": "segid PROA and name CA"},
              "lipids": {"selection": "resname POPC and name P"}}
    doc["selections"]["groups"] = deepcopy(groups)
    doc["analyses"]["rmsd"]["groups"] = ["patch", "lipids"]
    doc["analyses"]["alignment"]["enabled"] = True
    text, plan = review(doc, tmp_path)
    imported = import_document(text)
    assert imported["selections"]["groups"] == groups
    assert list(imported["selections"]["groups"]) == list(groups)
    assert plan["observable_contracts"][1]["alignment_selection"] == groups["patch"]["alignment_selection"]
    assert plan["observable_contracts"][1]["group_selection"] == groups["patch"]["selection"]
    assert not yaml.safe_load(text)["plots"]["include"]
    change_group(doc, "patch", "patch_copy", duplicate=True)
    assert list(doc["selections"]["groups"]) == ["patch", "patch_copy", "lipids"]
    change_group(doc, "patch", "renamed")
    assert doc["analyses"]["rmsd"]["groups"] == ["renamed", "lipids"]
    change_group(doc, "lipids")
    assert doc["analyses"]["rmsd"]["groups"] == ["renamed"]
    doc["analyses"]["rmsf"]["groups"] = ["renamed"]
    with pytest.raises(ValueError, match="groups"):
        resolve_config(doc)


def test_disabled_analysis_prunes_export_but_preserves_editable_choices(tmp_path):
    doc = new_document()
    doc["statistics"].update(enabled=True)
    doc["statistics"]["metric_selection"]["time_series"] = [{"metric": "membrane_thickness_A"}]
    doc["statistics"]["metric_selection"]["profiles"] = [{"profile": "rmsf"}]
    doc["plots"] = {"enabled": True, "include": ["membrane.temporal", "rmsf.residue_profile"]}
    original = deepcopy(doc)
    exported = yaml.safe_load(review(doc, tmp_path, {})[0])
    assert exported["statistics"]["metric_selection"]["time_series"] == []
    assert exported["statistics"]["metric_selection"]["profiles"] == []
    assert exported["plots"]["include"] == []
    assert doc == original
    doc["analyses"]["membrane"].update(enabled=True, headgroup_selection="name P")
    doc["analyses"]["rmsf"]["enabled"] = True
    exported = yaml.safe_load(review(doc, tmp_path, {})[0])
    assert exported["statistics"]["metric_selection"]["profiles"] == [{"profile": "rmsf"}]
    assert exported["statistics"]["metric_selection"]["time_series"] == [{"metric": "membrane_thickness_A"}]


def test_group_rename_and_delete_migrate_inference_identity():
    doc = new_document()
    doc["selections"]["groups"] = {"patch": {"selection": "name CA"}}
    selectors = doc["statistics"]["metric_selection"]
    selectors["time_series"] = [{"metric": "rmsd_A", "group": "patch"}]
    selectors["profiles"] = [{"profile": "rmsf__group_patch"}]
    change_group(doc, "patch", "renamed")
    assert doc["statistics"]["metric_selection"]["time_series"][0]["group"] == "renamed"
    assert doc["statistics"]["metric_selection"]["profiles"][0]["profile"] == "rmsf__group_renamed"
    change_group(doc, "renamed")
    assert doc["statistics"]["metric_selection"]["time_series"] == doc["statistics"]["metric_selection"]["profiles"] == []


def test_run_deletion_migrates_selectors_and_preserves_referenced_runs():
    from mdscope.studio.model import delete_named_run
    doc = new_document()
    doc["analyses"]["sasa"] = {"enabled": True, "runs": {
        "isolated": {}, "environment": {"reference_run": "isolated"}}}
    selectors = doc["statistics"]["metric_selection"]
    selectors["profiles"] = [{"profile": "sasa_mean__environment"}, {"profile": "sasa_buried_nm2__environment"}]
    doc["plots"] = {"enabled": True, "include": ["sasa.residue_accessibility"]}
    before = deepcopy(doc)
    with pytest.raises(ValueError, match="referenced"):
        delete_named_run(doc, "sasa", "isolated")
    assert doc == before
    delete_named_run(doc, "sasa", "environment")
    assert doc["statistics"]["metric_selection"]["profiles"] == []
    assert doc["plots"]["include"] == ["sasa.residue_accessibility"]
    with pytest.raises(ValueError, match="Last run"):
        delete_named_run(doc, "sasa", "isolated")


def test_disabled_run_statistics_are_filtered_without_losing_editable_choice(tmp_path):
    doc = new_document()
    doc["analyses"]["sasa"] = {"enabled": True, "runs": {"active": {}, "paused": {"enabled": False}}}
    doc["statistics"]["metric_selection"]["profiles"] = [{"profile": "sasa_mean__paused"}]
    raw = yaml.safe_load(review(doc, tmp_path, {})[0])
    assert raw["statistics"]["metric_selection"]["profiles"] == []
    assert doc["statistics"]["metric_selection"]["profiles"] == [{"profile": "sasa_mean__paused"}]


def test_group_lifecycle_migrates_density_distance_and_figure_choices():
    doc = new_document()
    doc["selections"]["groups"] = {"patch": {"selection": "name CA"}}
    doc["analyses"]["density_1d"] = {"enabled": True, "selections": {"target": {"selection": "all", "groups": True}}}
    doc["analyses"]["residue_membrane_distance"] = {"enabled": True, "groups": True}
    profiles = ["density_1d__default__target__patch", "residue_membrane_distance__default__group_patch__mean_min_distance_A"]
    doc["statistics"]["metric_selection"]["profiles"] = [{"profile": item} for item in profiles]
    ids = ["density_1d.profiles", "residue_membrane_distance.sequence_profile"]
    doc["plots"] = {"enabled": True, "include": ids}
    choices = {"statistics": list(ids)}
    change_group(doc, "patch", "new", choices=choices)
    expected = [item.replace("patch", "new") for item in profiles]
    assert [item["profile"] for item in doc["statistics"]["metric_selection"]["profiles"]] == expected
    assert doc["plots"]["include"] == choices["statistics"] == ids
    change_group(doc, "new", choices=choices)
    assert doc["plots"]["include"] == choices["statistics"] == ids
    assert doc["statistics"]["metric_selection"]["profiles"] == []


def test_commit_draft_owns_copy_and_accepts_incomplete_editor_state():
    from mdscope.studio.model import commit_draft
    document = new_document()
    draft = deepcopy(document)
    draft["systems"] = {}
    commit_draft(document, draft)
    draft["project"]["name"] = "later edit"
    assert document["systems"] == {}
    assert document["project"]["name"] != "later edit"


def test_invalid_run_creation_does_not_mutate_draft():
    from mdscope.studio.model import add_named_run
    doc = new_document()
    before = deepcopy(doc)
    with pytest.raises(ValueError, match="reserved"):
        add_named_run(doc, "sasa", "default")
    assert doc == before


def test_delete_disabled_run_removes_optional_contract_choices():
    from mdscope.studio.model import delete_named_run
    doc = new_document()
    doc["analyses"]["motif_environment"] = False
    doc["analyses"]["residue_membrane_distance"] = {"enabled": False, "runs": {
        "old": {"enabled": False}, "keep": {"enabled": False}}}
    profile = "residue_membrane_distance__old__fraction_frames_within_cutoff"
    doc["statistics"]["metric_selection"]["profiles"] = [{"profile": profile}]
    doc["plots"] = {"enabled": True, "include": ["residue_membrane_distance.sequence_profile"]}
    choices = {"statistics": ["residue_membrane_distance.sequence_profile"], "residue_membrane_distance": ["residue_membrane_distance.temporal_matrix"]}
    delete_named_run(doc, "residue_membrane_distance", "old", choices=choices)
    assert choices["residue_membrane_distance"] == ["residue_membrane_distance.temporal_matrix"]
    assert doc["statistics"]["metric_selection"]["profiles"] == []
    assert doc["plots"]["include"] == ["residue_membrane_distance.sequence_profile"]
    assert list(doc["analyses"]["residue_membrane_distance"]["runs"]) == ["keep"]


def test_disabled_membrane_suboption_filters_export_and_preserves_draft(tmp_path):
    doc = new_document()
    doc["analyses"]["membrane"] = {"enabled": True, "headgroup_selection": "name P", "area_per_lipid": {"enabled": False}}
    doc["statistics"]["metric_selection"]["time_series"] = [{"metric": "area_per_lipid_A2", "group": None}]
    before = deepcopy(doc)
    raw = yaml.safe_load(review(doc, tmp_path, {})[0])
    assert raw["statistics"]["metric_selection"]["time_series"] == []
    assert doc == before


def test_return_to_default_run_prunes_choices_and_protects_external_references(tmp_path):
    from mdscope.studio.model import clear_named_runs
    doc = new_document()
    doc["analyses"]["sasa"] = {"enabled": True, "runs": {"custom": {}}}
    profile = "sasa_mean__custom"
    doc["statistics"]["metric_selection"]["profiles"] = [{"profile": profile}]
    choices = {"sasa": ["sasa.residue_accessibility"]}
    doc["plots"] = {"enabled": True, "include": choices["sasa"][:]}
    doc["analyses"]["motif_environment"] = {"enabled": False, "sasa_run": "custom"}
    before = deepcopy(doc)
    with pytest.raises(ValueError, match="referenced"):
        clear_named_runs(doc, "sasa", choices=choices)
    assert doc == before
    doc["analyses"]["motif_environment"] = False
    clear_named_runs(doc, "sasa", choices=choices)
    assert "runs" not in doc["analyses"]["sasa"]
    assert choices["sasa"] == ["sasa.residue_accessibility"]
    assert doc["plots"]["include"] == choices["sasa"]
    assert yaml.safe_load(review(doc, tmp_path, choices)[0])["statistics"]["metric_selection"]["profiles"] == []


@pytest.mark.parametrize("operation", ["group", "run", "condition"])
def test_lifecycle_failure_preserves_document_and_figure_choices(monkeypatch, operation):
    """A late catalog failure must not leave partially pruned selectors or IDs."""
    from mdscope import planning
    from mdscope.studio import model

    doc = rmsd_document()
    doc["selections"]["groups"] = {"patch": {"selection": "protein"}}
    doc["analyses"]["rmsd"]["groups"] = ["patch"]
    doc["systems"]["condition2"] = deepcopy(doc["systems"]["condition1"])
    doc["analyses"]["sasa"] = {
        "enabled": True,
        "runs": {"first": {}, "second": {}},
    }
    choices = {"rmsd": ["time_series:rmsd_A:timeseries"],
               "sasa": ["profiles:sasa__first:profile"]}
    before, before_choices = deepcopy(doc), deepcopy(choices)
    original = planning.authoring_catalog
    calls = 0

    def fail_after_first(*args, **kwargs):
        nonlocal calls
        calls += 1
        if calls >= (2 if operation in {"group", "condition"} else 1):
            raise RuntimeError("injected catalog failure")
        return original(*args, **kwargs)

    monkeypatch.setattr(planning, "authoring_catalog", fail_after_first)
    with pytest.raises(RuntimeError, match="injected catalog failure"):
        if operation == "group":
            model.change_group(doc, "patch", "renamed", choices=choices)
        elif operation == "run":
            model.delete_named_run(doc, "sasa", "first", choices=choices)
        else:
            model.delete_system(doc, "condition2", choices=choices)
    assert doc == before
    assert choices == before_choices


def test_replica_lifecycle_rejects_invalid_removal_without_mutation():
    from mdscope.studio.model import add_replica, remove_replica

    doc = new_document()
    before = deepcopy(doc)
    with pytest.raises(ValueError, match="at least one replica"):
        remove_replica(doc, "condition1", 0)
    assert doc == before
    with pytest.raises(ValueError, match="Unknown replica index"):
        doc["systems"]["condition1"]["replicates"].append(
            {"label": "rep2", "trajectory": "rep2.xtc"})
        before = deepcopy(doc)
        remove_replica(doc, "condition1", 9)
    assert doc == before
    add_replica(doc, "condition1")
    labels = [rep["label"] for rep in doc["systems"]["condition1"]["replicates"]]
    assert labels == ["rep1", "rep2", "rep3"]
    remove_replica(doc, "condition1", 1)
    assert [rep["label"] for rep in doc["systems"]["condition1"]["replicates"]] == ["rep1", "rep3"]


def test_global_selections_replacement_is_atomic_and_exact():
    from mdscope.studio.model import replace_global_selections
    doc = rmsd_document()
    doc['selections'] = {'protein': 'protein', 'alignment': 'backbone',
                         'groups': {'patch': {'selection': 'resid 1:10'}}}
    original = deepcopy(doc)
    for invalid in (None, [], {'groups': {}}):
        with pytest.raises(ValueError):
            replace_global_selections(doc, invalid)
        assert doc == original
    replace_global_selections(doc, {'protein': 'name CA'})
    assert doc['selections'] == {'protein': 'name CA',
        'groups': {'patch': {'selection': 'resid 1:10'}}}
    text, _ = review(doc, '.')
    raw = yaml.safe_load(text)
    assert 'alignment' not in raw['selections']
    assert raw['selections']['groups'] == original['selections']['groups']


def test_rejected_group_and_named_run_mutations_preserve_all_choices():
    from mdscope.studio.model import add_named_run, change_group
    doc = rmsd_document()
    doc['selections']['groups'] = {'patch': {'selection': 'resid 1:10'}}
    doc['statistics']['metric_selection'] = {'time_series': [{'metric': 'rmsd_A', 'group': 'patch'}]}
    choices = {'rmsd': ['time_series:rmsd_A:timeseries']}
    before = deepcopy(doc)
    chosen = deepcopy(choices)
    with pytest.raises(ValueError, match='Unknown group'):
        change_group(doc, 'missing', 'renamed', choices=choices)
    assert doc == before and choices == chosen
    with pytest.raises(ValueError):
        add_named_run(doc, 'rmsd', 'run1')
    assert doc == before and choices == chosen
