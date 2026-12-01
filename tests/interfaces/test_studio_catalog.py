"""Tests for studio catalog."""
from copy import deepcopy
import pytest
import yaml
from mdscope.config import resolve_config
from mdscope.studio.model import new_document, review
from tests.interfaces.studio_support import rmsd_document


def test_statistical_figure_kind_classifies_exact_plot_variants():
    from mdscope.studio.app import figure_stat_type
    assert figure_stat_type("time_series:rmsd_A:autocorrelation") == "Autocorrelation"
    assert figure_stat_type("time_series:rmsd_A:bootstrap_table") == "Bootstrap & replicate statistics"
    assert figure_stat_type("profiles:rmsf:comparison_table") == "Hypothesis tests & condition comparisons"
    assert figure_stat_type("time_series:rmsd_A:timeseries") == "Other figures"


def test_bulk_statistical_figure_selection_preserves_other_types(tmp_path, monkeypatch):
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
    auto = "figure:tree:time_series:rmsd_A:autocorrelation"
    boot = "figure:tree:time_series:rmsd_A:bootstrap_table"
    method = "figure:tree:method:Autocorrelation"
    assert any(item.key == auto for item in at.checkbox)
    assert any(item.key == boot for item in at.checkbox)
    at.checkbox(key=boot).check().run()
    at.checkbox(key=method).check().run()
    assert at.checkbox(key=auto).value
    assert at.checkbox(key=boot).value
    at.checkbox(key=method).uncheck().run()
    assert not at.checkbox(key=auto).value
    assert at.checkbox(key=boot).value
    assert not at.exception


def test_guided_family_fields_reuse_backend_estimator_capabilities():
    from mdscope.studio.model import statistics_selector_fields
    assert statistics_selector_fields("profiles") == ["profile", "inference", "ci", "hypothesis_tests"]
    assert statistics_selector_fields("solvation_rdfs") == ["solvent", "target_class", "site_class", "inference", "ci"]
    assert "hypothesis_tests" not in statistics_selector_fields("diffusion")


def test_dssp_card_contract_matches_writer_fields():
    from pathlib import Path

    from mdscope.registry import FusedOutput, artifact_schema
    schema = artifact_schema(FusedOutput("dssp", Path("assignments.parquet")), Path("assignments.parquet"))
    assert schema["columns"] == ["time_ps", "topology_residue_index", "residue", "dssp"]
    assert schema["row_grain"] == "one residue per analyzed frame per replicate"
    assert schema["units"]["time_ps"] == "ps"


def test_interaction_card_schema_matches_empty_producer():
    from pathlib import Path

    import numpy as np

    from mdscope.interactions.lipid_hydrogen_bonds import tabulate_events
    from mdscope.registry import FusedOutput, artifact_schema
    expected = tabulate_events(np.empty((0, 6)), None, [], [])
    schema = artifact_schema(FusedOutput("lipid_hydrogen_bonds", Path("events.parquet")), Path("events.parquet"))
    assert schema["columns"] == list(expected.columns)


def test_descriptive_interaction_figures_follow_lifetime_control():
    from mdscope.planning import analysis_figure_candidates
    cfg = resolve_config(new_document())
    assert [item["id"] for item in analysis_figure_candidates(cfg, "hydrogen_bonds")] == [
        "interactions:hydrogen_bonds:occupancy_heatmap"]
    cfg["analyses"]["lifetimes"]["enabled"] = True
    candidates = analysis_figure_candidates(cfg, "hydrogen_bonds")
    assert candidates[-1]["id"] == "interactions:hydrogen_bonds:lifetime_distribution"
    assert not any(item["requires_statistics"] for item in candidates)


def test_nonstructural_statistical_figures_survive_export(tmp_path):
    from mdscope.planning import statistical_figure_candidates
    doc = new_document()
    doc["statistics"]["enabled"] = True
    doc["statistics"]["metric_selection"]["profiles"] = [{"profile": "sasa_mean"}]
    doc["statistics"]["metric_selection"]["interactions"] = [{"kind": "hydrogen_bonds", "metric": "occupancy"}]
    figures = statistical_figure_candidates(resolve_config(doc))
    assert all(item["requires_statistics"] for item in figures)
    chosen = "interactions:hydrogen_bonds:occupancy:comparison_table"
    raw = yaml.safe_load(review(doc, tmp_path, {"statistics": [chosen]})[0])
    assert raw["plots"]["include"] == [chosen]


def test_rmsf_profile_contracts_are_not_frame_series(tmp_path):
    from mdscope.registry import structural_profile_contracts
    doc = new_document()
    doc["analyses"]["rmsf"]["enabled"] = True
    doc["selections"]["groups"] = {"patch": {"selection": "name CA"}}
    contracts = structural_profile_contracts(resolve_config(doc))
    assert [item["path_within_replica"] for item in contracts] == ["raw/rmsf.parquet", "raw/group_rmsf.parquet"]
    assert "equivalent_bfactor_A2" in contracts[0]["columns"]
    assert "equivalent_bfactor_A2" not in contracts[1]["columns"]
    assert "time_ps" not in contracts[0]["columns"]
    assert all(item["coordinate_source"] == "source" for item in contracts)
    assert all("cache" in item["statistics_requirement"] for item in contracts)


def test_membrane_and_dssp_scalar_controls_share_exact_contracts(tmp_path):
    doc = new_document()
    doc["analyses"]["membrane"].update(enabled=True, headgroup_selection="name P")
    doc["analyses"]["dssp"]["enabled"] = True
    doc["statistics"]["enabled"] = True
    doc["statistics"]["metric_selection"]["time_series"] = [
        {"metric": "membrane_thickness_A", "group": None}]
    choices = {"membrane": ["time_series:area_per_lipid_A2:timeseries"],
               "statistics": ["time_series:membrane_thickness_A:comparison_table"]}
    text, plan = review(doc, tmp_path, choices)
    metrics = {item["metric"]: item for item in plan["observable_contracts"]}
    assert len(metrics) == 7
    assert metrics["area_per_lipid_A2"]["units"]["area_per_lipid_A2"] == "angstrom^2"
    assert metrics["helix_fraction"]["units"]["helix_fraction"] == "fraction"
    assert yaml.safe_load(text)["plots"]["include"] == [*choices["membrane"], *choices["statistics"]]
    doc["analyses"]["membrane"]["thickness"] = {"enabled": False}
    _, plan = review(doc, tmp_path)
    assert "membrane_thickness_A" not in {item["metric"] for item in plan["observable_contracts"]}


def test_named_sasa_and_dssp_profile_identity_catalog():
    from mdscope.registry import configured_profile_variables
    doc = new_document()
    doc["analyses"]["sasa"] = {"enabled": True, "runs": {
        "isolated": {"target_selection": "protein", "occluder_selection": "protein"},
        "environment": {"target_selection": "protein", "occluder_selection": "all", "reference_run": "isolated"}}}
    doc["analyses"]["dssp"]["enabled"] = True
    items = configured_profile_variables(resolve_config(doc))
    assert [item["profile"] for item in items] == ["sasa_mean__isolated", "sasa_mean__environment",
        "sasa_buried_nm2__environment", "dssp_helix_occupancy", "dssp_sheet_occupancy", "dssp_coil_occupancy"]
    assert all(item["statistics_selector"] == {"profile": item["profile"]} for item in items)


def test_density_contract_parity_with_real_accumulator(tmp_path):
    import pandas as pd
    from mdscope_test_support import membrane_universe

    from mdscope.config import analysis_runs
    from mdscope.observables.density_1d import (
        DensityProfileAccumulator,
        temporal_density_profiles,
    )
    from mdscope.registry import configured_profile_variables, density_output_contracts
    doc = new_document()
    doc["analyses"]["density_1d"] = {"enabled": True, "runs": {"lipids": {
        "selections": {"heads": "resname POPC"}}}}
    cfg = resolve_config(doc)
    run, = analysis_runs(cfg, "density_1d")
    u = membrane_universe()
    observer = DensityProfileAccumulator(u, cfg, run.spec, run.run_id)
    for ts in u.trajectory:
        observer.update(u, float(ts.frame))
    observer.flush_frames(tmp_path, 0)
    observer.finalize(tmp_path)
    contract, = density_output_contracts(cfg)
    saved = pd.read_parquet(tmp_path / contract["path_within_replica"])
    assert list(saved.columns) == contract["columns"]
    assert set(saved.density_unit) == {contract["units"]["density"]}
    actual = temporal_density_profiles(tmp_path, cfg)
    assert set(actual) == {item["profile"] for item in configured_profile_variables(cfg)}


def test_distance_run_plan_and_heatmap_lifecycle(tmp_path):
    from mdscope.studio.model import delete_named_run
    doc = new_document()
    doc["analyses"]["residue_membrane_distance"] = {"enabled": True, "runs": {
        "heads": {"membrane_selection": "name P", "contact_cutoff_A": None},
        "all_lipids": {"membrane_selection": "resname POPC"}}}
    _, plan = review(doc, tmp_path)
    profiles = {item["profile"] for item in plan["profile_variables"]}
    assert "residue_membrane_distance__heads__mean_min_distance_A" in profiles
    assert "residue_membrane_distance__heads__fraction_frames_within_cutoff" not in profiles
    identifier = "profiles:residue_membrane_distance__heads:condition1:distance_heatmap"
    raw = yaml.safe_load(review(doc, tmp_path, {"residue_membrane_distance": [identifier]})[0])
    assert raw["plots"]["include"] == [identifier]
    doc["plots"] = {"enabled": True, "include": [identifier]}
    delete_named_run(doc, "residue_membrane_distance", "heads")
    assert doc["plots"]["include"] == []
    raw = yaml.safe_load(review(doc, tmp_path, {"residue_membrane_distance": [identifier]})[0])
    assert raw["plots"]["include"] == []


def test_distance_group_control_is_backend_boolean(tmp_path, monkeypatch):
    pytest.importorskip("streamlit")
    from streamlit.testing.v1 import AppTest

    from mdscope.studio import app
    monkeypatch.chdir(tmp_path)
    at = AppTest.from_file(app.__file__).run()
    at.checkbox(key="enable:residue_membrane_distance").check().run()
    assert not at.exception
    at.checkbox(key="edit:setting:residue_membrane_distance:groups").check().run()
    assert not at.exception
    raw = yaml.safe_load(next(item.value for item in at.code if "analyses:" in item.value))
    assert raw["analyses"]["residue_membrane_distance"]["groups"] is True


def test_shared_catalog_supplies_all_guided_profile_figures():
    from mdscope.planning import authoring_catalog, statistical_figure_candidates
    doc = new_document()
    doc["analyses"]["rmsf"]["enabled"] = True
    doc["statistics"]["metric_selection"]["profiles"] = [{"profile": "rmsf"}]
    cfg = resolve_config(doc)
    assert {item["id"] for item in authoring_catalog(cfg)["figures"]["statistics"]} == {
        item["id"] for item in statistical_figure_candidates(cfg)}


def test_inactive_catalog_normalizes_boolean_imports_without_mutation():
    from mdscope.config import DEFAULTS, merge
    from mdscope.planning import authoring_catalog
    doc = new_document()
    doc["analyses"]["motif_environment"] = False
    doc["analyses"]["rmsd"] = True
    before = deepcopy(doc)
    catalog = authoring_catalog(merge(DEFAULTS, doc), include_inactive=True)
    assert any(item["metric"] == "rmsd_A" for item in catalog["scalars"])
    assert doc == before


@pytest.mark.parametrize("family", ["time_series", "profiles", "interactions",
                                    "solvation_rdfs", "diffusion", "coupling"])
def test_statistics_family_contract_preserves_unrestricted_dynamic_metrics(family):
    from mdscope.studio.model import (
        set_statistics_exact_family,
        set_statistics_family_mode,
        statistics_family_mode,
    )
    doc = {"statistics": {"enabled": True, "metric_selection": None}}
    assert statistics_family_mode(doc, family) == "all"
    set_statistics_family_mode(doc, family, "all")
    assert doc["statistics"]["metric_selection"] is None
    before = deepcopy(doc)
    with pytest.raises(ValueError, match="complete dynamic identity"):
        set_statistics_exact_family(doc, family, [])
    assert doc == before
    set_statistics_family_mode(doc, family, "none")
    assert statistics_family_mode(doc, family) == "none"
    assert doc["statistics"]["metric_selection"][family] == []
    set_statistics_family_mode(doc, family, "all")
    assert statistics_family_mode(doc, family) == "all"
    assert family not in doc["statistics"]["metric_selection"]


def test_statistics_exact_conversion_validates_atomically_and_preserves_other_families():
    from mdscope.studio.model import (
        set_statistics_exact_family,
        statistics_family_mode,
    )
    doc = {"statistics": {"metric_selection": {"profiles": [{"profile": "rmsf"}]}}}
    before = deepcopy(doc)
    with pytest.raises(ValueError, match="complete dynamic identity"):
        set_statistics_exact_family(doc, "time_series", [{"metric": "rmsd_A"}])
    assert doc == before
    with pytest.raises(ValueError, match="require"):
        set_statistics_exact_family(doc, "time_series", [{"unknown": "rmsd_A"}],
                                    catalog_complete=True)
    assert doc == before
    set_statistics_exact_family(doc, "time_series", [{"metric": "rmsd_A"}],
                                catalog_complete=True)
    assert statistics_family_mode(doc, "time_series") == "exact"
    assert doc["statistics"]["metric_selection"]["profiles"] == [{"profile": "rmsf"}]


@pytest.mark.parametrize("family", ["time_series", "profiles", "interactions",
                                    "solvation_rdfs", "diffusion", "coupling"])
def test_statistics_imported_family_semantics_are_preserved_without_conversion(family):
    from mdscope.studio.model import statistics_family_mode
    for selection, expected in ((None, "all"), ({}, "all"),
                                ({family: []}, "none")):
        doc = {"statistics": {"metric_selection": deepcopy(selection)}}
        before = deepcopy(doc)
        assert statistics_family_mode(doc, family) == expected
        assert doc == before
    entry = {
        "time_series": {"metric": "rmsd_A"},
        "profiles": {"profile": "rmsf"},
        "interactions": {"kind": "hydrogen_bonds"},
        "solvation_rdfs": {"solvent": "water", "target_class": "protein", "site_class": "backbone"},
        "diffusion": {"metric": "lipid_diffusion"},
        "coupling": {"mechanism": "protein_lipid"},
    }[family]
    doc = {"statistics": {"metric_selection": {family: [entry]}}}
    before = deepcopy(doc)
    assert statistics_family_mode(doc, family) == "exact"
    assert doc == before


def test_planning_snapshot_resolves_one_consistent_draft(tmp_path, monkeypatch):
    from mdscope.studio import model

    doc = rmsd_document()
    original = model.resolve_config
    calls = []
    def counted(*args, **kwargs):
        calls.append(1)
        return original(*args, **kwargs)
    monkeypatch.setattr(model, "resolve_config", counted)
    plan, figures = model.planning_snapshot(doc, tmp_path)
    assert len(calls) == 1
    assert any(item["analysis"] == "rmsd" for item in plan["analyses"])
    assert any(item["id"] == "time_series:rmsd_A:timeseries"
               for item in figures["rmsd"])

    doc["analyses"]["rmsd"]["enabled"] = False
    plan, figures = model.planning_snapshot(doc, tmp_path)
    assert len(calls) == 2
    assert not any(item["analysis"] == "rmsd" for item in plan["analyses"])
    assert not figures["rmsd"]


def test_model_figure_hierarchy_commit_is_atomic_and_catalog_owned(tmp_path):
    from mdscope.planning import authoring_catalog
    from mdscope.studio.model import set_figure_selection

    doc = rmsd_document()
    doc["plots"] = {"enabled": True, "include": None, "time_series": False}
    catalog = authoring_catalog(resolve_config(doc), include_inactive=True)["figures"]
    before = deepcopy(doc)
    with pytest.raises(ValueError, match="Unknown figure IDs"):
        set_figure_selection(doc, catalog, ["time_series:unowned:timeseries"])
    assert doc == before

    chosen = "time_series:rmsd_A:timeseries"
    choices = set_figure_selection(doc, catalog, [chosen, chosen])
    assert doc["plots"]["include"] == [chosen]
    assert doc["plots"]["time_series"] is False
    assert choices["rmsd"] == [chosen]
    exported, _ = review(doc, tmp_path, choices)
    from mdscope.config import figure_enabled
    assert figure_enabled(resolve_config(yaml.safe_load(exported)), chosen)


def test_scientific_analysis_grouping_preserves_every_backend_option():
    from mdscope.studio.app import analysis_category, grouped_analyses
    from mdscope.studio.model import analysis_options

    options = analysis_options()
    grouped = grouped_analyses(options)
    assert [name for names in grouped.values() for name in names] == [
        name for category in grouped for name in options if analysis_category(name) == category
    ]
    assert set(name for names in grouped.values() for name in names) == set(options)
    assert len([name for names in grouped.values() for name in names]) == len(options)
    assert analysis_category("rmsd") == "Protein structure & dynamics"
    assert analysis_category("membrane") == "Membrane structure & dynamics"
