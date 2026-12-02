"""Shared backend contracts retained after YAML authoring replacement."""
from copy import deepcopy
from mdscope.config import resolve_config
from tests.config_support import disabled_document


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


def test_rmsf_profile_contracts_are_not_frame_series(tmp_path):
    from mdscope.registry import structural_profile_contracts
    doc = disabled_document()
    doc["analyses"]["rmsf"]["enabled"] = True
    doc["selections"]["groups"] = {"patch": {"selection": "name CA"}}
    contracts = structural_profile_contracts(resolve_config(doc))
    assert [item["path_within_replica"] for item in contracts] == ["raw/rmsf.parquet", "raw/group_rmsf.parquet"]
    assert "equivalent_bfactor_A2" in contracts[0]["columns"]
    assert "equivalent_bfactor_A2" not in contracts[1]["columns"]
    assert "time_ps" not in contracts[0]["columns"]
    assert all(item["coordinate_source"] == "source" for item in contracts)
    assert all("cache" in item["statistics_requirement"] for item in contracts)


def test_named_sasa_and_dssp_profile_identity_catalog():
    from mdscope.registry import configured_profile_variables
    doc = disabled_document()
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
    doc = disabled_document()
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


def test_inactive_catalog_normalizes_boolean_imports_without_mutation():
    from mdscope.config import DEFAULTS, merge
    from mdscope.planning import authoring_catalog
    doc = disabled_document()
    doc["analyses"]["motif_environment"] = False
    doc["analyses"]["rmsd"] = True
    before = deepcopy(doc)
    catalog = authoring_catalog(merge(DEFAULTS, doc), include_inactive=True)
    assert any(item["metric"] == "rmsd_A" for item in catalog["scalars"])
    assert doc == before
