"""Tests for saved input validation."""
from copy import deepcopy
import numpy as np
import pandas as pd
import pytest
import yaml
from mdscope.config import iter_replicates, resolve_config
from mdscope.pipeline.runner import finalize_project
from mdscope.studio.model import inspect_results_directory
from tests.pipeline.saved_input_support import _row


@pytest.mark.parametrize("times", [[0., 0., 2.], [2., 1., 0.], [0., np.nan, 2.], []])
def test_inventory_and_finalize_reject_invalid_summary_without_mutation(tmp_path, times, saved_project):
    doc, cfg, root, rep, summary = saved_project
    pd.DataFrame({"time_ps": times}).to_parquet(summary)
    snapshot = {p: p.read_bytes() for p in root.rglob('*') if p.is_file()}
    row = _row(doc, tmp_path, root)
    assert row["status"] == "incompatible"
    assert "time_ps" in row["reason"]
    with pytest.raises(RuntimeError, match="persisted|verified"):
        finalize_project(tmp_path / "analysis.yaml", cfg=cfg, results_dir=root)
    assert all(p.read_bytes() == data for p, data in snapshot.items())
    assert not (root / "project_summary").exists()


@pytest.mark.parametrize("identity,processed", [(["wrong", "rep1"], 3),
                                              (["condition1", "rep1"], 2)])
def test_inventory_detects_checkpoint_identity_and_frame_mismatch(tmp_path, identity, processed, saved_project):
    doc, cfg, root, rep, summary = saved_project
    cache = summary.parent.parent / "cache"
    cache.mkdir()
    np.savez(cache / "stream_checkpoint.npz", replicate_identity=identity, processed=processed)
    row = _row(doc, tmp_path, root)
    assert row["status"] == "incompatible"
    assert "checkpoint" in row["reason"]


def test_missing_saved_replica_is_reported_instead_of_breaking_inventory(tmp_path, saved_project):
    doc, cfg, root, _, _ = saved_project
    doc["systems"]["other"] = deepcopy(doc["systems"]["condition1"])
    rows = inspect_results_directory(doc, tmp_path, root)
    assert any(r["condition"] == "other" and r["status"] == "missing" for r in rows)


def test_complete_products_without_saved_configuration_have_unknown_provenance(tmp_path, saved_project):
    doc, _, root, _, _ = saved_project
    (root / "resolved_config.yaml").unlink()
    row = _row(doc, tmp_path, root)
    assert row["status"] == "unknown"
    assert not row["statistics_ready"]
    assert "configuration" in row["reason"]


def test_coverage_includes_absent_expected_replica_rows():
    from mdscope.studio.model import results_coverage
    coverage = results_coverage([{
        "analysis": "sasa", "run_id": "A", "condition": "control",
        "replica": "rep1", "status": "verified_existing",
        "expected_replicates": ["rep1", "rep2"],
    }])
    assert coverage[0]["status"] == "partial"
    assert coverage[0]["replicas"]["rep2"] == "missing"


def test_streamed_scalar_inventory_rejects_missing_metric_without_mutation(tmp_path, project):
    from mdscope.config import load_config
    from mdscope.pipeline.runner import run_one
    path, root = project("missing_scalar")
    run_one(path, 0)
    cfg = load_config(path)
    rep = next(iter(iter_replicates(cfg, path)))
    summary = root / rep.system / rep.label / "summary/timeseries.parquet"
    table = pd.read_parquet(summary).drop(columns=["rmsd_A"])
    table.to_parquet(summary)
    before = {p: p.read_bytes() for p in root.rglob("*") if p.is_file()}
    row = next(r for r in inspect_results_directory(cfg, path.parent, root) if r["analysis"] == "rmsd")
    assert row["status"] == "incompatible"
    from mdscope.pipeline.persisted_inputs import validate_replica_products
    # Direct finalization must inspect core-stream contracts as well as fused outputs.
    with pytest.raises(RuntimeError, match="rmsd"):
        validate_replica_products(cfg, root, [rep])
    with pytest.raises(RuntimeError, match="rmsd"):
        finalize_project(path, cfg=cfg, results_dir=root)
    assert all(p.read_bytes() == value for p, value in before.items())


def test_temporal_rmsf_rejects_corruption_beyond_header_buffer(tmp_path):
    from zipfile import ZipFile

    from mdscope.observables.rmsf import temporal_rmsf_readiness
    cache = tmp_path / "cache"
    cache.mkdir()
    (tmp_path / "raw").mkdir()
    atoms = pd.DataFrame({"atom_index": np.arange(100), "residue": ["A:ALA1"] * 100})
    atoms.to_parquet(cache / "feature_atoms.parquet")
    atoms.to_parquet(tmp_path / "raw/rmsf.parquet")
    times = np.arange(1000.)
    path = cache / "aligned-part-00000.npz"
    np.savez(path, time_ps=times, xyz=np.zeros((1000, 100, 3)))
    assert temporal_rmsf_readiness(tmp_path, times)[0]
    with ZipFile(path) as archive:
        info = archive.getinfo("xyz.npy")
        offset = info.header_offset + 30 + len(info.filename) + len(info.extra) + info.compress_size - 1
    with path.open("r+b") as handle:
        handle.seek(offset)
        value = handle.read(1)
        handle.seek(offset)
        handle.write(bytes([value[0] ^ 1]))
    ready, reason = temporal_rmsf_readiness(tmp_path, times)
    assert not ready
    assert "CRC" in reason


@pytest.mark.parametrize("missing_column", ["tail", "carbon_position", "n_lipids"])
def test_registered_companion_schema_rejects_missing_fields_without_mutation(tmp_path, missing_column):
    """Readable companion Parquet files still need their registered columns."""
    from mdscope.pipeline.persisted_inputs import validate_analysis_output
    from mdscope.registry import FusedOutput

    entry = FusedOutput("membrane_order", tmp_path / "timeseries.parquet")
    cfg = {"analyses": {"membrane_order": {"enabled": True}}}
    pd.DataFrame({"time_ps": [0.0, 1.0]}).to_parquet(entry.path)
    mapping = tmp_path / "site_mapping.parquet"
    expected = pd.DataFrame({
        "resname": ["POPC"], "tail": ["sn1"], "carbon_position": [2],
        "atom_name": ["C32"], "n_lipids": [1],
    })
    expected.to_parquet(mapping)
    pd.DataFrame({"profile": pd.Series(dtype=str),
                  "file": pd.Series(dtype=str)}).to_parquet(tmp_path / "profile_index.parquet")

    validate_analysis_output(entry, cfg)
    expected.drop(columns=[missing_column]).to_parquet(mapping)
    before = {p: p.read_bytes() for p in tmp_path.iterdir() if p.is_file()}
    with pytest.raises(RuntimeError, match=f"site_mapping.parquet.*missing columns.*{missing_column}"):
        validate_analysis_output(entry, cfg)
    assert before == {p: p.read_bytes() for p in tmp_path.iterdir() if p.is_file()}


def test_registered_companion_schema_accepts_additional_dynamic_columns(tmp_path):
    """Registry contracts prescribe required columns, not a closed table schema."""
    from mdscope.pipeline.persisted_inputs import validate_analysis_output
    from mdscope.registry import FusedOutput

    entry = FusedOutput("membrane_order", tmp_path / "timeseries.parquet")
    cfg = {"analyses": {"membrane_order": {"enabled": True}}}
    pd.DataFrame({"time_ps": [0.0], "order_mean": [0.4]}).to_parquet(entry.path)
    pd.DataFrame({"resname": ["POPC"], "tail": ["sn1"],
                  "carbon_position": [2], "atom_name": ["C32"], "n_lipids": [1],
                  "new_optional_column": [0]}).to_parquet(tmp_path / "site_mapping.parquet")
    pd.DataFrame({"profile": pd.Series(dtype=str),
                  "file": pd.Series(dtype=str),
                  "other_metadata": pd.Series(dtype=str)}).to_parquet(tmp_path / "profile_index.parquet")
    validate_analysis_output(entry, cfg)


def test_saved_inventory_and_finalizer_share_companion_schema_verdict(tmp_path, saved_project):
    """A complete marker cannot promote a schema-incomplete companion to ready."""
    doc, _, root, rep, _ = saved_project
    doc["analyses"]["sasa"]["atom_sasa_selection"] = "name CA"
    cfg = resolve_config(doc, base=tmp_path)
    (root / "resolved_config.yaml").write_text(yaml.safe_dump(cfg))
    atom_file = root / rep.system / rep.label / "profiles/sasa/atom_sasa.parquet"
    atoms = pd.DataFrame({
        "time_ps": [0.0, 1.0, 2.0],
        "atom_index": [0, 0, 0],
        "topology_residue_index": [0, 0, 0],
        "atom_name": ["CA"] * 3,
        "sasa_nm2": [1.0, 2.0, 3.0],
    })
    atoms.to_parquet(atom_file)
    assert _row(doc, tmp_path, root)["status"] == "verified_existing"

    atoms.drop(columns=["atom_name"]).to_parquet(atom_file)
    snapshot = {p: p.read_bytes() for p in root.rglob("*") if p.is_file()}
    row = _row(doc, tmp_path, root)
    assert row["status"] == "incompatible"
    assert "atom_sasa.parquet" in row["reason"]
    assert "atom_name" in row["reason"]
    with pytest.raises(RuntimeError, match="atom_sasa.parquet.*missing columns"):
        finalize_project(tmp_path / "analysis.yaml", cfg=cfg, results_dir=root)
    assert snapshot == {p: p.read_bytes() for p in root.rglob("*") if p.is_file()}



def test_saved_project_copies_keep_numerical_data_and_provenance_isolated(tmp_path, saved_input_tables):
    from tests.pipeline.saved_input_support import build_saved_project

    _, _, _, _, first = build_saved_project(tmp_path / "first", saved_input_tables)
    doc, cfg, root, rep, second = build_saved_project(tmp_path / "second", saved_input_tables)
    assert first.read_bytes() == second.read_bytes() == saved_input_tables[1].read_bytes()
    first.write_bytes(b"corrupt")
    assert second.read_bytes() == saved_input_tables[1].read_bytes()
    assert cfg == resolve_config(doc, base=tmp_path / "second")
    assert yaml.safe_load((root / "resolved_config.yaml").read_text()) == cfg
    assert _row(doc, tmp_path / "second", root)["status"] == "verified_existing"
