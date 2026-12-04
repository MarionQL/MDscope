"""Tests for saved input validation."""
from copy import deepcopy
import numpy as np
import pandas as pd
import pytest
import yaml
from mdscope.config import iter_replicates, resolve_config
from mdscope.pipeline.runner import finalize_project
from mdscope.pipeline.persisted_inputs import inspect_results_directory
from tests.pipeline.saved_input_support import _row, saved_project


@pytest.mark.parametrize("times", [[0., 0., 2.], [2., 1., 0.], [0., np.nan, 2.], []])
def test_inventory_and_finalize_reject_invalid_summary_without_mutation(tmp_path, times):
    doc, cfg, root, rep, summary = saved_project(tmp_path)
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
def test_inventory_detects_checkpoint_identity_and_frame_mismatch(tmp_path, identity, processed):
    doc, cfg, root, rep, summary = saved_project(tmp_path)
    cache = summary.parent.parent / "cache"
    cache.mkdir()
    np.savez(cache / "stream_checkpoint.npz", replicate_identity=identity, processed=processed)
    row = _row(doc, tmp_path, root)
    assert row["status"] == "incompatible"
    assert "checkpoint" in row["reason"]


def test_missing_saved_replica_is_reported_instead_of_breaking_inventory(tmp_path):
    doc, cfg, root, _, _ = saved_project(tmp_path)
    doc["systems"]["other"] = deepcopy(doc["systems"]["condition1"])
    rows = inspect_results_directory(doc, tmp_path, root)
    assert any(r["condition"] == "other" and r["status"] == "missing" for r in rows)


def test_complete_products_without_saved_configuration_have_unknown_provenance(tmp_path):
    doc, _, root, _, _ = saved_project(tmp_path)
    (root / "resolved_config.yaml").unlink()
    row = _row(doc, tmp_path, root)
    assert row["status"] == "unknown"
    assert not row["statistics_ready"]
    assert "configuration" in row["reason"]


def test_coverage_includes_absent_expected_replica_rows():
    from mdscope.pipeline.persisted_inputs import results_coverage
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


def test_saved_inventory_and_finalizer_share_companion_schema_verdict(tmp_path):
    """A complete marker cannot promote a schema-incomplete companion to ready."""
    doc, _, root, rep, _ = saved_project(tmp_path)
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


def test_typed_apl_evidence_projects_and_preserves_identity(tmp_path):
    from dataclasses import replace

    import MDAnalysis as mda

    from mdscope.config.runs import bind_measurement_selections, measurement_requests
    from mdscope.contracts.outputs import (
        EvidenceBatch, EvidenceBinding, FrameGrid, FrameRange, ObservationState, PhysicalWindow,
    )
    from mdscope.core.evidence_io import iter_evidence, load_evidence_manifest, write_evidence
    from mdscope.pipeline.persisted_inputs import validate_saved_evidence

    request, = measurement_requests({"analyses": {"membrane": {
        "enabled": True, "headgroup_selection": "name P",
    }}})
    replica = ("project", "condition", "replica")
    topology = mda.Universe.empty(4, n_residues=2, atom_resindex=[0, 0, 1, 1])
    topology.add_TopologyAttr("names", ["P", "C", "P", "C"])
    topology.add_TopologyAttr("bonds", [(0, 1), (2, 3)])
    identities, receipts = bind_measurement_selections(
        topology, (request,), species_anchors={"lipid": np.array([0, 2])},
    )
    binding = EvidenceBinding.from_resolved(request, identities, receipts)
    assert binding.bound_scientific_id == receipts[request.key].fingerprint
    changed_groups, _ = bind_measurement_selections(
        topology, (request,), species_anchors={"other": np.array([0, 2])},
    )
    assert changed_groups.topology_id == identities.topology_id
    with pytest.raises(ValueError, match="resolved measurement receipt"):
        EvidenceBinding.from_resolved(request, changed_groups, receipts)
    grid = FrameGrid(replica, np.array([4, 5, 6]), np.array([8, 10, 12]),
                     np.array([2., 5., 9.]), np.array([True, True, False]),
                     "d" * 64, "source", "periodic")
    batches = []
    for group, count in ((("upper",), 1), (("lower",), 1)):
        for role, unit, values in (
            ("projected_area", "Å²", np.array([[24.], [30.], [0.]])),
            ("eligible_lipid_count", "lipids", np.array([[count], [count], [0]])),
        ):
            batches.append(EvidenceBatch(
                binding, grid, role, unit, (group,), values,
                np.array([[0], [0], [ObservationState.MISSING_OBSERVATION]], dtype=np.uint8),
                np.array([[True], [True], [False]]),
            ))
    hidden = replace(batches[0], values=np.ma.array(batches[0].values, mask=[[1], [0], [0]]))
    with pytest.raises(ValueError, match="Nonfinite observed evidence"):
        write_evidence(tmp_path / "hidden", iter((hidden, *batches[1:])), request, encoding="npy")
    roots = [tmp_path / "npy", tmp_path / "parquet"]
    manifests = [write_evidence(root, iter(batches), request, encoding=codec)
                 for root, codec in zip(roots, ("npy", "parquet-zstd-3"))]
    a, b = manifests
    assert a.scientific_id == b.scientific_id
    assert a.physical_id != b.physical_id
    with pytest.raises(ValueError, match="bonded"):
        write_evidence(tmp_path / "unbound",
                       (replace(batch, binding=replace(binding, bonded_population_bound=False)) for batch in batches),
                       request, encoding="npy")
    kwargs = dict(replica=replica, key=request.key, window=PhysicalWindow(2., 9.),
                  groups=(("upper",),), roles=("projected_area", "eligible_lipid_count"),
                  frames=FrameRange(5, 7), budget_bytes=4194304)
    for root, manifest in zip(roots, manifests):
        assert load_evidence_manifest(root) == manifest
        validate_saved_evidence(manifest, request, root, binding=binding)
        parts = list(iter_evidence(manifest, root, **kwargs))
        area, counts = {p.role: p for p in parts}.values()
        assert area.grid.ordinals.tolist() == [5, 6]
        assert area.grid.time_ps.tolist() == [5., 9.]
        assert area.values[0, 0] / counts.values[0, 0] == 30.
        assert area.state[:, 0].tolist() == [0, ObservationState.MISSING_OBSERVATION]
        assert not area.values.flags.writeable and not area.values.mask.flags.writeable
        assert not area.state.flags.writeable and not area.grid.time_ps.flags.writeable
        with pytest.raises(ValueError, match="budget"):
            list(iter_evidence(manifest, root, **{**kwargs, "budget_bytes": 1}))
    resized = []
    for batch in batches:
        for section in (slice(0, 1), slice(1, 3)):
            stripe = replace(grid, ordinals=grid.ordinals[section], source_indices=grid.source_indices[section],
                             time_ps=grid.time_ps[section], valid=grid.valid[section])
            resized.append(replace(batch, grid=stripe, values=batch.values[section],
                                   state=batch.state[section], eligible=batch.eligible[section]))
    changed = write_evidence(tmp_path / "rechunked", iter(resized), request, encoding="npy")
    assert changed.scientific_id == a.scientific_id
    assert changed.physical_id != a.physical_id
    with pytest.raises(ValueError, match="binding"):
        validate_saved_evidence(a, request, roots[0], binding=replace(binding, grouping_id="e" * 64))
    piece = roots[0] / a.parts[0].path
    payload = piece.read_bytes()
    piece.write_bytes(payload[:-1] + bytes([payload[-1] ^ 1]))
    with pytest.raises(ValueError, match="receipt"):
        validate_saved_evidence(a, request, roots[0])
