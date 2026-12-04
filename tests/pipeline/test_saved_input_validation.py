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


def _apl_generation(tmp_path, name, *, frames=96, stripe=32, encoding="npy"):
    """Two-leaflet APL evidence in aligned stripes, written by the public writer."""
    from mdscope.config.runs import measurement_requests
    from mdscope.contracts.outputs import EvidenceBatch, EvidenceBinding, FrameGrid, ObservationState
    from mdscope.core.evidence_io import write_evidence

    request, = measurement_requests({"analyses": {"membrane": {
        "enabled": True, "headgroup_selection": "name P",
    }}})
    binding = EvidenceBinding(request.key, "a" * 64, "b" * 64, "c" * 64, True, request.grouping)
    ordinals = np.arange(frames)
    valid = ordinals % 7 != 3
    state = np.where(valid, 0, ObservationState.MISSING_OBSERVATION).astype(np.uint8)[:, None].repeat(2, 1)
    area = np.linspace(55., 65., frames)[:, None].repeat(2, 1)
    counts = np.array([[1, 1]]).repeat(frames, 0)

    def batches():
        for start in range(0, frames, stripe):
            section = slice(start, start + stripe)
            grid = FrameGrid(("project", "condition", "replica"), ordinals[section], 2 * ordinals[section],
                             0.5 * ordinals[section], valid[section], "d" * 64, "source", "periodic")
            for role, unit, values in (("projected_area", "Å²", area), ("eligible_lipid_count", "lipids", counts)):
                yield EvidenceBatch(binding, grid, role, unit, (("lower",), ("upper",)), values[section],
                                    state[section], state[section] == 0)

    root = tmp_path / name
    return request, root, batches, write_evidence(root, batches(), request, encoding=encoding)


def test_admission_budget_covers_aligned_roles_before_payload_decode(tmp_path, monkeypatch):
    from mdscope.core import evidence_io
    from mdscope.pipeline.persisted_inputs import validate_saved_evidence

    request, root, batches, manifest = _apl_generation(tmp_path, "aligned")
    projection = dict(replica=manifest.replica, key=request.key, window=manifest.window)

    def single_role_fits(budget):
        try:
            for group in (("lower",), ("upper",)):
                for role in ("projected_area", "eligible_lipid_count"):
                    for _ in evidence_io.iter_evidence(manifest, root, groups=(group,), roles=(role,),
                                                       budget_bytes=budget, **projection):
                        pass
        except ValueError as exc:
            assert "budget" in str(exc)
            return False
        return True

    # Independently find the smallest budget at which every single stripe projects.
    low, high = 1, 1 << 26
    assert single_role_fits(high) and not single_role_fits(low)
    while high - low > 1:
        middle = (low + high) // 2
        low, high = (low, middle) if single_role_fits(middle) else (middle, high)
    opened = []
    decode = evidence_io._decode
    monkeypatch.setattr(evidence_io, "_decode", lambda *args: opened.append(args[1].path) or decode(*args))
    for budget in (high, high + 1024):
        with pytest.raises(ValueError, match="Aligned evidence stripe exceeds byte budget"):
            validate_saved_evidence(manifest, request, root, budget_bytes=budget)
        with pytest.raises(ValueError, match="Aligned evidence stripe exceeds byte budget"):
            evidence_io.verify_evidence(manifest, root, budget_bytes=budget)
    assert opened == []
    target = tmp_path / "unadmissible"
    with pytest.raises(ValueError, match="Aligned evidence stripe exceeds byte budget.*max_part_bytes"):
        evidence_io.write_evidence(target, batches(), request, encoding="npy", admission_budget_bytes=high)
    assert not target.exists() and not list(tmp_path.glob(".evidence-*"))
    opened.clear()
    validate_saved_evidence(manifest, request, root, budget_bytes=2 * high)
    assert sorted(opened) == sorted(part.path for part in manifest.parts)
    with pytest.raises(ValueError, match="admission budget"):
        validate_saved_evidence(manifest, request, root, budget_bytes=0)


def test_admission_rejects_forged_contradictory_support_with_valid_receipts(tmp_path):
    from dataclasses import asdict, replace
    from hashlib import sha256
    import json

    from mdscope.contracts.outputs import ObservationState
    from mdscope.core.evidence_io import iter_evidence, load_evidence_manifest, verify_evidence
    from mdscope.pipeline.persisted_inputs import validate_saved_evidence

    request, root, _, manifest = _apl_generation(tmp_path, "forged")
    validate_saved_evidence(manifest, request, root)

    def digest(data):
        return sha256(json.dumps(data, sort_keys=True, allow_nan=False).encode()).hexdigest()

    # Forge the upper-leaflet count stripe 0: frame 0 becomes an absent population
    # while the committed area still reports it observed. Each stripe stays valid alone.
    target = next(p for p in manifest.parts if (p.role, p.group, p.frames.start)
                  == ("eligible_lipid_count", ("upper",), 0))
    rows = np.load(root / target.path).copy()
    assert rows["state"][0] == ObservationState.OBSERVED
    rows["state"][0], rows["eligible"][0], rows["value"][0] = ObservationState.ABSENT_POPULATION, False, 0
    np.save(root / target.path, rows, allow_pickle=False)
    payload = (root / target.path).read_bytes()
    forged_part = replace(target, nbytes=len(payload), sha256=sha256(payload).hexdigest(),
                          logical_sha256=sha256(rows.tobytes()).hexdigest())
    parts = tuple(forged_part if p == target else p for p in manifest.parts)
    stream_digest = sha256()
    for part in sorted((p for p in parts if (p.role, p.group) == (target.role, target.group)),
                       key=lambda p: p.frames.start):
        stream_digest.update(np.load(root / part.path).tobytes())
    streams = tuple(replace(s, sha256=stream_digest.hexdigest()) if (s.role, s.group) == (target.role, target.group)
                    else s for s in manifest.streams)
    forged = replace(manifest, streams=streams, parts=parts, scientific_id="", physical_id="")
    logical = asdict(forged)
    receipts = logical.pop("parts")
    del logical["scientific_id"], logical["physical_id"]
    scientific_id = digest(logical)
    forged = replace(forged, scientific_id=scientific_id,
                     physical_id=digest({"logical": scientific_id, "parts": receipts}))
    (root / "manifest.json").write_text(json.dumps(asdict(forged)))

    # Receipts and every individual stripe are admissible on their own.
    assert load_evidence_manifest(root) == forged
    assert forged.scientific_id != manifest.scientific_id
    for role in ("projected_area", "eligible_lipid_count"):
        batches = list(iter_evidence(forged, root, replica=forged.replica, key=request.key, window=forged.window,
                                     groups=(("upper",),), roles=(role,), budget_bytes=4 << 20))
        assert len(batches) == 3
    with pytest.raises(ValueError, match="Contradictory aligned evidence support"):
        validate_saved_evidence(forged, request, root)
    with pytest.raises(ValueError, match="Contradictory aligned evidence support"):
        verify_evidence(forged, root, budget_bytes=4 << 20)
