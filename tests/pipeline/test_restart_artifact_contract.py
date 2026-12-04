"""Regression tests for restart marker and persisted summary integrity (#128)."""

import json

import pandas as pd
import pytest

from mdscope.pipeline.runner import RunState


pytestmark = pytest.mark.recovery


def test_runstate_accepts_completed_legacy_marker_regardless_of_hash(tmp_path):
    state = RunState(tmp_path)
    state.marker("stage").write_text(json.dumps({
        "config_hash": "expected", "status": "failed"
    }))
    assert not state.complete("stage")
    state.marker("stage").write_text(json.dumps({
        "config_hash": "other", "status": "complete"
    }))
    assert state.complete("stage")
    state.marker("stage").write_text("broken JSON")
    assert not state.complete("stage")
    state.mark("stage", {"status": "failed"})
    assert state.complete("stage")


def test_summary_marker_requires_inventory_and_valid_parquet(tmp_path):
    state = RunState(tmp_path)
    path = tmp_path / "replica" / "summary" / "timeseries.parquet"
    path.parent.mkdir(parents=True)
    pd.DataFrame({"time_ps": [0.0, 10.0], "value": [1., 2.]}).to_parquet(path)
    state.mark("summary")
    # Historical markers can reuse readable expected products.
    assert state.complete("summary", required_artifacts=(path,))
    state.mark("summary", {"artifacts": {str(path): path.stat().st_size}})
    assert state.complete("summary", required_artifacts=(path,))

    path.unlink()
    assert not state.complete("summary", required_artifacts=())
    pd.DataFrame({"time_ps": [0.0]}).to_parquet(path)
    assert not state.complete("summary", required_artifacts=(path,))
    state.mark("summary", {"artifacts": {str(path): path.stat().st_size}})
    assert state.complete("summary", required_artifacts=(path,))

    # Preserve the file length to check footer integrity independently of size.
    path.write_bytes(b"X" * path.stat().st_size)
    assert not state.complete("summary", required_artifacts=(path,))


def test_summary_marker_rejects_missing_secondary_artifact(tmp_path):
    state = RunState(tmp_path)
    summary = tmp_path / "summary"
    summary.mkdir()
    whole = summary / "timeseries.parquet"
    grouped = summary / "group_timeseries.parquet"
    pd.DataFrame({"time_ps": [0.0]}).to_parquet(whole)
    pd.DataFrame({"group": ["A"], "time_ps": [0.0]}).to_parquet(grouped)
    state.mark("summary", {"artifacts": {
        str(p): p.stat().st_size for p in (whole, grouped)
    }})
    assert state.complete("summary", required_artifacts=(whole, grouped))
    grouped.unlink()
    assert not state.complete("summary", required_artifacts=(whole,))


def test_finalizer_rejects_missing_standalone_profile_before_archiving(tmp_path):
    from copy import deepcopy

    import pytest

    from mdscope.config import DEFAULTS
    from mdscope.pipeline.runner import finalize_project
    cfg = deepcopy(DEFAULTS)
    for spec in cfg['analyses'].values():
        spec['enabled'] = False
    cfg['analyses']['dssp'].update(enabled=True, backend='multiprocessing')
    cfg['systems'] = {'test': {'topology': 'absent.pdb', 'replicates': [
        {'trajectory': 'absent.xtc', 'label': 'rep1'}]}}
    summary = tmp_path / 'test/rep1/summary'
    summary.mkdir(parents=True)
    pd.DataFrame({'time_ps': [0., 1.], 'value': [1., 2.]}).to_parquet(summary/'timeseries.parquet')
    previous = tmp_path/'project_summary/keep.txt'
    previous.parent.mkdir()
    previous.write_text('preserve')
    with pytest.raises(RuntimeError, match='dssp'):
        finalize_project(tmp_path/'unused.yaml', cfg, tmp_path, RunState(tmp_path), phase='statistics')
    assert previous.read_text() == 'preserve'


def test_completed_run_detects_missing_companion_without_trajectory_read(tmp_path, monkeypatch):
    import MDAnalysis as mda
    import pytest
    from validation_fixture import make_project

    from mdscope.pipeline import runner
    rep, cfg = make_project(tmp_path, 3)
    root = tmp_path/'results'
    state = runner.RunState(root)
    runner.run_replicate(rep, cfg, root, state)
    directory = root/'test/rep1/profiles/residue_membrane_distance/A'
    (directory/'time_ps.npy').unlink()
    primary = (directory/'distance_matrix_A.npy').read_bytes()
    def forbidden(*a, **k):
        raise AssertionError('validation reopened a trajectory')
    monkeypatch.setattr(mda, 'Universe', forbidden)
    with pytest.raises(RuntimeError, match='time_ps.npy'):
        runner.run_replicate(rep, cfg, root, state)
    assert (directory/'distance_matrix_A.npy').read_bytes() == primary


@pytest.mark.parametrize('damage', ['json', 'npz', 'npz_missing_key', 'schema', 'shape'])
def test_finalizer_rejects_invalid_companions_before_mutation(tmp_path, damage):
    import numpy as np
    from validation_fixture import make_project

    from mdscope.pipeline import runner
    rep, cfg = make_project(tmp_path, 3)
    root = tmp_path/'results'
    state = runner.RunState(root)
    runner.run_replicate(rep, cfg, root, state)
    base = root/'test/rep1'
    if damage == 'json':
        path = base/'extensions/helix_geometry/selection_audit.json'
        path.write_text('[]')
    elif damage == 'npz':
        path = base/'extensions/molecular_distributions/lipid_density_maps.npz'
        path.write_bytes(b'not an archive')
    elif damage == 'npz_missing_key':
        path = base/'extensions/molecular_distributions/lipid_density_maps.npz'
        with np.load(path, allow_pickle=False) as maps:
            remaining = {name: maps[name] for name in maps.files if name != 'nframes'}
        np.savez(path, **remaining)
    elif damage == 'schema':
        path = base/'extensions/solvation/counts.parquet'
        pd.DataFrame({'wrong': [1]}).to_parquet(path)
    else:
        path = base/'profiles/residue_membrane_distance/A/time_ps.npy'
        np.save(path, [0.])
    previous = root/'project_summary/keep.txt'
    previous.parent.mkdir(); previous.write_text('preserve')
    with pytest.raises(RuntimeError, match='invalid required'):
        runner.finalize_project(tmp_path/'unused.yaml', cfg, root, state, phase='statistics')
    assert previous.read_text() == 'preserve'


def test_specialized_task_readiness_follows_registered_products(tmp_path, monkeypatch):
    """A stale marker cannot hide an absent product; a missing marker cannot
    force recomputation of a validated product."""
    from validation_fixture import make_project

    from mdscope.pipeline import replica_tasks, runner
    rep, cfg = make_project(tmp_path, 3)
    cfg["analyses"]["dssp"].update(enabled=True, backend="parallel")
    root = tmp_path / "results"
    output = root / "test/rep1/profiles/dssp/assignments.parquet"
    calls = []

    def profiles(rep, cfg, repout):
        calls.append(1)
        output.parent.mkdir(parents=True, exist_ok=True)
        pd.DataFrame({"time_ps": [0., 2.], "topology_residue_index": [0, 0], "residue": ["A:ALA1"] * 2,
                      "dssp": ["H", "H"]}).to_parquet(output)
        return {"frames": 2}

    monkeypatch.setattr(replica_tasks, "run_structure_profiles", profiles)
    state = runner.RunState(root)
    runner.run_replicate(rep, cfg, root, state)
    marker, = state.root.glob("*-profiles.json")
    runner.run_replicate(rep, cfg, root, state)
    assert len(calls) == 1

    output.unlink()
    runner.run_replicate(rep, cfg, root, state)
    assert len(calls) == 2 and output.is_file()

    marker.unlink()
    saved = output.read_bytes()
    runner.run_replicate(rep, cfg, root, state)
    assert len(calls) == 2 and output.read_bytes() == saved

    # Profile summaries group by residue label: a product without it is not
    # reusable and must be rejected before the worker can overwrite it.
    pd.read_parquet(output).drop(columns="residue").to_parquet(output)
    damaged = output.read_bytes()
    with pytest.raises(RuntimeError, match="residue"):
        runner.run_replicate(rep, cfg, root, state)
    assert len(calls) == 2 and output.read_bytes() == damaged


def test_sparse_state_preservation_projected_decode_and_conversion(tmp_path, monkeypatch):
    from dataclasses import replace
    import numpy as np
    import pytest

    from mdscope.config.runs import MeasurementRequest, SelectionInput
    from mdscope.contracts.measurements import MeasurementKey, estimator_definition
    from mdscope.contracts.outputs import (
        EvidenceBatch, EvidenceBinding, FrameGrid, FrameRange, ObservationState as State,
        PhysicalWindow, validate_evidence_batch,
    )
    from mdscope.core import evidence_io

    request = MeasurementRequest(
        MeasurementKey("contact_occupancy", "fixture", ""), (SelectionInput("left", "index 0", "source"),),
        (), ("reference", "partner"), "source",
    )
    request = replace(request, key=replace(request.key, scientific_id=request.scientific_fingerprint()))
    binding = EvidenceBinding(request.key, "a" * 64, "b" * 64, "c" * 64, False, request.grouping)
    replica = ("project", "system", "independent-replica")
    grid = FrameGrid(replica, np.arange(5), np.array([2, 4, 6, 8, 10]),
                     np.array([2., 3., 4., 7., 11.]), np.array([1, 1, 1, 0, 1], dtype=bool),
                     "d" * 64, "source", "triclinic")
    groups = (("chain-A:7", "lipid"), ("chain-B:7", "lipid"))
    state = np.array([[0, 0], [0, 0], [State.ABSENT_POPULATION, 0],
                      [State.MISSING_OBSERVATION, State.MISSING_OBSERVATION],
                      [State.INVALID_DENOMINATOR, 0]], dtype=np.uint8)
    eligibility = state == State.OBSERVED
    presence = EvidenceBatch(binding, grid, "pair_presence", "indicator", groups,
                             np.array([1], dtype=np.uint8), state, eligibility,
                             np.array([[0, 0]]), True)
    support = replace(presence, role="pair_eligibility", unit="eligibility", values=eligibility,
                      sparse_indices=None, omitted_zero=False)
    definition = estimator_definition(request.key.estimator_id)
    with pytest.raises(ValueError, match="Duplicate sparse"):
        validate_evidence_batch(replace(presence, sparse_indices=np.array([[0, 0], [0, 0]]),
                                       values=np.ones(2, dtype=np.uint8)), definition)
    with pytest.raises(ValueError, match="attested"):
        validate_evidence_batch(replace(presence, omitted_zero=False), definition)
    with pytest.raises(ValueError, match="attested"):
        validate_evidence_batch(replace(presence, sparse_indices=np.array([[2, 0]])), definition)

    for bad in (
        replace(support, unit="fraction"),
        replace(support, values=support.values.astype(np.float64)),
        replace(support, values=np.zeros_like(support.values)),
    ):
        with pytest.raises(ValueError, match="'pair_eligibility' requires"):
            validate_evidence_batch(bad, definition)
    altered_state = support.state.copy()
    altered_state[0, 0] = State.ABSENT_POPULATION
    altered_eligible = support.eligible.copy()
    altered_eligible[0, 0] = False
    contradictory = replace(support, state=altered_state, eligible=altered_eligible,
                            values=altered_eligible)
    validate_evidence_batch(contradictory, definition)
    for codec in ("npy", "parquet-snappy"):
        target = tmp_path / ("contradiction-" + codec)
        with pytest.raises(ValueError, match="Contradictory"):
            evidence_io.write_evidence(target, iter((presence, contradictory)), request, encoding=codec)
        assert not target.exists()
    with pytest.raises(ValueError, match="budget"):
        evidence_io.write_evidence(tmp_path / "small-budget", iter((presence, support)),
                                   request, encoding="npy", admission_budget_bytes=100)
    assert not (tmp_path / "small-budget").exists()
    encode = evidence_io._encode

    def lossy(rows, encoding):
        altered = rows.copy()
        altered.view(np.uint8)[-1] ^= 1
        return encode(altered, encoding)

    # Publication proves each encoded stripe decodes to its logical receipt.
    for codec in ("npy", "parquet-zstd-1"):
        with monkeypatch.context() as scoped:
            scoped.setattr(evidence_io, "_encode", lossy)
            with pytest.raises(ValueError, match="logical evidence receipt"):
                evidence_io.write_evidence(tmp_path / "lossy", iter((presence, support)), request, encoding=codec)
        assert not (tmp_path / "lossy").exists()
    root = tmp_path / "source"
    with pytest.raises(ValueError, match="Incomplete"):
        evidence_io.write_evidence(root, iter((presence,)), request, encoding="npy")
    assert not root.exists()
    assert not list(tmp_path.glob(".evidence-*"))
    manifest = evidence_io.write_evidence(root, iter((presence, support)), request, encoding="parquet-snappy")
    sibling = (root / "manifest.json").read_bytes()

    def interrupted(*_args, **_kwargs):
        raise OSError("injected manifest commit failure")

    with monkeypatch.context() as scoped:
        scoped.setattr(evidence_io, "atomic_json", interrupted)
        with pytest.raises(OSError, match="injected"):
            evidence_io.write_evidence(tmp_path / "interrupted", iter((presence, support)),
                                       request, encoding="npy")
    assert not (tmp_path / "interrupted").exists()
    assert not list(tmp_path.glob(".evidence-*"))
    assert (root / "manifest.json").read_bytes() == sibling
    converted = evidence_io.convert_evidence(root, tmp_path / "new", request, encoding="npy",
                                             budget_bytes=4 << 20)
    assert manifest.scientific_id == converted.scientific_id
    assert manifest.physical_id != converted.physical_id
    assert (root / "manifest.json").is_file()
    with pytest.raises(FileExistsError):
        evidence_io.write_evidence(root, iter((presence, support)), request, encoding="npy")
    args = dict(replica=replica, key=request.key, window=PhysicalWindow(2.5, 11.),
                groups=groups[:1], roles=("pair_presence",), frames=FrameRange(1, 5), budget_bytes=4 << 20)
    opened = []
    original = evidence_io._read_rows

    def record(root, part, dtype):
        opened.append((part.role, part.group))
        return original(root, part, dtype)

    monkeypatch.setattr(evidence_io, "_read_rows", record)
    with pytest.raises(ValueError, match="budget"):
        list(evidence_io.iter_evidence(manifest, root, **{**args, "budget_bytes": 100}))
    assert opened == []
    with pytest.raises(ValueError, match="budget"):
        evidence_io.verify_evidence(manifest, root, budget_bytes=100)
    assert opened == []
    projected, = evidence_io.iter_evidence(manifest, root, **args)
    assert opened == [(None, None), ("pair_presence", groups[0])]
    assert projected.grid.ordinals.tolist() == [1, 2, 3, 4]
    assert projected.values[:, 0].tolist() == [0, None, None, None]
    assert projected.state[:, 0].tolist() == [0, State.ABSENT_POPULATION,
                                              State.MISSING_OBSERVATION, State.INVALID_DENOMINATOR]
    part = next(item for item in manifest.parts if item.role == "pair_eligibility")
    (root / part.path).unlink()
    with pytest.raises(ValueError, match="Missing or corrupt"):
        evidence_io.verify_evidence(manifest, root)
    assert evidence_io.load_evidence_manifest(tmp_path / "new") == converted
