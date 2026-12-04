"""Fault-injection integration tests for checkpoint restart equivalence."""
from copy import deepcopy

import MDAnalysis as mda
import numpy as np
import pandas as pd
import pytest

from mdscope.config import DEFAULTS, Replicate
from mdscope.pipeline import streaming


pytestmark = pytest.mark.recovery


def _system(tmp_path):
    pdb=tmp_path/"tiny.pdb"
    xyz=np.array([[10.,10.,10.],[13.,10.,10.],[10.,13.,10.],[10.,10.,13.]])
    lines=["CRYST1   50.000   50.000   50.000  90.00  90.00  90.00 P 1           1"]
    for i,(x,y,z) in enumerate(xyz,1):
        lines.append(f"ATOM  {i:5d}  CA  ALA A{i:4d}    {x:8.3f}{y:8.3f}{z:8.3f}{1.:6.2f}{0.:6.2f}           C")
    pdb.write_text("\n".join(lines+["TER","END"])+"\n")
    u=mda.Universe(str(pdb))
    assert len(u.select_atoms("protein and name CA"))==4
    trj=tmp_path/"tiny.dcd"
    with mda.Writer(str(trj),n_atoms=len(u.atoms)) as writer:
        for j in range(8):
            # No whole-body translation; perturb one site to produce nonzero RMSD/RMSF.
            positions=xyz.copy()
            positions[3,2]+=.1*j
            u.atoms.positions=positions
            u.dimensions=np.array([50,50,50,90,90,90])
            writer.write(u.atoms)
    cfg=deepcopy(DEFAULTS)
    cfg["selections"].update(protein="protein",alignment="protein and name CA",features="protein and name CA")
    cfg["trajectory"].update(start=None,stop=None,stride=1,chunk_frames=3)
    cfg["analyses"]["membrane"]["enabled"]=False
    cfg["analyses"]["dssp"]["enabled"]=False
    cfg["analyses"]["sasa"]["enabled"]=False
    cfg["analyses"]["salt_bridges"]["enabled"]=False
    cfg["analyses"]["hydrogen_bonds"]["enabled"]=False
    cfg["analyses"]["rmsd"]["enabled"]=True
    cfg["analyses"]["rmsf"]["enabled"]=True
    cfg["analyses"]["radius_of_gyration"]["enabled"]=True
    cfg["cache"]["aligned_coordinates"]=False
    rep=Replicate("test",1,pdb,trj,"rep1")
    return rep, cfg


def _snapshot(root):
    raw = root / "test" / "rep1" / "raw"
    timeseries = pd.concat(
        [pd.read_parquet(p) for p in sorted(raw.glob("timeseries-part-*.parquet"))],
        ignore_index=True,
    )
    rmsf = pd.read_parquet(raw / "rmsf.parquet")
    return timeseries, rmsf


@pytest.mark.parametrize("failure_point", ["mid_chunk", "after_chunk_write"])
def test_interrupted_streaming_equals_clean_run(tmp_path, monkeypatch, failure_point):
    rep, cfg = _system(tmp_path)
    reference = tmp_path / "reference"
    interrupted = tmp_path / "interrupted"
    streaming.run_streaming_pass(rep, cfg, reference)
    original_flush = streaming._flush
    original_rg = streaming.compute_rg
    counts = {"n": 0}

    if failure_point == "mid_chunk":
        def crash_during_frame(*args, **kwargs):
            counts["n"] += 1
            if counts["n"] == 5:  # chunk of 3 already committed; frame 5 uncommitted
                raise RuntimeError("simulated mid-chunk crash")
            return original_rg(*args, **kwargs)
        monkeypatch.setattr(streaming, "compute_rg", crash_during_frame)
    else:
        def crash_after_write(*args, **kwargs):
            original_flush(*args, **kwargs)
            counts["n"] += 1
            if counts["n"] == 2:  # chunk persisted but checkpoint not advanced
                raise RuntimeError("simulated crash before checkpoint")
        monkeypatch.setattr(streaming, "_flush", crash_after_write)

    with pytest.raises(RuntimeError, match="simulated"):
        streaming.run_streaming_pass(rep, cfg, interrupted)
    monkeypatch.setattr(streaming, "_flush", original_flush)
    monkeypatch.setattr(streaming, "compute_rg", original_rg)

    streaming.run_streaming_pass(rep, cfg, interrupted)
    actual_t, actual_r = _snapshot(interrupted)
    expected_t, expected_r = _snapshot(reference)
    assert len(actual_t) == len(expected_t) == 8
    assert actual_t["time_ps"].is_monotonic_increasing
    assert actual_t["time_ps"].is_unique
    pd.testing.assert_frame_equal(actual_t, expected_t, check_exact=False, rtol=1e-10, atol=1e-10)
    pd.testing.assert_frame_equal(actual_r, expected_r, check_exact=False, rtol=1e-10, atol=1e-10)


def test_unusable_checkpoint_preserves_existing_output(tmp_path):
    rep, cfg = _system(tmp_path)
    output = tmp_path / "interrupted"
    raw = output / "test" / "rep1" / "raw"
    cache = output / "test" / "rep1" / "cache"
    raw.mkdir(parents=True)
    cache.mkdir(parents=True)
    persisted = raw / "timeseries-part-000000.parquet"
    persisted.write_bytes(b"committed bytes")
    (cache / "stream_checkpoint.npz").write_bytes(b"corrupt checkpoint")
    with pytest.raises(RuntimeError, match="Invalid streaming checkpoint"):
        streaming.run_streaming_pass(rep, cfg, output)
    assert persisted.read_bytes() == b"committed bytes"


def test_missing_checkpoint_never_deletes_existing_parts(tmp_path):
    rep, cfg = _system(tmp_path)
    root = tmp_path / "recover"
    raw = root / "test" / "rep1" / "raw"
    raw.mkdir(parents=True)
    part = raw / "timeseries-part-000000.parquet"
    part.write_bytes(b"user output; do not delete")
    with pytest.raises(RuntimeError, match="Unsafe streaming restart"):
        streaming.run_streaming_pass(rep, cfg, root)
    assert part.read_bytes() == b"user output; do not delete"


def test_checkpoint_missing_committed_part_preserves_remaining(tmp_path):
    rep, cfg = _system(tmp_path)
    root = tmp_path / "recover"
    streaming.run_streaming_pass(rep, cfg, root)
    raw = root / "test" / "rep1" / "raw"
    missing = raw / "timeseries-part-000001.parquet"
    missing.unlink()
    survivor = raw / "timeseries-part-000002.parquet"
    before = survivor.read_bytes()
    with pytest.raises(RuntimeError, match="missing committed timeseries parts"):
        streaming.run_streaming_pass(rep, cfg, root)
    assert survivor.read_bytes() == before


def _apl_batch():
    """One stripe of the accepted #359 APL evidence fixture."""
    from mdscope.config.runs import measurement_requests
    from mdscope.contracts.outputs import EvidenceBatch, EvidenceBinding, FrameGrid

    request, = measurement_requests({"analyses": {"membrane": {
        "enabled": True, "headgroup_selection": "name P"}}})
    binding = EvidenceBinding(request.key, "a" * 64, "b" * 64, "c" * 64, True, request.grouping)
    ordinals = np.arange(3, dtype=np.int64)
    grid = FrameGrid(("synthetic-project", "condition", "replica"), ordinals, ordinals,
                     ordinals * 2.0, np.ones(3, bool), "d" * 64, "source", "orthorhombic")
    return EvidenceBatch(binding, grid, "projected_area", "Å²", (("lower",),),
                         np.full((3, 1), 24.0), np.zeros((3, 1), "u1"), np.ones((3, 1), bool))


@pytest.mark.parametrize("failure", ["evidence_handoff", "torn_checkpoint_write"])
def test_failed_part_commit_keeps_previous_checkpoint_and_resumes_equal(tmp_path, monkeypatch, failure):
    rep, cfg = _system(tmp_path)
    reference, interrupted = tmp_path / "reference", tmp_path / "interrupted"
    streaming.run_streaming_pass(rep, cfg, reference)
    checkpoint = interrupted / "test/rep1/cache/stream_checkpoint.npz"
    committed = {}
    commit = streaming.commit_evidence_part

    def second_commit_fails(repout, part, batches, *, checkpoint):
        if part == 0:
            commit(repout, part, batches, checkpoint=checkpoint)
            committed["bytes"] = (repout / "cache/stream_checkpoint.npz").read_bytes()
            return
        if failure == "evidence_handoff":
            return commit(repout, part, (_apl_batch(),), checkpoint=checkpoint)
        with monkeypatch.context() as patch:
            def torn(path, **payload):
                path.write_bytes(b"partial checkpoint")
                raise OSError("injected torn checkpoint write")
            patch.setattr(streaming.np, "savez_compressed", torn)
            commit(repout, part, batches, checkpoint=checkpoint)

    monkeypatch.setattr(streaming, "commit_evidence_part", second_commit_fails)
    expected = ("no per-part evidence stage" if failure == "evidence_handoff"
                else "injected torn checkpoint write")
    with pytest.raises((ValueError, OSError), match=expected) as error:
        streaming.run_streaming_pass(rep, cfg, interrupted)
    if failure == "evidence_handoff":
        assert "area_per_lipid" in str(error.value) and "core.evidence_io" in str(error.value)
    assert checkpoint.read_bytes() == committed["bytes"]
    with np.load(checkpoint) as cp:
        assert (int(cp["processed"]), int(cp["next_part"])) == (3, 1)
    # Chunk 1 is on disk but uncommitted; the resume prunes and rewrites it.
    assert (interrupted / "test/rep1/raw/timeseries-part-000001.parquet").is_file()
    monkeypatch.setattr(streaming, "commit_evidence_part", commit)
    streaming.run_streaming_pass(rep, cfg, interrupted)
    actual_t, actual_r = _snapshot(interrupted)
    expected_t, expected_r = _snapshot(reference)
    pd.testing.assert_frame_equal(actual_t, expected_t, check_exact=False, rtol=1e-10, atol=1e-10)
    pd.testing.assert_frame_equal(actual_r, expected_r, check_exact=False, rtol=1e-10, atol=1e-10)


def test_commit_rejects_a_checkpoint_for_another_part(tmp_path):
    (tmp_path / "cache").mkdir()
    with pytest.raises(ValueError, match="chunk 2 must commit 3 parts"):
        streaming.commit_evidence_part(tmp_path, 2, (), checkpoint={"next_part": np.asarray(2)})
    assert not list((tmp_path / "cache").iterdir())
