"""Fault-injection integration tests for checkpoint restart equivalence."""
from copy import deepcopy
import sys
import types

import json

import MDAnalysis as mda
import numpy as np
import pandas as pd
import pytest

from mdscope.config import DEFAULTS, Replicate
from mdscope.core.evidence_io import iter_evidence, load_evidence_manifest, verify_evidence
from mdscope.pipeline import fused_all, streaming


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


def _apl_request():
    """The configured APL request of the accepted #359 fixture."""
    from mdscope.config.runs import measurement_requests

    request, = measurement_requests({"analyses": {"membrane": {
        "enabled": True, "headgroup_selection": "name P"}}})
    return request


def _apl_batches(request, frames, source, times, area):
    """APL role stripes bound as in the accepted #359 fixture."""
    from mdscope.contracts.outputs import EvidenceBatch, EvidenceBinding, FrameGrid

    binding = EvidenceBinding(request.key, "a" * 64, "b" * 64, "c" * 64, True, request.grouping)
    n = len(frames)
    grid = FrameGrid(("synthetic-project", "condition", "replica"), np.asarray(frames, np.int64),
                     np.asarray(source, np.int64), np.asarray(times, float), np.ones(n, bool),
                     "d" * 64, "source", "orthorhombic")
    support = np.zeros((n, 1), "u1"), np.ones((n, 1), bool)
    return (EvidenceBatch(binding, grid, "projected_area", "Å²", (("lower",),),
                          np.asarray(area, float).reshape(n, 1), *support),
            EvidenceBatch(binding, grid, "eligible_lipid_count", "lipids", (("lower",),),
                          np.full((n, 1), 2, np.int64), *support))


def _apl_family(monkeypatch, calls):
    """The first canonical observer, entering only as the membrane family's producer.

    A test-local ``mdscope.analyses.membrane`` stands in for #360's module.
    Nothing registers it and neither frame loop names it: ``build_observers``
    reaches it through ``estimator_definition("area_per_lipid").family``.
    """
    request = _apl_request()

    class LeafletAPL:
        def __init__(self, requests, universe):
            (self.request,) = requests
            self.rows = []

        def update(self, ts, frame_index):
            calls.append(("update", frame_index))
            xyz = ts.positions  # borrowed source frame: reduce before returning
            self.rows.append((frame_index, ts.frame, ts.time,
                              float(np.ptp(xyz[:, 0]) * np.ptp(xyz[:, 1]) + xyz[3, 2])))

        def flush(self, part):
            calls.append(("flush", part))
            rows, self.rows = self.rows, []
            return _apl_batches(self.request, *zip(*rows))

        def prune_from(self, next_part):
            calls.append(("prune_from", next_part))

        def finalize(self):
            return {}

    module = types.ModuleType("mdscope.analyses.membrane")
    module.observers = lambda requests, universe: (LeafletAPL(requests, universe),)
    monkeypatch.setitem(sys.modules, module.__name__, module)
    monkeypatch.setattr(streaming, "measurement_requests", lambda cfg: (request,))
    monkeypatch.setattr(fused_all, "measurement_requests", lambda cfg: (request,))
    return request


def _committed_evidence(repout, request):
    """Committed evidence inventory, verified, and its decoded projected areas."""
    with np.load(repout / "cache/stream_checkpoint.npz") as cp:
        inventory = json.loads(str(cp["evidence_inventory"].item()))
    areas = []
    for relative in sorted(inventory):
        manifest = load_evidence_manifest(repout / relative)
        verify_evidence(manifest, repout / relative)
        assert manifest.physical_id == inventory[relative]
        for batch in iter_evidence(manifest, repout / relative, replica=manifest.replica,
                                   key=request.key, window=manifest.window, groups=(("lower",),),
                                   roles=("projected_area",), budget_bytes=1 << 22):
            areas.extend(batch.values[:, 0].tolist())
    return inventory, areas


def test_canonical_measurement_commits_evidence_parts_through_the_stream(tmp_path, monkeypatch):
    rep, cfg = _system(tmp_path)
    reference, canonical = tmp_path / "reference", tmp_path / "canonical"
    streaming.run_streaming_pass(rep, cfg, reference)
    calls = []
    request = _apl_family(monkeypatch, calls)
    streaming.run_streaming_pass(rep, cfg, canonical)
    repout = canonical / "test/rep1"
    inventory, areas = _committed_evidence(repout, request)
    assert sorted(inventory) == [f"evidence/parts/area_per_lipid/default/part-{i:06d}" for i in range(3)]
    assert [manifest.frames.start for manifest in map(
        load_evidence_manifest, (repout / relative for relative in sorted(inventory)))] == [0, 3, 6]
    assert len(areas) == 8 and len(set(areas)) == 8
    assert all(manifest.scientific_id for manifest in map(
        load_evidence_manifest, (repout / relative for relative in inventory)))
    # The stream recovers centrally: it never asks an observer to prune.
    assert [call for call in calls if call[0] != "update"] == [("flush", 0), ("flush", 1), ("flush", 2)]
    # Adding the canonical observer changes no legacy product.
    for actual, expected in zip(_snapshot(canonical), _snapshot(reference)):
        pd.testing.assert_frame_equal(actual, expected)

    # Missing-only replay builds it by key, gives it fresh state, then refuses
    # to publish: the saved manifest location is decided with #360.
    calls.clear()
    with pytest.raises(ValueError, match=r"Missing-only replay cannot publish canonical evidence.*#360"):
        fused_all.run_fused_only(rep, cfg, repout, only=(request.key,))
    assert [call for call in calls if call[0] != "update"] == [("prune_from", 0), ("flush", 0)]
    assert _committed_evidence(repout, request)[0] == inventory


@pytest.mark.parametrize("failure", ["after_evidence_before_checkpoint", "killed_evidence_writer"])
def test_interrupted_evidence_commit_resumes_with_equal_evidence(tmp_path, monkeypatch, failure):
    rep, cfg = _system(tmp_path)
    calls = []
    request = _apl_family(monkeypatch, calls)
    clean, interrupted = tmp_path / "clean", tmp_path / "interrupted"
    streaming.run_streaming_pass(rep, cfg, clean)
    repout = interrupted / "test/rep1"
    parts = repout / "evidence/parts/area_per_lipid/default"
    commit, write = streaming.commit_evidence_part, streaming.write_evidence

    def killed(destination, *args, **kwargs):
        # A hard kill inside the writer leaves its staging directory behind.
        (destination.parent / ".evidence-killed/generation").mkdir(parents=True)
        raise RuntimeError("injected writer kill")

    def second_commit_fails(repout, part, batches, **kwargs):
        if part == 0:
            return commit(repout, part, batches, **kwargs)
        with monkeypatch.context() as patch:
            if failure == "killed_evidence_writer":
                patch.setattr(streaming, "write_evidence", killed)
            else:
                def torn(path, **payload):
                    path.write_bytes(b"partial checkpoint")
                    raise OSError("injected torn checkpoint write")
                patch.setattr(streaming.np, "savez_compressed", torn)
            return commit(repout, part, batches, **kwargs)

    monkeypatch.setattr(streaming, "commit_evidence_part", second_commit_fails)
    with pytest.raises((OSError, RuntimeError), match="injected"):
        streaming.run_streaming_pass(rep, cfg, interrupted)
    monkeypatch.setattr(streaming, "commit_evidence_part", commit)
    assert write is streaming.write_evidence
    with np.load(repout / "cache/stream_checkpoint.npz") as cp:
        assert (int(cp["processed"]), int(cp["next_part"])) == (3, 1)
        assert list(json.loads(str(cp["evidence_inventory"].item()))) == [
            "evidence/parts/area_per_lipid/default/part-000000"]
    leftover = parts / ("part-000001" if failure == "after_evidence_before_checkpoint"
                        else ".evidence-killed")
    assert leftover.is_dir(), "the interrupted commit left uncommitted evidence on disk"

    calls.clear()
    streaming.run_streaming_pass(rep, cfg, interrupted)
    assert [frame for name, frame in calls if name == "update"] == list(range(3, 8))
    assert not (parts / ".evidence-killed").exists()
    assert _committed_evidence(repout, request) == _committed_evidence(clean / "test/rep1", request)
    for actual, expected in zip(_snapshot(interrupted), _snapshot(clean)):
        pd.testing.assert_frame_equal(actual, expected)


@pytest.mark.parametrize("damage", ["changed", "unrecorded"])
def test_damaged_committed_evidence_refuses_resume(tmp_path, monkeypatch, damage):
    rep, cfg = _system(tmp_path)
    _apl_family(monkeypatch, [])
    streaming.run_streaming_pass(rep, cfg, tmp_path / "out")
    parts = tmp_path / "out/test/rep1/evidence/parts"
    part = parts / "area_per_lipid/default/part-000001"
    if damage == "changed":
        damaged = next(path for path in sorted(part.rglob("*.npy")))
        damaged.write_bytes(damaged.read_bytes()[:-8] + bytes(8))
        expected = "Invalid streaming checkpoint"
    else:
        (parts / "area_per_lipid/other").mkdir()
        (parts / "area_per_lipid/other/part-000000").mkdir()
        expected = "Unrecorded committed evidence part: evidence/parts/area_per_lipid/other/part-000000"
    with pytest.raises(RuntimeError, match=f"{expected}.*Existing output was preserved"):
        streaming.run_streaming_pass(rep, cfg, tmp_path / "out")
    assert part.is_dir()


def test_evidence_without_a_checkpoint_is_an_unsafe_restart(tmp_path):
    rep, cfg = _system(tmp_path)
    staged = tmp_path / "out/test/rep1/evidence/parts/area_per_lipid/default/part-000000"
    staged.mkdir(parents=True)
    with pytest.raises(RuntimeError, match="Unsafe streaming restart.*Existing output was preserved"):
        streaming.run_streaming_pass(rep, cfg, tmp_path / "out")
    assert staged.is_dir()


@pytest.mark.parametrize("failure", ["unconfigured_evidence", "torn_checkpoint_write"])
def test_failed_part_commit_keeps_previous_checkpoint_and_resumes_equal(tmp_path, monkeypatch, failure):
    rep, cfg = _system(tmp_path)
    reference, interrupted = tmp_path / "reference", tmp_path / "interrupted"
    streaming.run_streaming_pass(rep, cfg, reference)
    checkpoint = interrupted / "test/rep1/cache/stream_checkpoint.npz"
    committed = {}
    commit = streaming.commit_evidence_part

    def second_commit_fails(repout, part, batches, **kwargs):
        if part == 0:
            records = commit(repout, part, batches, **kwargs)
            committed["bytes"] = (repout / "cache/stream_checkpoint.npz").read_bytes()
            return records
        if failure == "unconfigured_evidence":
            batch = _apl_batches(_apl_request(), [3], [3], [6.], [24.])
            return commit(repout, part, batch, **kwargs)
        with monkeypatch.context() as patch:
            def torn(path, **payload):
                path.write_bytes(b"partial checkpoint")
                raise OSError("injected torn checkpoint write")
            patch.setattr(streaming.np, "savez_compressed", torn)
            return commit(repout, part, batches, **kwargs)

    monkeypatch.setattr(streaming, "commit_evidence_part", second_commit_fails)
    expected = ("evidence for unconfigured.*area_per_lipid" if failure == "unconfigured_evidence"
                else "injected torn checkpoint write")
    with pytest.raises((ValueError, OSError), match=expected):
        streaming.run_streaming_pass(rep, cfg, interrupted)
    assert not (interrupted / "test/rep1/evidence").exists()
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
        streaming.commit_evidence_part(tmp_path, 2, (), checkpoint={"next_part": np.asarray(2)},
                                       requests=())
    assert not list((tmp_path / "cache").iterdir())
