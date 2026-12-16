"""One process memory allowance across live observers: aggregate rows, internal flushing and recovery (#411).

Contact searches retain one row per frame and group until they are flushed.
When the rows of every live search together would outgrow the allowance, the
stream flushes them to staging within the chunk and writes the chunk's part
from the staged rows. These tests hold the evidence to the unstaged
reference exactly (same scientific and physical identity, same values), interrupt every
step of the staged commit, resume under a different allowance, and check that
adding measurements divides the same allowance rather than adding to it.
"""
from math import ceil
from pathlib import Path

import MDAnalysis as mda
from MDAnalysis.coordinates.memory import MemoryReader
import numpy as np
import pytest

from mdscope.analyses.contacts import pairs
from mdscope.config.runs import measurement_requests
from mdscope.core.evidence_io import iter_evidence
from mdscope.core.resources import Allowance, MemoryLimitError, flush_frames
from mdscope.pipeline import streaming
from mdscope.pipeline.observers import build_observers, evidence_root, plan_replica
from analysis_runs import nested

REPLICA = ("s", "r")
N, FRAMES, CHUNK = 8, 10, 4
RUN = {"estimator": "contact_count", "left": "all", "right": "all", "axis_kinds": ["residue", "residue"]}
# Two criteria share one search (two live reductions); a third run is a second search.
RUNS = {"near": {**RUN, "cutoff_A": 3.}, "far": {**RUN, "estimator": "contact_occupancy", "cutoff_A": 4.5},
        "half": {**RUN, "left": "resid 1:4", "right": "resid 1:4", "cutoff_A": 3.}}


def _topology():
    topo = mda.Universe.empty(N, n_residues=N, atom_resindex=np.arange(N), trajectory=True)
    topo.add_TopologyAttr("resids", np.arange(1, N + 1))
    topo.add_TopologyAttr("names", ["C"] * N)
    topo.add_TopologyAttr("chainIDs", ["A"] * N)
    return topo


TOPOLOGY = _topology()
PROBE = Path("/nonexistent/mdscope-allowance-probe")
POSITIONS = np.random.default_rng(5).uniform(0, 10, (FRAMES, N, 3))


def _plan(root, runs=RUNS):
    requests = measurement_requests({"analyses": nested("contacts", runs)})
    return plan_replica(requests, TOPOLOGY, root, replica=REPLICA, trajectory_id="allowance-fixture")


def _reader():
    return TOPOLOGY.copy().load_new(POSITIONS, format=MemoryReader,
                                    dimensions=np.tile([10, 10, 10, 90, 90, 90], (FRAMES, 1)))


def _flushing(runs, frames):
    """An allowance whose retained rows hold exactly ``frames`` frames of every search of ``runs``."""
    probe = Allowance(1 << 30)
    observers = build_observers(_plan(PROBE, runs), probe)
    frame_bytes = sum(observer.frame_bytes for observer in observers)
    allowance = Allowance(ceil((frames * frame_bytes + probe.reserved) * 4 / 3) + 8)
    assert flush_frames(Allowance(allowance.total, reserved=probe.reserved), frame_bytes, 1 << 20) == frames
    return allowance


def _run(root, allowance, runs=RUNS):
    plan = _plan(root, runs)
    allowance = Allowance(allowance.total)
    return streaming.run_replica(plan, build_observers(plan, allowance), _reader, root, chunk_frames=CHUNK,
                                 encoding="npy", allowance=allowance)


def _ids(manifests):
    """Scientific and physical identities: staging leaves neither the evidence nor its layout changed."""
    return {key: (m.scientific_id, m.physical_id) for key, m in manifests.items()}


def _values(root, manifests):
    out = {}
    for key, manifest in manifests.items():
        for stream in manifest.streams:
            batches = list(iter_evidence(manifest, evidence_root(root, key), replica=REPLICA, key=key,
                                         window=manifest.window, groups=(stream.group,), roles=(stream.role,),
                                         budget_bytes=4 << 20))
            out[key, stream.role, stream.group] = (np.ma.concatenate([b.values[:, 0] for b in batches]).filled(0),
                                                   np.concatenate([b.state[:, 0] for b in batches]))
    return out


@pytest.fixture(scope="module")
def reference(tmp_path_factory):
    root = tmp_path_factory.mktemp("reference")
    manifests = _run(root, Allowance(1 << 30))
    return manifests, _values(root, manifests)


@pytest.fixture
def stages(monkeypatch):
    calls = []
    stage = streaming._stage

    def counted(repout, part, index, *args):
        calls.append((part, index))
        return stage(repout, part, index, *args)

    monkeypatch.setattr(streaming, "_stage", counted)
    return calls


@pytest.mark.parametrize("frames", [1, 3])
def test_flushing_within_chunks_publishes_identical_evidence(tmp_path, reference, stages, frames):
    manifests = _run(tmp_path, _flushing(RUNS, frames))
    # Ten frames in chunks of four: chunks of 4, 4 and 2 frames, flushed every ``frames``.
    expected = sum(ceil(n / frames) - 1 for n in (4, 4, 2))
    assert len(stages) == expected > 0
    assert _ids(manifests) == _ids(reference[0])
    values = _values(tmp_path, manifests)
    assert values.keys() == reference[1].keys()
    for name, (value, state) in reference[1].items():
        np.testing.assert_array_equal(values[name][0], value)
        np.testing.assert_array_equal(values[name][1], state)
    assert not (tmp_path / "stream").exists()


def _fail_staged_write(patch, count):
    # The count-th staged measurement flush fails after writing its first batch's rows.
    write = streaming.stage_rows
    calls = []

    def failing(root, batches):
        calls.append(root)
        if len(calls) != count:
            return write(root, batches)

        def interrupted():
            yield batches[0]
            raise RuntimeError("injected staging failure")
        write(root, interrupted())

    patch.setattr(streaming, "stage_rows", failing)


def _fail_part_write(patch, part):
    write = streaming.write_evidence

    def failing(destination, *args, **kwargs):
        if "parts" in destination.parts and destination.name == f"part-{part:06d}" and destination.parent.name == "far":
            raise RuntimeError("injected part failure")
        return write(destination, *args, **kwargs)

    patch.setattr(streaming, "write_evidence", failing)


def _fail_checkpoint(patch, next_part):
    save = streaming.atomic_json

    def failing(path, checkpoint):
        if checkpoint.get("next_part") == next_part:
            raise RuntimeError("injected checkpoint failure")
        save(path, checkpoint)

    patch.setattr(streaming, "atomic_json", failing)


@pytest.mark.parametrize("failure", ["staging", "part", "checkpoint"])
@pytest.mark.parametrize("resume", [1, None], ids=["resume-flushing", "resume-unflushed"])
def test_interrupted_staged_commit_resumes_to_identical_evidence(tmp_path, monkeypatch, reference, failure, resume):
    flushing = _flushing(RUNS, 1)
    with monkeypatch.context() as patch:
        {"staging": lambda: _fail_staged_write(patch, 5),
         "part": lambda: _fail_part_write(patch, 1),
         "checkpoint": lambda: _fail_checkpoint(patch, 2)}[failure]()
        with pytest.raises(RuntimeError, match="injected"):
            _run(tmp_path, flushing)
    stream = tmp_path / "stream"
    # Whatever the interruption left is uncommitted: the checkpoint still records one chunk.
    assert stream.exists()
    # A resumed stream may run on another node with another allowance: the evidence is the same.
    manifests = _run(tmp_path, flushing if resume else Allowance(1 << 30))
    assert _ids(manifests) == _ids(reference[0])
    assert not stream.exists()


def test_staged_rows_that_do_not_match_their_chunk_are_refused(tmp_path, monkeypatch, reference):
    write = streaming.stage_rows

    def mismatched(root, batches):
        write(root, batches)
        (root / "layout.json").write_text('["another measurement"]')

    with monkeypatch.context() as patch:
        patch.setattr(streaming, "stage_rows", mismatched)
        with pytest.raises(ValueError, match="Staged evidence differs"):
            _run(tmp_path, _flushing(RUNS, 1))
    assert _ids(_run(tmp_path, _flushing(RUNS, 1))) == _ids(reference[0])


def test_recovery_interrupted_again_resumes_to_identical_evidence(tmp_path, monkeypatch, reference):
    flushing = _flushing(RUNS, 1)
    for count in (2, 3):
        with monkeypatch.context() as patch:
            _fail_staged_write(patch, count)
            with pytest.raises(RuntimeError, match="injected"):
                _run(tmp_path, flushing)
        assert (tmp_path / "stream" / "staging").exists()
    manifests = _run(tmp_path, flushing)
    assert _ids(manifests) == _ids(reference[0])


def test_an_unflushed_interrupted_stream_resumes_with_flushing(tmp_path, monkeypatch, reference, stages):
    # A checkpoint written before internal flushing existed (or on a larger node) resumes unchanged.
    with monkeypatch.context() as patch:
        _fail_checkpoint(patch, 2)
        with pytest.raises(RuntimeError, match="injected"):
            _run(tmp_path, Allowance(1 << 30))
    assert not stages
    manifests = _run(tmp_path, _flushing(RUNS, 1))
    assert stages and _ids(manifests) == _ids(reference[0])


def test_adding_measurements_divides_the_allowance_instead_of_adding_to_it(tmp_path, monkeypatch):
    held = []
    flush = pairs.ContactSearch.flush

    def recording(self, grid):
        held.append((self, len(self.reductions[0][3])))
        return flush(self, grid)

    monkeypatch.setattr(pairs.ContactSearch, "flush", recording)
    allowance = _flushing(RUNS, 3)
    rows = {}
    for name, runs in (("one", {"near": RUNS["near"]}), ("two", {k: RUNS[k] for k in ("near", "far")}),
                       ("three", RUNS)):
        held.clear()
        live = Allowance(allowance.total)
        plan = _plan(tmp_path / name, runs)
        streaming.run_replica(plan, build_observers(plan, live), _reader, tmp_path / name, chunk_frames=CHUNK,
                              encoding="npy", allowance=live)
        # Rows held at each flush, summed over every live search, never exceed the shared retained bytes.
        searches = {id(observer): observer for observer, _ in held}
        per_flush = max(n for _, n in held)
        assert sum(o.frame_bytes for o in searches.values()) * per_flush <= live.retained
        rows[name] = per_flush
    # More live measurements flush more often; the same allowance bounds them all.
    assert rows["one"] == CHUNK and rows["two"] < rows["one"] and rows["three"] == 3


def test_one_frame_that_cannot_fit_is_refused_before_any_frame_is_measured(tmp_path, monkeypatch):
    probe = Allowance(1 << 30)
    observers = build_observers(_plan(PROBE), probe)
    frame_bytes = sum(observer.frame_bytes for observer in observers)
    # Enough for the reserved tables and a batch, not for one retained frame of all three runs.
    total = ceil((probe.reserved + frame_bytes // 2) * 4 / 3)
    monkeypatch.setattr(pairs.ContactSearch, "update", lambda *_: pytest.fail("a frame was measured"))
    plan = _plan(tmp_path)
    live = Allowance(total)
    with pytest.raises(MemoryLimitError, match="One frame of retained evidence for all live measurements"):
        streaming.run_replica(plan, build_observers(plan, live), _reader, tmp_path, chunk_frames=CHUNK,
                              encoding="npy", allowance=live)
    assert not any(evidence_root(tmp_path, key).exists() for key in plan.pending)


def test_other_families_reserve_their_own_budgets_from_the_same_allowance(tmp_path):
    topo = mda.Universe.empty(4, n_residues=4, atom_resindex=np.arange(4), trajectory=True)
    topo.add_TopologyAttr("names", ["P"] * 4)
    requests = measurement_requests({"analyses": {"geometry": {"minimum_distance_proximity": {"d": {
        "sites": ["index 0", "index 1"], "budget_bytes": 1 << 20}}}}})
    plan = plan_replica(requests, topo, tmp_path, replica=REPLICA, trajectory_id="legacy")
    allowance = Allowance(4 << 20)
    build_observers(plan, allowance)
    assert allowance.reserved == 1 << 20
    with pytest.raises(MemoryLimitError, match="minimum_distance_proximity/d \\(its own budget_bytes\\)"):
        build_observers(plan, Allowance(1 << 20))
