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
from mdscope.contracts.measurements import estimator_definition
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


def _flushes(plan, total):
    """Frames of retained rows a ``total`` allowance holds once every observer of ``plan`` is built.

    ``None`` when the observers themselves cannot be built; 0 when not one frame fits.
    """
    allowance = Allowance(total)
    try:
        observers = build_observers(plan, allowance)
    except MemoryLimitError:
        return None
    try:
        return flush_frames(allowance, sum(observer.frame_bytes for observer in observers), 1 << 20)
    except MemoryLimitError:
        return 0


def _smallest(plan, accept):
    """The smallest allowance total for which ``accept(_flushes(plan, total))`` holds, by bisection.

    Searches size their scratch from what is free, so the batch they claim
    grows with the allowance and the retained share is found, not computed.
    """
    low, high = 1 << 10, 1 << 30
    while high - low > 1:
        middle = (low + high) // 2
        low, high = (low, middle) if accept(_flushes(plan, middle)) else (middle, high)
    return high


def _flushing(runs, frames):
    """The smallest allowance whose retained rows hold ``frames`` frames of every search of ``runs``."""
    plan = _plan(PROBE, runs)
    total = _smallest(plan, lambda held: (held or 0) >= frames)
    assert _flushes(plan, total) == frames
    return Allowance(total)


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
    # The smallest allowance in which one search alone retains a whole chunk and all three run.
    allowance = max(_flushing({"near": RUNS["near"]}, CHUNK), _flushing(RUNS, 1), key=lambda a: a.total)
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
        assert sum(o.frame_bytes for o in searches.values()) * per_flush <= live.held <= live.retained
        rows[name] = per_flush
    # More live measurements flush more often; the same allowance bounds them all.
    assert rows["one"] == CHUNK > rows["two"] >= rows["three"] >= 1


def test_one_frame_that_cannot_fit_is_refused_before_any_frame_is_measured(tmp_path, monkeypatch):
    # The smallest allowance that builds every search: it holds their tables and batch, not one retained frame.
    total = _smallest(_plan(PROBE), lambda held: held is not None)
    assert _flushes(_plan(PROBE), total) == 0
    monkeypatch.setattr(pairs.ContactSearch, "update", lambda *_: pytest.fail("a frame was measured"))
    plan = _plan(tmp_path)
    live = Allowance(total)
    with pytest.raises(MemoryLimitError, match="One frame of retained evidence for all live measurements"):
        streaming.run_replica(plan, build_observers(plan, live), _reader, tmp_path, chunk_frames=CHUNK,
                              encoding="npy", allowance=live)
    assert not any(evidence_root(tmp_path, key).exists() for key in plan.pending)


# Frame measurements of other families beside the contact searches: every one is sized from, and
# flushed within, the same allowance.
MIXED = {**nested("contacts", RUNS),
         "geometry": {"minimum_distance_proximity": {"gap": {"sites": ["resid 1:2", "resid 5:8"]}},
                      "endpoint_distance": {"span": {"sites": ["resid 1", "resid 8"]}}},
         "distributions": {"density_1d": {"z": {"population": "all", "axis": "z",
                                               "edges_A": [[-5., -2.5, 0., 2.5, 5.]]}},
                           "rdf": {"g": {"target": "resid 1:4", "partner": "resid 5:8", "reference": "bulk",
                                         "edges_A": [[0., 1., 2., 3., 4.]]}}}}


def _run_mixed(root, allowance):
    plan = plan_replica(measurement_requests({"analyses": MIXED}), TOPOLOGY, root, replica=REPLICA,
                        trajectory_id="allowance-fixture")
    return streaming.run_replica(plan, build_observers(plan, allowance), _reader, root, chunk_frames=CHUNK,
                                 encoding="npy", allowance=allowance)


def test_every_family_shares_one_allowance_and_flushes_to_identical_evidence(tmp_path, monkeypatch, stages):
    plan = plan_replica(measurement_requests({"analyses": MIXED}), TOPOLOGY, PROBE, replica=REPLICA,
                        trajectory_id="allowance-fixture")
    probe = Allowance(1 << 30)
    observers = build_observers(plan, probe)
    families = {estimator_definition(key.estimator_id).family for o in observers for key in o.keys}
    assert families == {"contacts", "geometry", "distributions"}
    # Every frame producer reports its retained rows; their sum, not any one of them, sizes the flush.
    assert all(hasattr(observer, "frame_bytes") for observer in observers)
    frame_bytes = sum(observer.frame_bytes for observer in observers)
    assert frame_bytes > sum(o.frame_bytes for o in observers if isinstance(o, pairs.ContactSearch))
    # The smallest allowance that retains three frames of every family; the contact searches alone would
    # retain a whole chunk in it.
    allowance = Allowance(_smallest(plan, lambda held: (held or 0) >= 3))
    assert _flushes(plan, allowance.total) == 3 and _flushes(_plan(PROBE), allowance.total) >= CHUNK
    unflushed = _run_mixed(tmp_path / "reference", Allowance(1 << 30))
    assert not stages
    flushed = _run_mixed(tmp_path / "flushed", Allowance(allowance.total))
    assert len(stages) == FRAMES // CHUNK  # one flush inside each full chunk
    assert _ids(flushed) == _ids(unflushed)
    assert _values(tmp_path / "flushed", flushed).keys() == _values(tmp_path / "reference", unflushed).keys()
    # An interruption partway through staging a flush resumes, on another allowance, to the same evidence.
    with monkeypatch.context() as patch:
        _fail_staged_write(patch, 5)
        with pytest.raises(RuntimeError, match="injected"):
            _run_mixed(tmp_path / "resumed", Allowance(allowance.total))
    assert _ids(_run_mixed(tmp_path / "resumed", Allowance(1 << 30))) == _ids(unflushed)


def test_binding_membrane_profile_and_displacement_runs_costs_less_than_the_topology_already_held():
    # The plan-time construction charges these bindings carried were removed as redundant (#411): their
    # censuses and maps are a small multiple of the selected atoms, built once from the topology table,
    # which the process already holds. Measured here against that table, warm, in one process.
    import tracemalloc

    n = 4000  # bonded lipids of two atoms
    topo = mda.Universe.empty(2 * n, n_residues=n, atom_resindex=np.repeat(np.arange(n), 2), trajectory=True)
    topo.add_TopologyAttr("names", ["P", "C"] * n)
    topo.add_TopologyAttr("resids", np.arange(1, n + 1))
    topo.add_TopologyAttr("resnames", ["POPC", "CHOL"] * (n // 2))
    topo.add_TopologyAttr("bonds", [(2 * i, 2 * i + 1) for i in range(n)])
    anchors = {"POPC": np.arange(0, 2 * n, 4), "CHOL": np.arange(2, 2 * n, 4)}
    cohort = {"axis": "z", "lower": np.arange(0, 2 * n, 4), "upper": np.arange(2, 2 * n, 4)}
    base = {"geometry": {"endpoint_distance": {"e": {"sites": ["resid 1", "resid 2"]}}}}
    bound = {**base,
             "distributions": {"density_1d": {"d": {"population": "name P", "grouping": "molecular_type",
                                                   "edges_A": [[-5., 0., 5.]]}}},
             "membrane": {"thickness": {"t": {"anchors": "name P"}}},
             "displacement": {"multi_origin_msd": {"m": {"anchors": "name P", "grouping": "molecular_type"}}}}

    def peak(analyses):
        requests = measurement_requests({"analyses": analyses})
        tracemalloc.start()
        plan = plan_replica(requests, topo, PROBE, replica=REPLICA, trajectory_id="lipids", species_anchors=anchors,
                            leaflet_cohort=cohort)
        _, high = tracemalloc.get_traced_memory()
        tracemalloc.stop()
        return high, sum(value.nbytes for value in vars(plan.table).values() if isinstance(value, np.ndarray))

    peak(bound)  # warm selection and topology caches
    without, table = peak(base)
    with_bindings, _ = peak(bound)
    assert with_bindings - without < table


def test_rows_are_held_for_the_frames_still_to_measure_not_the_configured_chunk(tmp_path, reference):
    # Ten frames under a chunk of 1,000: the stream holds rows for ten frames, so a search's
    # candidate work keeps the rest of the batch. The measurements are unchanged (one part, not three).
    live = Allowance(1 << 24)
    plan = _plan(tmp_path)
    observers = build_observers(plan, live)
    frame_bytes = sum(observer.frame_bytes for observer in observers)
    assert live.retained // frame_bytes > FRAMES
    manifests = streaming.run_replica(plan, observers, _reader, tmp_path, chunk_frames=1000, encoding="npy",
                                      allowance=live)
    assert live.held == FRAMES * frame_bytes
    assert {k: m.scientific_id for k, m in manifests.items()} == {k: m.scientific_id
                                                                  for k, m in reference[0].items()}
