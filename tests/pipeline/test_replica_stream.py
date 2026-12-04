"""Shared replica frame stream: phases, commit, recovery and missing-only replay (#300).

Independent references: a membrane whose box and leaflet populations are set
per frame, and a protein rigidly rotated and translated every frame with one
atom displaced by a known vector, so the fitted RMSD is analytic. The two
observers are minimal synthetic producers, not scientific implementations.
"""
from dataclasses import replace
from hashlib import sha256
import shutil

import MDAnalysis as mda
from MDAnalysis.coordinates.memory import MemoryReader
import numpy as np
import pytest

from mdscope.config.runs import MeasurementRequest, SelectionInput, measurement_requests
from mdscope.contracts.measurements import MeasurementKey
from mdscope.contracts.outputs import EvidenceBatch, ObservationState
from mdscope.core.evidence_io import iter_evidence, load_evidence_manifest
from mdscope.pipeline import streaming
from mdscope.pipeline.fused_all import FitReference, build_observers, evidence_root, plan_replica
from mdscope.pipeline.streaming import commit_evidence_part, run_replica

FRAMES, CHUNK, INVALID, FLIP = 10, 4, 5, 7
REPLICA = ("synthetic", "condition", "replica-1")
TRAJECTORY = "synthetic-trajectory-v1"
CA = np.array([[0., 0., 0.], [3.8, 0., 0.], [3.8, 3.8, 0.], [0., 3.8, 3.8]])
FIT = FitReference(np.arange(10, 13), CA[:3])
ENCODING = "npy"

APL, = measurement_requests({"analyses": {"membrane": {"enabled": True, "headgroup_selection": "name P"}}})
_RMSD = MeasurementRequest(MeasurementKey("rmsd", "backbone", ""), (SelectionInput("backbone", "name CA", "fitted"),),
                           (), ("selection",), "fitted")
RMSD = replace(_RMSD, key=replace(_RMSD.key, scientific_id=_RMSD.scientific_fingerprint()))
REQUESTS = (APL, RMSD)


def box(frame):
    return np.array([30. + frame, 40., 50., 90., 90., 90.])


def upper_lipids(frame):
    return 4 if frame >= FLIP else 3


def rotation(frame):
    a, b = 0.3 * frame, 0.2 * frame
    rz = np.array([[np.cos(a), -np.sin(a), 0.], [np.sin(a), np.cos(a), 0.], [0., 0., 1.]])
    rx = np.array([[1., 0., 0.], [0., np.cos(b), -np.sin(b)], [0., np.sin(b), np.cos(b)]])
    return rz @ rx


def coordinates(frame):
    """Five two-atom lipids, then four CA atoms; the fourth CA is displaced 0.5*frame Å."""
    x = np.zeros((14, 3))
    for lipid in range(5):
        head = 35. if lipid < upper_lipids(frame) else 15.
        x[2 * lipid] = (5. + 5. * lipid, 10., head)
        x[2 * lipid + 1] = (5. + 5. * lipid, 10., head - 5. if head > 25. else head + 5.)
    protein = CA.copy()
    protein[3, 2] += 0.5 * frame
    x[10:] = protein @ rotation(frame).T + (1., -2., 3. + frame)
    if frame == INVALID:
        x[0, 0] = np.nan
    return x


def topology():
    universe = mda.Universe.empty(14, n_residues=9, atom_resindex=[0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 5, 6, 7, 8],
                                  trajectory=True)
    universe.add_TopologyAttr("names", ["P", "C"] * 5 + ["CA"] * 4)
    universe.add_TopologyAttr("resnames", ["POPC"] * 5 + ["ALA"] * 4)
    universe.add_TopologyAttr("chainIDs", ["M"] * 10 + ["A"] * 4)
    universe.add_TopologyAttr("bonds", [(0, 1), (2, 3), (4, 5), (6, 7), (8, 9)])
    return universe


def opener(opened):
    def open_trajectory():
        opened.append(True)
        universe = topology()
        universe.load_new(np.stack([coordinates(f) for f in range(FRAMES)]).astype(np.float32),
                          format=MemoryReader, dimensions=np.stack([box(f) for f in range(FRAMES)]), dt=2.0)
        return universe
    return open_trajectory


class LeafletArea:
    """Projected box area and headgroup count per leaflet, split at mid-box height."""

    coordinate_role = "source"

    def __init__(self, plan, log, fail_on_flush=None):
        self.keys, self.binding = (APL.key,), plan.bindings[APL.key]
        self.heads = plan.bound[APL.key].selections[0].atom_indices
        self.rows, self.log, self.fail_on_flush, self.flushes = [], log, fail_on_flush, 0

    def update(self, frame):
        assert not frame.positions.flags.writeable and frame.box is not None
        self.log.append(("source", frame.ordinal, frame.positions[10:].copy()))
        if not frame.valid:
            self.rows.append(None)
            return
        z = frame.positions[self.heads, 2]
        upper = int(np.sum(z > frame.box[2, 2] / 2))
        self.rows.append((float(np.cross(frame.box[0], frame.box[1])[2]), len(z) - upper, upper))

    def flush(self, grid):
        assert len(self.rows) == len(grid.ordinals) <= CHUNK and grid.coordinate_role == "source"
        if self.flushes == self.fail_on_flush:
            raise RuntimeError("injected flush failure")
        self.flushes += 1
        rows, self.rows = self.rows, []
        state = np.array([[0, 0] if row else [ObservationState.MISSING_OBSERVATION] * 2 for row in rows], np.uint8)
        area = np.array([[row[0]] * 2 if row else [0.] * 2 for row in rows])
        counts = np.array([row[1:] if row else (0, 0) for row in rows], dtype=np.int64)
        return tuple(EvidenceBatch(self.binding, grid, role, unit, (("lower",), ("upper",)), values, state, state == 0)
                     for role, unit, values in (("projected_area", "Å²", area),
                                                ("eligible_lipid_count", "lipids", counts)))


class AlignedRmsd:
    """RMSD of the CA atoms from their reference after the pipeline's rigid fit."""

    coordinate_role = "fitted"

    def __init__(self, plan, log):
        self.keys, self.binding = (RMSD.key,), plan.bindings[RMSD.key]
        self.atoms = plan.bound[RMSD.key].selections[0].atom_indices
        self.rows, self.log = [], log

    def update(self, frame):
        assert not frame.positions.flags.writeable and frame.box is None
        self.log.append(("fitted", frame.ordinal))
        delta = frame.positions[self.atoms] - CA
        self.rows.append(np.sqrt(np.mean(np.sum(delta ** 2, axis=1))) if frame.valid else None)

    def flush(self, grid):
        assert grid.coordinate_role == "fitted" and grid.fit_reference_id
        rows, self.rows = self.rows, []
        state = np.array([[0] if row is not None else [ObservationState.MISSING_OBSERVATION] for row in rows],
                         np.uint8)
        values = np.array([[row if row is not None else 0.] for row in rows])
        return (EvidenceBatch(self.binding, grid, "aligned_rmsd", "Å", (("backbone",),), values, state, state == 0),)


def plan_for(repout, requests=REQUESTS, **options):
    return plan_replica(requests, topology(), repout, replica=REPLICA, trajectory_id=TRAJECTORY, fit=FIT,
                        species_anchors={"POPC": np.arange(0, 10, 2)}, **options)


def observers_for(plan, log, **options):
    """What build_observers will return once family producers exist."""
    built = {APL.key: lambda: LeafletArea(plan, log, **options), RMSD.key: lambda: AlignedRmsd(plan, log)}
    return tuple(built[key]() for key in REQUESTS_ORDER if key in plan.pending)


REQUESTS_ORDER = (APL.key, RMSD.key)


def run(repout, *, log=None, opened=None, chunk_frames=CHUNK, **options):
    plan = plan_for(repout)
    log = [] if log is None else log
    return run_replica(plan, observers_for(plan, log, **options), opener([] if opened is None else opened),
                       repout, chunk_frames=chunk_frames, encoding=ENCODING)


def digest(root):
    """Names of every file and directory under ``root``, with file contents."""
    return sha256(b"".join(str(p.relative_to(root)).encode() + (p.read_bytes() if p.is_file() else b"/")
                           for p in sorted(root.rglob("*")))).hexdigest()


def published(repout, key):
    root = evidence_root(repout, key)
    manifest = load_evidence_manifest(root)
    out = {}
    for stream in manifest.streams:
        stripes = list(iter_evidence(manifest, root, replica=REPLICA, key=key, window=manifest.window,
                                     groups=(stream.group,), roles=(stream.role,), budget_bytes=4 << 20))
        grid = replace(stripes[0].grid, **{name: np.concatenate([getattr(b.grid, name) for b in stripes])
                                           for name in ("ordinals", "source_indices", "time_ps", "valid")})
        out[stream.role, stream.group] = (np.concatenate([b.values.data[:, 0] for b in stripes]),
                                          np.concatenate([b.state[:, 0] for b in stripes]), grid)
    return manifest, out


@pytest.fixture(scope="module")
def reference(tmp_path_factory):
    repout = tmp_path_factory.mktemp("reference")
    log, opened = [], []
    manifests = run(repout, log=log, opened=opened)
    return repout, manifests, log, opened


def test_shared_stream_matches_independent_references(reference):
    repout, manifests, log, opened = reference
    assert set(manifests) == {APL.key, RMSD.key} and len(opened) == 1
    assert not (repout / "stream").exists()
    # Every frame reaches the source observer, then the fitted one, once and in order.
    assert [(entry[0], entry[1]) for entry in log] == [(phase, f) for f in range(FRAMES)
                                                       for phase in ("source", "fitted")]
    # Source observers see raw coordinates, not the fitted ones.
    raw = [entry[2] for entry in log if entry[0] == "source"]
    for frame in (0, 3, 9):
        np.testing.assert_allclose(raw[frame], coordinates(frame)[10:].astype(np.float32))
    valid = np.arange(FRAMES) != INVALID
    _, apl = published(repout, APL.key)
    area, state, grid = apl["projected_area", ("upper",)]
    assert grid.ordinals.tolist() == list(range(FRAMES)) and grid.time_ps.tolist() == [2. * f for f in range(FRAMES)]
    assert grid.valid.tolist() == valid.tolist() and grid.coordinate_role == "source"
    assert state.tolist() == np.where(valid, 0, ObservationState.MISSING_OBSERVATION).tolist()
    np.testing.assert_allclose(area[valid], [box(f)[0] * box(f)[1] for f in range(FRAMES) if f != INVALID])
    counts, _, _ = apl["eligible_lipid_count", ("upper",)]
    assert counts[valid].tolist() == [upper_lipids(f) for f in range(FRAMES) if f != INVALID]
    counts, _, _ = apl["eligible_lipid_count", ("lower",)]
    assert counts[valid].tolist() == [5 - upper_lipids(f) for f in range(FRAMES) if f != INVALID]
    manifest, rmsd = published(repout, RMSD.key)
    values, state, grid = rmsd["aligned_rmsd", ("backbone",)]
    assert grid.coordinate_role == "fitted" and grid.fit_reference_id == manifest.fit_reference_id
    assert state.tolist() == np.where(valid, 0, ObservationState.MISSING_OBSERVATION).tolist()
    # Fit on the three rigid atoms recovers each frame's rotation; the fourth moved 0.5*f Å.
    np.testing.assert_allclose(values[valid], [0.25 * f for f in range(FRAMES) if f != INVALID], atol=2e-5)


def _break_at_part_one(kind, monkeypatch, repout):
    """Inject one failure while committing or publishing; return the run's options."""
    write, save = streaming.write_evidence, streaming.atomic_json
    if kind == "partial_flush":
        return {"fail_on_flush": 1}
    if kind == "checkpoint_write":
        def fail_second_commit(path, checkpoint):
            if checkpoint["next_part"] == 2:
                raise OSError("injected checkpoint write failure")
            save(path, checkpoint)
        monkeypatch.setattr(streaming, "atomic_json", fail_second_commit)
    if kind == "killed_part_writer":
        def killed(destination, *args, **kwargs):
            if destination.name == "part-000001" and destination.parent.parent.name == "rmsd":
                (destination.parent / ".evidence-killed" / "generation").mkdir(parents=True)
                raise KeyboardInterrupt
            return write(destination, *args, **kwargs)
        monkeypatch.setattr(streaming, "write_evidence", killed)
    if kind == "publication":
        def fail_second_publication(destination, *args, **kwargs):
            if destination == evidence_root(repout, RMSD.key):
                raise OSError("injected publication failure")
            return write(destination, *args, **kwargs)
        monkeypatch.setattr(streaming, "write_evidence", fail_second_publication)
    return {}


@pytest.mark.recovery
@pytest.mark.parametrize("kind", ["partial_flush", "checkpoint_write", "killed_part_writer", "publication"])
def test_interrupted_stream_resumes_only_unfinished_work_with_identical_evidence(
        tmp_path, monkeypatch, reference, kind):
    with monkeypatch.context() as patch:
        options = _break_at_part_one(kind, patch, tmp_path)
        with pytest.raises((RuntimeError, OSError, KeyboardInterrupt)):
            run(tmp_path, **options)
    checkpoint = (tmp_path / "stream/checkpoint.json").read_text()
    if kind == "publication":
        assert '"next_part": 3' in checkpoint
        apl = digest(evidence_root(tmp_path, APL.key))
    else:
        assert '"next_part": 1' in checkpoint and not (tmp_path / "evidence").exists()
    log, opened = [], []
    run(tmp_path, log=log, opened=opened)
    frames = sorted({entry[1] for entry in log})
    assert frames == ([] if kind == "publication" else list(range(CHUNK, FRAMES)))
    assert len(opened) == (0 if kind == "publication" else 1)
    assert not (tmp_path / "stream").exists()
    for key, expected in reference[1].items():
        manifest = load_evidence_manifest(evidence_root(tmp_path, key))
        assert (manifest.scientific_id, manifest.physical_id) == (expected.scientific_id, expected.physical_id)
        assert digest(evidence_root(tmp_path, key)) == digest(evidence_root(reference[0], key))
    if kind == "publication":
        assert digest(evidence_root(tmp_path, APL.key)) == apl
    assert not list(tmp_path.glob("evidence/*/.evidence-*"))


@pytest.mark.recovery
def test_missing_only_replay_keeps_completed_sibling_and_skips_reader_when_ready(tmp_path, reference):
    shutil.copytree(reference[0], tmp_path, dirs_exist_ok=True)
    shutil.rmtree(evidence_root(tmp_path, RMSD.key))
    sibling = digest(evidence_root(tmp_path, APL.key))
    plan = plan_for(tmp_path)
    assert (plan.ready, plan.pending) == ({APL.key}, {RMSD.key})
    log, opened = [], []
    observers = observers_for(plan, log)
    assert [type(o) for o in observers] == [AlignedRmsd]
    run_replica(plan, observers, opener(opened), tmp_path, chunk_frames=3, encoding=ENCODING)
    assert [entry[1] for entry in log] == list(range(FRAMES)) and len(opened) == 1
    assert digest(evidence_root(tmp_path, APL.key)) == sibling
    replayed = load_evidence_manifest(evidence_root(tmp_path, RMSD.key))
    # Stripe layout follows the replay's chunk size; the scientific evidence does not.
    assert replayed.scientific_id == reference[1][RMSD.key].scientific_id
    ready = plan_for(tmp_path)
    assert ready.pending == frozenset() and build_observers(ready) == ()
    assert run_replica(ready, (), opener(opened), tmp_path, chunk_frames=CHUNK, encoding=ENCODING) == {}
    assert len(opened) == 1


@pytest.mark.recovery
@pytest.mark.parametrize("damage", ["changed_payload", "missing_part"])
def test_damaged_committed_part_refuses_resume_without_mutation(tmp_path, damage):
    with pytest.raises(RuntimeError):
        run(tmp_path, fail_on_flush=2)
    # An uncommitted part sorts before the damage; refusal must not prune it either.
    (tmp_path / "stream/parts/area_per_lipid/default/part-000002").mkdir()
    part = tmp_path / "stream/parts/rmsd/backbone/part-000001"
    if damage == "missing_part":
        shutil.rmtree(part)
        reason = "missing"
    else:
        payload = next(path for path in part.iterdir() if path.name != "manifest.json")
        payload.write_bytes(payload.read_bytes()[:-1] + bytes([payload.read_bytes()[-1] ^ 1]))
        reason = "damaged"
    before = digest(tmp_path)
    with pytest.raises(ValueError, match=reason):
        run(tmp_path)
    assert digest(tmp_path) == before


@pytest.mark.recovery
@pytest.mark.parametrize("change,reason", [
    ({"chunk_frames": 3}, "different chunk_frames"),
    ({"frames": slice(0, 8)}, "different source_id"),
    ({"requests": (RMSD,)}, "started for"),
])
def test_changed_inputs_refuse_an_interrupted_stream(tmp_path, change, reason):
    with pytest.raises(RuntimeError):
        run(tmp_path, fail_on_flush=1)
    before = digest(tmp_path)
    plan = plan_for(tmp_path, **{name: value for name, value in change.items() if name != "chunk_frames"})
    with pytest.raises(ValueError, match=reason):
        run_replica(plan, observers_for(plan, []), opener([]), tmp_path,
                    chunk_frames=change.get("chunk_frames", CHUNK), encoding=ENCODING)
    assert digest(tmp_path) == before


@pytest.mark.recovery
def test_uncommitted_stream_without_checkpoint_is_discarded(tmp_path, reference):
    orphan = tmp_path / "stream/parts/rmsd/backbone/part-000000"
    orphan.mkdir(parents=True)
    (orphan / "manifest.json").write_text("{}")
    run(tmp_path)
    assert not (tmp_path / "stream").exists()
    for key, expected in reference[1].items():
        assert load_evidence_manifest(evidence_root(tmp_path, key)).physical_id == expected.physical_id


def test_invalid_published_evidence_stops_planning_unchanged(tmp_path, reference):
    shutil.copytree(reference[0], tmp_path, dirs_exist_ok=True)
    before = digest(tmp_path)
    with pytest.raises(ValueError, match="invalid.*different frames"):
        plan_for(tmp_path, frames=slice(0, None, 2))
    part = next(evidence_root(tmp_path, APL.key).glob("part-*"))
    part.write_bytes(part.read_bytes()[:-1] + bytes([part.read_bytes()[-1] ^ 1]))
    damaged = digest(tmp_path)
    assert damaged != before
    with pytest.raises(ValueError, match="invalid.*left unchanged"):
        plan_for(tmp_path)
    assert digest(tmp_path) == damaged


def test_preflight_refuses_unschedulable_measurements_before_writing(tmp_path):
    msd = MeasurementRequest(MeasurementKey("single_origin_msd", "lipids", ""),
                             (SelectionInput("lipids", "name P", "validated_msd_source"),), (),
                             ("leaflet",), "validated_msd_source")
    msd = replace(msd, key=replace(msd.key, scientific_id=msd.scientific_fingerprint()))
    with pytest.raises(ValueError, match="single_origin_msd/lipids needs validated_msd_source coordinates"):
        plan_for(tmp_path, requests=(msd,))
    surface = measurement_requests({"selections": {"protein": "name CA"}, "analyses": {"sasa": {
        "enabled": True, "runs": {"isolated": {"target_selection": "name CA"},
                                  "environment": {"reference_run": "isolated"}}}}})
    with pytest.raises(ValueError, match="sasa_burial/environment depends on other measurements"):
        plan_for(tmp_path, requests=surface)
    with pytest.raises(ValueError, match="need a fit reference"):
        plan_replica((RMSD,), topology(), tmp_path, replica=REPLICA, trajectory_id=TRAJECTORY)
    plan = plan_for(tmp_path)
    with pytest.raises(ValueError, match=r"No frame producer.*area_per_lipid/default \(membrane\).*"
                                         r"rmsd/backbone \(structure\)"):
        build_observers(plan)
    log = []
    source, fitted = observers_for(plan, log)
    for observers, reason in (((source,), "missing.*rmsd"), ((source, fitted, fitted), "repeated.*rmsd")):
        with pytest.raises(ValueError, match=reason):
            run_replica(plan, observers, opener([]), tmp_path, chunk_frames=CHUNK, encoding=ENCODING)
    fitted.coordinate_role = "source"
    with pytest.raises(ValueError, match="AlignedRmsd must observe"):
        run_replica(plan, (source, fitted), opener([]), tmp_path, chunk_frames=CHUNK, encoding=ENCODING)
    assert not any(tmp_path.iterdir())


def test_commit_accepts_only_the_next_complete_part(tmp_path, reference):
    repout = reference[0]
    _, apl = published(repout, APL.key)
    grid = apl["projected_area", ("upper",)][2]
    checkpoint = {"keys": [[APL.key.estimator_id, APL.key.run_id, APL.key.scientific_id],
                           [RMSD.key.estimator_id, RMSD.key.run_id, RMSD.key.scientific_id]],
                  "next_part": 1, "chunk_frames": CHUNK, "encoding": ENCODING, "parts": {}}
    batch = EvidenceBatch(plan_for(tmp_path).bindings[APL.key], grid, "projected_area", "Å²", (("upper",),),
                          np.ones((FRAMES, 1)), np.zeros((FRAMES, 1), np.uint8), np.ones((FRAMES, 1), bool))
    requests = {APL.key: APL, RMSD.key: RMSD}
    for part, reason in ((2, "cannot follow committed part 0"), (1, "missing.*rmsd/backbone")):
        with pytest.raises(ValueError, match=reason):
            commit_evidence_part(tmp_path, part, (batch,), checkpoint=checkpoint, requests=requests)
    with pytest.raises(ValueError, match="start at sample ordinal 4"):
        commit_evidence_part(tmp_path, 1, (batch,), checkpoint={**checkpoint, "keys": checkpoint["keys"][:1]},
                             requests=requests)
    assert not any(tmp_path.iterdir())
