"""Shared replica frame stream: phases, commit, recovery and missing-only replay (#300).

Independent references: a membrane whose box and leaflet populations are set
per frame, and a protein rigidly rotated and translated every frame with one
atom displaced by a known vector, so the fitted RMSD is analytic. The two
observers are minimal synthetic producers, not scientific implementations.
"""
from dataclasses import replace
from hashlib import sha256
import json
import re
import shutil

import MDAnalysis as mda
from MDAnalysis.coordinates.memory import MemoryReader
import numpy as np
import pytest

from mdscope.config.runs import MeasurementRequest, SelectionInput, measurement_requests
from mdscope.contracts.measurements import MeasurementKey
from mdscope.contracts.outputs import EvidenceBatch, ObservationState
from mdscope.core.evidence_io import iter_evidence, load_evidence_manifest, write_evidence
from mdscope.pipeline import streaming
from mdscope.pipeline.observers import FitReference, build_observers, evidence_root, plan_replica
from mdscope.pipeline.streaming import commit_evidence_part, run_replica
from tests.core.test_evidence_bounds import as_files_generation

FRAMES, CHUNK, INVALID, FLIP = 10, 4, 5, 7
REPLICA = ("condition", "replica-1")
TRAJECTORY = "synthetic-trajectory-v1"
CA = np.array([[0., 0., 0.], [3.8, 0., 0.], [3.8, 3.8, 0.], [0., 3.8, 3.8]])
FIT = FitReference(np.arange(10, 13), CA[:3], np.vstack((np.zeros((10, 3)), CA)))
ENCODING = "npy"

APL, = measurement_requests({"analyses": {"membrane": {"area_per_lipid": {"default": {"anchors": "name P"}}}}})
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
    return plan_replica(requests, topology(), repout, replica=REPLICA, trajectory_id=TRAJECTORY, fits=FIT,
                        species_anchors={"POPC": np.arange(0, 10, 2)}, **options)


def observers_for(plan, log, **options):
    """What build_observers will return once family producers exist."""
    built = {APL.key: lambda: LeafletArea(plan, log, **options), RMSD.key: lambda: AlignedRmsd(plan, log)}
    return tuple(built[key]() for key in REQUESTS_ORDER if key in plan.pending)


REQUESTS_ORDER = (APL.key, RMSD.key)


def run(repout, *, log=None, opened=None, chunk_frames=CHUNK, warnings=(), **options):
    plan = plan_for(repout)
    log = [] if log is None else log
    return run_replica(plan, observers_for(plan, log, **options), opener([] if opened is None else opened),
                       repout, chunk_frames=chunk_frames, encoding=ENCODING, warnings=warnings)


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


def test_publication_reads_each_committed_part_once(tmp_path, monkeypatch, reference):
    # A grouped measurement has many streams; re-verifying each part's receipt
    # once per stream made publication quadratic in the number of groups.
    calls = []
    read = streaming.iter_evidence
    monkeypatch.setattr(streaming, "iter_evidence", lambda *a, **k: calls.append(k["groups"]) or read(*a, **k))
    manifests = run(tmp_path)
    parts = -(-FRAMES // CHUNK)
    assert len(calls) == parts * len(manifests) and {len(groups) for groups in calls} == {1, 2}
    for key in manifests:
        assert published(tmp_path, key)[1].keys() == published(reference[0], key)[1].keys()
        for stream, (values, state, _) in published(tmp_path, key)[1].items():
            np.testing.assert_array_equal(values, published(reference[0], key)[1][stream][0])
            np.testing.assert_array_equal(state, published(reference[0], key)[1][stream][1])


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
        tmp_path, monkeypatch, reference, kind, caplog):
    with monkeypatch.context() as patch:
        options = _break_at_part_one(kind, patch, tmp_path)
        with pytest.raises((RuntimeError, OSError, KeyboardInterrupt)):
            run(tmp_path, **options)
    checkpoint_path = tmp_path / "stream/checkpoint.json"
    checkpoint = checkpoint_path.read_text()
    if kind == "publication":
        assert '"next_part": 3' in checkpoint
        apl = digest(evidence_root(tmp_path, APL.key))
        # Interrupted streams from before diagnostics recover the count from their saved frame grid.
        legacy = json.loads(checkpoint)
        del legacy["invalid_frames"]
        checkpoint_path.write_text(json.dumps(legacy))
    else:
        assert '"next_part": 1' in checkpoint and not (tmp_path / "evidence").exists()
    log, opened = [], []
    with caplog.at_level("INFO", logger="mdscope.pipeline.streaming"):
        run(tmp_path, log=log, opened=opened)
    summary = json.loads((tmp_path / "warnings.json").read_text())["warnings"]
    assert len(summary) == 1 and summary[0]["code"] == "nonfinite_frame_coordinates"
    assert summary[0]["context"]["frames"] == 1
    assert (tmp_path / "warnings.json").read_bytes() == (reference[0] / "warnings.json").read_bytes()
    progress = [record.progress for record in caplog.records if "sampled frames" in record.getMessage()]
    assert progress == ([] if kind == "publication" else [(CHUNK, FRAMES), (FRAMES, FRAMES)])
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
def test_planning_warnings_are_saved_once_beside_the_frame_warning_across_a_resume(tmp_path):
    def large(name, groups):
        return {"code": "large_pair_evidence", "message": "large",
                "context": {"stage": "execute", "measurement": name, "groups": groups}}

    def saved():
        return json.loads((tmp_path / "warnings.json").read_text())["warnings"]

    with pytest.raises(RuntimeError):
        run(tmp_path, fail_on_flush=1, warnings=[large("contact/b", 2), large("contact/a", 1)])
    assert saved() == [large("contact/a", 1), large("contact/b", 2)]
    # The resumed attempt replaces its own record and keeps the other.
    run(tmp_path, warnings=[large("contact/b", 3)])
    assert saved()[:2] == [large("contact/a", 1), large("contact/b", 3)]
    assert [item["code"] for item in saved()[2:]] == ["nonfinite_frame_coordinates"]


@pytest.mark.recovery
@pytest.mark.parametrize("fail_on_flush", [1, 2])
def test_a_stream_interrupted_in_the_version_two_layout_resumes_to_identical_evidence(tmp_path, reference, fail_on_flush):
    """Chunks committed as one file per part stay valid beside packed ones and consolidate to the same generation."""
    with pytest.raises(RuntimeError):
        run(tmp_path, fail_on_flush=fail_on_flush)
    path = tmp_path / "stream/checkpoint.json"
    checkpoint = json.loads(path.read_text())
    for label, receipts in checkpoint["parts"].items():
        for part in range(len(receipts)):
            receipts[part] = as_files_generation(tmp_path / f"stream/parts/{label}/part-{part:06d}").physical_id
    path.write_text(json.dumps(checkpoint))
    log = []
    run(tmp_path, log=log)
    assert sorted({entry[1] for entry in log}) == list(range(fail_on_flush * CHUNK, FRAMES))
    for key in reference[1]:
        assert digest(evidence_root(tmp_path, key)) == digest(evidence_root(reference[0], key))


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
@pytest.mark.parametrize("version", [1, None])
def test_earlier_checkpoint_generation_is_refused_unchanged(tmp_path, version):
    """A version 1 stream keyed its replica by project (#406): resuming it is refused before any write."""
    with pytest.raises(RuntimeError):
        run(tmp_path, fail_on_flush=1)
    path = tmp_path / "stream/checkpoint.json"
    checkpoint = json.loads(path.read_text())
    assert checkpoint["version"] == 2 and checkpoint["replica"] == list(REPLICA)
    checkpoint.update(version=version, replica=["synthetic", *REPLICA])
    path.write_text(json.dumps(checkpoint))
    before = digest(tmp_path)
    opened = []
    with pytest.raises(ValueError, match="checkpoint version .* generation; this version resumes version 2"):
        run(tmp_path, opened=opened)
    assert digest(tmp_path) == before and not opened


@pytest.mark.recovery
def test_missing_checkpoint_preserves_committed_stream(tmp_path):
    with pytest.raises(RuntimeError):
        run(tmp_path, fail_on_flush=1)
    (tmp_path / "stream/checkpoint.json").unlink()
    before = digest(tmp_path)
    opened = []
    with pytest.raises(ValueError, match="Missing checkpoint"):
        run(tmp_path, opened=opened)
    assert digest(tmp_path) == before and not opened


@pytest.mark.recovery
@pytest.mark.parametrize("content", [b"", b'{"version": 2, "replica"', b"[]", b"\xff\xfe"])
def test_damaged_checkpoint_names_itself_and_the_recovery_step(tmp_path, content):
    """An empty or truncated checkpoint, as a host losing power can leave, is refused unchanged with its path."""
    with pytest.raises(RuntimeError):
        run(tmp_path, fail_on_flush=1)
    path = tmp_path / "stream/checkpoint.json"
    path.write_bytes(content)
    before = digest(tmp_path)
    opened = []
    with pytest.raises(ValueError, match=rf"Damaged checkpoint {re.escape(str(path))} .*Move .* aside"):
        run(tmp_path, opened=opened)
    assert digest(tmp_path) == before and not opened


@pytest.mark.recovery
@pytest.mark.parametrize("field,value,reason", [
    ("next_part", -1, "counters"),
    ("next_part", True, "counters"),
    ("n_frames", 7, "frame interval"),
    ("n_parts", 4, "counters"),
    ("last_time_ps", 12.0, "last time differs"),
    ("keys", [["rmsd", "backbone", "bogus"]], "inventory keys"),
    ("parts", {}, "inventory keys"),
    ("extra_part", None, "part receipts"),
])
def test_checkpoint_corruption_is_refused_before_pruning(tmp_path, field, value, reason):
    with pytest.raises(RuntimeError):
        run(tmp_path, fail_on_flush=2)
    path = tmp_path / "stream/checkpoint.json"
    checkpoint = json.loads(path.read_text())
    if field == "n_frames":
        # Two committed chunks can still be present with a claimed shorter
        # final chunk. Both counters are internally consistent.
        checkpoint.update(n_frames=value, n_parts=2)
    elif field == "extra_part":
        checkpoint["parts"]["rmsd/backbone"].append("0" * 64)
    else:
        checkpoint[field] = value
    path.write_text(json.dumps(checkpoint))
    (tmp_path / "stream/parts/area_per_lipid/default/part-000002").mkdir()
    before = digest(tmp_path)
    opened = []
    with pytest.raises(ValueError, match=reason):
        run(tmp_path, opened=opened)
    assert digest(tmp_path) == before and not opened


def test_invalid_published_evidence_stops_planning_unchanged(tmp_path, reference):
    shutil.copytree(reference[0], tmp_path, dirs_exist_ok=True)
    before = digest(tmp_path)
    with pytest.raises(ValueError, match="invalid.*different frames"):
        plan_for(tmp_path, frames=slice(0, None, 2))
    part = next(evidence_root(tmp_path, APL.key).glob("evidence.pack"))
    part.write_bytes(part.read_bytes()[:-1] + bytes([part.read_bytes()[-1] ^ 1]))
    damaged = digest(tmp_path)
    assert damaged != before
    with pytest.raises(ValueError, match="invalid.*left unchanged"):
        plan_for(tmp_path)
    assert digest(tmp_path) == damaged


def test_preflight_refuses_unschedulable_measurements_before_writing(tmp_path):
    msd = MeasurementRequest(MeasurementKey("single_origin_msd", "lipids", ""),
                             (SelectionInput("lipids", "name P", "native_source"),), (),
                             ("leaflet",), "native_source")
    msd = replace(msd, key=replace(msd.key, scientific_id=msd.scientific_fingerprint()))
    with pytest.raises(ValueError, match="displacement requires anchors"):
        plan_for(tmp_path, requests=(msd,))
    surface = measurement_requests({"selections": {"protein": "name CA"}, "analyses": {"structure": {
        "defaults": {"target_selection": "@protein"}, "sasa": {"isolated": {}, "environment": {}},
        "sasa_burial": {"environment": {"isolated": "structure.sasa.isolated",
                                        "environment": "structure.sasa.environment"}}}}})
    with pytest.raises(ValueError, match="sasa_burial/environment depends on other measurements"):
        plan_for(tmp_path, requests=surface)
    with pytest.raises(ValueError, match="is fitted and needs its fit reference"):
        plan_replica((RMSD,), topology(), tmp_path, replica=REPLICA, trajectory_id=TRAJECTORY)
    with pytest.raises(ValueError, match="RMSD needs explicit reference coordinates"):
        plan_replica((RMSD,), topology(), tmp_path, replica=REPLICA, trajectory_id=TRAJECTORY,
                     fits=FitReference(FIT.atom_indices, FIT.positions))
    plan = plan_for(tmp_path)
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
    plan = plan_for(tmp_path)
    expected = {"source": grid}
    for part, reason in ((2, "cannot follow committed part 0"), (1, "missing.*rmsd/backbone")):
        with pytest.raises(ValueError, match=reason):
            commit_evidence_part(tmp_path, part, (batch,), checkpoint=checkpoint, plan=plan, grids=expected)
    with pytest.raises(ValueError, match=r"cover sample ordinals \[4, 8\)"):
        commit_evidence_part(tmp_path, 1, (batch,), checkpoint={**checkpoint, "keys": checkpoint["keys"][:1],
                                                               "n_frames": FRAMES}, plan=plan, grids=expected)
    assert not any(tmp_path.iterdir())


@pytest.mark.parametrize("field,value", [
    ("replica", ("other", "condition", "replica-1")),
    ("ordinals", np.arange(CHUNK) + 1),
    ("source_indices", np.arange(CHUNK) + 1),
    ("time_ps", np.arange(CHUNK, dtype=float) * 2 + 1),
    ("valid", np.array([True, True, False, True])),
    ("source_id", "0" * 64),
    ("coordinate_role", "source"),
    ("box_provenance", "trajectory"),
    ("fit_reference_id", "0" * 64),
    ("bound_scientific_id", "0" * 64),
    ("grouping_id", "0" * 64),
    ("topology_id", "0" * 64),
])
def test_flush_cannot_substitute_grid_or_binding(tmp_path, monkeypatch, field, value):
    flush = AlignedRmsd.flush

    def incompatible(self, grid):
        batch, = flush(self, grid)
        if field in {"bound_scientific_id", "grouping_id", "topology_id"}:
            return (replace(batch, binding=replace(batch.binding, **{field: value})),)
        return (replace(batch, grid=replace(grid, **{field: value})),)

    monkeypatch.setattr(AlignedRmsd, "flush", incompatible)
    with pytest.raises(ValueError, match="expected chunk|bound measurement identity"):
        run(tmp_path)
    checkpoint = json.loads((tmp_path / "stream/checkpoint.json").read_text())
    assert checkpoint["next_part"] == 0 and not (tmp_path / "stream/parts").exists()


def test_committed_part_with_valid_receipt_but_wrong_source_indices_is_refused(tmp_path):
    with pytest.raises(RuntimeError):
        run(tmp_path, fail_on_flush=1)
    root = tmp_path / "stream/parts/rmsd/backbone/part-000000"
    manifest = load_evidence_manifest(root)
    batches = iter_evidence(manifest, root, replica=REPLICA, key=RMSD.key, window=manifest.window,
                            groups=(("backbone",),), roles=("aligned_rmsd",), budget_bytes=4 << 20)
    alternate = write_evidence(root.with_name("alternate"),
                               (replace(b, grid=replace(b.grid, source_indices=b.grid.source_indices + 1))
                                for b in batches), RMSD, encoding=ENCODING)
    shutil.rmtree(root)
    root.with_name("alternate").rename(root)
    path = tmp_path / "stream/checkpoint.json"
    checkpoint = json.loads(path.read_text())
    checkpoint["parts"]["rmsd/backbone"][0] = alternate.physical_id
    path.write_text(json.dumps(checkpoint))
    before = digest(tmp_path)
    with pytest.raises(ValueError, match="source indices differ"):
        run(tmp_path)
    assert digest(tmp_path) == before


def test_competing_writer_and_stale_plan_are_refused(tmp_path):
    plan = plan_for(tmp_path)
    opened = []

    def first_reader():
        with pytest.raises(ValueError, match="Another writer"):
            run(tmp_path, opened=opened)
        assert not opened and not (tmp_path / "stream").exists()
        return opener(opened)()

    run_replica(plan, observers_for(plan, []), first_reader, tmp_path, chunk_frames=CHUNK, encoding=ENCODING)
    before = digest(tmp_path)
    with pytest.raises(ValueError, match="changed since planning"):
        run_replica(plan, observers_for(plan, []), opener(opened), tmp_path, chunk_frames=CHUNK, encoding=ENCODING)
    assert opened == [True] and digest(tmp_path) == before


def test_independent_replica_topology_files_atom_counts_order_and_stride(tmp_path):
    for replica_number, layout in enumerate((("CA", "CA", "CA", "CA", "N"),
                                             ("N", "O", "CA", "CA", "CA", "CA")), start=1):
        replica = (REPLICA[0], f"replica-{replica_number}")
        file = tmp_path / f"{replica[-1]}.pdb"
        file.write_text("".join(
            f"ATOM  {i:5d} {name:>4} ALA A{i:4d}    "
            f"{0.:8.3f}{0.:8.3f}{0.:8.3f}{1.:6.2f}{0.:6.2f}          {'C' if name == 'CA' else name:>2}  \n"
            for i, name in enumerate(layout, 1)) + "END\n")
        atoms = np.flatnonzero(np.array(layout) == "CA")
        reference = np.zeros((len(layout), 3))
        reference[atoms] = CA
        fit = FitReference(atoms[:3], CA[:3], reference)
        repout = tmp_path / replica[-1]
        plan = plan_replica((RMSD,), mda.Universe(file), repout, replica=replica,
                            trajectory_id=replica[-1], frames=slice(1, 9, 2), fits=fit)
        xyz = np.zeros((FRAMES, len(layout), 3), dtype=np.float32)
        xyz[:, atoms, :] = np.stack([coordinates(f)[10:] for f in range(FRAMES)])

        def reader():
            return mda.Universe(file, xyz, format=MemoryReader, dt=2.)

        result = run_replica(plan, (AlignedRmsd(plan, []),), reader, repout, chunk_frames=3, encoding=ENCODING)
        manifest = result[RMSD.key]
        rows = list(iter_evidence(manifest, evidence_root(repout, RMSD.key), replica=replica, key=RMSD.key,
                                  window=manifest.window, groups=(("backbone",),), roles=("aligned_rmsd",),
                                  budget_bytes=4 << 20))
        assert manifest.binding.topology_id == plan.table.topology_id
        assert np.concatenate([b.grid.source_indices for b in rows]).tolist() == [1, 3, 5, 7]
        np.testing.assert_allclose(np.concatenate([b.values[:, 0] for b in rows]),
                                   [0.25, 0.75, 1.25, 1.75], atol=2e-5)
        if replica_number == 1:
            first_topology = manifest.binding.topology_id
        else:
            assert first_topology != manifest.binding.topology_id


def test_same_size_reordered_topology_refused_before_pruning(tmp_path):
    with pytest.raises(RuntimeError):
        run(tmp_path, fail_on_flush=1)
    (tmp_path / "stream/parts/rmsd/backbone/part-000001").mkdir()
    before = digest(tmp_path)
    plan, opened = plan_for(tmp_path), []

    def wrong_order():
        universe = opener(opened)()
        indices = np.arange(universe.atoms.n_atoms)
        indices[[0, 1]] = indices[[1, 0]]
        universe.atoms.names = universe.atoms.names[indices]
        return universe

    with pytest.raises(ValueError, match="planned topology identity or atom order"):
        run_replica(plan, observers_for(plan, []), wrong_order, tmp_path, chunk_frames=CHUNK, encoding=ENCODING)
    assert opened == [True] and digest(tmp_path) == before


@pytest.mark.recovery
@pytest.mark.parametrize("change", ["group", "dtype"])
def test_incompatible_chunk_schema_preserves_checkpoint_and_recovers(tmp_path, monkeypatch, reference, change):
    with pytest.raises(RuntimeError, match="injected flush failure"):
        run(tmp_path, fail_on_flush=1)
    stream = tmp_path / "stream"
    checkpoint = (stream / "checkpoint.json").read_bytes()
    committed = digest(stream / "parts/rmsd/backbone/part-000000")
    flush = AlignedRmsd.flush

    def changed_schema(self, grid):
        batch, = flush(self, grid)
        return (replace(batch, groups=(("different",),)) if change == "group"
                else replace(batch, values=batch.values.astype(np.float32)),)

    with monkeypatch.context() as patch:
        patch.setattr(AlignedRmsd, "flush", changed_schema)
        with pytest.raises(ValueError, match="Inconsistent role/group schema"):
            run(tmp_path)
    assert (stream / "checkpoint.json").read_bytes() == checkpoint
    assert digest(stream / "parts/rmsd/backbone/part-000000") == committed
    assert not (tmp_path / "evidence").exists()

    log = []
    manifests = run(tmp_path, log=log)
    assert [entry[1] for entry in log if entry[0] == "fitted"] == list(range(CHUNK, FRAMES))
    assert manifests == reference[1]
    assert not stream.exists()


@pytest.mark.recovery
@pytest.mark.parametrize(("change", "reason"), [
    ("dtype", "Inconsistent role/group schema"),
    ("time", "Inconsistent committed frame coverage"),
])
def test_individually_valid_part_must_match_its_checkpoint_siblings(tmp_path, change, reason):
    with pytest.raises(RuntimeError, match="injected flush failure"):
        run(tmp_path, fail_on_flush=2)
    root = streaming._part_root(tmp_path, RMSD.key, 1)
    manifest = load_evidence_manifest(root)
    batch, = iter_evidence(manifest, root, replica=REPLICA, key=RMSD.key, window=manifest.window,
                           groups=(("backbone",),), roles=("aligned_rmsd",), budget_bytes=4 << 20)
    if change == "dtype":
        batch = replace(batch, values=batch.values.astype(np.float32))
    else:
        batch = replace(batch, grid=replace(batch.grid, time_ps=batch.grid.time_ps + 0.5))
    alternate = root.with_name("alternate")
    receipt = write_evidence(alternate, (batch,), RMSD, encoding=ENCODING)
    shutil.rmtree(root)
    alternate.rename(root)
    path = tmp_path / "stream/checkpoint.json"
    checkpoint = json.loads(path.read_bytes())
    checkpoint["parts"][streaming._label(RMSD.key)][1] = receipt.physical_id
    path.write_text(json.dumps(checkpoint))

    before, opened = digest(tmp_path), []
    with pytest.raises(ValueError, match=reason):
        run(tmp_path, opened=opened)
    assert digest(tmp_path) == before and not opened


@pytest.mark.parametrize("change,reason", [
    ("source", "source indices differ"),
    ("ordinal", "ordinal coverage"),
    ("past_stop", "ordinal coverage"),
    ("sibling_time", "coverage differs between replica measurements"),
])
def test_published_evidence_must_match_available_frame_coverage(tmp_path, change, reason):
    selection = slice(1, None, 2)
    plan = plan_for(tmp_path, frames=selection)
    result = run_replica(plan, observers_for(plan, []), opener([]), tmp_path,
                         chunk_frames=CHUNK, encoding=ENCODING)
    # First prove the exact non-unit selection admits both original siblings.
    assert plan_for(tmp_path, frames=selection).ready == {APL.key, RMSD.key}
    if change == "past_stop":
        shutil.rmtree(evidence_root(tmp_path, APL.key))
        selection = slice(1, 7, 2)
        narrower = plan_replica((RMSD,), topology(), tmp_path / "empty", replica=REPLICA,
                                trajectory_id=TRAJECTORY, frames=selection, fits=FIT)
    root = evidence_root(tmp_path, RMSD.key)
    manifest = result[RMSD.key]
    batches = iter_evidence(manifest, root, replica=REPLICA, key=RMSD.key, window=manifest.window,
                            groups=(("backbone",),), roles=("aligned_rmsd",), budget_bytes=4 << 20)

    def changed_grid(grid):
        if change == "source":
            return replace(grid, source_indices=grid.source_indices + 1)
        if change == "ordinal":
            return replace(grid, ordinals=grid.ordinals + 1)
        if change == "past_stop":
            return replace(grid, source_id=narrower.source_id)
        return replace(grid, time_ps=grid.time_ps + 0.25)

    alternate = root.with_name("alternate")
    write_evidence(alternate, (replace(b, grid=changed_grid(b.grid)) for b in batches),
                   RMSD, encoding=ENCODING)
    shutil.rmtree(root)
    alternate.rename(root)
    before = digest(tmp_path)
    with pytest.raises(ValueError, match=reason):
        plan_for(tmp_path, frames=selection)
    assert digest(tmp_path) == before


def test_replay_and_publication_resume_refuse_different_ready_grid(tmp_path, reference):
    shutil.copytree(reference[0], tmp_path, dirs_exist_ok=True)
    shutil.rmtree(evidence_root(tmp_path, RMSD.key))
    sibling = digest(evidence_root(tmp_path, APL.key))
    plan = plan_for(tmp_path)

    def shifted_clock():
        universe = opener([])()
        universe.trajectory.ts.dt = 3.0
        return universe

    with pytest.raises(ValueError, match="admitted ready sibling"):
        run_replica(plan, observers_for(plan, []), shifted_clock, tmp_path,
                    chunk_frames=CHUNK, encoding=ENCODING)
    checkpoint = tmp_path / "stream/checkpoint.json"
    assert json.loads(checkpoint.read_bytes())["next_part"] == 3
    staged = digest(tmp_path / "stream")
    opened = []
    with pytest.raises(ValueError, match="admitted ready sibling"):
        run(tmp_path, opened=opened)
    assert not opened
    assert digest(tmp_path / "stream") == staged
    assert digest(evidence_root(tmp_path, APL.key)) == sibling
    assert not evidence_root(tmp_path, RMSD.key).exists()


@pytest.mark.recovery
def test_a_filesystem_without_locks_is_refused_before_anything_is_written(tmp_path, monkeypatch):
    import errno

    def unsupported(fd, operation):
        raise OSError(errno.ENOSYS, "Function not implemented")

    monkeypatch.setattr(streaming, "flock", unsupported)
    opened = []
    with pytest.raises(ValueError, match="cannot lock the replica for its single writer"):
        run(tmp_path, opened=opened)
    assert not opened and not (tmp_path / "stream").exists()
