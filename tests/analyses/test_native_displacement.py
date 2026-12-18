"""Independent references for displacement reconstructed over every native frame.

Each test builds a stored trajectory from a known continuous path, so the
expected displacement is known without any MDscope code: positions are the
path, optionally rewritten into other periodic images. The references are
direct O(n²) sums over those known paths.
"""


import MDAnalysis as mda
from MDAnalysis.coordinates.memory import MemoryReader
from MDAnalysis.lib.mdamath import triclinic_vectors
import numpy as np
import pytest

from mdscope.config.runs import measurement_requests
from mdscope.contracts.statistics import ReplicaSource
from mdscope.core.resources import Allowance
from mdscope.pipeline import streaming
from mdscope.pipeline.observers import build_observers, evidence_root, plan_replica
from mdscope.statistics.displacement import infer_displacement
from tests.system_definitions import census_definition
from analysis_runs import nested

REPLICA = ("one", "r1")
L = 20.


def topology(count):
    """``count`` lipids, each a P anchor bonded to one C; the first half are the lower leaflet."""
    u = mda.Universe.empty(2 * count, n_residues=count, atom_resindex=np.tile(np.arange(count), 2), trajectory=True)
    u.add_TopologyAttr("names", ["P"] * count + ["C"] * count)
    u.add_TopologyAttr("resnames", ["LIP"] * count)
    u.add_TopologyAttr("bonds", [(i, i + count) for i in range(count)])
    return u


def universe(anchors, boxes, *, dt=1., times=None):
    """A trajectory from anchor positions [frame, lipid, 3]; each tail sits 1 Å below its anchor.

    ``times`` replaces the stored time of every frame as the reader decodes it.
    """
    frames, count, _ = anchors.shape
    xyz = np.concatenate([anchors, anchors - (0., 0., 1.)], axis=1).astype(np.float32)
    boxes = np.asarray(boxes, dtype=float)
    if boxes.ndim == 1:
        boxes = np.repeat(boxes[None], frames, axis=0)
    u = topology(count).load_new(xyz, format=MemoryReader, dimensions=boxes, dt=dt)
    if times is not None:
        original = u.trajectory._read_frame

        def read(frame):
            ts = original(frame)
            ts.time = float(times[frame])
            return ts

        u.trajectory._read_frame = read
    return u


def decoded(manifest, root, req):
    """Every saved value and state of a published displacement generation, in group order."""
    from mdscope.core.evidence_io import iter_evidence

    batches = iter_evidence(manifest, root, replica=manifest.replica, key=req.key, window=manifest.window,
                            groups=tuple(dict.fromkeys(s.group for s in manifest.streams)),
                            roles=("displacement_source",), budget_bytes=8 << 20)
    rows = {}
    for batch in batches:
        values, state = rows.setdefault(batch.groups, ([], []))
        values.append(np.asarray(batch.values.data))
        state.append(np.asarray(batch.state))
    return {group: (np.concatenate(v), np.concatenate(st)) for group, (v, st) in rows.items()}


def request(estimator, **options):
    if estimator == "diffusion_coefficient":
        options.setdefault("fit_window_ps", [1, 4])
    return measurement_requests({"analyses": nested("displacement", {
        "motion": {"estimator": estimator, "anchors": "name P", "grouping": "leaflet", **options},
    })})[0]


def measure(req, opener, count, root, *, frames=slice(None), chunk=2, allowance=None):
    """Execute one replica and return its saved source for inference."""
    half = count // 2
    planned = plan_replica((req,), topology(count), root, replica=REPLICA, trajectory_id="native", frames=frames,
                           species_anchors={"LIP": np.arange(count)},
                           leaflet_cohort={"axis": "z", "lower": list(range(half)),
                                           "upper": list(range(half, count))})
    manifests = streaming.run_replica(planned, build_observers(planned, allowance), opener, root,
                                      chunk_frames=chunk, encoding="npy", allowance=allowance)
    source = ReplicaSource(evidence_root(root, req.key), planned.bindings[req.key],
                           census_definition((("LIP", count),)))
    return {REPLICA: source}, manifests.get(req.key)


def curve(req, sources, group=("lower",)):
    rows = [r for r in infer_displacement(req, sources) if r.group == group and r.record_kind == "replica"]
    return np.array([r.metric_coordinate[0] for r in rows]), np.array([np.nan if r.value is None else r.value
                                                                        for r in rows])


def single_reference(paths, lateral=(0, 1)):
    """Mean squared lateral displacement from the first sample."""
    d = paths[:, :, lateral] - paths[:1, :, lateral]
    return np.mean(np.sum(d * d, axis=-1), axis=1)


def multi_reference(paths, lateral=(0, 1)):
    """Direct average over every origin and particle at each lag."""
    p = paths[:, :, lateral]
    return np.array([0.] + [np.mean(np.sum((p[lag:] - p[:-lag]) ** 2, axis=-1)) for lag in range(1, len(p))])


def sampled_frame_reconstruction(stored, boxes, stride):
    """The superseded estimator: minimum-image increments between retained (subsampled) frames only."""
    w = stored[::stride, :, :2] % boxes[::stride, None, :2]
    delta = np.diff(w, axis=0)
    delta -= np.rint(delta / boxes[stride::stride, None, :2]) * boxes[stride::stride, None, :2]
    return np.concatenate([np.zeros((1, *w.shape[1:])), np.cumsum(delta, axis=0)])


def wrapped(paths, box_lengths):
    out = paths.copy()
    out[..., :2] %= np.asarray(box_lengths)[..., None, :2]
    return out


def crossing_paths():
    """Four lipids: one boundary crossing, several crossings per retained interval, a reversal, and rest."""
    n = 25
    t = np.arange(n, dtype=float)
    paths = np.zeros((n, 4, 3))
    paths[:, :, 2] = [8., 8., 12., 12.]
    paths[:, 0, 0] = 17. + .5 * t                       # crosses x = 20 once, at frame 6
    paths[:, 1, 0] = 2. + 3.5 * t                       # 14 Å per retained interval: crosses repeatedly
    paths[:, 1, 1] = 5. - 2.5 * t                       # and the y face, backwards
    paths[:, 2, 0] = 10. + 9. * np.sin(np.pi * t / 4)   # goes out ±9 Å and back between retained frames
    paths[:, 3, :2] = (4., 4.)
    return paths


@pytest.mark.parametrize("stride", [1, 4])
def test_native_frames_recover_known_displacement_that_sampled_frames_alias(tmp_path, stride):
    """The key regression: at stride 4 the superseded reconstruction is wrong; native reconstruction is exact."""
    paths = crossing_paths()
    boxes = np.repeat([[L, L, L, 90., 90., 90.]], len(paths), axis=0)
    stored = wrapped(paths, boxes[:, :3])
    sources, _ = measure(request("single_origin_msd"), lambda: universe(stored, boxes), 4, tmp_path,
                         frames=slice(0, None, stride))
    retained = paths[::stride]
    for group, members in ((("lower",), [0, 1]), (("upper",), [2, 3])):
        times, values = curve(request("single_origin_msd"), sources, group)
        np.testing.assert_array_equal(times, np.arange(0, len(paths), stride))
        np.testing.assert_allclose(values, single_reference(retained[:, members]), atol=1e-4)
    if stride > 1:
        old = sampled_frame_reconstruction(stored, boxes[:, :3], stride)
        old_msd = np.mean(np.sum((old[:, :2] - old[:1, :2]) ** 2, axis=-1), axis=1)
        known = single_reference(retained[:, :2])
        assert np.max(np.abs(old_msd - known)) > 100.  # the superseded estimator misses whole periodic images


def test_multi_origin_msd_matches_the_direct_reference_over_native_frames(tmp_path):
    paths = crossing_paths()
    boxes = [L, L, L, 90., 90., 90.]
    stored = wrapped(paths, np.repeat([boxes], len(paths), axis=0)[:, :3])
    req = request("multi_origin_msd")
    sources, _ = measure(req, lambda: universe(stored, boxes), 4, tmp_path, frames=slice(0, None, 3), chunk=3)
    times, values = curve(req, sources)
    np.testing.assert_array_equal(times, 3. * np.arange(len(times)))
    np.testing.assert_allclose(values, multi_reference(paths[::3, :2]), atol=1e-4)


@pytest.mark.parametrize("representation", ["wrapped", "unwrapped", "random_images", "far"])
def test_equivalent_periodic_images_give_identical_evidence(tmp_path, representation):
    """Wrapped, continuous, per-frame lattice-translated and far-unwrapped storage of one path are one measurement."""
    paths = crossing_paths()
    boxes = np.repeat([[L, L, L, 90., 90., 90.]], len(paths), axis=0)
    rng = np.random.default_rng(5)
    stored = {"wrapped": wrapped(paths, boxes[:, :3]), "unwrapped": paths,
              "random_images": paths + L * rng.integers(-3, 4, (*paths.shape[:2], 3)),
              "far": paths + L * np.array([400., -300., 0.])}[representation]
    req = request("multi_origin_msd")
    sources, _ = measure(req, lambda: universe(stored, boxes), 4, tmp_path, frames=slice(0, None, 4))
    _, values = curve(req, sources)
    # float32 storage of coordinates 8000 Å from the origin carries about 1e-3 Å of rounding.
    np.testing.assert_allclose(values, multi_reference(paths[::4, :2]), atol=.05 if representation == "far" else 1e-4)


def test_skew_cell_crossings_follow_the_cell_vectors(tmp_path):
    """A hexagonal cell (γ = 60°): a path crossing the oblique face repeatedly between retained frames."""
    dims = np.array([L, L, 30., 90., 90., 60.])
    cell = triclinic_vectors(dims).astype(float)
    n = 21
    t = np.arange(n, dtype=float)
    paths = np.zeros((n, 2, 3))
    paths[:, 0, :2] = np.c_[3. + 2.6 * t, 1. + 1.9 * t]
    paths[:, 1, :2] = np.c_[10. - 1.7 * t, 6. + 2.2 * t]
    paths[:, :, 2] = [8., 20.]
    fractions = paths @ np.linalg.inv(cell)
    stored = (fractions - np.floor(fractions)) @ cell     # every frame in the primary cell
    req = request("single_origin_msd")
    sources, _ = measure(req, lambda: universe(stored, dims), 2, tmp_path, frames=slice(0, None, 5))
    for group, member in ((("lower",), 0), (("upper",), 1)):
        _, values = curve(req, sources, group)
        np.testing.assert_allclose(values, single_reference(paths[::5, [member]]), atol=1e-4)


def npt_trajectory(seed=3, n=4000, count=64, sigma=.4, scale=.01):
    """Stored positions as an NPT engine writes them: barostat scaling of wrapped positions, a Brownian step,
    then rewrapping into the new cell. Returns the stored positions, the box lengths and the free steps."""
    rng = np.random.default_rng(seed)
    lengths = L * (1 + scale * np.sin(np.arange(n) / 7.) + scale * rng.normal(0, .5, n))
    stored = np.zeros((n, count, 3))
    stored[0, :, :2] = rng.uniform(0, lengths[0], (count, 2))
    stored[:, :, 2] = np.where(np.arange(count) < count // 2, 8., 12.)
    free = rng.normal(0, sigma, (n, count, 2))
    for i in range(1, n):
        moved = stored[i - 1, :, :2] * (lengths[i] / lengths[i - 1]) + free[i]
        stored[i, :, :2] = moved % lengths[i]
    return stored, lengths, free


def test_fluctuating_npt_cell_uses_destination_cell_steps_and_avoids_lattice_image_inflation(tmp_path):
    """Under a fluctuating cell, each step is the free step plus the barostat's bounded affine shift.

    The lattice-image ("heuristic") unwrapping adds n·ΔL for a molecule n images away, which grows with
    every crossing; the destination-cell displacement convention does not.
    """
    stored, lengths, free = npt_trajectory()
    n, count = stored.shape[:2]
    boxes = np.c_[np.repeat(lengths[:, None], 2, axis=1), np.full(n, 30.), np.full((n, 3), 90.)]
    # The convention, from the generating process alone: free step + affine shift of the previous position.
    affine = stored[:-1, :, :2] * (lengths[1:, None, None] / lengths[:-1, None, None] - 1)
    expected = np.concatenate([np.zeros((1, count, 2)), np.cumsum(free[1:] + affine, axis=0)])
    req = request("single_origin_msd")
    sources, _ = measure(req, lambda: universe(stored, boxes), count, tmp_path, frames=slice(0, None, 50),
                         chunk=16)
    _, values = curve(req, sources)
    reference = np.mean(np.sum((expected[::50, :count // 2] - expected[:1, :count // 2]) ** 2, axis=-1), axis=1)
    # float32 storage: rounding of each stored coordinate, accumulated over 4000 steps.
    np.testing.assert_allclose(values, reference, rtol=2e-4, atol=1e-2)
    # The lattice-image scheme keeps image counts and multiplies them by the current box.
    images = np.zeros((count, 2))
    lattice = np.zeros((n, count, 2))
    lattice[0] = stored[0, :, :2]
    for i in range(1, n):
        jump = stored[i, :, :2] - stored[i - 1, :, :2]
        images -= np.rint(jump / lengths[i])
        lattice[i] = stored[i, :, :2] + images * lengths[i]
    lattice_msd = np.mean(np.sum((lattice[-1, :count // 2] - lattice[0, :count // 2]) ** 2, axis=-1))
    free_msd = np.mean(np.sum(np.sum(free[1:, :count // 2], axis=0) ** 2, axis=-1))
    assert abs(values[-1] - free_msd) < abs(lattice_msd - free_msd)


def test_diffusion_coefficient_is_recovered_from_a_controlled_random_walk(tmp_path):
    """Lateral Brownian motion with D = 0.5 nm²/ns (σ² = 2·D·Δt per lateral axis, Δt = 10 ps)."""
    rng = np.random.default_rng(11)
    n, count, dt, coefficient = 801, 200, 10., .5
    sigma = np.sqrt(2 * coefficient * .1 * dt)          # Å per step: 1 nm²/ns is 0.1 Å²/ps
    paths = np.zeros((n, count, 3))
    paths[:, :, 2] = np.where(np.arange(count) < count // 2, 8., 12.)
    paths[1:, :, :2] = np.cumsum(rng.normal(0, sigma, (n - 1, count, 2)), axis=0)
    paths[:, :, :2] += rng.uniform(0, 30., (count, 2))
    boxes = [30., 30., 30., 90., 90., 90.]
    stored = wrapped(paths, np.repeat([boxes], n, axis=0)[:, :3])
    req = request("diffusion_coefficient", fit_window_ps=[100, 1000])
    sources, _ = measure(req, lambda: universe(stored, boxes, dt=dt), count, tmp_path, frames=slice(0, None, 5),
                         chunk=40)
    rows = [r for r in infer_displacement(req, sources) if r.record_kind == "replica"]
    assert len(rows) == 2
    for row in rows:
        assert row.diffusion_fit.status == "fit"
        assert row.value == pytest.approx(coefficient, rel=.15)


def drifting_membrane(n=41, count=40, drift=(1.5, -.8), seed=2):
    rng = np.random.default_rng(seed)
    paths = np.zeros((n, count, 3))
    paths[:, :, 2] = np.where(np.arange(count) < count // 2, 8., 12.)
    paths[1:, :, :2] = np.cumsum(rng.normal(0, .5, (n - 1, count, 2)), axis=0)
    paths[:, :, :2] += np.arange(n)[:, None, None] * np.asarray(drift) + rng.uniform(0, L, (count, 2))
    return paths


@pytest.mark.parametrize("frame", ["laboratory", "membrane"])
def test_membrane_reference_frame_removes_only_the_collective_lipid_translation(tmp_path, frame):
    """A whole-membrane drift adds v²t² in the laboratory frame; the membrane frame removes the equal-weight
    mean displacement of every bound lipid marker (both leaflets), and nothing else."""
    paths = drifting_membrane()
    boxes = [L, L, 30., 90., 90., 90.]
    stored = wrapped(paths, np.repeat([boxes], len(paths), axis=0)[:, :3])
    req = request("multi_origin_msd", reference_frame=frame)
    sources, _ = measure(req, lambda: universe(stored, boxes), paths.shape[1], tmp_path, frames=slice(0, None, 2))
    expected = paths[::2].copy()
    if frame == "membrane":
        expected[:, :, :2] -= (expected[:, :, :2] - expected[:1, :, :2]).mean(axis=1, keepdims=True)
    for group, members in ((("lower",), slice(0, 20)), (("upper",), slice(20, 40))):
        _, values = curve(req, sources, group)
        np.testing.assert_allclose(values, multi_reference(expected[:, members]), atol=1e-4)


def test_reference_frame_is_part_of_measurement_identity_and_binding():
    laboratory, membrane = (request("multi_origin_msd", reference_frame=f) for f in ("laboratory", "membrane"))
    assert request("multi_origin_msd") == laboratory
    assert laboratory.key.scientific_id != membrane.key.scientific_id
    assert dict(membrane.criterion_values)["reference_frame"] == '"membrane"'
    with pytest.raises(ValueError, match="reference_frame"):
        request("multi_origin_msd", reference_frame="protein")


@pytest.mark.recovery
@pytest.mark.parametrize("chunk", [1, 2, 3, 7])
def test_interruption_chunking_and_flushing_never_change_reconstructed_evidence(tmp_path, monkeypatch, chunk):
    """Every chunk is seeded from its previous sampled frame: chunking, staging and resuming are invisible."""
    paths = crossing_paths()
    boxes = [L, L, L, 90., 90., 90.]
    stored = wrapped(paths, np.repeat([boxes], len(paths), axis=0)[:, :3])
    req = request("multi_origin_msd")

    def opener():
        return universe(stored, boxes)

    _, whole = measure(req, opener, 4, tmp_path / "whole", frames=slice(0, None, 3), chunk=9)
    root = tmp_path / "resumed"
    atomic = streaming.atomic_json

    def interrupt(path, data):
        atomic(path, data)
        if data.get("next_part") == 2:
            raise RuntimeError("interrupted")

    with monkeypatch.context() as patch:
        patch.setattr(streaming, "atomic_json", interrupt)
        with pytest.raises(RuntimeError, match="interrupted"):
            measure(req, opener, 4, root, frames=slice(0, None, 3), chunk=chunk)
    _, resumed = measure(req, opener, 4, root, frames=slice(0, None, 3), chunk=chunk)
    _, uninterrupted = measure(req, opener, 4, tmp_path / "uninterrupted", frames=slice(0, None, 3), chunk=chunk)
    assert (resumed.scientific_id, resumed.physical_id) == (uninterrupted.scientific_id, uninterrupted.physical_id)
    # Another chunk size stores other parts, never other values.
    expected = decoded(whole, evidence_root(tmp_path / "whole", req.key), req)
    actual = decoded(resumed, evidence_root(root, req.key), req)
    assert expected.keys() == actual.keys()
    for group, (values, state) in expected.items():
        np.testing.assert_array_equal(actual[group][0], values)
        np.testing.assert_array_equal(actual[group][1], state)
    # A small allowance stages the rows within each chunk; the published evidence is unchanged.
    probe = Allowance(1 << 30)
    planned = plan_replica((req,), topology(4), tmp_path / "probe", replica=REPLICA, trajectory_id="native",
                           frames=slice(0, None, 3), species_anchors={"LIP": np.arange(4)},
                           leaflet_cohort={"axis": "z", "lower": [0, 1], "upper": [2, 3]})
    frame_bytes, = (o.frame_bytes for o in build_observers(planned, probe))
    tight = Allowance(2 * frame_bytes + probe.reserved + probe.needed + 1)
    _, staged = measure(req, opener, 4, tmp_path / "staged", frames=slice(0, None, 3), chunk=9, allowance=tight)
    assert (staged.scientific_id, staged.physical_id) == (whole.scientific_id, whole.physical_id)


class CountingReader:
    """Counts the frames a trajectory reader decodes."""

    def __init__(self, universe):
        self.universe, self.frames = universe, []
        original = universe.trajectory._read_frame

        def read(frame):
            self.frames.append(frame)
            return original(frame)

        universe.trajectory._read_frame = read


def test_native_frames_are_read_only_for_displacement_and_reach_no_other_observer(tmp_path):
    """Structural measurements alone read sampled frames; displacement adds the frames between them, which
    reach only the displacement observer."""
    paths = crossing_paths()
    boxes = [L, L, L, 90., 90., 90.]
    stored = wrapped(paths, np.repeat([boxes], len(paths), axis=0)[:, :3])
    thickness = measurement_requests({"analyses": {"membrane": {"thickness": {"t": {"anchors": "name P"}}}}})[0]
    seen = {}

    for name, reqs in (("structure", (thickness,)), ("both", (thickness, request("multi_origin_msd")))):
        reader = CountingReader(universe(stored, boxes))
        reader.frames.clear()
        planned = plan_replica(reqs, topology(4), tmp_path / name, replica=REPLICA, trajectory_id="native",
                               frames=slice(0, None, 4), species_anchors={"LIP": np.arange(4)},
                               leaflet_cohort={"axis": "z", "lower": [0, 1], "upper": [2, 3]})
        observers = build_observers(planned)
        structural = next(o for o in observers if thickness.key in o.keys)
        calls = []
        update = structural.update
        structural.update = lambda frame, update=update: calls.append(frame.source_index) or update(frame)
        streaming.run_replica(planned, observers, lambda reader=reader: reader.universe, tmp_path / name,
                              chunk_frames=3, encoding="npy")
        seen[name] = sorted(set(reader.frames)), calls
    sampled = list(range(0, 25, 4))
    assert seen["structure"] == (sampled, sampled)
    assert seen["both"][0] == list(range(25))
    assert seen["both"][1] == sampled


def test_stored_frames_out_of_time_order_are_refused(tmp_path):
    paths = crossing_paths()[:9]
    boxes = [L, L, L, 90., 90., 90.]
    times = np.arange(9.)
    times[5] = 3.5                                      # an unsampled native frame goes back in time
    with pytest.raises(ValueError, match="native frames in increasing time"):
        measure(request("multi_origin_msd"), lambda: universe(paths, boxes, times=times), 4, tmp_path,
                frames=slice(0, None, 4))


def test_irregular_native_intervals_between_regular_samples_are_followed(tmp_path):
    """Native frames need not be evenly spaced; only the sampled frames define the lag grid."""
    paths = crossing_paths()[:17]
    boxes = [L, L, L, 90., 90., 90.]
    times = np.arange(17.)
    times[1:4] = [.5, 1.7, 3.9]                         # irregular inside the first interval of 4 ps
    req = request("multi_origin_msd")
    sources, _ = measure(req, lambda: universe(wrapped(paths, np.repeat([boxes], 17, axis=0)[:, :3]), boxes,
                                               times=times), 4, tmp_path, frames=slice(0, None, 4))
    lags, values = curve(req, sources)
    np.testing.assert_array_equal(lags, [0., 4., 8., 12., 16.])
    np.testing.assert_allclose(values, multi_reference(paths[::4, :2]), atol=1e-4)


@pytest.mark.parametrize("damage", ["position", "cell", "jump"])
def test_unreconstructable_native_step_starts_a_new_block(tmp_path, damage):
    """A native frame without finite coordinates or a cell, or a step of half a cell, breaks continuity there."""
    paths = crossing_paths()[:13, :, :]
    stored = wrapped(paths, np.full((13, 3), L))
    boxes = np.repeat([[L, L, L, 90., 90., 90.]], 13, axis=0)
    if damage == "position":
        stored[5, 0, 0] = np.nan
    elif damage == "cell":
        boxes[5, :3] = 0
    else:
        stored[5:, 3, 0] += 10.                         # one lipid jumps exactly half a cell
    req = request("multi_origin_msd")
    sources, _ = measure(req, lambda: universe(stored, boxes), 4, tmp_path, frames=slice(0, None, 4))
    rows = [r for r in infer_displacement(req, sources) if r.group == ("lower",) and r.record_kind == "replica"]
    # Samples 0, 4, 8, 12: the interval 4 → 8 holds frame 5, so blocks are [0, 4] and [8, 12]: two origins
    # of each block at lag 0, one at lag 4 ps (undamaged: 4, 3, 2, 1).
    assert [r.eligible_count for r in rows] == [4, 2, 0, 0]
