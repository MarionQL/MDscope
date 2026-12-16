"""Independent synthetic references for fixed-cohort periodic displacement."""

from dataclasses import replace
from types import SimpleNamespace

import MDAnalysis as mda
from MDAnalysis.coordinates.memory import MemoryReader
import numpy as np
import pytest

from mdscope.analyses.displacement import fit_diffusion, multi_origin_msd
from mdscope.config.runs import measurement_requests
from mdscope.contracts.outputs import ObservationState
from mdscope.contracts.statistics import InferencePolicy, ReplicaSource
from mdscope.core import evidence_io
from mdscope.core.resources import Allowance, MemoryLimitError
from mdscope.pipeline import streaming
from mdscope.pipeline.observers import build_observers, evidence_root, plan_replica
from mdscope.statistics.displacement import infer_displacement
from mdscope.statistics.manifest import write_statistics
from mdscope.reporting.saved_products import iter_statistical_records, read_statistics_inventory
from tests.system_definitions import census_definition
from tests.core.test_evidence_bounds import _forge, _resign_manifest
from analysis_runs import nested

REPLICA = ("one", "r1")
SPECIES = {"alpha": [0, 1], "beta": [2, 3], "absent": []}
COHORT = {"axis": "z", "lower": [0, 2], "upper": [1, 3]}
BOX = [20, 20, 20, 90, 90, 90]


def topology():
    u = mda.Universe.empty(8, n_residues=4, atom_resindex=[0, 1, 2, 3, 0, 1, 2, 3], trajectory=True)
    u.add_TopologyAttr("names", ["P"] * 4 + ["C"] * 4)
    u.add_TopologyAttr("bonds", [(0, 4), (1, 5), (2, 6), (3, 7)])
    return u


def trajectory(speed=1., *, n=8, dt=1., damage=None):
    # Starts just before the periodic face. The z coordinates swap sides
    # halfway through the trace without changing the original cohorts.
    i = np.arange(n)[:, None]
    positions = np.zeros((n, 8, 3), dtype=np.float32)
    positions[:, :, 0] = (19 + i * speed * np.tile([1, 2, 0, 1], 2)) % 20
    positions[:, :, 2] = np.where(i < 4, [5, 15, 5, 15] * 2, [15, 5, 15, 5] * 2)
    boxes = np.repeat([BOX], n, axis=0)
    if damage == "position":
        positions[3, 0, 0] = np.nan
    elif damage == "cell":
        boxes[3, 3] = 80
    u = topology().load_new(positions, format=MemoryReader, dimensions=boxes, dt=dt)
    if damage == "topology":
        u.atoms.names = ["C"] * 4 + ["P"] * 4
    return u


def request(estimator, *, name="motion", **options):
    if estimator == "diffusion_coefficient":
        options.setdefault("fit_window_ps", [1, 4])
    return measurement_requests({"analyses": nested("displacement", {
        name: {"estimator": estimator, "anchors": "name P", "grouping": "molecular_type", **options},
    })})[0]


def plan(reqs, root, *, replica=REPLICA, source=None, frames=slice(None)):
    return plan_replica(reqs, topology(), root, replica=replica, trajectory_id="primary", frames=frames,
                        species_anchors={k: np.asarray(v, dtype=np.int64) for k, v in SPECIES.items()},
                        leaflet_cohort=COHORT, msd_trajectory_id=source)


def run(reqs, root, *, replica=REPLICA, opener=trajectory, alternate=None, chunk=2, encoding="npy",
        allowance=None):
    planned = plan(reqs, root, replica=replica, source="alternate" if alternate else None)
    manifests = streaming.run_replica(planned, build_observers(planned, allowance), opener, root,
                                     chunk_frames=chunk, encoding=encoding, open_msd_trajectory=alternate,
                                     allowance=allowance)
    return planned, manifests


def source(root, req, binding, system):
    return ReplicaSource(evidence_root(root, req.key), binding, census_definition((("alpha", 2), ("beta", 2))))


def saved(root, req, planned):
    return {planned.replica: source(root, req, planned.bindings[req.key], planned.replica[0])}


def points(records, group, kind="replica"):
    return [r for r in records if r.group == group and r.record_kind == kind]


def test_periodic_history_and_multi_origin_follow_fixed_population(tmp_path):
    single, multi = (request(name, name=name) for name in ("single_origin_msd", "multi_origin_msd"))
    planned, _ = run((single, multi), tmp_path)
    for req in (single, multi):
        rows = list(infer_displacement(req, saved(tmp_path, req, planned)))
        for group, speed in ((("alpha", "lower"), 1), (("alpha", "upper"), 2), (("beta", "lower"), 0)):
            matched = points(rows, group)
            np.testing.assert_array_equal([r.metric_coordinate[0] for r in matched], np.arange(8.))
            np.testing.assert_allclose([r.value for r in matched], (speed * np.arange(8.)) ** 2, atol=1e-10)
            assert [r.eligible_count for r in matched] == (list(range(8, 0, -1)) if req is multi else [1] * 8)
            assert all(r.confidence_interval is None and r.uncertainty_status == "unsupported" for r in matched)
        assert all(r.observation_status == ObservationState.ABSENT_POPULATION
                   for r in points(rows, ("absent", "upper")))
        if req is single:
            assert {r.record_kind for r in rows} == {"replica"}


def test_fft_matches_independent_direct_oracle():
    rng = np.random.default_rng(7)
    xyz = rng.normal(size=(31, 5, 3)).cumsum(axis=0)
    lags, actual = multi_origin_msd(xyz, normal_axis=1, particle_batch=2)
    expected = [0.] + [np.mean(np.sum((xyz[lag:, :, [0, 2]] - xyz[:-lag, :, [0, 2]]) ** 2, axis=-1))
                       for lag in range(1, len(xyz))]
    np.testing.assert_array_equal(lags, np.arange(len(xyz)))
    np.testing.assert_allclose(actual, expected, rtol=1e-12)


@pytest.mark.parametrize(("damage", "counts"), [
    ("position", [7, 5, 3, 1, 0, 0, 0, 0]),
    ("cell", [7, 5, 3, 1, 0, 0, 0, 0]),
])
def test_only_original_continuous_blocks_contribute(tmp_path, damage, counts):
    single, multi = (request(name, name=name) for name in ("single_origin_msd", "multi_origin_msd"))
    planned, _ = run((single, multi), tmp_path, opener=lambda: trajectory(damage=damage))
    history = points(infer_displacement(single, saved(tmp_path, single, planned)), ("alpha", "lower"))
    assert [r.value for r in history] == [0., 1., 4., *([None] * 5)]
    curve = points(infer_displacement(multi, saved(tmp_path, multi, planned)), ("alpha", "lower"))
    assert [r.eligible_count for r in curve] == counts
    for i, row in enumerate(curve):
        assert row.value == pytest.approx(i * i) if counts[i] else row.value is None
        assert row.confidence_interval is None


@pytest.mark.parametrize(("make", "reason"), [
    (lambda: trajectory(damage="topology"), "topology identity"),
    (lambda: trajectory(n=7), "different frame coverage"),
    (lambda: trajectory(dt=2), "physical sampling times"),
])
def test_alternate_source_refuses_incompatible_reader(tmp_path, make, reason):
    req = request("multi_origin_msd")
    with pytest.raises(ValueError, match=reason):
        run((req,), tmp_path, alternate=make)
    assert not evidence_root(tmp_path, req.key).exists()


def test_validated_alternate_source_identity_and_fitted_refusal(tmp_path):
    req = request("multi_origin_msd")
    planned, _ = run((req,), tmp_path, opener=lambda: trajectory(speed=0), alternate=trajectory)
    curve = points(infer_displacement(req, saved(tmp_path, req, planned)), ("alpha", "lower"))
    assert planned.bindings[req.key].displacement_source_id == "alternate"
    assert curve[-1].value == pytest.approx(49)
    with pytest.raises(ValueError, match="binding"):
        plan((req,), tmp_path)
    with pytest.raises(ValueError, match="coordinate role"):
        plan((replace(req, coordinate_role="fitted"),), tmp_path / "fitted")


def test_physical_fit_oracle_and_fit_failures():
    lag = np.arange(6.)
    counts = np.arange(6, 0, -1)
    result = fit_diffusion(lag, 4 * lag, counts, fit_window_ps=(1, 4))
    assert result.coefficient == pytest.approx(10)
    assert result.slope_A2_ps == pytest.approx(4)
    assert result.r_squared == pytest.approx(1)
    assert (result.points, result.min_origins) == (4, 2)
    fractional = lag * .1
    assert fit_diffusion(fractional, 4 * fractional, counts, fit_window_ps=(.1, .4)).coefficient == pytest.approx(10)
    assert fit_diffusion(lag, 0 * lag, counts, fit_window_ps=(1, 4)).status == "zero_motion"
    assert fit_diffusion(lag, 8 - lag, counts, fit_window_ps=(1, 4)).status == "invalid_slope"
    assert fit_diffusion(lag, 4 * lag, counts, fit_window_ps=(1, 3)).coefficient is None
    with pytest.raises(ValueError, match="fit_window_ps"):
        request("diffusion_coefficient", fit_window_ps=[4, 1])


def test_descriptive_diffusion_equal_replicas_and_saved_round_trip(tmp_path):
    req = request("diffusion_coefficient")
    sources = {}
    for system, rid, speed, size in (("one", "r1", 1, 8), ("one", "r2", 2, 9), ("two", "r1", 3, 8)):
        root, rk = tmp_path / system / rid, (system, rid)
        p, _ = run((req,), root, replica=rk, opener=lambda: trajectory(speed, n=size))
        sources.update(saved(root, req, p))
    contrast = ("one", "two")
    rows = list(infer_displacement(req, sources, contrasts=(contrast,)))
    group = ("alpha", "lower")
    estimates = {r.system: r for r in points(rows, group, "system")}
    assert estimates["one"].value == pytest.approx((12.5 + 50.) / 2)
    assert estimates["two"].value == pytest.approx(112.5)
    forward, = points(rows, group, "contrast")
    reverse, = points(infer_displacement(req, sources, contrasts=(contrast[::-1],)), group, "contrast")
    assert reverse.value == -forward.value
    assert all(r.confidence_interval is None and not r.bootstrap_draws for r in rows)
    assert all(r.diffusion_fit.status == "fit" for r in points(rows, group))
    root = tmp_path / "stats"
    write_statistics(root, rows)
    _, _, inventory = read_statistics_inventory(root, budget_bytes=8 << 20)
    assert list(iter_statistical_records(root, inventory, SimpleNamespace(record_keys=tuple(inventory)),
                                         budget_bytes=8 << 20)) == rows


@pytest.mark.parametrize("failure", ["group", "period", "population"])
def test_forged_displacement_receipt_is_refused(tmp_path, failure):
    req = request("multi_origin_msd")
    _, manifests = run((req,), tmp_path)
    m = manifests[req.key]
    root = evidence_root(tmp_path, req.key)
    role, group = "displacement_source", ("alpha", "lower")
    if failure == "group":
        forged = _resign_manifest(root, replace(m, streams=tuple(s for s in m.streams if s.group != group),
                                                parts=tuple(p for p in m.parts if p.group != group)))
        reason = "cohort groups"
    else:
        def mutate(rows):
            if failure == "period":
                rows["value"][..., 2:] *= 2
            else:
                rows["state"] = ObservationState.ABSENT_POPULATION
                rows["eligible"] = False

        forged = _forge(root, m, role, group, 0, mutate)
        reason = "cell periods" if failure == "period" else "cannot be absent"
    with pytest.raises(ValueError, match=reason):
        evidence_io.verify_evidence(forged, root)


@pytest.mark.recovery
@pytest.mark.parametrize("opener", [trajectory, lambda: changing_cell()[0]], ids=["fixed", "changing"])
def test_combined_and_missing_only_restart(tmp_path, monkeypatch, opener):
    reqs = tuple(request(est, name=est) for est in ("single_origin_msd", "multi_origin_msd", "diffusion_coefficient"))
    _, complete = run(reqs, tmp_path / "complete", opener=opener)
    root = tmp_path / "restart"
    _, standalone = run(reqs[:1], root, opener=opener)
    assert standalone[reqs[0].key] == complete[reqs[0].key]
    sibling = evidence_root(root, reqs[0].key)
    prior = {p.name: p.read_bytes() for p in sibling.iterdir()}
    atomic = streaming.atomic_json

    def interrupt(path, data):
        atomic(path, data)
        if data.get("next_part") == 2:
            raise RuntimeError("interrupted")

    with monkeypatch.context() as patch:
        patch.setattr(streaming, "atomic_json", interrupt)
        with pytest.raises(RuntimeError, match="interrupted"):
            run(reqs, root, opener=opener)
    planned, resumed = run(reqs, root, opener=opener)
    assert planned.ready == {reqs[0].key}
    assert resumed == {req.key: complete[req.key] for req in reqs[1:]}
    assert {p.name: p.read_bytes() for p in sibling.iterdir()} == prior


def test_resource_refusal_before_manifest_or_coordinate_allocation(tmp_path, monkeypatch):
    req = request("multi_origin_msd")
    planned, _ = run((req,), tmp_path)
    def prohibited(*args, **kwargs):
        pytest.fail("decoded the manifest before enforcing the byte budget")

    monkeypatch.setattr(evidence_io, "_load_manifest", prohibited)
    with pytest.raises(ValueError, match="metadata exceeds byte budget"):
        next(infer_displacement(req, saved(tmp_path, req, planned), budget_bytes=4096))
    # Recording the source rows sizes itself from the process allowance, not from budget_bytes.
    with pytest.raises(MemoryLimitError, match="displacement cohorts .*needs .*Run with more memory"):
        build_observers(plan((req,), tmp_path / "low"), Allowance(4096))


@pytest.mark.parametrize("alternate", [False, True], ids=["primary", "alternate-source"])
def test_source_rows_flushed_within_a_chunk_publish_identical_evidence(tmp_path, monkeypatch, alternate):
    staged = []
    stage = streaming._stage
    monkeypatch.setattr(streaming, "_stage", lambda *args: staged.append(args[2]) or stage(*args))
    req = request("multi_origin_msd")
    opened = (lambda: trajectory(speed=2.)) if alternate else None
    _, unflushed = run((req,), tmp_path / "whole", chunk=8, alternate=opened)
    assert not staged
    probe = Allowance(1 << 30)
    frame_bytes, = (o.frame_bytes for o in build_observers(plan((req,), tmp_path / "probe"), probe))
    # Retained rows for three frames (half of what the cohorts and the claimed batch leave): each
    # 8-frame chunk is flushed twice before it is committed.
    allowance = Allowance(6 * frame_bytes + probe.reserved + probe.needed + 1)
    planned, flushed = run((req,), tmp_path / "flushed", chunk=8, alternate=opened, allowance=allowance)
    assert len(staged) == 2
    assert ((flushed[req.key].scientific_id, flushed[req.key].physical_id)
            == (unflushed[req.key].scientific_id, unflushed[req.key].physical_id))
    curve = points(infer_displacement(req, saved(tmp_path / "flushed", req, planned)), ("alpha", "lower"))
    assert curve[0].eligible_count == 8


def test_irregular_samples_keep_elapsed_history_but_refuse_fft(tmp_path, monkeypatch):
    original = MemoryReader._read_frame

    def read(self, frame):
        ts = original(self, frame)
        ts.time = float(frame) + (.25 if frame == 2 else 0.)
        return ts

    monkeypatch.setattr(MemoryReader, "_read_frame", read)
    single, multi = (request(name, name=name) for name in ("single_origin_msd", "multi_origin_msd"))
    planned, _ = run((single, multi), tmp_path)
    history = points(infer_displacement(single, saved(tmp_path, single, planned)), ("alpha", "lower"))
    assert history[2].metric_coordinate == (2.25,)
    assert history[2].value == 4.
    with pytest.raises(ValueError, match="regularly sampled"):
        next(infer_displacement(multi, saved(tmp_path, multi, planned)))


def test_alternate_frame_number_mismatch():
    from mdscope.analyses.displacement import paired_source_frames

    with pytest.raises(ValueError, match="frame identity"):
        list(paired_source_frames([SimpleNamespace(frame=0, time=0.)], [SimpleNamespace(frame=1, time=0.)]))


def test_ambiguous_half_period_breaks_continuity(tmp_path):
    req = request("multi_origin_msd")
    p, _ = run((req,), tmp_path, opener=lambda: trajectory(speed=10.))
    curve = points(infer_displacement(req, saved(tmp_path, req, p)), ("alpha", "lower"))
    assert curve[0].eligible_count == 8
    assert not any(row.eligible_count for row in curve[1:])


def test_staged_generation_rejects_omitted_cohort(tmp_path):
    req = request("multi_origin_msd")
    _, manifests = run((req,), tmp_path)
    m = manifests[req.key]
    root = evidence_root(tmp_path, req.key)
    groups = tuple(s.group for s in m.streams if s.group != ("alpha", "upper"))
    batches = evidence_io.iter_evidence(m, root, replica=m.replica, key=req.key, window=m.window,
                                         groups=groups, roles=("displacement_source",), budget_bytes=8 << 20)
    with pytest.raises(ValueError, match="cohort groups"):
        evidence_io.write_evidence(tmp_path / "refused", batches, req, encoding="npy")
    assert not (tmp_path / "refused").exists()


def wide_source(root, *, n=192, count=96, segmented=False, replica=REPLICA, estimator="multi_origin_msd"):
    """Unequal deterministic speeds and a cohort wider than the admitted FFT tile."""
    def wide_topology():
        u = mda.Universe.empty(2 * count, n_residues=count, atom_resindex=np.tile(np.arange(count), 2),
                               trajectory=True)
        u.add_TopologyAttr("names", ["P"] * count + ["C"] * count)
        u.add_TopologyAttr("bonds", [(i, i + count) for i in range(count)])
        return u

    config = request(estimator, grouping="leaflet")
    speeds = np.tile(np.linspace(0., .5, count), 2)
    xyz = np.zeros((n, 2 * count, 3), dtype=np.float32)
    frames = np.arange(n)
    boxes = np.repeat([BOX], n, axis=0).astype(float)
    if segmented:
        boxes[:, :2] += .01 * (frames % 7)[:, None]
        boxes[15::16, 3] = 80
        xyz[:, :, 0] = 3. + (frames % 16)[:, None] * speeds
    else:
        xyz[:, :, 0] = (19. + frames[:, None] * speeds) % 20.
    u = wide_topology()
    planned = plan_replica((config,), u, root, replica=replica, trajectory_id="wide",
                           species_anchors={"lipid": np.arange(count)},
                           leaflet_cohort={"axis": "z", "lower": list(range(count // 2)),
                                           "upper": list(range(count // 2, count))})
    streaming.run_replica(planned, build_observers(planned),
                          lambda: wide_topology().load_new(xyz, format=MemoryReader,
                                                           dimensions=boxes, dt=1.),
                          root, chunk_frames=32 if segmented else 8, encoding="npy")
    manifest_source = ReplicaSource(evidence_root(root, config.key), planned.bindings[config.key],
                                    census_definition((("lipid", count),)))
    return config, {replica: manifest_source}, speeds[:count // 2]


def test_large_cohort_uses_bounded_particle_tiles(tmp_path, monkeypatch):
    from mdscope.statistics import displacement

    req, sources, speeds = wide_source(tmp_path)
    widths = []
    fft = displacement.multi_origin_msd

    def measured(xyz, **kwargs):
        widths.append(xyz.shape[1])
        return fft(xyz, **kwargs)

    monkeypatch.setattr(displacement, "multi_origin_msd", measured)
    rows = points(infer_displacement(req, sources, budget_bytes=8 << 20), ("lower",))
    assert 0 < max(widths) < len(speeds)
    assert rows[-1].eligible_count == 1
    np.testing.assert_allclose([r.value for r in rows], np.arange(len(rows)) ** 2 * np.mean(speeds**2),
                               atol=1e-5, rtol=1e-7)


def test_single_origin_histories_keep_distinct_sampling_and_saved_ranges(tmp_path):
    req = request("single_origin_msd")
    sources = {}
    for name, dt in (("one", 1.), ("two", 2.)):
        root, replica = tmp_path / name, (name, "r1")
        planned, _ = run((req,), root, replica=replica, opener=lambda: trajectory(dt=dt))
        sources.update(saved(root, req, planned))
    rows = list(infer_displacement(req, sources))
    group = points(rows, ("alpha", "lower"))
    assert [r.value for r in group if r.metric_coordinate == (2.,)] == [4., 1.]
    assert {r.sample_windows_ps for r in group} == {((0., 7.),), ((0., 14.),)}
    write_statistics(tmp_path / "saved", rows)


def changing_cell():
    """Analytic paths with an expansion crossing and a reverse contraction crossing."""
    periods = np.array([20., 20.1, 20.2, 20.15, 20.1, 20.05, 20., 19.95])
    boxes = np.repeat([BOX], len(periods), axis=0).astype(float)
    boxes[:, 0] = periods
    boxes[:, 1] += np.arange(len(periods)) * .01
    pos = np.zeros((len(periods), 8, 3))
    pos[:, :, 0] = np.tile(np.stack((
        [19.6, 19.9, .1, .4, .2, 19.95, 19.8, 19.6],
        periods * .25,
        np.full(len(periods), 5.),
        2. + np.arange(len(periods)) * .2,
    ), axis=1), (1, 2))
    # Written by hand from the two known images and the interior paths.
    expected = {
        ("alpha", "lower"): np.r_[0., np.cumsum([.3, .4, .3, -.2, -.3, -.15, -.2])],
        ("alpha", "upper"): (periods - periods[0]) * .25,
        ("beta", "lower"): np.zeros(len(periods)),
        ("beta", "upper"): np.arange(len(periods)) * .2,
    }
    return topology().load_new(pos, format=MemoryReader, dimensions=boxes, dt=1.), expected


def test_destination_cell_motion_and_crossings_against_cartesian_oracles(tmp_path):
    reqs = tuple(request(est, name=est) for est in ("single_origin_msd", "multi_origin_msd", "diffusion_coefficient"))
    trajectory, expected = changing_cell()
    planned, _ = run(reqs, tmp_path, opener=lambda: trajectory)
    single, multi, diffusion = [list(infer_displacement(r, saved(tmp_path, r, planned))) for r in reqs]
    for group, track in expected.items():
        np.testing.assert_allclose([r.value for r in points(single, group)], track**2, atol=5e-6)
        direct = [0.] + [np.mean((track[lag:] - track[:-lag])**2) for lag in range(1, len(track))]
        curve = points(multi, group)
        np.testing.assert_allclose([r.value for r in curve], direct, atol=5e-6)
        assert [r.eligible_count for r in curve] == list(range(8, 0, -1))
    zero, = points(diffusion, ("beta", "lower"))
    motion, = points(diffusion, ("beta", "upper"))
    assert zero.value == 0 and zero.diffusion_fit.status == "zero_motion"
    assert motion.value == pytest.approx(.5, abs=1e-6) and motion.diffusion_fit.points == 4


@pytest.mark.parametrize(("second_period", "wrapped_x"), [(12., 1.), (4., 1.)])
def test_variable_cell_ambiguous_or_nonlocal_step_breaks_origins(tmp_path, second_period, wrapped_x):
    req = request("multi_origin_msd")
    xyz = np.zeros((6, 8, 3))
    xyz[:, :, 0] = np.array([18., 19., wrapped_x, 2., 3., 4.])[:, None]
    boxes = np.repeat([BOX], len(xyz), axis=0).astype(float)
    boxes[2:, 0] = second_period
    if second_period == 4.:
        xyz[-1, :, 0] = 3.5
    planned, _ = run((req,), tmp_path, opener=lambda: topology().load_new(xyz, format=MemoryReader,
                                                                         dimensions=boxes, dt=1.))
    curve = points(infer_displacement(req, saved(tmp_path, req, planned)), ("alpha", "lower"))
    # 19 -> 1 is either a three-halves tie in the new 12 Å cell or a
    # multi-image jump in the 4 Å cell. Only the original 2- and 4-frame blocks count.
    assert [r.eligible_count for r in curve] == [6, 4, 2, 1, 0, 0]


@pytest.mark.parametrize(("n", "window", "damage", "state", "fit_points"), [
    (1, None, None, ObservationState.INVALID_DENOMINATOR, 0),
    (8, (.1, .2), None, ObservationState.MISSING_OBSERVATION, 0),
    (8, (3., 3.), "position", ObservationState.MISSING_OBSERVATION, 0),
    (8, (1., 1.), None, ObservationState.INVALID_DENOMINATOR, 0),
    (4, None, None, ObservationState.INVALID_DENOMINATOR, 3),
])
def test_unavailable_diffusion_fit_has_typed_support(tmp_path, n, window, damage, state, fit_points):
    req = request("diffusion_coefficient")
    planned, _ = run((req,), tmp_path, opener=lambda: trajectory(n=n, damage=damage))
    rows = list(infer_displacement(req, saved(tmp_path, req, planned), InferencePolicy(window_ps=window)))
    level, = points(rows, ("alpha", "lower"))
    assert level.value is None and level.observation_status == state
    assert level.diffusion_fit.status == "insufficient_common_positive_lags"
    assert level.diffusion_fit.points == fit_points
    if window is not None and window[0] == .1:
        assert level.sample_windows_ps == (None,)
    absent, = points(rows, ("absent", "upper"))
    assert absent.value is None
    if state != ObservationState.MISSING_OBSERVATION:
        assert absent.observation_status == ObservationState.ABSENT_POPULATION


def test_short_replica_preserves_other_replica_diffusion_and_absence(tmp_path):
    req = request("diffusion_coefficient")
    sources = {}
    for rid, n in (("short", 1), ("long", 8)):
        replica = (REPLICA[0], rid)
        root = tmp_path / rid
        planned, _ = run((req,), root, replica=replica, opener=lambda: trajectory(n=n))
        sources.update(saved(root, req, planned))
    rows = list(infer_displacement(req, sources))
    r = {r.replica[-1]: r for r in points(rows, ("alpha", "lower"))}
    assert r["short"].value is None and r["short"].observation_status == ObservationState.INVALID_DENOMINATOR
    assert r["long"].value == pytest.approx(12.5)
    result, = points(rows, ("alpha", "lower"), kind="system")
    assert result.value == pytest.approx(12.5)
    assert result.contributing_replicas == (r["long"].replica,)
    assert all(r.observation_status == ObservationState.ABSENT_POPULATION for r in points(rows, ("absent", "lower")))


def long_segmented_sources(tmp_path, *, estimator="multi_origin_msd"):
    sources = {}
    for index in (1, 2):
        req, saved_sources, speeds = wide_source(tmp_path / str(index), n=1024, count=32, segmented=True,
                                                 replica=(REPLICA[0], f"long{index}"), estimator=estimator)
        sources.update(saved_sources)
    return req, sources, speeds


def test_long_changing_history_has_bounded_original_segments(tmp_path, monkeypatch):
    from mdscope.statistics import displacement

    req, sources, speeds = long_segmented_sources(tmp_path)
    records = points(infer_displacement(req, sources, budget_bytes=12 << 20), ("lower",), kind="system")
    assert len(records) == 1024
    assert [r.eligible_count for r in records[:15]] == [128 * i for i in range(15, 0, -1)]
    np.testing.assert_allclose([r.value for r in records[:15]], np.arange(15)**2 * np.mean(speeds**2), atol=1e-6)
    assert all(r.value is None and r.eligible_count == 0 for r in records[15:])
    def prohibited(*args, **kwargs):
        pytest.fail("entered FFT before refusing the insufficient saved budget")

    monkeypatch.setattr(displacement, "multi_origin_msd", prohibited)
    with pytest.raises(ValueError, match="exceeds byte budget"):
        next(infer_displacement(req, sources, budget_bytes=4 << 20))


def test_long_single_origin_histories_merge_elapsed_axes(tmp_path):
    req, sources, speeds = long_segmented_sources(tmp_path, estimator="single_origin_msd")
    last_time = -1
    last_replica = None
    seen = 0
    for row in infer_displacement(req, sources, budget_bytes=12 << 20):
        if row.group != ("lower",):
            continue
        time, = row.metric_coordinate
        if time == last_time:
            assert last_replica < row.replica
        else:
            assert time > last_time
        if time < 15:
            assert row.value == pytest.approx(time**2 * np.mean(speeds**2), abs=1e-6)
        else:
            assert row.value is None
        last_time, last_replica = time, row.replica
        seen += 1
    assert seen == 2048



@pytest.mark.parametrize("estimator", ["multi_origin_msd", "diffusion_coefficient"])
def test_contrast_records_are_charged_to_the_displacement_budget(tmp_path, monkeypatch, estimator):
    """Held contrast records come out of the displacement working allowance, and are refused when it cannot hold them."""
    from mdscope.statistics import common, displacement

    req = request(estimator)
    sources = {}
    for system, speed in (("one", 1), ("two", 3)):
        root = tmp_path / system
        p, _ = run((req,), root, replica=(system, "r1"), opener=lambda speed=speed: trajectory(speed))
        sources.update(saved(root, req, p))
    budget = 16 << 20
    support = displacement._support
    allowances = []

    def spy(manifest, root, window, group, read_budget, scratch):
        allowances.append(scratch)
        return support(manifest, root, window, group, read_budget, scratch)

    monkeypatch.setattr(displacement, "_support", spy)

    def scratch(contrasts):
        allowances.clear()
        rows = list(infer_displacement(req, sources, contrasts=contrasts, budget_bytes=budget))
        assert len(set(allowances)) == 1
        return allowances[0], rows

    pair = ("one", "two")
    (none, plain), (one, forward), (both, _) = scratch(()), scratch((pair,)), scratch((pair, pair[::-1]))
    # One record is built at a time; a pair requested in both orders holds its record for the reversal.
    assert none - one == common.RECORD_BYTES and one - both == common.RECORD_BYTES
    assert [r for r in forward if r.record_kind != "contrast"] == plain
    # A contrast record the working allowance cannot hold is refused before any lag is computed.
    monkeypatch.setattr(common, "RECORD_BYTES", none)
    with pytest.raises(ValueError, match="exceeds byte budget"):
        list(infer_displacement(req, sources, contrasts=(pair,), budget_bytes=budget))
    assert list(infer_displacement(req, sources, budget_bytes=budget)) == plain
