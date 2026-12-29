"""Sampling source frames by index or by physical time on the trajectory's stored timestamps."""
import MDAnalysis as mda
import numpy as np
import pytest
import yaml

from mdscope import cli
from mdscope.core.sampling import RESOLVER, TimeGrid, agrees, canonical_request, representation_precision, resolve
from mdscope.pipeline import runner
from tests.pipeline.test_study_workflows import digests, edit
from tests.study_fixture import FRAMES, write_study


def run(*args):
    return cli.main([str(arg) for arg in args])


# The canonical request ----------------------------------------------------------------------------------------------

def test_omitted_sampling_and_frame_mode_keep_integer_index_slices():
    assert canonical_request(None) == canonical_request({}) == canonical_request({"unit": "frame"}) == {
        "unit": "frame", "start": 0, "stop": None, "stride": 1}
    assert canonical_request({"start": 3, "stop": 39, "stride": 2}) == {
        "unit": "frame", "start": 3, "stop": 39, "stride": 2}


def test_equivalent_ps_and_ns_spellings_are_one_canonical_physical_request():
    ns = canonical_request({"unit": "ns", "start": 100, "stop": 700, "stride": 10})
    ps = canonical_request({"unit": "ps", "start": 100000, "stop": 700000.0, "stride": 10000})
    assert ns == ps == {"unit": "ps", "start": "100000", "stop": "700000", "stride": "10000"}
    # Fractional times stay exact decimals; omitted values mean first frame, end and every stored frame.
    assert canonical_request({"unit": "ns", "start": 180, "stride": 0.2}) == {
        "unit": "ps", "start": "180000", "stop": None, "stride": "200"}
    assert canonical_request({"unit": "ps", "start": 0.0, "stride": 0.1}) == {
        "unit": "ps", "start": "0", "stop": None, "stride": "0.1"}
    assert canonical_request({"unit": "ns"}) == {"unit": "ps", "start": None, "stop": None, "stride": None}


@pytest.mark.parametrize("frames,message", [
    ({"unit": "us"}, "frames.unit must be one of frame, ps, ns"),
    ({"start": 1.5}, "frames.start must be an integer frame index"),
    ({"stride": 0}, "frames.stride must be an integer frame index ≥ 1"),
    ({"start": 5, "stop": 5}, "frames.stop must be an integer frame index after start"),
    ({"unit": "ns", "start": -1}, "frames.start must be ≥ 0 ns"),
    ({"unit": "ps", "stride": 0}, "frames.stride must be a positive time in ps"),
    ({"unit": "ps", "start": 10, "stop": 10}, "frames.stop must come after frames.start"),
    ({"unit": "ps", "stop": float("inf")}, "frames.stop must be a finite number of ps"),
    ({"unit": "ns", "start": "100ns"}, "frames.start must be a finite number of ns"),
])
def test_invalid_units_and_values_are_refused(frames, message):
    with pytest.raises(ValueError, match=message):
        canonical_request(frames)


# Resolution on stored timestamps ------------------------------------------------------------------------------------

def grid(times):
    return TimeGrid("XTC", np.asarray(times, dtype=np.float64))


def ps(**values):
    return canonical_request({"unit": "ps", **values})


REGULAR = grid(100 + 2.5 * np.arange(20))  # a nonzero source start: 100 to 147.5 ps every 2.5 ps


def test_bounds_select_the_first_stored_frame_at_or_after_start_and_exclude_stop():
    frames, times, report = resolve(ps(start=105, stop=120), REGULAR)
    assert frames == (2, 8, 1) and times[:2] == (105., 2.5)
    assert report["n_sampled"] == 6 and report["last_sampled_ps"] == 117.5
    assert not report["start_adjusted"] and not report["stop_adjusted"]
    # Off-grid bounds move to the next stored frame and are reported.
    frames, _, report = resolve(ps(start=104, stop=119), REGULAR)
    assert frames == (2, 8, 1) and report["start_adjusted"] and report["stop_adjusted"]
    # Omitted bounds and stride sample every stored frame of the trajectory.
    assert resolve(ps(), REGULAR)[0] == (0, None, 1)


def test_a_physical_stride_is_a_whole_number_of_stored_intervals_anchored_at_the_first_sample():
    frames, times, report = resolve(ps(start=102, stride=10), REGULAR)
    assert frames == (1, None, 4) and times[:2] == (102.5, 10.)
    assert report["sampled_interval_ps"] == 10. and report["stored_interval_ps"] == 2.5
    for stride, message in ((6, "not a positive whole number"), (1, "not a positive whole number")):
        with pytest.raises(ValueError, match=message):
            resolve(ps(stride=stride), REGULAR)


def test_single_precision_timestamps_resolve_on_their_exact_decimal_grid():
    stored = np.float32(1e5 + 0.2 * np.arange(1000)).astype(np.float64)  # XTC stores float32 times
    assert np.abs(np.diff(stored) - 0.2).max() > 1e-6
    frames, _, report = resolve(ps(start=100000.4, stride=1), grid(stored))
    assert frames == (2, None, 5)
    assert report["grid"] == {"first_frame": 2, "n_frames": 998, "first_ps": "100000.4", "interval_ps": "0.2"}
    storage, precision = representation_precision(stored)
    assert storage == "float32" and precision.max() == 2. ** -8  # half a float32 unit (2⁻⁷ ps) at 1e5 ps


def test_equivalent_requests_resolve_to_different_slices_on_different_saved_intervals():
    request = ps(start=20, stop=100, stride=20)
    every_10 = resolve(request, grid(10. * np.arange(24)))
    every_5_offset = resolve(request, grid(15 + 5. * np.arange(24)))
    assert every_10[0] == (2, 10, 2) and every_5_offset[0] == (1, 17, 4)
    for frames, (first, interval, *_), _ in (every_10, every_5_offset):
        assert first == 20. and interval == 20.


@pytest.mark.parametrize("times,request_,message", [
    (10. * np.arange(5), {"start": 100}, "no stored frame lies in the requested window"),
    (10. * np.arange(5), {"start": 10, "stop": 15}, None),
    ([0., 10., 30., 40.], {}, "timestamps are irregular in the sampled window"),
    ([0., 10., 10., 20.], {}, "not strictly increasing"),
    ([0., 20., 10., 30.], {}, "not strictly increasing"),
    ([0., np.nan, 20.], {}, "non-finite timestamps"),
    (10. * np.arange(5), {"start": 10, "stop": 15, "stride": 10}, "one stored frame lies in the window"),
])
def test_empty_irregular_and_unresolvable_windows_are_refused(times, request_, message):
    if message is None:
        assert resolve(ps(**request_), grid(times))[0] == (1, 2, 1)
        return
    with pytest.raises(ValueError, match=message):
        resolve(ps(**request_), grid(times))


def test_irregular_timestamps_outside_the_sampled_window_do_not_matter():
    times = [0., 3., 10., 20., 30., 40.]
    assert resolve(ps(start=10, stride=20), grid(times))[0] == (2, None, 2)


def test_formats_without_stored_timestamps_are_refused(tmp_path):
    from mdscope.core.sampling import time_grid

    universe = mda.Universe.empty(3, trajectory=True)
    universe.load_new(np.zeros((4, 3, 3)), dt=5.)  # times would be frame × dt
    with pytest.raises(ValueError, match="store no per-frame timestamps"):
        time_grid(universe)


# Studies ------------------------------------------------------------------------------------------------------------

def sampled(config, frames):
    return edit(config, lambda cfg: cfg.update(frames=frames))


def receipts(config):
    root = config.parent / "results" / "replicas"
    found = {f"{path.parent.parent.name}/{path.parent.name}": yaml.safe_load(path.read_text())
             for path in sorted(root.glob(f"*/*/{runner.RECEIPT}"))}
    assert len(found) == 4
    return found


def evidence(config):
    return {path: digest for path, digest in digests(config.parent).items() if "/evidence/" in f"/{path}"}


def test_an_equivalent_physical_request_reuses_the_frame_mode_evidence(tmp_path, monkeypatch, capsys):
    config = sampled(write_study(tmp_path), {"start": 2, "stop": 20, "stride": 2})
    assert run("execute", config) == 0
    before = evidence(config)
    assert run("statistics", config, "--output", tmp_path / "frame") == 0
    # Stored times are 10·index ps: 15 ps is off the grid, so sampling starts at frame 2 (20 ps); 200 ps is
    # frame 20, excluded; 0.02 ns is two stored intervals.
    sampled(config, {"unit": "ns", "start": 0.015, "stop": 0.2, "stride": 0.02})
    capsys.readouterr()
    assert run("execute", config) == 0
    captured = capsys.readouterr()
    assert captured.out.count("produced 0") == 4
    assert captured.err.count("→ frames [2:20:2], 9 sampled from 20 to 180 ps; stored 24 frames 0–230 ps every 10 ps "
                              "(times read from XTC frame headers), sampled every 20 ps; requested start falls between "
                              "stored frames") == 4
    assert evidence(config) == before
    for receipt in receipts(config).values():
        assert receipt["frames"] == [2, 20, 2]
        assert receipt["sampling"]["request"] == {"unit": "ps", "start": "15", "stop": "200", "stride": "20"}
        assert receipt["sampling"]["time_grid"]["n_frames"] == FRAMES
    assert run("statistics", config, "--output", tmp_path / "physical") == 0
    assert ((tmp_path / "physical/records.jsonl").read_bytes() == (tmp_path / "frame/records.jsonl").read_bytes())
    # The same request in ps is the same canonical request: saved statistics need no execution.
    sampled(config, {"unit": "ps", "start": 15, "stop": 200, "stride": 20})
    assert run("statistics", config, "--output", tmp_path / "ps") == 0
    # A replay of unchanged inputs reuses the receipt's resolution and reads no trajectory.
    opened, universe = [], runner._universe
    monkeypatch.setattr(runner, "_universe", lambda *paths: opened.append(len(paths)) or universe(*paths))
    assert run("execute", config) == 0
    assert opened == [1, 1] * 4


def test_each_replica_resolves_the_request_on_its_own_timestamps(tmp_path, capsys):
    starts = {("plain", 1): (0., 10.), ("plain", 2): (0., 5.), ("enriched", 1): (50., 10.),
              ("enriched", 2): (55., 5.)}
    config = write_study(tmp_path, times=lambda system, replica, index: (
        starts[system, replica][0] + starts[system, replica][1] * index))
    sampled(config, {"unit": "ps", "start": 50, "stop": 150, "stride": 20})
    assert run("execute", config) == 0
    resolved = {name: (receipt["frames"], receipt["sampling"]["resolved"]["first_sampled_ps"],
                       receipt["sampling"]["resolved"]["last_sampled_ps"])
                for name, receipt in receipts(config).items()}
    assert resolved == {"plain/r1": ([5, 15, 2], 50., 130.), "plain/r2": ([10, 24, 4], 50., 110.),
                        "enriched/r1": ([0, 10, 2], 50., 130.), "enriched/r2": ([0, 19, 4], 55., 135.)}
    lines = {line.split(":")[0].removeprefix("INFO "): line for line in capsys.readouterr().err.splitlines()
             if "→ frames" in line}
    assert "between stored frames" not in lines["plain/r1"]
    assert "requested start and stop fall between stored frames" in lines["enriched/r2"]


@pytest.mark.parametrize("frames,times,message", [
    ({"unit": "ps", "stride": 15}, None, "stride 15 ps is not a positive whole number of the stored 10 ps"),
    ({"unit": "ps", "start": 10000}, None, "no stored frame lies in the requested window"),
    ({"unit": "ps"}, lambda system, replica, index: index ** 1.5, "timestamps are irregular"),
])
def test_unsupported_physical_sampling_is_refused_before_any_evidence(tmp_path, capsys, frames, times, message):
    config = sampled(write_study(tmp_path, **({"times": times} if times else {})), frames)
    capsys.readouterr()
    assert run("execute", config) == 2
    assert message in capsys.readouterr().err
    assert not list((tmp_path / "results").rglob("evidence/*"))


def test_frame_index_sampling_remains_available_for_irregular_timestamps(tmp_path):
    config = sampled(write_study(tmp_path, times=lambda system, replica, index: index ** 1.5), {"stride": 3})
    assert run("execute", config) == 0


def test_topology_only_binding_reports_physical_intent_without_reading_trajectories(tmp_path, monkeypatch, capsys):
    config = sampled(write_study(tmp_path), {"unit": "ns", "start": 0.1, "stride": 0.02})
    opened, universe = [], runner._universe
    monkeypatch.setattr(runner, "_universe", lambda *paths: opened.append(len(paths)) or universe(*paths))
    for command in ("validate", "plan"):
        capsys.readouterr()
        assert run(command, config, "--bind") == 0
        assert ("sampling: 100 ps to the end (exclusive), every 20 ps; resolved per replica on its stored "
                "trajectory timestamps at execution (no trajectory is read here)") in capsys.readouterr().out
    assert 2 not in opened


def test_saved_only_statistics_use_the_attested_resolution_and_refuse_a_changed_request(tmp_path, monkeypatch,
                                                                                         capsys):
    config = sampled(write_study(tmp_path), {"unit": "ps", "start": 20, "stride": 20})
    assert run("execute", config) == 0
    before = digests(tmp_path)
    for path in tmp_path.glob("*_r*.xtc"):
        path.unlink()
    monkeypatch.setattr(mda, "Universe", lambda *a, **k: pytest.fail("saved-only work opened an input"))
    assert run("statistics", config, "--output", tmp_path / "saved") == 0
    sampled(config, {"unit": "ps", "start": 30, "stride": 20})
    capsys.readouterr()
    assert run("statistics", config, "--output", tmp_path / "changed") == 2
    assert ("was executed with 20 ps to the end (exclusive), every 20 ps, not the configured 30 ps to the end "
            "(exclusive), every 20 ps") in capsys.readouterr().err
    assert not (tmp_path / "changed").exists() and digests(tmp_path) == before


def test_every_streamed_frame_is_checked_against_the_resolved_grid(tmp_path):
    """Evidence is never written on a time grid the trajectory does not have."""
    from dataclasses import replace

    from mdscope.config import load_config, resolve_config
    from mdscope.pipeline.observers import build_observers
    from mdscope.pipeline.streaming import run_replica

    config = sampled(write_study(tmp_path), {"unit": "ps", "stride": 20})
    cfg = load_config(config)
    inputs = next(iter(runner.replicas(cfg, config.parent)))
    plan, _, open_trajectory, root, receipt = runner.plan_study_replica(cfg, config.parent, resolve_config(cfg),
                                                                          inputs)
    assert plan.frames == (0, None, 2) and receipt["sampling"]["sample_times"] == [0., 20., "float32"]
    assert plan.sample_times == (0., 20., "float32")
    shifted = replace(plan, sample_times=(0., 30., "float32"))
    with pytest.raises(ValueError, match="Frame 2 time 20.0 ps of sample 1 is off the resolved physical sampling grid"):
        run_replica(shifted, build_observers(shifted), open_trajectory, root, chunk_frames=8, encoding="npy")


def _retimed(source, destination, shift):
    """A copy of ``source`` with every stored timestamp moved by ``shift`` ps."""
    universe = mda.Universe(str(source.with_name(source.name.split("_")[0] + ".pdb")), str(source))
    with mda.Writer(str(destination), universe.atoms.n_atoms) as writer:
        for ts in universe.trajectory:
            ts.time = ts.time + shift
            writer.write(universe.atoms)


def test_physical_displacement_follows_native_frames_and_refuses_a_separate_msd_trajectory(tmp_path, capsys):
    """Displacement sampled every 20 ps is reconstructed from every stored frame; msd_trajectory is retired."""
    config = write_study(tmp_path)

    def change(cfg):
        cfg["frames"] = {"unit": "ps", "start": 20, "stride": 20}
        cfg["analyses"]["displacement"] = {"multi_origin_msd": {"msd": {"anchors": "@heads"}}}

    edit(config, change)
    assert run("execute", config) == 0
    assert list((tmp_path / "results").rglob("evidence/multi_origin_msd/msd"))
    retired = tmp_path / "retired.yaml"
    retired.write_text(config.read_text())

    def unwrapped(cfg):
        for system, spec in cfg["systems"].items():
            for replica, item in spec["replicas"].items():
                item["msd_trajectory"] = item["trajectory"]

    edit(retired, unwrapped)
    capsys.readouterr()
    assert run("validate", retired) == 2
    assert "msd_trajectory is no longer accepted; displacement is reconstructed" in capsys.readouterr().err


def test_an_interrupted_physical_stream_resumes_to_the_evidence_of_its_equivalent_frame_slice(
        tmp_path_factory, monkeypatch, capsys):
    from mdscope.pipeline import streaming

    frame = sampled(write_study(tmp_path_factory.mktemp("frame")), {"start": 2, "stride": 2})
    assert run("execute", frame) == 0
    physical = sampled(write_study(tmp_path_factory.mktemp("physical")), {"unit": "ns", "start": 0.02,
                                                                          "stride": 0.02})
    save = streaming.atomic_json

    def fail_second_commit(path, checkpoint):
        if checkpoint.get("next_part") == 1:
            raise OSError("injected checkpoint write failure")
        save(path, checkpoint)

    with monkeypatch.context() as patch:
        patch.setattr(streaming, "atomic_json", fail_second_commit)
        assert run("execute", physical) == 2  # the injected OSError is reported, not raised
    assert list((physical.parent / "results").rglob("stream/checkpoint.json"))
    assert run("execute", physical) == 0
    assert not list((physical.parent / "results").rglob("stream"))
    assert evidence(physical) == evidence(frame)


# Exact resolution at microsecond times ----------------------------------------------------------------------------

def intended(base, interval, start, stop, stride, count):
    """Independent oracle: the sampled frames of exact intended times, compared as fractions."""
    from fractions import Fraction

    times = [Fraction(base) + k * Fraction(interval) for k in range(count)]
    first = next(k for k, time in enumerate(times) if time >= Fraction(start))
    end = next((k for k, time in enumerate(times) if time >= Fraction(stop)), count)
    step = Fraction(stride) / Fraction(interval)
    assert step.denominator == 1
    return list(range(first, end, int(step))), [float(time) for time in times]


def stored32(times):
    """Times as an XTC stores them: float32."""
    return np.asarray(times, dtype=np.float32).astype(np.float64)


# Saved intervals finer than the former 2⁻²⁰-of-magnitude tolerance (≈0.1 ps at 100 ns, 1 ps at 1 μs, 2 ps at
# 2 μs), with fractional bounds between stored frames.
SCALES = {
    "100 ns": ("100000", "0.02", "100000.013", "100000.37", "0.06"),
    "1 us": ("1000000", "0.2", "1000000.3", "1000003.9", "0.4"),
    "2 us": ("2000000", "2", "2000001.5", "2000030.5", "4"),
    "2 us fine": ("2000000", "0.5", "2000000.7", "2000009.3", "1.5"),
}


@pytest.mark.parametrize("scale", SCALES)
def test_fine_saved_intervals_at_long_times_resolve_to_the_exact_frames(scale):
    base, interval, start, stop, stride = SCALES[scale]
    indices, times = intended(base, interval, start, stop, stride, 400)
    stored = stored32(times)
    frames, (first, sampled, storage), report = resolve(
        ps(start=float(start), stop=float(stop), stride=float(stride)), grid(stored))
    assert list(range(len(stored))[slice(*frames)]) == indices
    assert (first, sampled) == (times[indices[0]], float(stride))
    assert report["n_sampled"] == len(indices) and report["stored_interval_ps"] == float(interval)
    assert report["start_adjusted"] and report["stop_adjusted"]
    # Every sampled stored time agrees with its intended time at its own precision, finer than half the interval.
    assert storage == "float32" and agrees(storage, stored[indices], np.asarray(times)[indices])
    assert representation_precision(stored)[1].max() < float(interval) / 2


@pytest.mark.parametrize("base,interval,request_,message", [
    # A stride near, but not at, a whole number of intervals is refused, never rounded to one.
    ("2000000", "2", {"stride": 3}, "stride 3 ps is not a positive whole number of the stored 2 ps"),
    ("2000000", "0.5", {"stride": 0.6}, "stride 0.6 ps is not a positive whole number of the stored 0.5 ps"),
    ("1000000", "0.2", {"stride": 0.25}, "stride 0.25 ps is not a positive whole number of the stored 0.2 ps"),
    # A bound within a stored time's precision that is not its recorded time cannot be placed.
    ("2000000", "2", {"start": 2000002.01}, "requested start 2000002.01 ps lies within the stored precision"),
    ("1000000", "0.2", {"stop": 1000000.21}, "requested stop 1000000.21 ps lies within the stored precision"),
    # Times closer than their single-precision representation are not resolvable.
    ("1048576", "0.15", {}, "closer than their stored precision"),
])
def test_unrepresentable_strides_and_ambiguous_bounds_are_refused(base, interval, request_, message):
    stored = stored32(intended(base, interval, base, f"{base}1", interval, 400)[1])
    with pytest.raises(ValueError, match=message):
        resolve(ps(**request_), grid(stored))


def test_a_bound_on_a_stored_frame_selects_it_and_excludes_it_as_stop():
    stored = stored32(intended("2000000", "0.5", "0", "1", "0.5", 400)[1])
    frames, _, report = resolve(ps(start=2000001.5, stop=2000003), grid(stored))
    assert frames == (3, 6, 1) and not report["start_adjusted"] and not report["stop_adjusted"]


def test_double_precision_timestamps_keep_their_exact_decimal_grid():
    stored = 0.002 * np.arange(100_000)  # A double-precision t = step × dt, as TNG and H5MD store it
    frames, (first, sampled, *_), report = resolve(ps(start=1.001, stop=150, stride=0.01), grid(stored))
    assert frames == (501, 75000, 5) and (first, sampled) == (1.002, 0.01)
    assert report["storage"] == "float64" and report["grid"]["interval_ps"] == "0.002"


@pytest.mark.parametrize("stored,message", [
    # At 2 μs a float32 time is known to ±1/16 ps: 0.2 and 0.3 ps intervals fit two frames 0.25 ps apart equally.
    ([2000000.0, 2000000.25], "2000000 \\+ k × 0.2 ps, 2000000 \\+ k × 0.3 ps"),
    ([2000000.0, 2000000.25, 2000000.5], "2000000 \\+ k × 0.22 ps, 2000000 \\+ k × 0.23 ps"),
])
def test_ambiguous_decimal_grids_are_refused(stored, message):
    with pytest.raises(ValueError, match="more than one decimal time grid at their stored precision \\(" + message):
        resolve(ps(), grid(stored))
    # The same spacing with more frames fixes the grid.
    assert resolve(ps(), grid(stored32(2000000 + .25 * np.arange(40))))[2]["grid"]["interval_ps"] == "0.25"


@pytest.mark.parametrize("scale", ["100 ns", "1 us", "2 us"])
def test_a_study_samples_the_exact_frames_times_and_values_at_long_times(tmp_path, scale):
    """Evidence holds the independently expected source frames, stored times, values and support."""
    from mdscope.config import load_config, resolve_config
    from mdscope.config.runs import measurement_path
    from mdscope.core.evidence_io import iter_evidence, load_evidence_manifest
    from mdscope.contracts.outputs import ObservationState
    from mdscope.pipeline.observers import evidence_root

    base, interval, start, stop, stride = SCALES[scale]
    indices, times = intended(base, interval, start, stop, stride, FRAMES)
    config = write_study(tmp_path, times=lambda system, replica, index: times[index])

    def only_distance(cfg):
        cfg["frames"] = {"unit": "ps", "start": float(start), "stop": float(stop), "stride": float(stride)}
        cfg["analyses"] = {"geometry": cfg["analyses"]["geometry"]}
        cfg.pop("publication")
        cfg.pop("fits")

    edit(config, only_distance)
    assert run("execute", config) == 0
    request = next(request for request in resolve_config(load_config(config))
                   if measurement_path(request) == "geometry.endpoint_distance.span")
    for path, receipt in receipts(config).items():
        system, replica = path.split("/")
        assert receipt["frames"][0] == indices[0] and len(range(*receipt["frames"][:2], receipt["frames"][2])) == len(
            indices)
        universe = mda.Universe(str(tmp_path / f"{system}.pdb"), str(tmp_path / f"{system}_{replica}.xtc"))
        ends = [universe.select_atoms(f"chainID A and resid {resid} and name CA") for resid in (1, 2)]
        expected = []
        for ts in universe.trajectory:
            expected.append(np.linalg.norm(ends[0].positions[0].astype(float) - ends[1].positions[0].astype(float)))
        root = evidence_root(tmp_path / "results" / "replicas" / system / replica, request.key)
        manifest = load_evidence_manifest(root, key=request.key)
        batches = list(iter_evidence(manifest, root, replica=manifest.replica, key=request.key,
                                     window=manifest.window, groups=tuple(stream.group for stream in manifest.streams),
                                     roles=(manifest.streams[0].role,), budget_bytes=4 << 20))
        source = np.concatenate([batch.grid.source_indices for batch in batches])
        stamps = np.concatenate([batch.grid.time_ps for batch in batches])
        values = np.ma.concatenate([batch.values[:, 0] for batch in batches])
        state = np.concatenate([batch.state[:, 0] for batch in batches])
        assert source.tolist() == indices
        np.testing.assert_array_equal(stamps, stored32(times)[indices])
        assert (state == ObservationState.OBSERVED).all() and not np.ma.getmaskarray(values).any()
        np.testing.assert_allclose(values.filled(np.nan), np.asarray(expected)[indices], rtol=0, atol=1e-4)


# Saved resolutions are admitted only as recorded --------------------------------------------------------------------

def _tamper(config, change):
    """Apply ``change`` to every replica's saved sampling receipt."""
    import json

    for path in sorted((config.parent / "results" / "replicas").glob(f"*/*/{runner.RECEIPT}")):
        receipt = json.loads(path.read_text())
        change(receipt["sampling"])
        path.write_text(json.dumps(receipt))


def _shift(sampling, shift=10, ends=False, step=None, configured=False):
    """A self-consistent resolution of the same frames on a grid ``shift`` ps later.

    ``ends`` moves every attested trajectory time with it (the time grid's
    first and last times and the window's edge frames); ``step`` records
    another frame step. Every dependent field is rewritten to agree.
    ``configured`` keeps the configured request.
    """
    from decimal import Decimal

    from mdscope.core.sampling import DecimalGrid, _report

    resolved = sampling["resolved"]
    grid = DecimalGrid.from_receipt(resolved["grid"])
    moved = DecimalGrid(grid.first_frame, grid.n_frames, grid.first_ps + Decimal(str(shift)), grid.interval_ps)
    request = {**sampling["request"], "start": str(Decimal(sampling["request"]["start"]) + Decimal(str(shift)))}
    frames = list(resolved["frames"])
    if step is not None:
        frames[2] = step
        request["stride"] = str(grid.interval_ps * step)
    _, times, report = _report(request, moved, tuple(frames), resolved["storage"])
    report["boundary"] = resolved["boundary"]
    if ends:
        for name in ("first_ps", "last_ps"):
            sampling["time_grid"][name] += shift
        for edge in report["boundary"].values():
            if edge is not None:
                edge["stored_ps"] += shift
    sampling.update(request=sampling["request"] if configured else request, resolved=report,
                    sample_times=list(times))
    return request


def _retained(sampling, request):
    """The saved resolution's grid, slice and attested edges, with ``request`` and its regenerated report."""
    from mdscope.core.sampling import DecimalGrid, _report

    resolved = sampling["resolved"]
    _, times, report = _report(request, DecimalGrid.from_receipt(resolved["grid"]), tuple(resolved["frames"]),
                               resolved["storage"])
    report["boundary"] = resolved["boundary"]
    return {**sampling, "request": request, "resolved": report, "sample_times": list(times)}


@pytest.mark.parametrize("change,refusal", [
    (lambda sampling: sampling["resolved"]["frames"].__setitem__(2, 3), "disagrees with its recorded exact grid"),
    (lambda sampling: sampling["sample_times"].__setitem__(1, 30.), "disagrees with its recorded exact grid"),
    (lambda sampling: sampling["resolved"]["grid"].__setitem__("interval_ps", "5"),
     "disagrees with its recorded exact grid"),
    (lambda sampling: sampling["resolved"].__setitem__("resolver", "magnitude-tolerance/0"),
     f"has no {RESOLVER} resolution"),
])
def test_an_altered_saved_resolution_is_refused_without_writes(tmp_path, capsys, change, refusal):
    config = sampled(write_study(tmp_path), {"unit": "ps", "start": 15, "stride": 20})
    assert run("execute", config) == 0
    _tamper(config, change)
    before = digests(tmp_path)
    capsys.readouterr()
    assert run("statistics", config, "--output", tmp_path / "saved") == 2
    assert refusal in capsys.readouterr().err
    assert not (tmp_path / "saved").exists() and digests(tmp_path) == before
    if "has no" in refusal:
        # Execution resolves the request again on the attested trajectory, to the evidence already saved.
        assert run("execute", config) == 0
        assert {path: digest for path, digest in digests(tmp_path).items() if "/evidence/" in f"/{path}"} == {
            path: digest for path, digest in before.items() if "/evidence/" in f"/{path}"}
    else:
        assert run("execute", config) == 2
        assert refusal in capsys.readouterr().err
        assert digests(tmp_path) == before


def _refused_without_writes(tmp_path, capsys, config, refusal, execute_refusal=None):
    before = digests(tmp_path)
    capsys.readouterr()
    assert run("statistics", config, "--output", tmp_path / "saved") == 2
    assert refusal in capsys.readouterr().err
    assert run("execute", config) == 2
    assert (execute_refusal or refusal) in capsys.readouterr().err
    assert not (tmp_path / "saved").exists() and digests(tmp_path) == before


def test_a_consistent_resolution_on_other_times_is_refused_by_its_attested_time_grid_and_evidence(tmp_path, capsys):
    config = sampled(write_study(tmp_path), {"unit": "ps", "start": 15, "stride": 20})
    assert run("execute", config) == 0
    saved = {path: path.read_bytes() for path in (tmp_path / "results" / "replicas").glob(f"*/*/{runner.RECEIPT}")}
    requests = []
    _tamper(config, lambda sampling: requests.append(_shift(sampling)))
    sampled(config, {"unit": "ps", "start": float(requests[0]["start"]), "stride": 20})
    # The trajectory's attested first time (0 ps) is not on a grid starting at 10 ps.
    _refused_without_writes(tmp_path, capsys, config, "disagrees with its recorded exact grid")
    for path, content in saved.items():
        path.write_bytes(content)
    _tamper(config, lambda sampling: _shift(sampling, ends=True))
    # With the attested ends moved too, the saved evidence still holds the times it sampled.
    _refused_without_writes(
        tmp_path, capsys, config,
        "evidence covers sample ordinals 0–10 at 20–220 ps, not the 11 samples at 30–230 ps",
        "are off the resolved physical sampling grid")


@pytest.mark.parametrize("change", [
    # The grid moved 0.5 ps and 0.01 ps, with the attested trajectory times retained.
    lambda sampling: _shift(sampling, 0.5, configured=True),
    lambda sampling: _shift(sampling, 0.01, configured=True),
    # The window's attested edge frames rewritten to another stored time.
    lambda sampling: sampling["resolved"]["boundary"]["before"].update(stored_ps=15.),
    lambda sampling: sampling["resolved"]["boundary"]["first"].update(stored_ps=30.),
    # Another frame step and its stride, every dependent field rewritten (the configured stride is unchanged).
    lambda sampling: _shift(sampling, 0, step=4, configured=True),
    # Storage the format cannot have (XTC holds single-precision times).
    lambda sampling: (sampling["resolved"].update(storage="float64"), _shift(sampling, 0)),
    # A resolution past the end of the attested trajectory.
    lambda sampling: sampling["time_grid"].update(n_frames=sampling["time_grid"]["n_frames"] + 1),
])
def test_consistently_altered_dependent_receipt_fields_are_refused_without_writes(tmp_path, capsys, change):
    config = sampled(write_study(tmp_path), {"unit": "ps", "start": 15, "stride": 20})
    assert run("execute", config) == 0
    before = digests(tmp_path)
    receipts_ = {path: path.read_bytes() for path in (tmp_path / "results" / "replicas").glob(f"*/*/{runner.RECEIPT}")}
    _tamper(config, change)
    _refused_without_writes(tmp_path, capsys, config, "disagrees with its recorded exact grid")
    # Removing the altered receipts recovers: execution resolves again, to the evidence already saved.
    for path in receipts_:
        path.unlink()
    assert run("execute", config) == 0
    assert evidence(config) == {path: digest for path, digest in before.items() if "/evidence/" in f"/{path}"}
    assert {path: path.read_bytes() for path in receipts_} == receipts_
    assert run("statistics", config, "--output", tmp_path / "recovered") == 0


def test_a_resolution_on_another_trajectory_is_refused_without_writes(tmp_path, capsys):
    config = sampled(write_study(tmp_path), {"unit": "ps", "start": 15, "stride": 20})
    assert run("execute", config) == 0
    _tamper(config, lambda sampling: sampling.__setitem__("trajectory", "sha256:" + "0" * 64))
    before = digests(tmp_path)
    capsys.readouterr()
    assert run("statistics", config, "--output", tmp_path / "saved") == 2
    assert "resolved its physical sampling on another trajectory" in capsys.readouterr().err
    assert not (tmp_path / "saved").exists() and digests(tmp_path) == before
    # A trajectory whose timestamps changed resolves to another sample, and the saved evidence is not overwritten.
    trajectory = tmp_path / "plain_r1.xtc"
    _retimed(trajectory, tmp_path / "retimed.xtc", 5.)
    (tmp_path / "retimed.xtc").replace(trajectory)
    assert run("execute", config) == 2
    assert "Published evidence is invalid for the configured measurements and was left unchanged" in (
        capsys.readouterr().err)
    after = digests(tmp_path)
    assert {path: digest for path, digest in after.items() if "/evidence/" in f"/{path}"} == {
        path: digest for path, digest in before.items() if "/evidence/" in f"/{path}"}


def test_xtc_timestamps_are_read_from_frame_headers_without_decoding_coordinates(tmp_path, monkeypatch):
    from mdscope.core.sampling import time_grid

    config = write_study(tmp_path, times=lambda system, replica, index: 1e6 + 0.2 * index)
    decoded = [ts.time for ts in mda.Universe(str(tmp_path / "plain.pdb"), str(tmp_path / "plain_r1.xtc")).trajectory]
    universe = mda.Universe(str(tmp_path / "plain.pdb"), str(tmp_path / "plain_r1.xtc"))
    reads, reader = [], type(universe.trajectory)
    seek, step = reader._read_frame, reader._read_next_timestep
    monkeypatch.setattr(reader, "_read_frame", lambda self, frame: reads.append(frame) or seek(self, frame))
    monkeypatch.setattr(reader, "_read_next_timestep", lambda self, ts=None: reads.append("next") or step(self, ts))
    grid_ = time_grid(universe)
    assert grid_.method == "frame headers" and grid_.receipt()["read"] == "frame headers"
    np.testing.assert_array_equal(grid_.times, np.asarray(decoded, dtype=np.float64))
    # Only the first and last frames are decoded, to check the headers, and the reader is rewound.
    assert set(reads) - {"next"} <= {0, FRAMES - 1} and reads.count("next") <= 3
    monkeypatch.undo()
    # TRR has no header path here: every frame is decoded once, and the receipt says so.
    trr = tmp_path / "plain_r1.trr"
    with mda.Writer(str(trr), universe.atoms.n_atoms) as writer:
        for _ in universe.trajectory:
            writer.write(universe.atoms)
    other = time_grid(mda.Universe(str(tmp_path / "plain.pdb"), str(trr)))
    assert other.method == "decoded frames"
    np.testing.assert_array_equal(other.times, grid_.times)
    assert config.exists()


def test_an_xtc_header_that_disagrees_with_its_offsets_is_not_trusted(tmp_path):
    from mdscope.core.sampling import _xtc_header_times

    write_study(tmp_path, times=lambda system, replica, index: 10. * index)
    universe = mda.Universe(str(tmp_path / "plain.pdb"), str(tmp_path / "plain_r1.xtc"))
    reader = universe.trajectory
    np.testing.assert_array_equal(_xtc_header_times(reader), 10. * np.arange(FRAMES))
    offsets = list(reader._xdr.offsets)
    # An offset that does not start a frame header, and one past the end of the file.
    reader._xdr.offsets[1] = offsets[1] + 4
    assert _xtc_header_times(reader) is None
    reader._xdr.offsets[1] = (tmp_path / "plain_r1.xtc").stat().st_size
    assert _xtc_header_times(reader) is None


def _receipt(stored, request, format_="XTC"):
    grid_ = TimeGrid(format_, np.asarray(stored, dtype=np.float64))
    frames, times, report = resolve(request, grid_)
    return frames, {"request": request, "time_grid": grid_.receipt(), "resolved": report, "sample_times": list(times)}


@pytest.mark.parametrize("stored", [
    stored32(intended("2000000", "0.5", "0", "1", "0.5", 400)[1]),
    np.float32(2. ** 20 - 2.5 + 0.5 * np.arange(10)).astype(np.float64),  # across a float32 binade
    0.002 * np.arange(100_000),
    2. ** 30 - 3 + 1.5 * np.arange(6),  # double precision across a binade
])
def test_one_precision_policy_admits_what_resolution_reconstructed(stored):
    from mdscope.core.sampling import DecimalGrid, check_resolution, check_sampled_frames

    frames, receipt = _receipt(stored, ps(), "TNG")
    storage = representation_precision(stored)[0]
    exact = DecimalGrid.from_receipt(receipt["resolved"]["grid"])
    recorded = [float(exact.time(frame)) for frame in range(len(stored))]
    assert receipt["resolved"]["storage"] == storage and agrees(storage, stored, recorded)
    assert check_resolution(receipt, ps(), "r") == (frames, tuple(receipt["sample_times"]))
    check_sampled_frames(frames, receipt["sample_times"], np.arange(len(stored)), np.arange(len(stored)), stored)


def test_a_time_off_its_own_precision_is_refused_wherever_the_largest_precision_would_admit_it():
    """The review's case: 0–2 μs every 10 ps, 10 ns stride; the grid origin moved 0.01 ps."""
    from decimal import Decimal

    from mdscope.core.sampling import DecimalGrid, check_resolution, check_sampled_frames

    stored = stored32(10. * np.arange(200_001))
    request = ps(stride=10000)
    frames, receipt = _receipt(stored, request)
    assert representation_precision(stored)[1].max() == 0.0625
    exact = DecimalGrid.from_receipt(receipt["resolved"]["grid"])
    moved = DecimalGrid(exact.first_frame, exact.n_frames, exact.first_ps + Decimal("0.01"), exact.interval_ps)
    altered = _retained({**receipt, "resolved": {**receipt["resolved"], "grid": moved.receipt()}}, request)
    with pytest.raises(ValueError, match="disagrees with its recorded exact grid, its attested trajectory times"):
        check_resolution(altered, request, "r")
    ordinals = np.arange(altered["resolved"]["n_sampled"])
    sources = frames[0] + frames[2] * ordinals
    with pytest.raises(ValueError, match="time 0.0 ps of sample 0 is off the resolved physical sampling grid"):
        check_sampled_frames(frames, altered["sample_times"], ordinals, sources, stored[sources])
    # The same samples are admitted on the grid they were resolved on.
    check_sampled_frames(frames, receipt["sample_times"], ordinals, sources, stored[sources])


def test_saved_storage_must_be_one_the_format_and_its_attested_times_allow():
    from mdscope.core.sampling import _report, check_resolution, DecimalGrid

    request = ps(stride=20)
    frames, receipt = _receipt(10. * np.arange(24), request)
    assert check_resolution(receipt, request, "r")[0] == frames == (0, None, 2)
    exact = DecimalGrid.from_receipt(receipt["resolved"]["grid"])
    # XTC holds single-precision times only: a double-precision claim, however consistent, is refused.
    _, times, report = _report(request, exact, frames, "float64")
    with pytest.raises(ValueError, match="disagrees with its recorded exact grid"):
        check_resolution({**receipt, "resolved": report, "sample_times": list(times)}, request, "r")
    # Double-precision attested times are not single-precision storage.
    stored = 0.1 + 10. * np.arange(24)
    frames, receipt = _receipt(stored, request, "TNG")
    assert receipt["resolved"]["storage"] == "float64"
    _, times, report = _report(request, DecimalGrid.from_receipt(receipt["resolved"]["grid"]), frames, "float32")
    with pytest.raises(ValueError, match="disagrees with its recorded exact grid"):
        check_resolution({**receipt, "resolved": report, "sample_times": list(times)}, request, "r")


def test_every_saved_sample_is_held_to_its_source_frame_time_and_storage():
    from mdscope.core.sampling import check_resolution, check_sampled_frames

    stored = stored32(1e6 + 0.2 * np.arange(200))
    request = ps(stride=0.4)
    frames, receipt = _receipt(stored, request)
    frames, times = check_resolution(receipt, request, "r")
    ordinals = np.arange(100)
    sources = frames[0] + frames[2] * ordinals
    check_sampled_frames(frames, times, ordinals, sources, stored[sources])
    moved = stored[sources].copy()
    moved[50] = np.float32(moved[50] + 0.2)
    with pytest.raises(ValueError, match="time 1000020.1875 ps of sample 50 is off the resolved physical sampling"):
        check_sampled_frames(frames, times, ordinals, sources, moved)
    with pytest.raises(ValueError, match="source frames differ from the resolved physical sampling"):
        check_sampled_frames(frames, times, ordinals, sources + 1, stored[sources + 1])
    with pytest.raises(ValueError, match="not the single-precision values its resolution records"):
        check_sampled_frames(frames, times, ordinals, sources, stored[sources] + 2. ** -20)


def test_saved_only_inference_holds_every_saved_frame_to_the_resolution(tmp_path, monkeypatch, capsys):
    from mdscope.core import evidence_io

    config = sampled(write_study(tmp_path), {"unit": "ps", "start": 15, "stride": 20})
    assert run("execute", config) == 0
    held, verify = [], evidence_io.verify_frame_grid
    monkeypatch.setattr(evidence_io, "verify_frame_grid",
                        lambda manifest, root, check, **kw: held.append(manifest.grid_sha256)
                        or verify(manifest, root, check, **kw))
    assert run("statistics", config, "--output", tmp_path / "saved") == 0
    assert held and len(set(held)) == 1  # every replica sampled the same frames at the same times
    # A saved sample off the resolution, which the window's ends do not show, is refused without writes.
    before = digests(tmp_path)
    capsys.readouterr()
    from mdscope.core import sampling

    monkeypatch.setattr(sampling, "check_sampled_frames", lambda *args: (_ for _ in ()).throw(
        ValueError("time 100 ps of sample 4 is off the resolved physical sampling grid")))
    assert run("statistics", config, "--output", tmp_path / "off") == 2
    assert "sample 4 is off the resolved physical sampling grid" in capsys.readouterr().err
    assert not (tmp_path / "off").exists() and digests(tmp_path) == before


# Timestamp resource admission ---------------------------------------------------------------------------------------

class _Enormous:
    """An XTC reader of a billion frames that fails on any read, offset or time."""

    format = "XTC"
    n_atoms = 1

    def __len__(self):
        return 10 ** 9

    def __getattr__(self, name):
        pytest.fail(f"an enormous trajectory was read ({name}) before its timestamps were admitted")


def test_an_enormous_trajectory_is_refused_before_any_timestamp_array_exists():
    import tracemalloc
    from types import SimpleNamespace

    from mdscope.core.sampling import TIMESTAMP_BUDGET_BYTES, time_grid

    tracemalloc.start()
    with pytest.raises(ValueError, match=f"plain/r1: resolving physical sampling on 1000000000 stored frames needs "
                                         f"about 96000000000 bytes of timestamps, beyond the {TIMESTAMP_BUDGET_BYTES}"
                                         "-byte timestamp bound; use frames.unit: frame"):
        time_grid(SimpleNamespace(trajectory=_Enormous()), "plain/r1")
    assert tracemalloc.get_traced_memory()[1] < 1 << 20
    tracemalloc.stop()
    with pytest.raises(ValueError, match="beyond the .*-byte timestamp bound"):
        resolve(ps(), SimpleNamespace(format="XTC", times=np.broadcast_to(np.float64(0), 10 ** 9)))


def test_timestamps_are_admitted_up_to_their_bound_and_a_saved_resolution_needs_none(tmp_path, monkeypatch, capsys):
    from mdscope.core import sampling

    config = sampled(write_study(tmp_path), {"unit": "ps", "start": 15, "stride": 20})
    monkeypatch.setattr(sampling, "TIMESTAMP_BUDGET_BYTES", sampling.TIMESTAMP_BYTES_PER_FRAME * FRAMES - 1)
    capsys.readouterr()
    assert run("execute", config) == 2
    assert (f"plain/r1: resolving physical sampling on {FRAMES} stored frames needs about "
            f"{sampling.TIMESTAMP_BYTES_PER_FRAME * FRAMES} bytes") in capsys.readouterr().err
    assert not digests(tmp_path)
    monkeypatch.setattr(sampling, "TIMESTAMP_BUDGET_BYTES", sampling.TIMESTAMP_BYTES_PER_FRAME * FRAMES)
    assert run("execute", config) == 0
    before = digests(tmp_path)
    # A saved resolution, saved-only inference and topology-only planning read no timestamps.
    monkeypatch.setattr(sampling, "TIMESTAMP_BUDGET_BYTES", 0)
    assert run("execute", config) == 0 and digests(tmp_path) == before
    assert run("statistics", config, "--output", tmp_path / "saved") == 0
    assert run("plan", config, "--bind") == 0


# Saved windows are complete: every frame of the requested window and no other ------------------------------------

WINDOWS = [
    # Omitted bounds, bounds between frames, exact bounds, a single-frame window and a stop past the end.
    (10. * np.arange(24), {}),
    (10. * np.arange(24), {"start": 15, "stop": 95}),
    (10. * np.arange(24), {"start": 20, "stop": 50, "stride": 10}),
    (10. * np.arange(24), {"start": 20, "stop": 25}),
    (10. * np.arange(24), {"start": 100, "stop": 1000, "stride": 30}),
    # Another replica's interval and origin under the same requests.
    (15 + 5. * np.arange(40), {"start": 15, "stop": 95}),
    (15 + 5. * np.arange(40), {"start": 20, "stop": 50, "stride": 10}),
    # Single-precision times at 1 μs, where a frame's precision is ±1/16 ps.
    (stored32(1e6 + 0.5 * np.arange(60)), {"start": 1000002.25, "stop": 1000010.5}),
]
BOUNDS = [None, 0, 5, 10, 15, 19.99, 20, 25, 50, 50.01, 95, 100, 230, 1000, 1000002, 1000002.5, 1000010.5, 1000011]


@pytest.mark.parametrize("stored,window", WINDOWS)
def test_a_saved_window_is_admitted_for_exactly_the_requests_that_resolve_to_it(stored, window):
    """Oracle: a retained resolution is admitted under another request only if resolution gives it exactly."""
    from mdscope.core.sampling import check_resolution

    request = ps(**window)
    frames, receipt = _receipt(stored, request)
    assert check_resolution(receipt, request, "r") == (frames, tuple(receipt["sample_times"]))
    compared = 0
    for start in BOUNDS:
        for stop in BOUNDS:
            try:
                other = ps(**{**window, "start": start, "stop": stop})
            except ValueError:
                continue  # start not before stop
            retained = _retained(receipt, other)
            try:
                same = resolve(other, TimeGrid("XTC", stored))
                same = same[0] == frames and same[2] == retained["resolved"]
            except ValueError:
                same = False  # an empty or ambiguous window
            try:
                admitted = check_resolution(retained, other, "r") == (frames, tuple(retained["sample_times"]))
            except ValueError:
                admitted = False
            assert admitted == same, (start, stop)
            compared += 1
    assert compared > 100


def test_a_saved_window_widened_beyond_its_attested_edge_is_refused_without_writes(tmp_path, capsys):
    """The review's case: a stop moved past the first excluded frame, with the grid and slice retained."""
    config = sampled(write_study(tmp_path), {"unit": "ps", "stop": 95})
    assert run("execute", config) == 0
    assert {receipt["frames"][1] for receipt in receipts(config).values()} == {10}
    widened = canonical_request({"unit": "ps", "stop": 200})
    _tamper(config, lambda sampling: sampling.update(_retained(sampling, widened)))
    sampled(config, {"unit": "ps", "stop": 200})
    # The first excluded frame (10, at 100 ps) is attested before the widened stop: 20 frames lie in the window.
    _refused_without_writes(tmp_path, capsys, config, "disagrees with its recorded exact grid, its attested "
                                                      "trajectory times or its requested window")


# Interrupted physical-time streams --------------------------------------------------------------------------------

def _interrupted(tmp_path, monkeypatch, frames):
    """A study interrupted after its first committed part (four samples per part)."""
    from mdscope.pipeline import streaming

    config = sampled(write_study(tmp_path), frames)
    edit(config, lambda cfg: cfg.setdefault("execution", {}).update(chunk_frames=4))
    save = streaming.atomic_json

    def fail_second_commit(path, checkpoint):
        if checkpoint.get("next_part") == 2:
            raise OSError("injected checkpoint write failure")
        save(path, checkpoint)

    with monkeypatch.context() as patch:
        patch.setattr(streaming, "atomic_json", fail_second_commit)
        assert run("execute", config) == 2  # the injected OSError is reported, not raised
    checkpoints = list((tmp_path / "results").rglob("stream/checkpoint.json"))
    assert checkpoints and all(json_of(path)["next_part"] == 1 for path in checkpoints)
    return config


def json_of(path):
    import json

    return json.loads(path.read_text())


def test_committed_checkpoint_parts_are_held_to_the_resolution_before_anything_is_pruned(tmp_path, monkeypatch):
    from dataclasses import replace

    from mdscope.config import load_config, resolve_config
    from mdscope.pipeline.observers import build_observers
    from mdscope.pipeline.streaming import run_replica

    config = _interrupted(tmp_path, monkeypatch, {"unit": "ps", "start": 15, "stride": 20})
    cfg = load_config(config)
    inputs = next(iter(runner.replicas(cfg, config.parent)))
    plan, _, open_trajectory, root, receipt = runner.plan_study_replica(cfg, config.parent, resolve_config(cfg),
                                                                          inputs)
    assert plan.sample_times == (20., 20., "float32") and (root / "stream" / "checkpoint.json").exists()
    before = digests(tmp_path)
    admitted = []
    # The same frames and trajectory (one source identity), on a grid 0.01 ps later.
    moved = replace(plan, sample_times=(20.01, 20., "float32"))
    with pytest.raises(ValueError, match="Committed evidence part .* is missing or damaged: Committed part time 20.0 "
                                         "ps of sample 0 is off the resolved physical sampling grid"):
        run_replica(moved, build_observers(moved), open_trajectory, root, chunk_frames=4, encoding="npy",
                    admitted=lambda: admitted.append(True))
    assert not admitted and digests(tmp_path) == before
    # On its own resolution the stream resumes and publishes.
    run_replica(plan, build_observers(plan), open_trajectory, root, chunk_frames=4, encoding="npy",
                admitted=lambda: admitted.append(True))
    assert admitted == [True] and not (root / "stream").exists() and receipt["sampling"]["sample_times"] == [
        20., 20., "float32"]


def test_the_input_receipt_is_written_only_after_its_interrupted_stream_is_verified(tmp_path, monkeypatch, capsys):
    config = _interrupted(tmp_path, monkeypatch, {"unit": "ps", "start": 15, "stride": 20})
    replicas_root = tmp_path / "results" / "replicas"
    receipts_ = sorted(replicas_root.glob(f"*/*/{runner.RECEIPT}"))
    for path in receipts_:
        path.unlink()
    part = sorted(replicas_root.glob("plain/r1/stream/parts/*/*/*/evidence.pack"))[0]
    part.write_bytes(part.read_bytes()[:-8])  # a damaged committed part
    before = digests(tmp_path)
    capsys.readouterr()
    assert run("execute", config) == 2
    assert "is missing or damaged" in capsys.readouterr().err
    assert digests(tmp_path) == before and not (replicas_root / "plain" / "r1" / runner.RECEIPT).exists()


# Resolution never materializes a long list of equally minimal candidates -------------------------------------------

def test_an_ambiguous_wide_precision_is_refused_without_listing_its_candidates():
    import tracemalloc

    # One double-precision time at 10¹⁵ ps is known to ±2.3 × 10⁵ ps: about 465,000 whole numbers fit.
    stored = np.array([1e15])
    assert representation_precision(stored)[1][0] > 2e5
    tracemalloc.start()
    with pytest.raises(ValueError, match="consistent with more than one decimal time grid"):
        resolve(ps(), TimeGrid("TNG", stored))
    assert tracemalloc.get_traced_memory()[1] < 1 << 20
    tracemalloc.stop()
