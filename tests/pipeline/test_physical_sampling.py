"""Sampling source frames by index or by physical time on the trajectory's stored timestamps."""
import MDAnalysis as mda
import numpy as np
import pytest
import yaml

from mdscope import cli
from mdscope.core.sampling import TimeGrid, canonical_request, resolve, tolerance_ps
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


def test_single_precision_timestamps_resolve_within_the_documented_tolerance():
    stored = np.float32(1e5 + 0.2 * np.arange(1000)).astype(np.float64)  # XTC stores float32 times
    assert np.abs(np.diff(stored) - 0.2).max() > 1e-6
    frames, _, _ = resolve(ps(start=100000.4, stride=1), grid(stored))
    assert frames == (2, None, 5)
    assert tolerance_ps(stored) == pytest.approx(stored.max() * 2 ** -20)


def test_equivalent_requests_resolve_to_different_slices_on_different_saved_intervals():
    request = ps(start=20, stop=100, stride=20)
    every_10 = resolve(request, grid(10. * np.arange(24)))
    every_5_offset = resolve(request, grid(15 + 5. * np.arange(24)))
    assert every_10[0] == (2, 10, 2) and every_5_offset[0] == (1, 17, 4)
    for frames, (first, interval, _), _ in (every_10, every_5_offset):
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
    out = capsys.readouterr().out
    assert out.count("produced 0") == 4
    assert out.count("→ frames [2:20:2], 9 sampled from 20 to 180 ps; stored 24 frames 0–230 ps every 10 ps, "
                     "sampled every 20 ps; requested start falls between stored frames") == 4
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
    lines = {line.split(":")[0]: line for line in capsys.readouterr().out.splitlines() if "→ frames" in line}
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
    plan, _, open_trajectory, _, root, receipt = runner.plan_study_replica(cfg, config.parent, resolve_config(cfg),
                                                                          inputs)
    tolerance = tolerance_ps(10. * np.arange(FRAMES))
    assert plan.frames == (0, None, 2) and receipt["sampling"]["sample_times"] == [0., 20., tolerance]
    assert plan.sample_times == (0., 20., tolerance)
    shifted = replace(plan, sample_times=(0., 30., tolerance))
    with pytest.raises(ValueError, match="time 20.0 ps is off the resolved physical sampling grid"):
        run_replica(shifted, build_observers(shifted), open_trajectory, root, chunk_frames=8, encoding="npy")


def _retimed(source, destination, shift):
    """A copy of ``source`` with every stored timestamp moved by ``shift`` ps."""
    universe = mda.Universe(str(source.with_name(source.name.split("_")[0] + ".pdb")), str(source))
    with mda.Writer(str(destination), universe.atoms.n_atoms) as writer:
        for ts in universe.trajectory:
            ts.time = ts.time + shift
            writer.write(universe.atoms)


@pytest.mark.parametrize("shift,accepted", [(0., True), (5., False)])
def test_unwrapped_msd_frames_must_carry_the_sampled_times(tmp_path, capsys, shift, accepted):
    config = write_study(tmp_path)

    def change(cfg):
        cfg["frames"] = {"unit": "ps", "start": 20, "stride": 20}
        cfg["analyses"]["displacement"] = {"multi_origin_msd": {"msd": {"anchors": "@heads"}}}
        for system, spec in cfg["systems"].items():
            for replica, item in spec["replicas"].items():
                item["msd_trajectory"] = f"{system}_{replica}_unwrapped.xtc"
                _retimed(tmp_path / item["trajectory"], tmp_path / item["msd_trajectory"], shift)

    edit(config, change)
    capsys.readouterr()
    assert run("execute", config) == (0 if accepted else 2)
    if not accepted:
        assert "Alternate MSD source physical sampling times differ" in capsys.readouterr().err
        assert not list((tmp_path / "results").rglob("evidence/multi_origin_msd/*"))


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
        with pytest.raises(OSError, match="injected"):
            run("execute", physical)
    assert list((physical.parent / "results").rglob("stream/checkpoint.json"))
    assert run("execute", physical) == 0
    assert not list((physical.parent / "results").rglob("stream"))
    assert evidence(physical) == evidence(frame)
