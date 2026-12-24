"""A system's estimates and its contrasts never depend on which other systems are configured."""
from dataclasses import replace
from types import SimpleNamespace

import numpy as np
import pytest

from mdscope.contracts.measurements import MeasurementKey
from mdscope.contracts.outputs import PhysicalWindow
from mdscope.contracts.statistics import InferencePolicy
from mdscope.statistics.common import system_windows
from mdscope.statistics.scalar import infer_scalar

POLICY = InferencePolicy(draws=120, block_frames=3, min_effective=4, min_blocks=3)
KEY = MeasurementKey("synthetic", "default", "fixture")
# Physical coverage of each system's replicas, in ps: c is the shortest.
STOPS = {"a": 59, "b": 59, "c": 29}


def _series(systems, stops=STOPS):
    for system in systems:
        k = "abc".index(system)
        times = np.arange(stops[system] + 1, dtype=float)
        for replica in range(3):
            rng = np.random.default_rng((k, replica))  # one stream per replica, whatever its length
            values = k + .3 * replica + .02 * times + rng.normal(0, .5, times.size)
            yield ((system, f"r{replica}"), times, values, np.zeros(times.size, np.uint8),
                   f"grid-{system}-{replica}", f"receipt-{system}-{replica}")


def _windows(systems, stops=STOPS):
    manifests = {(system, f"r{replica}"): SimpleNamespace(window=PhysicalWindow(0, stops[system]))
                 for system in systems for replica in range(3)}
    return system_windows(manifests, POLICY)


def _identity(systems):
    # Adapters end their identity with one entry per admitted replica, keyed by (system, replica).
    return ("fixture", [((system, f"r{replica}"), f"receipt-{system}-{replica}")
                        for system in systems for replica in range(3)])


def _infer(systems, contrasts, stops=STOPS):
    return list(infer_scalar(KEY, ("g",), "Å", _windows(systems, stops), _series(systems, stops), POLICY,
                             _identity(systems), contrasts))


def test_a_shorter_added_system_changes_no_other_window():
    assert _windows(("a", "b")) == {"a": PhysicalWindow(0, 59), "b": PhysicalWindow(0, 59)}
    assert _windows(("a", "b", "c")) == {**_windows(("a", "b")), "c": PhysicalWindow(0, 29)}


def test_adding_a_system_leaves_every_other_record_unchanged():
    pair = _infer(("a", "b"), (("a", "b"),))
    extended = _infer(("a", "b", "c"), (("a", "b"), ("a", "c")))
    kept = [r for r in extended if "c" not in (r.system, r.reference_system)
            and (r.replica is None or r.replica[0] != "c")]
    assert kept == pair
    assert any(r.record_kind == "contrast" and r.uncertainty_status == "supported" for r in pair)


def test_a_contrast_uses_the_window_its_two_systems_share():
    records = _infer(("a", "b", "c"), (("a", "c"),))
    systems = {r.system: r for r in records if r.record_kind == "system"}
    contrast, = (r for r in records if r.record_kind == "contrast")
    assert systems["a"].window == PhysicalWindow(0, 59) and systems["c"].window == PhysicalWindow(0, 29)
    assert contrast.window == PhysicalWindow(0, 29)
    # The contrast is a's estimate over c's coverage, not a's full-window estimate.
    short = {"a": 29, "b": 59, "c": 29}
    alone = {r.system: r for r in _infer(("a", "c"), (), short) if r.record_kind == "system"}
    assert contrast.value == pytest.approx(alone["c"].value - alone["a"].value)
    assert contrast.value != pytest.approx(systems["c"].value - systems["a"].value)


def test_a_contrast_without_shared_coverage_is_reported_not_fatal():
    from mdscope.statistics.common import NO_SHARED_COVERAGE, covered_contrasts

    windows = {"a": PhysicalWindow(0, 50), "b": PhysicalWindow(60, 100), "c": PhysicalWindow(0, 100)}
    reported = []
    kept = covered_contrasts((("a", "b"), ("a", "c")), windows, lambda pair, reason: reported.append((pair, reason)))
    assert kept == (("a", "c"),) and reported == [(("a", "b"), NO_SHARED_COVERAGE)]
    with pytest.raises(ValueError, match=NO_SHARED_COVERAGE):
        covered_contrasts((("a", "b"),), windows)


def _episodes(tmp_path, frames, steps=None, contrasts=(), incompatible=None, *, adaptive=False):
    from tests.statistics.test_derived import CONTACTS, POLICY, _contact_sources, _episode_requests

    from mdscope.statistics.derived import infer_episodes

    rng = np.random.default_rng(5)
    presence = {replica: (rng.random((80, 2)) < .6).astype(int)[:n] for replica, n in frames.items()}
    times = {replica: np.arange(n) * (steps or {}).get(replica[0], 1.) for replica, n in frames.items()}
    sources = _contact_sources(tmp_path, presence, times=times)
    runs = _episode_requests(survival={"estimator": "event_survival_function", "horizon_ps": 6},
                             rmst={"estimator": "restricted_mean_episode_duration", "horizon_ps": 6})
    policy = replace(POLICY, draws=None) if adaptive else POLICY
    return {name: list(infer_episodes(run, CONTACTS, sources, policy, contrasts=contrasts, incompatible=incompatible))
            for name, run in runs.items()}


def test_adaptive_episode_intervals_keep_replica_cluster_draws_and_exact_reversal(tmp_path):
    frames = {(system, replica): 80 for system in ("X", "Y") for replica in ("1", "2")}
    records = _episodes(tmp_path, frames, contrasts=(("X", "Y"), ("Y", "X")), adaptive=True)
    for rows in records.values():
        forward = {(r.group, r.metric_coordinate): r for r in rows if r.reference_system == "X"}
        reverse = {(r.group, r.metric_coordinate): r for r in rows if r.reference_system == "Y"}
        assert forward.keys() == reverse.keys()
        assert any(r.bootstrap_precision is not None for r in forward.values())
        for coordinate, row in forward.items():
            if row.confidence_interval is None:
                continue
            back = reverse[coordinate]
            assert row.interval_method == "direct_replica_cluster_percentile"
            assert row.bootstrap_draws == back.bootstrap_draws
            assert back.confidence_interval == tuple(-bound for bound in row.confidence_interval[::-1])


def test_episode_records_do_not_depend_on_another_systems_cadence_or_length(tmp_path):
    from mdscope.statistics.derived import EPISODE_CADENCE

    pair = {("X", "1"): 80, ("X", "2"): 80, ("Y", "1"): 80, ("Y", "2"): 80}
    alone = _episodes(tmp_path / "pair", pair, contrasts=(("X", "Y"),))
    reported = []
    # Z is shorter and sampled every 2 ps: it no longer shortens X and Y or refuses their inference.
    extended = _episodes(tmp_path / "three", {**pair, ("Z", "1"): 30, ("Z", "2"): 30}, {"Z": 2.},
                         (("X", "Y"), ("X", "Z")), lambda found, reason: reported.append((found, reason)))
    for name, records in alone.items():
        kept = [r for r in extended[name] if "Z" not in (r.system, r.reference_system)]
        assert kept == records, name
        assert any(r.record_kind == "contrast" for r in records)
    assert reported and set(reported) == {(("X", "Z"), EPISODE_CADENCE)}


def test_episode_contrasts_are_recomputed_on_the_shared_window(tmp_path):
    unequal = _episodes(tmp_path / "unequal", {("X", "1"): 80, ("X", "2"): 80, ("Y", "1"): 50, ("Y", "2"): 50},
                        contrasts=(("X", "Y"),))
    truncated = _episodes(tmp_path / "truncated", {("X", "1"): 50, ("X", "2"): 50, ("Y", "1"): 50, ("Y", "2"): 50},
                          contrasts=(("X", "Y"),))
    for name, records in unequal.items():
        systems = {r.system: r for r in records if r.record_kind == "system"}
        assert systems["X"].window == PhysicalWindow(0, 79) and systems["Y"].window == PhysicalWindow(0, 49)
        contrasts = [r for r in records if r.record_kind == "contrast"]
        expected = [r for r in truncated[name] if r.record_kind == "contrast"]
        assert contrasts and all(r.window == PhysicalWindow(0, 49) for r in contrasts)
        # X re-extracted on [0, 49] ps: the same values as X saved only for that window.
        assert [(r.metric_coordinate, r.value) for r in contrasts] == [(r.metric_coordinate, r.value)
                                                                       for r in expected], name


def _displacement(tmp_path, replicas, estimator, contrasts=(), incompatible=None):
    from tests.analyses.test_displacement import request, run, saved, trajectory

    from mdscope.statistics.displacement import infer_displacement

    req = request(estimator)
    sources = {}
    for (system, rid), (speed, size, dt) in replicas.items():
        root = tmp_path / system / rid
        planned, _ = run((req,), root, replica=(system, rid),
                         opener=lambda speed=speed, size=size, dt=dt: trajectory(speed, n=size, dt=dt))
        sources.update(saved(root, req, planned))
    return list(infer_displacement(req, sources, contrasts=contrasts, incompatible=incompatible))


@pytest.mark.parametrize("estimator", ["multi_origin_msd", "diffusion_coefficient"])
def test_displacement_records_do_not_depend_on_other_systems(tmp_path, estimator):
    pair = {("one", "r1"): (1, 8, 1.), ("one", "r2"): (2, 8, 1.), ("two", "r1"): (3, 8, 1.)}
    alone = _displacement(tmp_path / "pair", pair, estimator, (("one", "two"),))
    reported = []
    extended = _displacement(tmp_path / "three", {**pair, ("three", "r1"): (1, 12, 2.)}, estimator,
                             (("one", "two"), ("one", "three")), lambda found, reason: reported.append(found))
    kept = [r for r in extended if "three" not in (r.system, r.reference_system)]
    assert kept == alone and any(r.record_kind == "contrast" for r in alone)
    if estimator == "multi_origin_msd":
        # A longer system sampled at another lag interval adds no lags to the others; its contrast is reported.
        assert {r.metric_coordinate for r in alone} == {(float(i),) for i in range(8)}
        assert set(reported) == {("one", "three")}


@pytest.mark.parametrize("estimator", ["multi_origin_msd", "diffusion_coefficient"])
def test_displacement_contrasts_are_recomputed_on_the_shared_window(tmp_path, estimator):
    unequal = _displacement(tmp_path / "unequal", {("one", "r1"): (1, 12, 1.), ("two", "r1"): (3, 8, 1.)},
                            estimator, (("one", "two"),))
    truncated = _displacement(tmp_path / "truncated", {("one", "r1"): (1, 8, 1.), ("two", "r1"): (3, 8, 1.)},
                              estimator, (("one", "two"),))
    contrasts = [r for r in unequal if r.record_kind == "contrast"]
    expected = [r for r in truncated if r.record_kind == "contrast"]
    assert contrasts and {r.window for r in contrasts} == {PhysicalWindow(0, 7)}
    assert [(r.group, r.metric_coordinate) for r in contrasts] == [(r.group, r.metric_coordinate) for r in expected]
    for found, oracle in zip(contrasts, expected, strict=True):
        assert found.value == (None if oracle.value is None else pytest.approx(oracle.value))


def test_a_conditional_mean_contrast_counts_its_support_on_the_shared_window(tmp_path):
    from tests.statistics.test_derived import POLICY, _dssp_sasa

    from mdscope.contracts.statistics import ConditionalSupport
    from mdscope.statistics.derived import infer_paired

    # X is in the helix state only after 4 ps; Y covers only [0, 3] ps. On the shared window X's
    # frames are labelled but never in state: the contrast's X side is a state absence, not a crash.
    labels = {("X", "1"): "EEEEHHHH", ("X", "2"): "EEEEHHHH", ("Y", "1"): "HEHE", ("Y", "2"): "HHEE"}
    areas = {replica: np.arange(len(codes), dtype=float) + 1 for replica, codes in labels.items()}
    request, parents, sources = _dssp_sasa(tmp_path, labels, areas)
    records = [r for r in infer_paired(request, parents, sources, POLICY, contrasts=(("X", "Y"),))
               if not r.metric_coordinate]
    systems = {r.system: r for r in records if r.record_kind == "system"}
    contrast, = (r for r in records if r.record_kind == "contrast")
    assert systems["X"].window == PhysicalWindow(0, 7) and systems["X"].conditional_support.status == "supported"
    assert contrast.window == PhysicalWindow(0, 3) and contrast.value is None
    # Counted on [0, 3] ps, where X never enters the state: only Y contributes, and the contrast is not
    # labelled supported from X's full-window counts.
    assert contrast.conditional_support == ConditionalSupport(8, 4, 8, 4, "incomplete_support")
    assert contrast.contributing_replicas == (("Y", "1"), ("Y", "2"))


def test_figure_planning_compares_windows_per_system_or_contrast_panel(tmp_path):
    from mdscope.reporting.saved_products import panel_windows_agree, read_statistics_inventory
    from mdscope.statistics.manifest import write_statistics

    # Group g holds a contrast on the shared window; group h has none (an unsupported comparison).
    records = [*_infer(("a", "c"), (("a", "c"),)),
               *(replace_group(r, ("h",)) for r in _infer(("a", "c"), ()))]
    write_statistics(tmp_path / "stats", records)
    _, _, inventory = read_statistics_inventory(tmp_path / "stats", budget_bytes=8 << 20)
    g, h = (next(item for key, item in inventory.items() if key[1] == group) for group in (("g",), ("h",)))
    assert g["windows"] == {("a", None): PhysicalWindow(0, 59), ("c", None): PhysicalWindow(0, 29),
                            ("c", "a"): PhysicalWindow(0, 29)}
    assert set(h["windows"]) == {("a", None), ("c", None)}
    # The two groups hold different window sets, but every panel keeps one window: a figure is planned.
    assert panel_windows_agree((g, h))
    assert not panel_windows_agree((g, {"windows": {("a", None): PhysicalWindow(0, 29)}}))


def replace_group(record, group):
    from dataclasses import replace

    return replace(record, group=group)


def test_a_disjoint_state_conditioned_pair_is_reported_and_both_systems_kept(tmp_path):
    from tests.statistics.test_derived import POLICY, _dssp_sasa

    from mdscope.statistics.common import NO_SHARED_COVERAGE
    from mdscope.statistics.derived import infer_paired

    labels = {("X", "1"): "HEHE", ("X", "2"): "HHEE", ("Y", "1"): "HEHE", ("Y", "2"): "EHHE"}
    areas = {replica: np.arange(4, dtype=float) + 1 for replica in labels}
    # X covers 0-3 ps and Y 10-13 ps: no shared coverage.
    frames = {replica: np.arange(4) + (10 if replica[0] == "Y" else 0) for replica in labels}
    request, parents, sources = _dssp_sasa(tmp_path, labels, areas, frames=frames)
    reported = []
    records = list(infer_paired(request, parents, sources, POLICY, contrasts=(("Y", "X"),),
                                incompatible=lambda pair, reason: reported.append((pair, reason))))
    standalone = list(infer_paired(request, parents, sources, POLICY))
    assert reported == [(("Y", "X"), NO_SHARED_COVERAGE)] and records == standalone
    assert {r.system for r in records if r.record_kind == "system"} == {"X", "Y"}
    with pytest.raises(ValueError, match=NO_SHARED_COVERAGE):
        list(infer_paired(request, parents, sources, POLICY, contrasts=(("X", "Y"),)))


def _offset_episodes(tmp_path, contrasts, incompatible):
    from tests.statistics.test_derived import CONTACTS, POLICY, _contact_sources, _episode_requests

    from mdscope.statistics.derived import infer_episodes

    # One cadence (10 ps) on offset grids: X's window is 5-200 ps and Y's 196-396 ps. They overlap on
    # 196-200 ps, where X/2 (samples at 195 and 205 ps) has none. Z shares X/1's grid.
    starts = {("X", "1"): 0, ("X", "2"): 5, ("Y", "1"): 196, ("Y", "2"): 196, ("Z", "1"): 0, ("Z", "2"): 0}
    rng = np.random.default_rng(8)
    presence = {replica: (rng.random((21, 2)) < .6).astype(int) for replica in starts}
    times = {replica: start + 10. * np.arange(21) for replica, start in starts.items()}
    sources = _contact_sources(tmp_path, presence, times=times)
    run = _episode_requests(rmst={"estimator": "restricted_mean_episode_duration", "horizon_ps": 30})["rmst"]
    return list(infer_episodes(run, CONTACTS, sources, POLICY, contrasts=contrasts, incompatible=incompatible))


def test_an_episode_pair_window_without_samples_is_reported_and_the_rest_completes(tmp_path):
    from mdscope.statistics.derived import EPISODE_EMPTY

    reported = []
    records = _offset_episodes(tmp_path / "all", (("X", "Y"), ("X", "Z")),
                               lambda pair, reason: reported.append((pair, reason)))
    assert reported and set(reported) == {(("X", "Y"), EPISODE_EMPTY)}
    assert {(r.reference_system, r.system) for r in records if r.record_kind == "contrast"} == {("X", "Z")}
    standalone = _offset_episodes(tmp_path / "alone", (), None)
    assert [r for r in records if r.record_kind != "contrast"] == standalone
    assert {r.system for r in standalone if r.record_kind == "system"} == {"X", "Y", "Z"}


@pytest.mark.parametrize("requested", [(("Z", "X"),), (("X", "Z"), ("Z", "X"))])
def test_incompatible_cadences_are_reported_in_the_requested_order(tmp_path, requested):
    from mdscope.statistics.derived import EPISODE_CADENCE
    from mdscope.statistics.displacement import LAG_CADENCE

    frames = {("X", "1"): 40, ("X", "2"): 40, ("Z", "1"): 40, ("Z", "2"): 40}
    reported = []
    _episodes(tmp_path / "episodes", frames, {"Z": 2.}, requested, lambda pair, reason: reported.append((pair, reason)))
    groups = len(reported) // len(requested)
    assert groups and reported == [(pair, EPISODE_CADENCE) for _ in range(groups) for pair in requested]
    order = tuple(tuple("one" if system == "X" else "three" for system in pair) for pair in requested)
    reported.clear()
    _displacement(tmp_path / "msd", {("one", "r1"): (1, 8, 1.), ("three", "r1"): (1, 12, 2.)}, "multi_origin_msd",
                  order, lambda pair, reason: reported.append((pair, reason)))
    groups = len(reported) // len(order)
    assert groups and reported == [(pair, LAG_CADENCE) for _ in range(groups) for pair in order]


def test_episode_cluster_tables_are_shared_and_pair_units_are_charged(tmp_path, monkeypatch):
    from mdscope.statistics import derived

    frames = {(system, rid): 80 if system != "Y" else 50 for system in ("X", "Y", "W") for rid in ("1", "2")}
    keys, charged = [], []
    draw_key, charge = derived.draw_key, derived._pair_charge
    monkeypatch.setattr(derived, "draw_key", lambda *a: keys.append(a[-1]) or draw_key(*a))
    monkeypatch.setattr(derived, "_pair_charge", lambda *a: charged.append(a[1]) or charge(*a))
    records = _episodes(tmp_path / "shared", frames, contrasts=(("X", "W"), ("W", "X"), ("X", "Y"), ("W", "Y")))
    groups = len({r.group for r in records["rmst"]})
    tables = keys.count("replica_clusters")
    # Per identity and run: three own tables, then X and W redrawn once on Y's window (shared by
    # X−Y and W−Y); X−W reuses the own tables of both systems.
    assert tables == 2 * groups * (3 + 2)
    # Every contrast unit is charged at admission, on its pair window.
    assert set(charged) == {PhysicalWindow(0, 79), PhysicalWindow(0, 49)}
    # Contrast units that cannot fit are refused before any column is decoded.
    monkeypatch.setattr(derived, "_pair_charge", lambda *a: 1 << 40)
    monkeypatch.setattr(derived, "_column", lambda *a: pytest.fail("decoded before admission"))
    with pytest.raises(ValueError, match="Episode inference need"):
        _episodes(tmp_path / "refused", frames, contrasts=(("X", "Y"),))
