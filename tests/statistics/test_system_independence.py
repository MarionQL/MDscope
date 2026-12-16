"""A system's estimates and its contrasts never depend on which other systems are configured."""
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
