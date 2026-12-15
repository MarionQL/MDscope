"""Several ordered contrasts in one inference share each system's draws and change no other record."""
from itertools import permutations

import numpy as np
import pytest

from mdscope.contracts.outputs import PhysicalWindow
from mdscope.contracts.measurements import MeasurementKey
from mdscope.contracts.statistics import InferencePolicy
from mdscope.statistics import scalar
from mdscope.statistics.common import check_contrasts
from mdscope.statistics.scalar import infer_scalar, ordered_contrast

SYSTEMS = ("a", "b", "c")
POLICY = InferencePolicy(draws=120, block_frames=3, min_effective=4, min_blocks=3)
KEY = MeasurementKey("synthetic", "default", "fixture")
CONTRASTS = (("a", "b"), ("a", "c"), ("b", "a"))


def _series():
    times = np.arange(60, dtype=float)
    rng = np.random.default_rng(7)
    for k, system in enumerate(SYSTEMS):
        for replica in range(3):
            values = k + .3 * replica + rng.normal(0, .5, times.size)
            yield ((system, f"r{replica}"), times, values, np.zeros(times.size, np.uint8),
                   f"grid-{system}-{replica}", f"receipt-{system}-{replica}")


def _infer(contrasts):
    return list(infer_scalar(KEY, ("g",), "Å", PhysicalWindow(0, 59), _series(), POLICY, "oracle", contrasts))


def test_system_draws_are_computed_once_and_shared_by_every_contrast(monkeypatch):
    calls, original = [], scalar.hierarchical_mean
    monkeypatch.setattr(scalar, "hierarchical_mean", lambda *args, **kw: calls.append(1) or original(*args, **kw))
    none = _infer(())
    alone = len(calls)
    calls.clear()
    combined = _infer(CONTRASTS)
    # One hierarchical draw per system and ordinal, however many contrasts read the system.
    assert len(calls) == alone == POLICY.draws * len(SYSTEMS)
    assert [r for r in combined if r.record_kind != "contrast"] == none
    contrasts = [r for r in combined if r.record_kind == "contrast"]
    assert [(r.reference_system, r.system) for r in contrasts] == list(CONTRASTS)
    assert all(r.uncertainty_status == "supported" for r in contrasts)
    systems = {r.system: r for r in none if r.record_kind == "system"}
    for row in contrasts:
        assert row.value == pytest.approx(systems[row.system].value - systems[row.reference_system].value)
    # The reversal is the exact projection of the same canonical record.
    assert contrasts[2] == ordered_contrast(contrasts[0], reference="b", target="a")


def test_combined_contrasts_equal_separate_inference_in_any_order():
    separate = {pair: [r for r in _infer((pair,)) if r.record_kind == "contrast"] for pair in CONTRASTS}
    for order in permutations(CONTRASTS):
        combined = [r for r in _infer(order) if r.record_kind == "contrast"]
        assert combined == [separate[pair][0] for pair in order]


def test_contrast_pairs_are_checked_against_the_inferred_systems():
    assert check_contrasts([["a", "b"], ("b", "a")], SYSTEMS) == (("a", "b"), ("b", "a"))
    for bad in ((("a", "a"),), (("a", "z"),), (("a", "b", "c"),)):
        with pytest.raises(ValueError, match="two explicitly configured independent systems"):
            check_contrasts(bad, SYSTEMS)
    with pytest.raises(ValueError, match="requested more than once"):
        check_contrasts((("a", "b"), ("a", "b")), SYSTEMS)
