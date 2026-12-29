"""Several ordered contrasts in one inference share each system's draws and change no other record."""
from dataclasses import dataclass, replace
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
    calls, original = [], scalar._system_draws

    def counted(resampled, choice, temporal, ordinals, *args):
        calls.extend((choice, ordinal) for ordinal in ordinals.tolist())
        return original(resampled, choice, temporal, ordinals, *args)

    monkeypatch.setattr(scalar, "_system_draws", counted)
    none = _infer(())
    alone = len(calls)
    calls.clear()
    combined = _infer(CONTRASTS)
    # One hierarchical draw per system and ordinal, however many contrasts read the system.
    assert len(calls) == len(set(calls)) == alone == POLICY.draws * len(SYSTEMS)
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


def test_a_canonical_record_is_held_only_until_its_reversal():
    from mdscope.statistics.common import RECORD_BYTES, contrast_record_bytes
    from mdscope.statistics.scalar import direct_contrasts

    @dataclass(frozen=True)
    class Record:
        reference_system: str
        system: str
        value: float = 1.
        confidence_interval: tuple = (0., 2.)
        circular_period: None = None
        bootstrap_precision: None = None

    built = []

    def canonical(low, high):
        built.append((low, high))
        return Record(low, high)

    order = (("a", "b"), ("a", "c"), ("c", "a"), ("b", "c"), ("b", "a"))
    stream = direct_contrasts(order, canonical)
    held = []
    for _ in order:
        next(stream, None)
        held.append(set(stream.gi_frame.f_locals["held"]))
    # a–b waits for b→a; a–c is released as soon as c→a is yielded; b–c, with no reversal, is never held.
    assert held == [{("a", "b")}, {("a", "b"), ("a", "c")}, {("a", "b")}, {("a", "b")}, set()]
    assert built == [("a", "b"), ("a", "c"), ("b", "c")]
    # Budgets charge the record being built and the reversals awaited at once.
    assert contrast_record_bytes(()) == 0
    assert contrast_record_bytes((("a", "b"), ("b", "c"))) == RECORD_BYTES
    assert contrast_record_bytes(order) == 3 * RECORD_BYTES


def test_held_contrast_records_are_charged_to_the_adapter_budget(tmp_path):
    from mdscope.statistics.common import RECORD_BYTES
    from tests.statistics.test_pairwise import COUNT, POLICY as PAIR_POLICY, X, Y, _sources
    from mdscope.statistics.pairwise import infer_pairwise

    sources = _sources(tmp_path)
    # Enough draws that the group's draw and record scratch, not the manifests, binds the least budget.
    policy = replace(PAIR_POLICY, draws=40000)

    def smallest(contrasts):
        low, high = 1 << 12, 64 << 20
        while high - low > 1:
            middle = (low + high) // 2
            try:
                next(infer_pairwise(COUNT, sources, policy, contrasts=contrasts, budget_bytes=middle))
                high = middle
            except ValueError as error:
                assert "bytes of memory" in str(error) or "budget" in str(error), error
                low = middle
        return high

    # The decoder lease stays constant when adding another contrast.
    assert smallest(((X, Y), (Y, X))) - smallest(((X, Y),)) == RECORD_BYTES


def test_the_statistics_receipt_lists_unsupported_contrasts(tmp_path):
    import json

    from mdscope.statistics.manifest import write_statistics

    rows = _infer(CONTRASTS[:1])
    write_statistics(tmp_path / "stats", rows, contrasts={"b_minus_a": ("a", "b")},
                     incompatible={(KEY, "a", "c", "A compared system does not publish the canonical group"): 3})
    receipt = json.loads((tmp_path / "stats/manifest.json").read_text())
    assert receipt["incompatible_contrasts"] == [{
        "measurement": {"estimator_id": "synthetic", "run_id": "default", "scientific_id": "fixture"},
        "reference": "a", "target": "c", "reason": "A compared system does not publish the canonical group",
        "groups": 3}]
