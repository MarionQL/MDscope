from dataclasses import replace
import json

import numpy as np
import pytest
from scipy.stats import binom, lognorm
import yaml

from mdscope import cli
from mdscope.config.options import setting
from mdscope.config.resolution import explicit_config
from mdscope.contracts.statistics import ADAPTIVE_DRAW_CAP, InferencePolicy
from mdscope.reporting.saved_products import _decode_record
from mdscope.statistics.bootstrap import _LOOKS, _endpoint_ranks, adaptive_interval, cached_batches
from mdscope.statistics.circular import circular_offsets
from mdscope.statistics.manifest import _record_line
from mdscope.statistics.scalar import contrast_interval, ordered_contrast, with_interval

from tests.statistics.test_system_independence import _infer
from tests.study_fixture import write_study


def test_resolve_preserves_adaptive_omission_and_fixed_override():
    for config, expected in (({}, None), ({"statistics": {"draws": 5000}}, 5000)):
        explicit = explicit_config(config, ())
        assert setting(explicit, "statistics", "draws") == expected
        assert ("draws" in explicit["statistics"]) == (expected is not None)


def test_cli_default_adapts_and_publication_preserves_the_receipt(tmp_path):
    config = write_study(tmp_path / "study")
    authored = yaml.safe_load(config.read_text())
    authored.pop("fits")
    authored["analyses"] = {"membrane": {"area_per_lipid": {"default": {"anchors": "@heads"}}}}
    authored["publication"].pop("figures")
    del authored["statistics"]["draws"]
    config.write_text(yaml.safe_dump(authored))
    resolved, statistics, figures = (tmp_path / name for name in ("study/resolved.yaml", "statistics", "figures"))
    assert cli.main(["resolve", str(config), "--output", str(resolved)]) == 0
    assert cli.main(["execute", str(resolved)]) == 0
    assert cli.main(["statistics", str(resolved), "--output", str(statistics)]) == 0
    exact = (statistics / "records.jsonl").read_bytes()
    records = [json.loads(line) for line in exact.splitlines()]
    contrasts = [r for r in records if r["record_kind"] == "contrast"]
    assert contrasts and all(r["bootstrap_draws"] == 3000 for r in contrasts)
    assert all(r["bootstrap_precision"]["status"] == "converged" for r in contrasts)
    assert cli.main(["publish", str(resolved), "--statistics", str(statistics), "--output", str(figures)]) == 0
    assert (figures / "records.jsonl").read_bytes() == exact


def test_rank_bounds_cover_both_endpoints_at_all_scheduled_looks():
    probabilities = (0.025, 0.975)
    error = 0.
    for count in _LOOKS:
        low, high = _endpoint_ranks(count)
        error += binom.cdf(low, count, probabilities).sum() + binom.sf(high, count, probabilities).sum()
    assert 0.04 < error <= 0.05


def test_adaptive_check_uses_only_new_draw_ordinals():
    batches = []

    def sample(start, stop):
        batches.append((start, stop))
        return np.full(stop - start, 4.)

    bounds, receipt = adaptive_interval(sample, lambda draws: draws)
    assert bounds == (4., 4.)
    assert receipt.status == "converged" and receipt.draws == 3000
    assert receipt.endpoint_errors == (0., 0.) and receipt.tolerance == 0
    assert batches == [(0, 2000), (2000, 3000)]


def test_discrete_tail_at_quantile_boundary_reaches_the_cap():
    def sample(start, stop):
        return (np.arange(start, stop) % 40 != 0).astype(float)

    bounds, receipt = adaptive_interval(sample, lambda draws: draws)
    assert receipt.status == "cap_reached" and receipt.draws == ADAPTIVE_DRAW_CAP
    assert receipt.endpoint_errors[0] > receipt.tolerance
    np.testing.assert_array_equal(bounds, np.quantile(sample(0, ADAPTIVE_DRAW_CAP), [.025, .975]))


@pytest.mark.parametrize("law", [lognorm(s=0.65), lognorm(s=1.3)])
def test_skewed_endpoints_against_the_analytic_quantiles(law):
    draws = law.rvs(size=ADAPTIVE_DRAW_CAP, random_state=np.random.default_rng(8))
    bounds, receipt = adaptive_interval(lambda start, stop: draws[start:stop], lambda values: values)
    assert receipt.status == "converged"
    assert np.all(np.abs(bounds - law.ppf([.025, .975])) <= receipt.endpoint_errors)


def test_circular_offsets_and_undefined_draws():
    draw = lambda start, stop: np.resize([178., -178.], stop - start)
    bounds, receipt = adaptive_interval(draw, lambda values: circular_offsets(-180., values))
    assert bounds == (-2., 2.) and receipt.status == "converged"

    def invalid(start, stop):
        return np.full(stop - start, 0. if start else -180.)

    bounds, receipt = adaptive_interval(invalid, lambda values: circular_offsets(-180., values))
    assert bounds is None and receipt.status == "unsupported" and receipt.draws == 3000


def test_contrast_can_extend_a_finished_system_and_reverse_its_receipt():
    system, = (r for r in _infer(("a",), ()) if r.record_kind == "system")
    policy = InferencePolicy(draws=None)
    asked = []

    def sample(start, stop):
        asked.append((start, stop))
        return np.zeros(stop - start)

    left = cached_batches(sample, policy.draw_budget)
    record = with_interval(system, left, policy, "moving_block")
    assert record.bootstrap_draws == 3000

    def right(start, stop):
        return (np.arange(start, stop) % 40 != 0).astype(float)

    contrast = contrast_interval(replace(system, record_kind="contrast", system="b", reference_system="a"),
                                 left, right, policy, "direct_hierarchical_moving_block")
    assert contrast.bootstrap_draws == ADAPTIVE_DRAW_CAP
    assert asked == [(0, 2000), (2000, 3000)] + [(n, n + 1000) for n in range(3000, ADAPTIVE_DRAW_CAP, 1000)]
    assert record.bootstrap_draws == 3000
    reverse = ordered_contrast(contrast, reference="b", target="a")
    assert reverse.confidence_interval == tuple(-bound for bound in contrast.confidence_interval[::-1])
    assert reverse.bootstrap_precision.endpoint_errors == contrast.bootstrap_precision.endpoint_errors[::-1]
    assert _decode_record(json.loads(_record_line(contrast))) == contrast
    assert "bootstrap_precision" not in json.loads(_record_line(system))
