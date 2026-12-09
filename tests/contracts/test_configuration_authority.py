"""The configuration authority: one declaration gives the schema, runtime validation and defaults."""

import copy

import pytest
import yaml

from mdscope.config import resolve_config
from mdscope.config.options import ANALYSES, json_schema
from mdscope.errors import ConfigError
from tests.study_fixture import CONFIG

BASE = yaml.safe_load(CONFIG.format(style="{}", composition="category_estimates"))


def _set(path, value):
    def change(cfg):
        *parents, last = path
        node = cfg
        for key in parents:
            node = node.setdefault(key, {}) if isinstance(key, str) else node[key]
        node[last] = value
    return change


CASES = [
    # (change, accepted)
    (_set(("frames", "stop"), None), True),          # documented nullable setting
    (_set(("frames", "stride"), 0), False),
    (_set(("execution", "chunk_frames"), 0), False),
    (_set(("statistics", "budget_bytes"), 100), False),
    (_set(("statistics", "window_ps"), None), True),
    (_set(("statistics", "draws"), 2.5), False),
    (_set(("saved_publication", "style"), {"dpi": 200}), True),
    (_set(("saved_publication", "style"), {"dpi": 160.5}), False),   # DPI is an integer
    (_set(("saved_publication", "style"), {"dpi": 100_000}), False),  # within its range
    (_set(("saved_publication", "style"), {"line_scale": "wide"}), False),
    (_set(("saved_publication", "budget_bytes"), None), True),
    (_set(("analyses", "membrane", "runs", "order"), False), True),   # reserved disabled run
    (_set(("analyses", "membrane", "runs", "order"), True), False),
    (_set(("analyses", "sasa", "n_points"), None), True),
    (_set(("analyses", "sasa", "n_points"), 0), False),
    (_set(("analyses", "sasa", "probe_radius_A"), -1), False),
    (_set(("saved_publication", "figures", 0, "measurement"), {"estimator_id": "lipid_order"}), False),
    (_set(("saved_publication", "figures", 1, "slices"), [{"axis": "w", "at": 0}]), False),
    (_set(("analyses", "distributions", "runs", "heads", "edges_A"), "wide"), False),
]


@pytest.mark.parametrize("change,accepted", CASES)
def test_generated_schema_and_runtime_validation_agree(change, accepted):
    from jsonschema import Draft202012Validator

    document = copy.deepcopy(BASE)
    change(document)
    schema_ok = not list(Draft202012Validator(json_schema()).iter_errors(document))
    try:
        resolve_config(document)
        runtime_ok = True
    except (ConfigError, ValueError):
        runtime_ok = False
    assert schema_ok == runtime_ok == accepted


def test_omitted_defaults_equal_the_declared_defaults():
    """Stating every declared default explicitly changes no scientific identity."""
    explicit = copy.deepcopy(BASE)
    stated = 0
    for owner, spec in explicit["analyses"].items():
        entry = ANALYSES[owner]
        runs = spec.get("runs") or {"default": spec}
        for run in runs.values():
            estimator = run.get("estimator") or next(iter(entry.estimators))
            for key, option in entry.estimators[estimator].items():
                if option.default is not None and key not in run and key not in spec:
                    run[key] = copy.deepcopy(option.default)
                    stated += 1
    assert stated > 10
    assert [request.key for request in resolve_config(explicit)] == [
        request.key for request in resolve_config(copy.deepcopy(BASE))]
