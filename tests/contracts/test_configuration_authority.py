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


def _regular_heads(axis):
    def change(cfg):
        run = cfg["analyses"]["distributions"]["density_1d"]["heads"]
        run.pop("edges_A")
        run["bins"] = {"z": axis}
    return change


CASES = [
    # (change, accepted)
    (_regular_heads({"start": 0, "stop": 2, "width": 1}), True),
    (_regular_heads({"start": 0, "stop": 2, "width": "a"}), False),
    (_regular_heads({"start": 0, "stop": 2, "width": 1, "count": 2}), False),
    (_set(("frames", "stop"), None), True),          # documented nullable setting
    (_set(("frames", "stride"), 0), False),
    (_set(("frames", "start"), 1.5), False),         # frame indices are integers
    (_set(("frames", "start"), -1), False),
    (_set(("frames", "unit"), "us"), False),
    (_set(("frames", "unit"), "ns"), True),
    (lambda cfg: cfg.update(frames={"unit": "ns", "start": 0.5, "stride": 0.02}), True),
    (_set(("execution", "chunk_frames"), 0), False),
    (_set(("statistics", "budget_bytes"), 65536), False),
    (_set(("statistics", "window_ps"), None), True),
    (_set(("statistics", "draws"), 2.5), False),
    (_set(("publication", "style"), {"dpi": 200}), True),
    (_set(("publication", "style"), {"dpi": 160.5}), False),   # DPI is an integer
    (_set(("publication", "style"), {"dpi": 100_000}), False),  # within its range
    (_set(("publication", "style"), {"line_scale": "wide"}), False),
    (_set(("publication", "budget_bytes"), None), False),
    (_set(("analyses", "membrane", "lipid_order", "order", "enabled"), False), True),   # disabled run
    (_set(("analyses", "membrane", "enabled"), False), True),   # disabled family
    (_set(("analyses", "membrane", "lipid_order", "order"), True), False),
    (_set(("analyses", "membrane", "lipid_order", "order.x"), {}), False),   # run-name grammar
    (_set(("analyses", "structure", "defaults", "n_points"), None), True),
    (_set(("analyses", "structure", "defaults", "n_points"), 0), False),
    (_set(("analyses", "structure", "sasa", "isolated", "probe_radius_A"), -1), False),
    (_set(("analyses", "structure", "estimator"), "sasa"), False),
    (_set(("analyses", "sasa"), {"isolated": {}}), False),
    (_set(("publication", "figures", "membrane.lipid_order.order", "measurement"), "membrane.lipid_order.order"),
     False),   # the key names the measurement
    (_set(("publication", "figures", "distributions.density_1d.heads", "slices"), [{"axis": "w", "at": 0}]), False),
    (_set(("analyses", "distributions", "density_1d", "heads", "edges_A"), "wide"), False),
    (_set(("analyses", "distributions", "density_1d", "heads", "bins"),
          {"z": {"start": 0, "stop": 2, "width": 1}}), False),     # bins and edges_A are exclusive
    (_set(("analyses", "structure", "defaults", "probe"), 1), False),   # undeclared default
    (_set(("analyses", "structure", "defaults", "n_points"), "many"), False),
    (_set(("analyses", "structure", "rmsf", "defaults"), {}), False),   # reserved run name
    (_set(("analyses", "structure", "rmsf"), {}), False),               # an estimator names at least one run
    (_set(("analyses", "structure", "sasa_burial", "environment", "isolated"), "structure.sasa"), False),
    # One publication section (#406 S6): path-keyed overrides of automatic baseline figures
    (_set(("publication", "figures", "membrane.lipid_order"), {}), False),          # not a measurement path
    (_set(("publication", "figures", "membrane.lipid_order.order"), []), False),     # an empty list draws nothing
    (_set(("publication", "figures", "membrane.lipid_order.order"), "contrasts"), False),
    (_set(("publication", "figures", "membrane.lipid_order.order"), {"enabled": False}), True),
    (_set(("publication", "figures", "membrane.lipid_order.order"), {"enabled": "no"}), False),
    (_set(("publication", "figures", "membrane.lipid_order.order"),
          [{"composition": "category_estimates"}, {"composition": "category_contrasts"}]), True),
    (_set(("publication", "figures", "structure.rmsf.backbone"), {"composition": "lollipop"}), False),
    (_set(("publication", "baseline"), False), True),
    (_set(("publication", "baseline"), "auto"), False),
    (_set(("publication", "systems"), ["plain"]), True),
    (lambda cfg: cfg.update(saved_publication=cfg.pop("publication")), False),     # removed section
    (lambda cfg: cfg.update(scalar_publication={"formats": ["svg"]}), False),
    (_set(("selections", "heads"), ""), False),
    (_set(("selections", "a b"), "name P"), False),
    # Named fits (#406 S5)
    (_set(("systems", "plain", "replicas", "r1", "fit_references"), {"peptide": "reference.pdb"}), True),
    (_set(("systems", "plain", "replicas", "r1", "fit_references"), {"peptide": 3}), False),
    (_set(("systems", "plain", "replicas", "r1", "fit_references"), {"a b": "reference.pdb"}), False),
    (_set(("systems", "plain", "replicas", "r1", "fit_reference"), "reference.pdb"), False),   # removed key
    (_set(("fit",), {"selection": "name CA"}), False),                                         # removed key
    (_set(("fits", "peptide", "selection"), ""), False),
    (_set(("fits", "peptide", "weights"), "mass"), False),
    (_set(("fits", "peptide"), "name CA"), False),
    (_set(("fits", "a b"), {"selection": "name CA"}), False),
    (_set(("analyses", "structure", "rmsf", "backbone", "fit"), ""), False),
    (_set(("analyses", "structure", "rmsf", "backbone", "fit"), 3), False),
    (lambda cfg: (cfg["analyses"]["structure"]["defaults"].update(fit="peptide"),
                  cfg["analyses"]["structure"]["rmsf"]["backbone"].pop("fit")), True),   # a family default fit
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


@pytest.mark.parametrize("path", [
    ("statistics", "budget_bytes"),
    ("publication", "budget_bytes"),
    ("analyses", "membrane", "thickness", "thick", "budget_bytes"),
    ("analyses", "membrane", "defaults", "budget_bytes"),
    ("analyses", "distributions", "density_1d", "heads", "budget_bytes"),
])
def test_retired_budget_keys_name_their_migration(path):
    """Every place a #411-retired per-stage budget appeared is refused with the one migration, not a near-miss hint."""
    document = copy.deepcopy(BASE)
    _set(path, 64 << 20)(document)
    with pytest.raises((ConfigError, ValueError)) as refused:
        resolve_config(document)
    message = str(refused.value)
    assert "budget_bytes is no longer accepted" in message and "memory: 8GiB" in message
    assert "did you mean" not in message


def test_omitted_defaults_equal_the_declared_defaults():
    """Stating every declared default explicitly changes no scientific identity."""
    explicit = copy.deepcopy(BASE)
    stated = 0
    for family, spec in explicit["analyses"].items():
        defaults = spec.get("defaults", {})
        for estimator, runs in spec.items():
            if estimator in ("defaults", "enabled"):
                continue
            for run in runs.values():
                for key, option in ANALYSES[family].estimators[estimator].items():
                    if option.default is not None and key not in run and key not in defaults:
                        run[key] = copy.deepcopy(option.default)
                        stated += 1
    assert stated > 10
    assert [request.key for request in resolve_config(explicit)] == [
        request.key for request in resolve_config(copy.deepcopy(BASE))]
