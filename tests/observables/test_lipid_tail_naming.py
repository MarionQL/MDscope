"""Tests for lipid tail naming."""
from __future__ import annotations
import re
from pathlib import Path
import numpy as np
import pytest
import yaml
from mdscope.config import DEFAULTS, resolve_config
from mdscope.core.provenance import config_hash
from mdscope.observables.membrane_order import _tail_spec
from tests.observables.lipid_order_support import MACROG_TAILS, _resolved, _run_order, bilayer


def test_legacy_results_require_new_config_hash_and_rerun(tmp_path):
    """Pre-fix stored sn1=C2x and sn2=C3x must not masquerade as corrected data."""
    options = {"lipid_selection": "resname POPC", "leaflet_anchor_selection": "name P"}
    corrected = _resolved(options)
    legacy = _resolved({**options, "tails": {
        "sn1": {"carbon_pattern": r"^C2(\d+)$"},
        "sn2": {"carbon_pattern": r"^C3(\d+)$"},
    }})
    assert config_hash(corrected) != config_hash(legacy)
    universe = bilayer("charmm36").universe()
    new_profiles, _ = _run_order(universe, corrected, tmp_path / "corrected")
    old_profiles, _ = _run_order(bilayer("charmm36").universe(), legacy, tmp_path / "legacy")
    for chain, old_chain in (("sn1", "sn2"), ("sn2", "sn1")):
        np.testing.assert_array_equal(
            new_profiles[f"lipid_order__{chain}"][0],
            old_profiles[f"lipid_order__{old_chain}"][0],
        )
        np.testing.assert_allclose(
            new_profiles[f"lipid_order__{chain}"][1],
            old_profiles[f"lipid_order__{old_chain}"][1],
            atol=1e-5,
        )


def test_tail_preset_resolution_precedence_and_round_trip():
    explicit = {"carbon_names": ["C32", "C33", "C34", "C35"]}
    cfg = _resolved({"tail_preset": "charmm36", "tails": {"sn1": explicit,
                                                          "sn3": {"carbon_pattern": r"^C4(\d+)$"}}})
    order = cfg["analyses"]["membrane_order"]
    assert order["tails"] == {"sn1": explicit, "sn2": {"carbon_pattern": r"^C2(\d+)$"},
                              "sphingosine": {"carbon_pattern": r"^C(\d+)S$"},
                              "n_acyl": {"carbon_pattern": r"^C(\d+)F$"},
                              "sn3": {"carbon_pattern": r"^C4(\d+)$"}}
    assert resolve_config(yaml.safe_load(yaml.safe_dump(cfg))) == cfg
    # Without a preset an explicit tail still merges into the default tail.
    legacy = _resolved({"tails": {"sn1": explicit}})["analyses"]["membrane_order"]["tails"]
    assert legacy["sn1"] == {"carbon_pattern": r"^C3(\d+)$", **explicit}
    assert legacy["sn2"] == {"carbon_pattern": r"^C2(\d+)$"}
    # A per-lipid naming override replaces the shared naming for that lipid only.
    spec = {"tails": {"sn1": {"carbon_names": ["C21"], "positions": [1]}},
            "lipid_overrides": {"DOPC": {"sn1": {"carbon_pattern": r"^C3(\d+)$"}}}}
    assert _tail_spec(spec, "DOPC", "sn1") == {"carbon_pattern": r"^C3(\d+)$"}
    assert _tail_spec(spec, "POPC", "sn1") == spec["tails"]["sn1"]


@pytest.mark.parametrize("order,message", [
    ({"tail_preset": "charmm"}, "tail_preset must be null or one of ['charmm36']"),
    ({"tail_preset": "charmm36", "tails": ["sn1"]}, "membrane_order.tails must be a mapping"),
    ({"lipid_overrides": {"POPC": {"sn3": {"carbon_pattern": "^C4(\\d+)$"}}}},
     "lipid_overrides.POPC.sn3: tail 'sn3' is not defined"),
    ({"tails": {"sn1": {"carbon_pattern": "^C3(\\d+$"}}}, "not a valid regular expression"),
    ({"tails": {"sn1": {"carbon_names": ["C31", "C32"], "positions": [1]}}},
     "tails.sn1.positions must match carbon_names"),
])
def test_invalid_tail_naming_fails_before_topology(order, message):
    with pytest.raises(ValueError, match=re.escape(message)):
        _resolved(order)


def test_disabled_membrane_order_accepts_preset_and_keeps_production_yaml_unchanged():
    disabled = resolve_config({"systems": {"s": {"topology": "s.pdb", "replicates": [{"trajectory": "s.dcd"}]}},
                               "analyses": {"membrane_order": {"tail_preset": "charmm36"}}})
    assert disabled["analyses"]["membrane_order"]["tails"]["sn1"] == {"carbon_pattern": r"^C3(\d+)$"}
    for name in ("synd4_baseline.yaml", "synd4_full_mechanisms.yaml",
                 "synd4_full_mechanisms_finalize_fast.yaml"):
        with open(name) as handle:
            raw = yaml.safe_load(handle)
        order = resolve_config(raw)["analyses"]["membrane_order"]
        expected_preset = name != "synd4_baseline.yaml"
        assert order.get("tail_preset") == ("charmm36" if expected_preset else None)
        assert {key: order["tails"][key] for key in ("sn1", "sn2")} == DEFAULTS["analyses"]["membrane_order"]["tails"]
        if expected_preset:
            assert set(order["tails"]) == {"sn1", "sn2", "sphingosine", "n_acyl"}
        else:
            assert set(order["tails"]) == {"sn1", "sn2"}
        assert order["lipid_overrides"] == {}


def test_documented_user_defined_example_is_the_tested_mapping():
    text = Path("docs/USAGE.md").read_text(encoding="utf-8")
    section = text[text.index("## Lipid-tail naming for -S_CH"):]
    block = section[section.index("```yaml") + 7:section.index("```", section.index("```yaml") + 7)]
    order = yaml.safe_load(block)["analyses"]["membrane_order"]
    assert order["tails"] == MACROG_TAILS
