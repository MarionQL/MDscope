"""Tests for lipid order reference."""
from __future__ import annotations
import numpy as np
import pandas as pd
import pytest
from mdscope.config import DEFAULTS
from mdscope.mechanisms.geometry import _normal_order_setup
from tests.observables.lipid_order_support import MACROG_TAILS, _psm, _resolved, _run_order, _validated, bilayer, expected_minus_sch


def test_charmm36_maps_sphingolipid_chains_without_pooling_them_into_sn_chains(tmp_path):
    cfg = _resolved({"tail_preset": "charmm36", "lipid_selection": "resname POPC PSM",
                     "leaflet_anchor_selection": "name P", "per_leaflet": False})
    profiles, mapping = _run_order(bilayer("charmm36", extra=(_psm,)).universe(), cfg, tmp_path)
    for tail, first, last in (("sphingosine", 1, 18), ("n_acyl", 2, 16)):
        for profile in (f"lipid_order__{tail}", f"lipid_order__PSM__{tail}"):
            positions, values = profiles[profile]
            np.testing.assert_array_equal(positions, np.arange(first, last + 1), err_msg=profile)
            np.testing.assert_allclose(values, 0.5, atol=1e-5, err_msg=profile)
    # Pooled sn-1/sn-2 stay POPC-only: PSM chains never enter them.
    for chain in ("sn1", "sn2"):
        positions, expected = expected_minus_sch(chain)
        np.testing.assert_array_equal(profiles[f"lipid_order__{chain}"][0], positions)
        np.testing.assert_allclose(profiles[f"lipid_order__{chain}"][1],
                                   np.tile(expected, (5, 1)), atol=1e-5)
    psm = mapping[mapping.resname == "PSM"]
    assert set(psm["tail"]) == {"sphingosine", "n_acyl"}
    assert set(psm.n_lipids) == {1}


def test_two_naming_conventions_reproduce_the_same_analytic_sn_profiles(tmp_path):
    charmm = _resolved({"tail_preset": "charmm36", "lipid_selection": "resname POPC",
                        "leaflet_anchor_selection": "name P"})
    macrog = _resolved({"tails": MACROG_TAILS, "lipid_selection": "resname POPC",
                        "leaflet_anchor_selection": "name P8"})
    results = {}
    for name, cfg in (("charmm36", charmm), ("macrog", macrog)):
        results[name] = _run_order(bilayer(name).universe(), cfg, tmp_path / name)
    for name, (profiles, mapping) in results.items():
        for chain in ("sn1", "sn2"):
            positions, expected = expected_minus_sch(chain)
            for profile in (f"lipid_order__{chain}", f"lipid_order__POPC__{chain}",
                            f"lipid_order__{chain}__upper", f"lipid_order__POPC__{chain}__lower"):
                observed_positions, values = profiles[profile]
                np.testing.assert_array_equal(observed_positions, positions, err_msg=f"{name} {profile}")
                np.testing.assert_allclose(values, np.tile(expected, (5, 1)), atol=1e-5,
                                           err_msg=f"{name} {profile}")
        assert set(mapping.n_lipids) == {4}
    identity = ["resname", "tail", "carbon_position", "n_lipids"]
    pd.testing.assert_frame_equal(results["charmm36"][1][identity], results["macrog"][1][identity])


def test_default_tails_label_the_correct_charmm36_chains(tmp_path):
    """Omitted naming and the preset must identify sn-1 as C3x, sn-2 as C2x."""
    cfg = _resolved({"lipid_selection": "resname POPC", "leaflet_anchor_selection": "name P"})
    assert "tail_preset" not in cfg["analyses"]["membrane_order"]
    assert cfg["analyses"]["membrane_order"]["tails"] == DEFAULTS["analyses"]["membrane_order"]["tails"]
    assert cfg["analyses"]["membrane_order"]["tails"] == {
        "sn1": {"carbon_pattern": r"^C3(\d+)$"},
        "sn2": {"carbon_pattern": r"^C2(\d+)$"},
    }
    profiles, mapping = _run_order(bilayer("charmm36").universe(), cfg, tmp_path)
    for chain in ("sn1", "sn2"):
        positions, expected = expected_minus_sch(chain)
        np.testing.assert_array_equal(profiles[f"lipid_order__{chain}"][0], positions)
        np.testing.assert_allclose(profiles[f"lipid_order__{chain}"][1],
                                   np.tile(expected, (5, 1)), atol=1e-5)
        subset = mapping[mapping["tail"] == chain]
        assert set(subset["atom_name"].str.match(r"^C" + ("3" if chain == "sn1" else "2"))) == {True}


def test_default_sdc4_local_order_follows_correct_sn_chain_names():
    universe = bilayer("charmm36").universe()
    local = {"enabled": True, "lipid_selection": "resname POPC", "min_carbons_per_tail": 4}
    naming = _resolved({})["analyses"]["membrane_order"]
    setup = _normal_order_setup(universe, local, naming)
    for site in setup["sites"]:
        assert site.atom_name.startswith("C3" if site.tail == "sn1" else "C2")


def test_sdc4_local_order_uses_membrane_order_naming(tmp_path):
    universe = bilayer("macrog").universe()
    local = {"enabled": True, "lipid_selection": "resname POPC", "min_carbons_per_tail": 4}
    # The SDC4 observer previously always used the default CHARMM-like patterns.
    with pytest.raises(ValueError, match="contradicts topology bonds"):
        _normal_order_setup(universe, local)
    naming = _resolved({"tails": MACROG_TAILS}, local_order=local)["analyses"]["membrane_order"]
    setup = _normal_order_setup(universe, local, naming)
    assert sorted({(s.tail, s.position) for s in setup["sites"]}) == sorted(
        [("sn1", p) for p in range(2, 17)] + [("sn2", p) for p in range(2, 19)])
    _, _, counts, text = _validated(tmp_path, bilayer("macrog"), {"tails": MACROG_TAILS,
                                    "lipid_selection": "resname POPC"}, local_order=local)
    assert "local_membrane local_order POPC sn2: 8/8 lipids, positions 2-18" in text
    assert counts["s"]["local_membrane"]["local_order"]["lipids_without_anchor"] == 0
