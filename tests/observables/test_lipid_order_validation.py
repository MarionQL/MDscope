"""Tests for lipid order validation."""
from __future__ import annotations
import pytest
from mdscope.errors import ConfigError
from mdscope.observables.membrane_order import order_preflight, order_setup
from mdscope.pipeline.preflight import validate_selections
from mdscope.planning import build_plan
from tests.observables.lipid_order_support import MACROG_TAILS, _candidate_sites, _cholesterol, _psm, _resolved, _validated, bilayer


@pytest.mark.parametrize("order", [{"tail_preset": "charmm36"}, {}])
def test_charmm_patterns_on_sequentially_numbered_topology_fail_bond_preflight(order):
    """^C2/^C3 also match MacRog C20-C29 and C30-C39: plausible but wrong.

    C29 (sn-2 chain) bonds to C30 in the other configured tail and C36 bonds
    to C38 two positions away; the bond graph rejects the mapping.
    """
    spec = _resolved({**order, "lipid_selection": "resname POPC"})["analyses"]["membrane_order"]
    universe = bilayer("macrog").universe()
    with pytest.raises(ValueError, match="contradicts topology bonds"):
        _candidate_sites(universe, spec)
    with pytest.raises(ValueError, match="contradicts topology bonds"):
        order_setup(universe, spec)
    # Without bonds the same mapping cannot be checked; preflight says so.
    unbonded = order_preflight(bilayer("macrog").universe(bonds=False), spec)
    assert unbonded["chains"] == {"bond_graph": False, "residue_tails": 8, "verified_residue_tails": 0}
    assert unbonded["ch_pairs"] == "distance fallback"


def test_split_tail_and_non_carbon_mappings_are_rejected():
    universe = bilayer("charmm36").universe()
    gap = {"sn1": {"carbon_names": ["C32", "C33", "C35", "C36"]}}
    spec = _resolved({"tail_preset": "charmm36", "tails": gap,
                      "lipid_selection": "resname POPC"})["analyses"]["membrane_order"]
    with pytest.raises(ValueError, match="2 disconnected bonded segments"):
        _candidate_sites(universe, spec)
    oxygen = {"sn1": {"carbon_names": ["O31", "C32", "C33", "C34"]}}
    spec = _resolved({"tail_preset": "charmm36", "tails": oxygen,
                      "lipid_selection": "resname POPC"})["analyses"]["membrane_order"]
    with pytest.raises(ValueError, match="non-carbon atom POPC tail sn1 atom O31"):
        _candidate_sites(universe, spec)
    shared = {"sn2": {"carbon_pattern": r"^C3(\d+)$"}}
    spec = _resolved({"tail_preset": "charmm36", "tails": shared,
                      "lipid_selection": "resname POPC"})["analyses"]["membrane_order"]
    with pytest.raises(ValueError, match="maps POPC atom C31 to both tails sn1 and sn2"):
        _candidate_sites(universe, spec)


def test_united_atom_tails_report_unavailable_order_instead_of_zero():
    spec = _resolved({"tails": MACROG_TAILS, "lipid_selection": "resname POPC"})["analyses"]["membrane_order"]
    with pytest.raises(ValueError, match="no explicit lipid hydrogens"):
        order_preflight(bilayer("macrog", hydrogens=False).universe(), spec)


def test_leaflet_anchor_must_cover_every_order_lipid():
    spec = _resolved({"tail_preset": "charmm36", "lipid_selection": "resname POPC",
                      "leaflet_anchor_selection": "name P and resid 1:3"})["analyses"]["membrane_order"]
    with pytest.raises(ValueError, match="matched no atom in 1 order lipids"):
        order_setup(bilayer("charmm36").universe(), spec)


def test_validate_shows_counts_and_explicit_exclusions_per_species_and_tail(tmp_path):
    builder = bilayer("charmm36", extra=(_psm, _cholesterol))
    cfg, path, counts, text = _validated(tmp_path, builder, {
        "tail_preset": "charmm36", "lipid_selection": "resname POPC PSM CHL1",
        "leaflet_anchor_selection": "name P",
        "lipid_overrides": {"DOPC": {"sn1": {"carbon_pattern": r"^C3(\d+)$"}}}})
    assert ("membrane_order: tail_preset=charmm36, 5 lipids, C-H pairs from topology bonds, "
            "tail chains bond-verified for 10/10 residue tails") in text
    assert "membrane_order POPC sn1: 4/4 lipids, positions 2-16, 124 C-H bonds" in text
    assert "membrane_order POPC sn2: 4/4 lipids, positions 2-18, 132 C-H bonds" in text
    assert "membrane_order POPC sphingosine: unavailable for all 4 lipids (4 no matching carbons)" in text
    assert "membrane_order PSM sphingosine: 1/1 lipids, positions 1-18, 18 C-H bonds" in text
    assert "membrane_order PSM n_acyl: 1/1 lipids, positions 2-16, 15 C-H bonds" in text
    assert "membrane_order PSM sn1: unavailable for all 1 lipids (1 no matching carbons)" in text
    assert "membrane_order CHL1: 1 residues excluded by exclude_resnames" in text
    assert "membrane_order: lipid_overrides.DOPC matches no selected residue" in text
    assert "membrane_order initial leaflets at topology coordinates: upper=3, lower=2" in text
    audit = counts["s"]["membrane_order"]
    assert audit["multi_residue_molecules"] == 0
    psm = {row["tail"]: row["mapped_residues"] for row in audit["species"] if row["resname"] == "PSM"}
    assert psm == {"sn1": 0, "sn2": 0, "sphingosine": 1, "n_acyl": 1}
    plan = build_plan(cfg, path, validation_mode="topology_aware", topology_counts=counts)
    order_entry = next(item for item in plan["analyses"] if item["analysis"] == "membrane_order")
    assert order_entry["tail_naming"] == {
        "tail_preset": "charmm36",
        "tails": {"sn1": {"carbon_pattern": r"^C3(\d+)$"}, "sn2": {"carbon_pattern": r"^C2(\d+)$"},
                  "sphingosine": {"carbon_pattern": r"^C(\d+)S$"},
                  "n_acyl": {"carbon_pattern": r"^C(\d+)F$"}},
        "lipid_overrides": {"DOPC": {"sn1": {"carbon_pattern": r"^C3(\d+)$"}}}}
    assert plan["topology_counts"]["s"]["membrane_order"]["species"] == audit["species"]


def test_validate_fails_with_system_context_for_wrong_mapping(tmp_path):
    with pytest.raises(ConfigError, match=r"s: membrane_order tail mapping contradicts topology bonds"):
        _validated(tmp_path, bilayer("macrog"), {"tail_preset": "charmm36",
                                                 "lipid_selection": "resname POPC"})


@pytest.mark.parametrize("domain", ["tm_chains", "ectodomains"])
def test_sdc4_preflight_rejects_lipid_residues_as_protein_domains(tmp_path, domain):
    cfg, _, _, _ = _validated(
        tmp_path, bilayer("macrog"),
        {"tails": MACROG_TAILS, "lipid_selection": "resname POPC"},
        local_order={"enabled": True, "lipid_selection": "resname POPC"},
    )
    # The old fixture used POPC residues as fake protein domains.
    cfg["analyses"]["helix_geometry"]["enabled"] = True
    cfg["selections"]["mechanisms"][domain]["A"] = "resid 1"
    with pytest.raises(ConfigError, match=rf"SDC4 {domain}\.A includes residues outside"):
        validate_selections(cfg, tmp_path)
