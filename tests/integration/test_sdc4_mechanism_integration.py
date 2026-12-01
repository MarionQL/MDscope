"""Tests for sdc4 mechanism integration."""
import json
import numpy as np
import pandas as pd
import pytest
from mdscope.core.mechanism_products import mechanism_product, read_mechanism_timeseries
from mdscope.mechanisms.fused import (FusedMechanisms)
from tests.mechanisms.sdc4_support import _cfg, _run, _synthetic


@pytest.mark.parametrize("lipid", [False, True])
def test_sdc4_observer_and_checkpoint_recovery(tmp_path, lipid):
    _run(tmp_path / "clean", lipid=lipid, occlusion=True)
    _run(tmp_path / "resume", resume=True, lipid=lipid, occlusion=True)
    for folder in ("clean", "resume"):
        out = tmp_path / folder
        data = read_mechanism_timeseries(out)
        assert len(data) == 4
        assert np.all(np.isfinite(data["sdc4_tm_crossing_angle_deg"]))
        assert np.all(np.isfinite(data["sdc4_ectodomain_A_height_A"]))
        assert "sdc4_motif_NxIP_PROA_1_steric_occlusion_fraction" in data
        assert "sdc4_hs_A1_hydration_water_count" in data
        assert np.all(np.isfinite(data["sdc4_local_thickness_A"]))
        assert "sdc4_ectodomain_A_membrane_contact_state" in data
        with np.load(mechanism_product(out, "lipid_density_maps.npz"), allow_pickle=False) as maps:
            assert int(maps["nframes"]) == 4
            assert int(maps["counts"].sum()) <= 4*20
            assert maps["density_per_nm2"].shape[0] == 8
            assert np.all(np.isfinite(maps["bulk_density_per_nm2"]))
        audit = json.loads((out / "extensions/protein_interface/selection_audit.json").read_text())
        assert len(audit["motif_resindices"]) == 2
        assert all(len(audit["gxxxg_resindices"][chain]) == 5 for chain in ("A", "B"))
        assert audit["gxxxg_tm_sequences"] == {"A": "GGIVGAA", "B": "GGIVGAA"}
    a = tmp_path / "clean"
    b = tmp_path / "resume"
    pd.testing.assert_frame_equal(read_mechanism_timeseries(a),
                                  read_mechanism_timeseries(b))
    pd.testing.assert_frame_equal(pd.read_parquet(mechanism_product(a, "residue_occlusion.parquet")),
                                  pd.read_parquet(mechanism_product(b, "residue_occlusion.parquet")))
    if lipid:
        for name in ("lipid_region_specificity", "motif_lipid_residence",
                     "motif_lipid_residence_intermittent", "lipid_residue_contacts"):
            pd.testing.assert_frame_equal(pd.read_parquet(mechanism_product(a, f"{name}.parquet")),
                                          pd.read_parquet(mechanism_product(b, f"{name}.parquet")))
    with np.load(mechanism_product(a, "lipid_density_maps.npz")) as left, np.load(mechanism_product(b, "lipid_density_maps.npz")) as right:
        np.testing.assert_array_equal(left["counts"], right["counts"])


def test_missing_ggivg_fails_with_tm_sequence(tmp_path):
    u, cfg = _synthetic(), _cfg()
    # Changing one residue in B must fail, even if a different GxxxG
    # pattern is present elsewhere in the selected TM segment.
    b = u.select_atoms("chainID PROB and resid 7 and name CA")
    assert len(b) == 1
    u.residues[b.resindices[0]].resname = "ALA"
    with pytest.raises(ValueError, match="No GGIVG found in TM chain B.*sequence="):
        FusedMechanisms(u, cfg, tmp_path)


def test_hs_shape_has_independent_linear_chain_reference(tmp_path):
    _run(tmp_path)
    data=read_mechanism_timeseries(tmp_path)
    # HS_A has two equal-weight sites at z=26 and z=31 Å: Rg=2.5 Å,
    # a perfectly linear shape, and a 5 Å vertical span.
    np.testing.assert_allclose(data.sdc4_hs_A1_radius_of_gyration_A,2.5)
    np.testing.assert_allclose(data.sdc4_hs_A1_shape_anisotropy,1.)
    np.testing.assert_allclose(data.sdc4_hs_A1_vertical_span_A,5.)
