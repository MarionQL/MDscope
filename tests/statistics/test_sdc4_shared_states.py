"""Tests for sdc4 shared states."""
import json
import numpy as np
import pandas as pd
import pytest
from mdscope.statistics.shared_states import fit_shared_states


def test_shared_state_model_replicate_balance_and_sampling(tmp_path):
    cfg = {"analyses": {
        "helix_geometry": {"enabled": True},
        "shared_states": {"enabled": True,
                          "features": ["sdc4_ectodomain_A_height_A",
                                       "sdc4_tm_crossing_angle_deg"],
                          "n_states": 2, "seed": 7,
                          "bootstrap_draws": 30,
                          "training_frames_per_replicate": 30,
                          "min_complete_fraction": 1.0},
    }}
    paths = {}
    for system, shift in (("carb", 0.), ("nocarb", 3.)):
        paths[system] = []
        for rep in ("rep1", "rep2"):
            folder = tmp_path / system / rep
            out = folder / "extensions/sdc4_mechanisms"
            out.mkdir(parents=True)
            x = np.r_[np.linspace(1, 2, 20), np.linspace(8, 9, 20)]
            df = pd.DataFrame({
                "time_ps": np.arange(40)*100.,
                "sdc4_ectodomain_A_height_A": x + shift,
                "sdc4_tm_crossing_angle_deg": x * 2 + shift,
                "sdc4_hs_A1_membrane_contact_state": np.r_[[0]*20, [1]*20],
                "sdc4_hs_A1_hydration_water_per_heavy_atom": x,
                "sdc4_hs_A1_ion_Na_count": x*0 + 2,
            })
            df.to_parquet(out / "timeseries.parquet", index=False)
            paths[system].append(folder)
    folder = fit_shared_states(cfg, tmp_path, paths)
    pop = pd.read_parquet(folder / "replicate_populations.parquet")
    assert len(pop) == 8
    assert np.allclose(pop.groupby(["system", "replicate"]).fraction.sum(), 1)
    assignments = pd.read_parquet(folder / "frame_assignments.parquet")
    assert len(assignments) == 160
    conditioned = pd.read_parquet(folder / "state_conditioned_hs_solvation.parquet")
    assert "hydration_water_per_heavy_atom_mean" in conditioned
    assert len(pd.read_parquet(folder / "sampling_diagnostics.parquet")) == 4
    model = json.loads((folder / "model.json").read_text())
    assert model["n_replicates"] == 4


def test_shared_states_exports_replica_conditioned_nxip(tmp_path):
    from mdscope.statistics.shared_states import fit_shared_states
    cfg = {"analyses": {"helix_geometry": {"enabled": True},
                         "shared_states": {"enabled": True, "features": [
                             "sdc4_ectodomain_A_height_A",
                             "sdc4_ectodomain_B_height_A"],
                             "n_states": 2, "seed": 5,
                             "bootstrap_draws": 30,
                             "training_frames_per_replicate": 20,
                             "min_complete_fraction": 1.0}}}
    paths = {}
    for sys, shift in (("with", 0.0), ("without", 1.0)):
        paths[sys] = []
        for r in (1, 2):
            folder = tmp_path / sys / f"rep{r}"
            dest = folder / "extensions/sdc4_mechanisms"
            dest.mkdir(parents=True)
            height = np.r_[np.linspace(1, 2, 10),
                           np.linspace(7, 8, 10)] + shift
            pd.DataFrame({
                "time_ps": np.arange(20) * 10.,
                "sdc4_ectodomain_A_height_A": height,
                "sdc4_ectodomain_B_height_A": height * 1.5,
                "sdc4_motif_NxIP_PROB_1_steric_occlusion_fraction":
                    np.r_[np.full(10, .8), np.full(10, .2)],
                "sdc4_motif_NxIP_PROB_1_hs_PROB_S309_contact_state": np.r_[np.ones(10), np.zeros(10)],
                "sdc4_ectodomain_B_membrane_contact_state": np.r_[np.ones(10), np.zeros(10)],
                "sdc4_hs_A1_membrane_contact_state": np.zeros(20, dtype=int),
                "sdc4_hs_A1_hydration_water_per_heavy_atom": np.ones(20),
            }).to_parquet(dest / "timeseries.parquet", index=False)
            pd.DataFrame({
                "time_ps": np.arange(20) * 10.,
                "region": ["TM_A"] * 20,
                "species": ["GM1a" if sys == "with" else "CER160"] * 20,
                "leaflet": ["upper"] * 20,
                "moiety": ["any"] * 20,
                "contact_fraction": np.full(20, 0.25 * r),
                "composition_enrichment": np.full(20, 1.5 * r),
                "local_composition_enrichment": np.full(20, float(r)),
                "matched_local_contact_fraction": np.full(20, .1 * r),
                "matched_local_composition_enrichment": np.r_[np.full(10, .5 * r), np.full(10, np.nan)],
                "available_molecules": np.full(20, 4),
            }).to_parquet(dest / "lipid_region_specificity.parquet", index=False)
            paths[sys].append(folder)
    output = fit_shared_states(cfg, tmp_path, paths)
    cond = pd.read_parquet(output / "state_conditioned_nxip.parquet")
    assert set(cond["replicate"]) == {"rep1", "rep2"}
    assert len(cond) == 8
    assert (cond["frames_in_state"] > 0).all()
    comp = pd.read_parquet(output / "state_conditioned_nxip_comparisons.parquet")
    assert len(comp) == 2
    assert (comp["n_replicates_0"] == 2).all()
    assert set(comp["inference"]) == {"exploratory; no multiplicity-adjusted test"}
    hs = pd.read_parquet(output / "nxip_hs_contact_conditioning.parquet")
    assert len(hs) == 4
    assert set(hs["hs_chain"]) == {"PROB_S309"}
    membrane = pd.read_parquet(
        output / "nxip_membrane_contact_conditioning.parquet"
    )
    assert len(membrane) == 8
    subset = membrane[membrane.chain.eq("B")]
    assert (subset.frames == 10).all()
    expected = {0: .2, 1: .8}
    for row in subset.itertuples():
        assert row.mean_nxip_occlusion == pytest.approx(
            expected[row.membrane_contact_state]
        )

    assert (hs["frames_contact"] == 10).all()
    assert (hs["frames_no_contact"] == 10).all()
    np.testing.assert_allclose(hs["occlusion_contact_mean"], .8)
    np.testing.assert_allclose(hs["occlusion_no_contact_mean"], .2)

    exposure = pd.read_parquet(
        output / "nxip_state_exposure_threshold_sensitivity.parquet"
    )
    assert set(exposure.threshold) == {.25, .5, .75}
    null = pd.read_parquet(output / "nxip_state_circular_shift_null.parquet")
    assert len(null) == 8
    assert (null.n_shifts == 19).all()
    assert null.observed_difference.notna().all()
    assert (null.shift_null_ci_low <= null.shift_null_ci_high).all()

    assert exposure["exposed_fraction_given_state"].between(0, 1).all()
    mid = exposure[exposure.threshold.eq(.5)]
    assert set(mid["exposed_fraction_given_state"]) == {0., 1.}

    lipid_rep = pd.read_parquet(output / "lipid_specificity_replicate_statistics.parquet")
    assert len(lipid_rep) == 4
    assert set(lipid_rep.species) == {"GM1a", "CER160"}
    sys_stats = pd.read_parquet(output / "lipid_specificity_system_statistics.parquet")
    row = sys_stats.loc[
        sys_stats.system.eq("with")
        & sys_stats.species.eq("GM1a")
        & sys_stats.measure.eq("mean_contact_fraction")
    ].iloc[0]
    assert row.n_replicates == 2
    assert row.replicate_mean == pytest.approx(.375)
    assert row.replicate_bootstrap_ci_low >= .25
    assert row.replicate_bootstrap_ci_high <= .5
    matched = sys_stats.loc[
        sys_stats.system.eq("with")
        & sys_stats.measure.eq("mean_matched_local_enrichment")
    ].iloc[0]
    assert matched.replicate_mean == pytest.approx(.75)
    assert lipid_rep.frames_matched_local_enrichment.eq(10).all()
    assert lipid_rep.frames_matched_local_available.eq(20).all()


@pytest.mark.parametrize("missing,irregular", [(True, False), (False, True)])
def test_shared_states_do_not_resample_across_unknown_temporal_gaps(tmp_path, missing, irregular):
    folder = tmp_path / "system/rep1"
    out = folder / "extensions/sdc4_mechanisms"
    out.mkdir(parents=True)
    x = np.r_[np.zeros(5), np.nan if missing else 0., np.ones(6)*10.]
    times = np.arange(12, dtype=float)
    if irregular:
        times[6:] += 2.
    pd.DataFrame({"time_ps": times, "height": x,
                  "sdc4_motif_NxIP_PROA_1_steric_occlusion_fraction": np.nan_to_num(x)/10.
                  }).to_parquet(out / "timeseries.parquet")
    cfg = {"analyses": {"helix_geometry": {"enabled": True},
                       "shared_states": {"enabled": True, "features": ["height"],
                                         "n_states": 2, "bootstrap_draws": 20,
                                         "min_complete_fraction": .8}}}
    result = fit_shared_states(cfg, tmp_path, {"system": [folder]})
    diag = pd.read_parquet(result / "sampling_diagnostics.parquet").iloc[0]
    assert diag.missing_feature_frames == int(missing)
    assert diag.observed_transitions == (0 if missing else 1)
    assert diag.transitions_across_missing_gaps == int(missing)
    pop = pd.read_parquet(result / "replicate_populations.parquet")
    assert pop.within_replicate_block_ci_low.isna().all()
    assert pd.read_parquet(result / "nxip_state_circular_shift_null.parquet").empty
