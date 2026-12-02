"""Producer-shaped saved products for the remaining catalog families."""


import json
import numpy as np
import pandas as pd
import pytest

from mdscope.config.defaults import DEFAULTS, merge
from mdscope.core.persistence import atomic_json, atomic_npz, atomic_parquet
from mdscope.reporting.catalog import publish_catalog
from mdscope.reporting.hbond_review import prepare_hbonds
from mdscope.reporting.prototype_data import D, LOW, HIGH, SavedProducts


@pytest.fixture
def extended(tmp_path):
    root = tmp_path / "project_summary/statistics"
    systems = ("film", "solution")
    population = {s: ["r1", "r2"] for s in systems}
    atomic_json(root / "manifest.json", {"status": "complete", "families": {}, "methods": {},
                "replica_population": population, "replicate_paths": [f"{s}/{r}" for s in systems for r in population[s]]})

    def write(path, rows):
        atomic_parquet(root / path, pd.DataFrame(rows))

    rdf = []
    for system in systems:
        for i in range(12):
            rdf.append(dict(system=system, solvent="water", target_class="protein", site_class="polar",
                            r_inner_A=float(i), r_outer_A=float(i + 1), mean_g_bulk=1 + np.exp(-i / 3),
                            sd_g_bulk=.1, n_replicates=2, expected_replicates=2, complete_replica_coverage=i != 4))
    write("solvation/system_rdf.parquet", rdf)
    write("solvation/replicate_rdf.parquet", [dict(row, replicate="r1", g_bulk=row["mean_g_bulk"]) for row in rdf])
    for family, replica_file, comparison_file, identity, value in (
        ("diffusion", "replicate_common_lag_slopes", "common_lag_comparisons", {"metric": "lipid_xy"}, "value"),
        ("coupling", "replicate_correlations", "system_comparisons", {"mechanism": "association", "x": "angle", "y": "water"}, "pearson_block_r"),
    ):
        write(f"{family}/{replica_file}.parquet", [
            dict(identity, system=s, replicate=r, **{value: .4 if s == systems[0] else .5})
            for s in systems for r in population[s]])
        write(f"{family}/{comparison_file}.parquet", [
            dict(identity, system_1=systems[0], system_2=systems[1], **{D: .1, LOW: -.1, HIGH: .2, "ci_level": .95})])
    atomic_parquet(root.parent / "diffusion/replicate_coefficients.parquet", pd.DataFrame([
        dict(system=s, replicate=r, metric="lipid_xy", diffusion_nm2_ns=.15 + .1 * i)
        for i, s in enumerate(systems) for r in population[s]
    ]))
    for name, keys in (
        ("pairs", {"residue_1": "X:ALA1", "residue_2": "X:SER7", "scope": "intrachain"}),
        ("pair_chemistry", {"residue_1": "X:ALA1", "residue_2": "X:SER7", "scope": "intrachain", "chemistry": "backbone_backbone"}),
        ("participation", {"residue": "X:ALA1", "category": "backbone"}),
        ("alpha", {"donor_residue": "X:SER7"}),
    ):
        write(f"figure_inputs/hydrogen_bonds/condition_{name}.parquet", [
            dict(keys, system=s, occupancy=.2 if s == systems[0] else .3, mean_bonds=.5,
                 n_replicates_observed=2, n_replicates_expected=2) for s in systems])
        write(f"figure_inputs/hydrogen_bonds/{name}_contrasts.parquet", [
            dict(keys, system_1=systems[0], system_2=systems[1],
                 occupancy_system2_minus_system1=.1, mean_bonds_system2_minus_system1=0.)])
    write("figure_inputs/hydrogen_bonds/replica_coverage.parquet", [
        dict(system=s, replicate=r, status="static_roles_attested", n_frames=20) for s in systems for r in population[s]])
    response = [dict(system_1=systems[0], system_2=systems[1], chain="X", resid=i, profile=p,
                     position_label=f"X:ALA{i}", standardized_effect=np.sin(i / 4), ci_excludes_zero=i % 3 == 0,
                     difference_system2_minus_system1=.1, difference_ci_low=-.1, difference_ci_high=.2, region_id=None)
                for i in range(1, 42) for p in ("rmsf", "sasa_mean")]
    write("profiles/residue_response_matrix.parquet", response)
    write("profiles/residue_response_regions.parquet", [])
    write("time_series/autocorrelation.parquet", [
        dict(system=s, replicate=r, metric=metric, group=None,
             lag_ps=float(lag), autocorrelation=float(value))
        for s in systems for r in population[s]
        for metric in ("rmsd_A", "area_per_lipid_A2")
        for lag, value in ((0., 1.), (100., .55), (250., -.08))
    ])
    write("time_series/replicate_statistics.parquet", [
        dict(system=s, replicate=r, metric="rmsd_A", group=None, n_frames=100, duration_ps=1000.,
             block_length_frames=5, mean=.3) for s in systems for r in population[s]])
    for s in systems:
        for r in population[s]:
            path = tmp_path / s / r
            atomic_npz(path / "extensions/molecular_distributions/lipid_density_maps.npz",
                       species=np.array(["L1"]), leaflet=np.array(["upper"]), x_edges_A=np.linspace(-10, 10, 6),
                       y_edges_A=np.linspace(-10, 10, 6), density_per_nm2=np.ones((1, 5, 5)),
                       enrichment_fold=np.ones((1, 5, 5)), nframes=np.array(20))
            atomic_json(path / "extensions/molecular_distributions/selection_audit.json", {
                "schema_version": 1, "map_rotation": "common local xy basis",
                "map_density_units": "lipids/nm^2; no protein excluded-area correction",
                "settings": {"map_reference_direction": [1., 0.]},
            })
            atomic_json(path / "extensions/potassium_bridge_audit/topology_audit.json", {
                "schema_version": 1, "same_ion_identity": "topology atom index",
            })
            atomic_parquet(path / "extensions/potassium_bridge_audit/chemical_sites.parquet",
                           pd.DataFrame({"site": ["motif_X"], "atom_index": [1]}))
            atomic_parquet(path / "extensions/potassium_bridge_audit/bridge_frames.parquet",
                           pd.DataFrame({"frame": [0], "time_ps": [0.], "acid_patch": ["motif_X"],
                                         "hs_chain": ["G1"], "eligible_ions": [2], "bridging_ions": [1]}))
            atomic_parquet(path / "extensions/potassium_bridge_audit/rdf_peak_candidates.parquet",
                           pd.DataFrame({"kind": ["K-water"], "first_peak_A": [3.]}))
            atomic_parquet(path / "extensions/solvation/survival.parquet", pd.DataFrame({
                "solvent": ["water"] * 5, "target_id": ["X:ALA1"] * 5, "duration_ps": np.arange(5.) * 10,
                "survival_probability": [1., .8, .6, .3, .1]}))
            atomic_parquet(path / "extensions/potassium_bridge_audit/rdf.parquet", pd.DataFrame({
                "kind": ["K-water"] * 10, "r_inner_A": np.arange(10.), "r_outer_A": np.arange(1., 11.),
                "g_box": 1 + np.exp(-np.arange(10.)), "pair_count": np.arange(10)}))
            atomic_parquet(path / "extensions/potassium_bridge_audit/bridge_summary.parquet", pd.DataFrame({
                "acid_patch": ["motif_X"], "hs_chain": ["G1"], "occupancy": [.2]}))
    for system in systems:
        for replica in population[system]:
            directory = tmp_path / system / replica / "extensions/molecular_contacts"
            atomic_parquet(directory / "lipid_region_specificity.parquet", pd.DataFrame({
                "time_ps": np.arange(8.) * 10, "region": ["motif_X"] * 8,
                "species": ["L1"] * 8, "leaflet": ["upper"] * 8, "moiety": ["any"] * 8,
                "contact_fraction": np.linspace(0, .5, 8),
                "matched_local_contact_fraction": np.linspace(0, .7, 8),
                "matched_local_composition_enrichment": np.linspace(.7, 1.5, 8),
            }))
    from mdscope.statistics.evidence import file_digest
    snapshot = tmp_path / "project_summary/density_snapshots/example"
    atomic_parquet(snapshot / "points.parquet", pd.DataFrame({
        "target": ["membrane"] * 20, "y_A": np.linspace(-10, 10, 20), "z_A": np.sin(np.arange(20.)) * 4,
    }))
    atomic_parquet(snapshot / "selections.parquet", pd.DataFrame({"target": ["membrane"], "selection": ["name P"]}))
    atomic_json(snapshot / "manifest.json", {
        "schema_version": 1, "system": systems[0], "replicate": "r1", "run": "bilayer", "frame": 0,
        "trajectory_time_ps": 0., "outputs": {
            name: file_digest(snapshot / name) for name in ("points.parquet", "selections.parquet")
        },
    })
    state_folder = tmp_path / "project_summary/shared_states"
    atomic_parquet(state_folder / "replicate_populations.parquet", pd.DataFrame([
        dict(system=system, replicate=replica, state=state, fraction=.4 if state == 0 else .6,
             frames=40 if state == 0 else 60, total_frames=100)
        for system in systems for replica in population[system] for state in (0, 1)
    ]))
    atomic_parquet(state_folder / "system_populations.parquet", pd.DataFrame([
        dict(system=system, state=state, mean_replicate_fraction=.4 if state == 0 else .6)
        for system in systems for state in (0, 1)
    ]))
    atomic_parquet(state_folder / "state_centroids.parquet", pd.DataFrame({"state": [0, 1], "rmsd_A": [.2, .8]}))
    atomic_parquet(state_folder / "sampling_diagnostics.parquet", pd.DataFrame([
        dict(system=system, replicate=replica, frames=100, missing_feature_frames=0)
        for system in systems for replica in population[system]
    ]))
    atomic_parquet(state_folder / "full_population_comparisons.parquet", pd.DataFrame([
        dict(state=state, system_1=systems[0], system_2=systems[1], **{D: 0., LOW: -.1, HIGH: .1, "ci_level": .95})
        for state in (0, 1)
    ]))
    cfg = merge(DEFAULTS, {"systems": dict.fromkeys(systems, {})})
    return root, cfg, systems


def test_extended_saved_catalog_renders_and_reverses(extended, tmp_path):
    root, cfg, systems = extended
    ids = ("solvation.rdf_profiles", "quality_control.autocorrelation", "membrane.diffusion",
           "membrane.single_origin_diffusion", "coupling_screen.associations",
           "hydrogen_bonds.connectivity", "hydrogen_bonds.participation",
           "molecular_distributions.spatial_atlas", "solvation.residence_survival",
           "integrative.residue_response", "quality_control.replica_sampling",
           "potassium_bridge_audit.coordination_rdf", "shared_states.populations",
           "density_1d.snapshot", "molecular_contacts.region_cohort_atlas", "shared_states.sampling")
    out = publish_catalog(cfg, root, tmp_path / "catalog", systems[::-1], ids, synthetic=True)
    assert len(list(out.rglob("*.png"))) >= len(ids)
    for identifier in ids:
        folder = out / identifier.split(".")[0] / identifier
        assert list(folder.glob("*.png")) and list(folder.glob("*.csv"))
    single = pd.read_csv(out / "membrane/membrane.single_origin_diffusion/single_origin_values.csv")
    assert set(single.metric) == {"lipid_xy"}
    assert single.diffusion_nm2_ns.notna().all()
    assert set(single.system) == set(systems)
    diffusion = pd.read_csv(out / "membrane/membrane.diffusion/contrast_values.csv").iloc[0]
    assert (diffusion.effect, diffusion.low, diffusion.high) == (-.1, -.2, .1)
    tables = prepare_hbonds(SavedProducts(root, synthetic=True), systems[::-1], "participation")
    assert tables["alpha_contrasts"].display_occupancy.iloc[0] == -.1
    assert tables["alpha_contrasts"].display_mean_bonds.iloc[0] == 0.


def test_mechanistic_scalar_owners_use_native_units(extended, tmp_path):
    from mdscope.registry import statistical_variable_owner

    root, cfg, systems = extended
    cfg["analyses"]["bilayer_normal"]["enabled"] = True
    examples = {
        "bilayer_normal.diagnostics": ("bilayer_normal_valid_fraction", None, "fraction"),
        "helix_geometry.orientation": ("sdc4_tm_crossing_angle_deg", None, "degrees"),
        "protein_interface.geometry_effects": ("sdc4_tm_interface_residue_pairs", None, "residue pairs"),
        "glycan_conformation.shape_association": ("sdc4_hs_G1_extension_A", None, "angstrom"),
        "motif_environment.fingerprint": ("sdc4_motif_example_hydration_water_count", None, "water molecules"),
        "local_membrane.local_bulk": ("sdc4_local_thickness_A", None, "angstrom"),
        "local_environment.composition_fingerprint": ("local_hs_ion_contacts_count", None, "residue pairs"),
        "lipid_enrichment.shell_atlas": ("lipid_footprint_L1_upper_0_5A_area_density_ratio", None, "ratio"),
        "solvation.bridges": ("bridge_present_fraction", "solvation_bridges/water/protein/polar", "fraction"),
        "solvation.coordination": ("mean_n_solvent", "solvation/water/protein/polar", "molecules"),
        "hydration.compartment_site_profiles": ("unique_water_count", "hydration/protein/residue/X:ALA1", "molecules"),
    }
    replicas, contrasts = [], []
    for identifier, (metric, group, units) in examples.items():
        assert statistical_variable_owner(cfg, "time_series", {"metric": metric, "group": group}) == (
            identifier.split(".")[0], units)
        for system in systems:
            for replica in ("r1", "r2"):
                replicas.append(dict(system=system, replicate=replica, metric=metric, group=group, mean=.5,
                                     n_frames=100, duration_ps=1000., block_length_frames=5))
        contrasts.append(dict(system_1=systems[0], system_2=systems[1], metric=metric, group=group,
                              mean_difference_system2_minus_system1=0., mean_difference_ci_low=-.1,
                              mean_difference_ci_high=.1, ci_level=.95))
    atomic_parquet(root / "time_series/replicate_statistics.parquet", pd.DataFrame(replicas))
    atomic_parquet(root / "time_series/system_comparisons.parquet", pd.DataFrame(contrasts))
    out = publish_catalog(cfg, root, tmp_path / "mechanisms", systems, examples, synthetic=True)
    assert len(list(out.rglob("*.png"))) == len(examples)


def test_catalog_owner_coverage_and_cache(extended, tmp_path):
    import json

    from mdscope.reporting.catalog_audit import analysis_coverage, legacy_dispositions

    root, cfg, systems = extended
    coverage = analysis_coverage(cfg)
    assert len(coverage) == 32 and not any(row["status"] == "missing" for row in coverage)
    before = pd.read_parquet(root / "diffusion/replicate_common_lag_slopes.parquet")
    out = publish_catalog(cfg, root, tmp_path / "one", systems,
                          ["membrane.diffusion", "coupling_screen.associations"], synthetic=True)
    assert json.loads((out / "catalog.json").read_text())["saved_table_reads"] == 4
    pd.testing.assert_frame_equal(before, pd.read_parquet(root / "diffusion/replicate_common_lag_slopes.parquet"))
    ids = ["time_series:rmsd_A:timeseries", "profiles:rmsf:system_difference",
           "interactions:ligand_residue:occupancy_heatmap"]
    records = legacy_dispositions(cfg, ids)
    assert len(records) == len(ids)
    # The new temporal composition resolves raw RMSD traces, while distinct
    # interaction heatmaps still require cutover adjudication.
    by_id = {record["legacy_id"]: record for record in records}
    assert by_id["time_series:rmsd_A:timeseries"]["replacement_candidates"] == ["rmsd.temporal"]
    unresolved = by_id["interactions:ligand_residue:occupancy_heatmap"]
    assert unresolved["disposition"] == "catalog_pending"
    assert not unresolved["replacement_candidates"]



def test_replica_population_subset_and_missing_receipts(extended, tmp_path):
    import json

    root, cfg, systems = extended
    manifest = json.loads((root / "manifest.json").read_text())
    manifest["replica_population"]["third"] = ["r1"]
    manifest["replicate_paths"].append("third/r1")
    atomic_json(root / "manifest.json", manifest)
    source = root.parents[1] / systems[0] / "r2/extensions/solvation/survival.parquet"
    source.unlink()
    out = publish_catalog(cfg, root, tmp_path / "subset", systems, ["solvation.residence_survival"], synthetic=True)
    folder = out / "solvation/solvation.residence_survival"
    receipt = json.loads((folder / "dependencies.json").read_text())
    assert any(name.endswith("survival.parquet") and value is None
               for name, value in receipt["dependencies"]["inputs"].items())
    assert (folder / "missing_expected_sources.csv").is_file()
    assert "replica_products.py" in receipt["dependencies"]["code"]



def test_saved_survival_rejects_nonmonotonic_durations(extended, tmp_path):
    root, cfg, systems = extended
    source = root.parents[1] / systems[0] / "r1/extensions/solvation/survival.parquet"
    rows = pd.read_parquet(source)
    rows.loc[2, "survival_probability"] = .95
    atomic_parquet(source, rows)
    with pytest.raises(ValueError, match="Nonmonotonic"):
        publish_catalog(cfg, root, tmp_path / "bad-survival", systems,
                        ["solvation.residence_survival"], synthetic=True)


def test_saved_rdf_rejects_overlapping_radius_bins(extended, tmp_path):
    root, cfg, systems = extended
    source = root / "solvation/system_rdf.parquet"
    rows = pd.read_parquet(source)
    rows.loc[1, "r_inner_A"] = .5
    atomic_parquet(source, rows)
    with pytest.raises(ValueError, match="Overlapping saved RDF bins"):
        publish_catalog(cfg, root, tmp_path / "bad-rdf", systems,
                        ["solvation.rdf_profiles"], synthetic=True)



def test_replica_qc_uses_named_identity_not_input_row_order():
    import matplotlib.pyplot as plt
    from mdscope.reporting.integrative_review import qc_pages

    records = pd.DataFrame([
        dict(system="film", replicate="r1", metric="rmsd_A", group=None, n_frames=100, duration_ps=1000),
        dict(system="solution", replicate="r2", metric="rmsd_A", group=None, n_frames=120, duration_ps=1200),
        dict(system="solution", replicate="r1", metric="rmsd_A", group=None, n_frames=100, duration_ps=1000),
        dict(system="film", replicate="r2", metric="rmsd_A", group=None, n_frames=120, duration_ps=1200),
    ])
    name, figure = next(qc_pages(records, ("film", "solution"),
                                 ("Film", "Solution"), ("#006971", "#aa4b26")))
    try:
        assert name.startswith("quality_control.replica_sampling__page")
        assert "Saved measurement row" not in figure.axes[0].get_xlabel()
        assert {"rmsd_A · r1", "rmsd_A · r2"} == {
            tick.get_text() for tick in figure.axes[0].get_yticklabels()}
        offsets = [collection.get_offsets() for collection in figure.axes[0].collections]
        assert len(offsets) == 2
        # Identical values remain distinguishable by condition, not occluded.
        assert offsets[0][0, 1] != offsets[1][0, 1]
    finally:
        plt.close(figure)



def test_legacy_density_profiles_are_reconciled_without_false_retention():
    from mdscope.reporting.catalog_audit import legacy_dispositions

    cfg = {"systems": {"film": {}, "solution": {}}}
    names = [
        "profiles:density_1d__membrane_relative__water_oxygen__chain_A:profile",
        "profiles:density_1d__membrane_relative__water_oxygen__chain_A:system_difference",
        "profiles:density_1d__membrane_relative__water_oxygen__chain_A:distribution",
        "time_series:rmsd_A:timeseries",
    ]
    rows = {item["legacy_id"]: item for item in legacy_dispositions(cfg, names)}
    for identifier in names[:2]:
        assert rows[identifier]["analysis"] == "density_1d"
        assert rows[identifier]["disposition"] == "consolidated"
        assert rows[identifier]["replacement_candidates"] == ["density_1d.profiles"]
    assert rows[names[2]]["disposition"] == "consolidated"
    assert rows[names[3]]["disposition"] == "consolidated"
    assert rows[names[3]]["replacement_candidates"] == ["rmsd.temporal"]


def test_catalog_rejects_source_change_between_compositions(extended, tmp_path, monkeypatch):
    from mdscope.reporting.catalog import COMPOSITIONS
    from mdscope.statistics.evidence import file_digest

    root, cfg, systems = extended
    source = root / "diffusion/replicate_common_lag_slopes.parquet"
    initial = file_digest(source)
    original = COMPOSITIONS["membrane.diffusion"]

    def replace_source_after_first_figure(*args, **kwargs):
        result = original(*args, **kwargs)
        values = pd.read_parquet(source)
        values["value"] += 1.
        atomic_parquet(source, values)
        return result

    monkeypatch.setitem(COMPOSITIONS, "membrane.diffusion", replace_source_after_first_figure)
    destination = tmp_path / "not_published"
    with pytest.raises(ValueError, match="Saved catalog input changed"):
        publish_catalog(cfg, root, destination, systems,
                        ["membrane.diffusion", "coupling_screen.associations"], synthetic=True)
    assert not destination.exists()
    assert file_digest(source) != initial


def test_legacy_exact_saved_source_replacement_boundaries():
    from mdscope.reporting.catalog_audit import legacy_dispositions

    cfg = {"systems": {"film": {}, "solution": {}}}
    expected = {
        "overview:glycan_conformation:effects": "glycan_conformation.shape_association",
        "overview:coupling_screen:effects": "coupling_screen.associations",
        "lipid_contacts:lipid_contact_matrix_film_upper_enrichment": "lipid_contacts.enrichment_atlas",
        "lipid_contacts:lipid_contact_matrix_film_upper_neighbors_per_molecule": "lipid_contacts.neighbor_count_atlas",
        "sdc4:film:lipid_density_maps": "molecular_distributions.spatial_atlas",
        "profiles:interprotomer_contact_occupancy:profile": "protein_interface.contact_atlas",
        "solvation:contact_survival": "solvation.residence_survival",
        "shared_states:state_sampling_diagnostics": "shared_states.sampling",
    }
    rows = {item["legacy_id"]: item for item in legacy_dispositions(cfg, list(expected))}
    for old, new in expected.items():
        assert rows[old]["disposition"] == "consolidated"
        assert rows[old]["replacement_candidates"] == [new]
    rows = {item["legacy_id"]: item for item in legacy_dispositions(
        cfg, ["diffusion:diffusion_coefficients",
              "sdc4:film:vvhplvpl_proline_ramachandran"])}
    assert rows["diffusion:diffusion_coefficients"]["replacement_candidates"] == [
        "membrane.single_origin_diffusion"]
    assert rows["sdc4:film:vvhplvpl_proline_ramachandran"]["replacement_candidates"] == [
        "motif_environment.ramachandran"]


def test_density_snapshot_uses_configured_condition_palette(extended):
    import matplotlib.pyplot as plt
    from matplotlib.colors import to_rgba
    from mdscope.reporting.snapshot_review import snapshot_pages

    _, _, systems = extended
    points = pd.DataFrame({"target": ["membrane"], "y_A": [1.], "z_A": [2.]})
    palette = ("#123456", "#abcdef")
    _, fig = next(snapshot_pages([({"system": systems[1], "replicate": "r1",
                                    "frame": 0, "trajectory_time_ps": 0.}, points)],
                                 systems, palette))
    try:
        colors = fig.axes[0].collections[0].get_facecolors()[0]
        np.testing.assert_allclose(colors, to_rgba(palette[1], alpha=.5))
    finally:
        plt.close(fig)


def test_single_origin_diffusion_is_not_common_lag_inference(extended, tmp_path):
    root, cfg, systems = extended
    from mdscope.reporting.catalog_audit import legacy_dispositions

    record, = legacy_dispositions(cfg, ["diffusion:diffusion_coefficients"])
    assert record["disposition"] == "consolidated"
    assert record["replacement_candidates"] == ["membrane.single_origin_diffusion"]
    out = publish_catalog(cfg, root, tmp_path / "origin", systems,
                          ["membrane.single_origin_diffusion"], synthetic=True)
    folder = out / "membrane/membrane.single_origin_diffusion"
    receipt = json.loads((folder / "dependencies.json").read_text())
    assert "../diffusion/replicate_coefficients.parquet" in receipt["dependencies"]["inputs"]
    assert "contrast_values.csv" not in {path.name for path in folder.iterdir()}


def test_saved_autocorrelation_preserves_lag_and_identity(extended, tmp_path):
    from mdscope.reporting.catalog_audit import legacy_dispositions

    root, cfg, systems = extended
    old = ["time_series:rmsd_A:autocorrelation",
           "time_series:area_per_lipid_A2:autocorrelation"]
    results = legacy_dispositions(cfg, old)
    assert all(item["replacement_candidates"] == ["quality_control.autocorrelation"]
               and item["disposition"] == "consolidated" for item in results)
    out = publish_catalog(cfg, root, tmp_path / "acf", systems,
                          ["quality_control.autocorrelation"], synthetic=True)
    rows = pd.read_csv(out / "quality_control/quality_control.autocorrelation/saved_acf.csv")
    assert set(rows.metric) == {"rmsd_A", "area_per_lipid_A2"}
    assert set(rows.lag_ps) == {0., 100., 250.}
    assert rows.loc[rows.lag_ps.eq(0.), "autocorrelation"].eq(1.).all()
    assert (rows.autocorrelation < 0).any()


def test_saved_autocorrelation_rejects_duplicate_lag(extended, tmp_path):
    root, cfg, systems = extended
    source = root / "time_series/autocorrelation.parquet"
    rows = pd.read_parquet(source)
    rows.loc[1, "lag_ps"] = rows.loc[0, "lag_ps"]
    atomic_parquet(source, rows)
    with pytest.raises(ValueError, match="Duplicate saved autocorrelation lag"):
        publish_catalog(cfg, root, tmp_path / "bad-acf", systems,
                        ["quality_control.autocorrelation"], synthetic=True)


def test_profile_replica_distribution_has_exact_legacy_mapping():
    from mdscope.reporting.catalog_audit import legacy_dispositions

    cfg = {"systems": {"film": {}, "solution": {}}}
    identities = {
        "profiles:rmsf:distribution": "rmsf.residue_profile",
        "profiles:sasa_mean:distribution": "sasa.residue_accessibility",
        "profiles:sasa_buried_nm2__local:distribution": "sasa.burial",
        "profiles:lipid_order__POPC__sn1:distribution": "membrane_order.tail_profiles",
        "profiles:residue_membrane_distance__default__mean_min_distance_A:distribution":
            "residue_membrane_distance.sequence_profile",
        "profiles:interprotomer_contact_occupancy:distribution": "protein_interface.contact_atlas",
    }
    records = {row["legacy_id"]: row for row in legacy_dispositions(cfg, list(identities))}
    for source, target in identities.items():
        assert records[source]["disposition"] == "consolidated"
        assert records[source]["replacement_candidates"] == [target]
    residual = legacy_dispositions(cfg, ["profiles:density_1d__membrane_relative__water:distribution"])
    assert residual[0]["disposition"] == "consolidated"


def test_density_distribution_legacy_has_saved_replica_composition():
    from mdscope.reporting.catalog_audit import legacy_dispositions

    cfg = {"systems": {"film": {}, "solution": {}}}
    records = legacy_dispositions(cfg, [
        "profiles:density_1d__membrane_relative__water:distribution"])
    assert records[0]["disposition"] == "consolidated"
    assert records[0]["replacement_candidates"] == ["density_1d.profiles"]


def test_distance_matrix_basic(extended, tmp_path):
    from mdscope.reporting.catalog_audit import legacy_dispositions

    root, cfg, systems = extended
    cfg["analyses"]["residue_membrane_distance"] = {"enabled": True}
    for system in systems:
        for rep in ("r1", "r2"):
            folder = root.parents[1] / system / rep / "profiles/residue_membrane_distance/default"
            folder.mkdir(parents=True, exist_ok=True)
            np.save(folder / "distance_matrix_A.npy", np.array([
                [2., 3., np.nan], [1., 4., 6.], [0., 7., 8.]], dtype=np.float32))
            np.save(folder / "time_ps.npy", np.array([0., 110., 600.]))
            atomic_parquet(folder / "residues.parquet", pd.DataFrame({
                "residue_order": [0, 1, 2],
                "topology_residue_index": [101, 108, 115],
                "residue": ["A:ALA9", "A:GLY20", "B:SER2"],
            }))
    identifier = "residue_membrane_distance.temporal_matrix"
    out = publish_catalog(cfg, root, tmp_path / "distance", systems[::-1],
                          [identifier], synthetic=True)
    folder = out / "residue_membrane_distance" / identifier
    assert list(folder.glob("*.png"))
    sources = pd.read_csv(folder / "matrix_sources.csv")
    assert set(sources.system) == set(systems)
    assert set(sources.n_residues) == {3}
    assert set(sources.n_frames) == {3}
    source_labels = pd.read_csv(folder / "residue_axis.csv")
    assert set(source_labels.residue) == {"A:ALA9", "A:GLY20", "B:SER2"}
    assert set(source_labels.topology_residue_index) == {101, 108, 115}
    record, = legacy_dispositions(cfg, [
        "profiles:residue_membrane_distance__default:film:distance_heatmap"])
    assert record["replacement_candidates"] == [identifier]


def test_distance_matrix_invalid_time(extended, tmp_path):
    root, cfg, systems = extended
    cfg["analyses"]["residue_membrane_distance"] = {"enabled": True}
    folder = root.parents[1] / systems[0] / "r1/profiles/residue_membrane_distance/default"
    folder.mkdir(parents=True, exist_ok=True)
    np.save(folder / "distance_matrix_A.npy", np.ones((3, 2), dtype=np.float32))
    np.save(folder / "time_ps.npy", np.array([0., 100., 100.]))
    atomic_parquet(folder / "residues.parquet", pd.DataFrame({
        "residue_order": [0, 1], "topology_residue_index": [1, 2],
        "residue": ["A:GLY1", "A:GLY2"],
    }))
    with pytest.raises(ValueError, match="Invalid saved distance time axis"):
        publish_catalog(cfg, root, tmp_path / "invalid", systems,
                        ["residue_membrane_distance.temporal_matrix"], synthetic=True)
    assert not (tmp_path / "invalid").exists()


def test_region_summary_basic(extended, tmp_path):
    root, cfg, systems = extended
    source = root.parents[1] / systems[0] / "r1/extensions/molecular_contacts/lipid_region_specificity.parquet"
    frame = pd.read_parquet(source)
    frame["local_composition_enrichment"] = np.linspace(.5, 1.5, len(frame))
    atomic_parquet(source, frame)
    ids = ["molecular_contacts.region_summary"]
    out = publish_catalog(cfg, root, tmp_path / "region-summary", systems, ids, synthetic=True)
    folder = out / "molecular_contacts/molecular_contacts.region_summary"
    assert list(folder.glob("*.png"))
    descriptive = pd.read_csv(folder / "region_replica_descriptive_means.csv")
    assert "local_composition_enrichment" in descriptive
    assert "n_finite_contact_fraction" in descriptive
    assert descriptive.loc[descriptive.n_finite_contact_fraction.gt(0), "contact_fraction"].notna().all()
    raw = pd.read_csv(folder / "region_raw_values.csv")
    assert set(raw.system) == set(systems)
    from mdscope.reporting.catalog_audit import legacy_dispositions
    for variant in ("lipid_region_mean_contact_fraction", "lipid_region_mean_local_enrichment",
                    "lipid_region_mean_matched_local_contact_fraction",
                    "lipid_region_mean_matched_local_enrichment",
                    "lipid_region_moiety_contact_fraction"):
        row, = legacy_dispositions(cfg, [f"sdc4:film:{variant}"])
        assert row["replacement_candidates"] == ids


def test_solvation_trace_basic(extended, tmp_path):
    from mdscope.reporting.catalog_audit import legacy_dispositions

    root, cfg, systems = extended
    for system in systems:
        for replicate in ("r1", "r2"):
            source = root.parents[1] / system / replicate / "extensions/solvation/species_timeseries.parquet"
            atomic_parquet(source, pd.DataFrame({
                "time_ps": [0., 100., 290., 700.],
                "solvent": ["water"] * 4,
                "target_class": ["protein"] * 4,
                "site_class": ["polar"] * 4,
                "mean_n_solvent": [0., 2., 4., 1.],
            }))
    identifier = "solvation.count_traces"
    out = publish_catalog(cfg, root, tmp_path / "solvation-traces", systems,
                          [identifier], synthetic=True)
    folder = out / "solvation" / identifier
    assert len(list(folder.glob("*.png"))) == 1
    rows = pd.read_csv(folder / "solvation_replica_count_traces.csv")
    assert set(rows.time_ps) == {0., 100., 290., 700.}
    assert rows.mean_n_solvent.eq(0).any()
    old, = legacy_dispositions(cfg, ["solvation:water_and_ions"])
    assert old["replacement_candidates"] == [identifier]


def test_overview_source_basic(extended, tmp_path):
    from mdscope.reporting.catalog_audit import legacy_dispositions
    from mdscope.reporting.prototype_data import D, LOW, HIGH

    root, cfg, systems = extended
    cfg["analyses"]["lipid_contacts"] = {"enabled": True}
    rep_path = root / "time_series/replicate_statistics.parquet"
    reps = pd.read_parquet(rep_path)
    records = []
    for metric in ("lipid_contact_pair_count", "sdc4_lipid_leaflet_upper_count"):
        for system in systems:
            for replicate in ("r1", "r2"):
                records.append(dict(system=system, replicate=replicate,
                                    metric=metric, group=None, mean=2.))
    atomic_parquet(rep_path, pd.concat([reps, pd.DataFrame(records)], ignore_index=True))
    atomic_parquet(root / "time_series/system_comparisons.parquet", pd.DataFrame([
        dict(system_1=systems[0], system_2=systems[1], metric=metric, group=None,
             **{"mean_" + D: .5, "mean_" + LOW: -.1, "mean_" + HIGH: 1.2,
                "ci_level": .95})
        for metric in ("lipid_contact_pair_count", "sdc4_lipid_leaflet_upper_count")
    ]))
    for system in systems:
        for replicate in ("r1", "r2"):
            source = (root.parents[1] / system / replicate /
                      "extensions/molecular_distributions/timeseries.parquet")
            atomic_parquet(source, pd.DataFrame({
                "time_ps": [0., 100., 270.],
                "sdc4_lipid_leaflet_upper_count": [2., 3., 4.],
            }))
    ids = ["lipid_contacts.scalar_effects", "molecular_distributions.scalar_effects",
           "molecular_distributions.temporal"]
    out = publish_catalog(cfg, root, tmp_path / "overview", systems, ids, synthetic=True)
    for identifier in ids:
        owner = identifier.split(".", 1)[0]
        assert list((out / owner / identifier).glob("*.png"))
    mappings = {
        "overview:lipid_contacts:effects": ids[0],
        "overview:molecular_distributions:effects": ids[1],
        "overview:molecular_distributions:distributions": ids[2],
    }
    for old, new in mappings.items():
        record, = legacy_dispositions(cfg, [old])
        assert record["disposition"] == "consolidated"
        assert record["replacement_candidates"] == [new]
    for retired in ("overview:molecular_contacts:effects",
                    "overview:residue_environment:distributions"):
        record, = legacy_dispositions(cfg, [retired])
        assert record["disposition"] == "retired"
        assert record["replacement_candidates"]


def test_catalog_vector_pdf_books_are_selected_and_receipted(extended, tmp_path):
    from pypdf import PdfReader
    from mdscope.reporting.catalog import publish_catalog

    root, cfg, systems = extended
    ids = ["quality_control.autocorrelation", "solvation.rdf_profiles"]
    out = publish_catalog(cfg, root, tmp_path / "pdf-books", systems, ids, synthetic=True)
    catalog = json.loads((out / "catalog.json").read_text())
    reports = catalog["reports"]
    assert set(reports) == {"quality_control", "scientific"}
    assert reports["quality_control"]["source_pages"][0]["figure_id"] == ids[0]
    assert reports["scientific"]["source_pages"][0]["figure_id"] == ids[1]
    for name, record in reports.items():
        destination = out / record["path"]
        pages = PdfReader(destination).pages
        assert len(pages) == record["page_count"]
        sources = [out / item["source"] for item in record["source_pages"]]
        source_pages = [page for source in sources for page in PdfReader(source).pages]
        assert len(pages) == len(source_pages)
        for assembled, original in zip(pages, source_pages):
            assert float(assembled.mediabox.width) == pytest.approx(float(original.mediabox.width))
            assert float(assembled.mediabox.height) == pytest.approx(float(original.mediabox.height))
        for item in record["source_pages"]:
            source = out / item["source"]
            assert source.is_file()
            assert item["sha256"] == __import__("hashlib").sha256(source.read_bytes()).hexdigest()
        assert destination.read_bytes().startswith(b"%PDF-")


def test_catalog_pdf_assembly_failure_preserves_prior_generation(extended, tmp_path, monkeypatch):
    import mdscope.reporting.catalog as catalog

    root, cfg, systems = extended
    target = tmp_path / "published"
    previous = catalog.publish_catalog(
        cfg, root, target, systems, ["solvation.rdf_profiles"], synthetic=True)
    initial = {p.relative_to(previous): p.read_bytes()
               for p in previous.rglob("*") if p.is_file()}

    def fail(*args, **kwargs):
        raise RuntimeError("synthetic PDF merge failed")

    monkeypatch.setattr(catalog, "assemble_pdf_reports", fail)
    with pytest.raises(RuntimeError, match="synthetic PDF merge failed"):
        catalog.publish_catalog(cfg, root, target, systems,
                                ["quality_control.autocorrelation"], synthetic=True)
    assert {p.relative_to(previous): p.read_bytes()
            for p in previous.rglob("*") if p.is_file()} == initial
    assert not list(tmp_path.glob(".catalog-review-*"))


def test_catalog_reuses_current_generation_and_invalidates_changed_source(extended, tmp_path, monkeypatch):
    import mdscope.reporting.catalog as catalog
    from mdscope.core.persistence import atomic_parquet

    root, cfg, systems = extended
    chosen = ("solvation.rdf_profiles", "quality_control.autocorrelation")
    output = tmp_path / "reusable"
    catalog.publish_catalog(cfg, root, output, systems, chosen, synthetic=True)
    before = {p.relative_to(output): p.read_bytes()
              for p in output.rglob("*") if p.is_file()}

    def unwanted(*args, **kwargs):
        raise RuntimeError("Unchanged figure was rerendered")

    original = catalog.COMPOSITIONS[chosen[0]]
    with monkeypatch.context() as patch:
        patch.setitem(catalog.COMPOSITIONS, chosen[0], unwanted)
        catalog.publish_catalog(cfg, root, output, systems, chosen, synthetic=True)
    assert {p.relative_to(output): p.read_bytes()
            for p in output.rglob("*") if p.is_file()} == before

    changed = root / "solvation/replicate_rdf_shells.parquet"
    # The RDF source change affects one scientific composition but not the ACF.
    # Reuse is checked against the exact saved input digest, not a timestamp.
    with monkeypatch.context() as patch:
        patch.setitem(catalog.COMPOSITIONS, chosen[0], unwanted)
        with pytest.raises(RuntimeError, match="Unchanged figure was rerendered"):
            table = pd.read_parquet(changed)
            table.iloc[0, table.columns.get_loc("g_bulk")] += 0.1
            atomic_parquet(changed, table)
            catalog.publish_catalog(cfg, root, output, systems, chosen, synthetic=True)
    # A failed replacement leaves the previous generation and every byte intact.
    assert {p.relative_to(output): p.read_bytes()
            for p in output.rglob("*") if p.is_file()} == before

    catalog.publish_catalog(cfg, root, output, systems, chosen, synthetic=True)
    receipt = json.loads((output / "catalog.json").read_text())
    assert "quality_control.autocorrelation" in receipt["reused_figure_ids"]
    assert "solvation.rdf_profiles" not in receipt["reused_figure_ids"]


def test_catalog_rejects_corrupt_previous_pdf_for_reuse(extended, tmp_path, monkeypatch):
    import mdscope.reporting.catalog as catalog

    root, cfg, systems = extended
    target = tmp_path / "corrupt"
    identifier = "solvation.rdf_profiles"
    catalog.publish_catalog(cfg, root, target, systems, [identifier], synthetic=True)
    receipt = json.loads((target / "catalog.json").read_text())
    source = target / receipt["reports"]["scientific"]["source_pages"][0]["source"]
    source.write_bytes(b"bad PDF bytes")
    original = catalog.COMPOSITIONS[identifier]
    calls = []
    def checked(*args, **kwargs):
        calls.append(True)
        return original(*args, **kwargs)
    with monkeypatch.context() as patch:
        patch.setitem(catalog.COMPOSITIONS, identifier, checked)
        catalog.publish_catalog(cfg, root, target, systems, [identifier], synthetic=True)
    assert calls
    assert (target / "reports/scientific.pdf").read_bytes().startswith(b"%PDF-")
