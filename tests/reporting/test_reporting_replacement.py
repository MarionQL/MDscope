"""Saved-table contracts for the isolated #321 compositions."""

import json
from itertools import product

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from PIL import Image
import pytest

from mdscope.config.defaults import DEFAULTS
from mdscope.config.validators.plots import validate_plots
from mdscope.core.persistence import atomic_parquet
from mdscope.reporting import prototype_data as data, prototype_draw as draw
from mdscope.reporting.prototype_review import publish_review
from mdscope.statistics.dependencies import family_dependencies, output_receipt

SYSTEMS = ("alpha", "beta")


@pytest.fixture
def saved(tmp_path):
    root = tmp_path / "statistics"

    def write(path, rows):
        atomic_parquet(root / f"{path}.parquet", pd.DataFrame(rows))

    contrasts = dict(system_1="alpha", system_2="beta", ci_level=.95, bootstrap_draws=2000)
    keys = [f"bilayer_normal_{leaf}_mean_deg" for leaf in ("upper", "lower")]
    write("time_series/system_comparisons", [
        {**contrasts, "group": None, "metric": metric,
         "mean_" + data.D: estimate, "mean_" + data.LOW: low, "mean_" + data.HIGH: high}
        for metric, estimate, low, high in zip(keys, [-1., 0.], [-2., np.nan], [-.5, np.nan])
    ])
    write("time_series/system_statistics", [
        dict(system="alpha", group=None, metric="bilayer_normal_TEST_upper_mean_deg", mean=8.)
    ])
    write("evidence/families/bilayer_normal", [
        dict(record_type="contrast", estimator="mean", system_1="alpha", system_2="beta",
             observable=json.dumps(dict(group="", metric=keys[0])), adjusted_supported=True,
             source_table="time_series/system_comparisons.parquet", evidence_id="adjusted")
    ])
    topology, means, profiles = [], [], []
    for system, pos in product(SYSTEMS, [1, 2, 4, 5]):
        label = f"P:ALA{pos + 10}"
        index = pos + (10 if system == "alpha" else 120)
        complete = pos != 5 or system == "alpha"
        topology.append(dict(system=system, chain="P", residue=label, topology_residue_index=index,
                             n_replicates_expected=3, n_replicates_observed=3 if complete else 2))
        for state, effect in zip(data.STATES, (.2, -.1, -.1)):
            identity = dict(profile=f"dssp_{state}_occupancy", position_label=label, position=pos - 1.)
            means.append(dict(**identity, system=system, mean=.3 + (effect if system == "beta" else 0.)))
            if system == "alpha":
                profiles.append({**contrasts, **identity, data.D: effect,
                                 data.LOW: effect - .05, data.HIGH: effect + .05})
    write("figure_inputs/dssp/condition_diversity", topology)
    write("profiles/system_profiles", means)
    write("profiles/system_comparisons", profiles)
    species = ["A", "B"]
    cells, comparisons = [], []
    for a, b in product(species, repeat=2):
        identity = dict(leaflet="upper", level="species", metric="enrichment", species_a=a, species_b=b)
        value = 0. if a == b else np.nan
        cells.extend(dict(**identity, system=system, mean=value, ci_level=.95,
                          mean_ci_low=np.nan, mean_ci_high=np.nan) for system in SYSTEMS)
        comparisons.append({**identity, **contrasts, data.D: value, data.LOW: np.nan,
                            data.HIGH: np.nan})
    write("lipid_contacts/system_statistics", cells)
    write("lipid_contacts/system_comparisons", comparisons)
    write("time_series/replicate_statistics", [
        dict(system=system, replicate="r1", group=None, metric=metric, mean=8.)
        for system, metric in product(SYSTEMS, keys)
    ])
    write("profiles/replicate_profiles", [
        dict(system=row["system"], replicate="r1", profile=row["profile"],
             position_label=row["position_label"], position=row["position"], value=row["mean"])
        for row in means
    ])
    write("figure_inputs/dssp/replica_diversity", [
        dict(**row, replicate="r1", n_frames=20, n_frames_observed=19 if row["system"] == "beta"
             and row["residue"] == "P:ALA15" else 20) for row in topology
    ])
    write("lipid_contacts/replicate_statistics", [dict(**row, replicate="r1") for row in cells])
    return root


def test_saved_identity_reversal_and_missingness(saved):
    products = data.SavedProducts(saved, synthetic=True)
    table = data.bilayer(products, SYSTEMS[::-1]).set_index("metric")
    upper = table.loc["bilayer_normal_upper_mean_deg"]
    assert [upper.effect, upper.low, upper.high] == [1., .5, 2.]
    assert upper.adjusted
    assert upper.evidence_id == "adjusted"
    assert upper["mean_" + data.D] == -1.
    assert upper.system_1 == "alpha" and upper.display_system_1 == "beta"
    assert table.loc["bilayer_normal_lower_mean_deg", "evidence_status"] == "no_ci"
    assert table.loc["bilayer_normal_TEST_upper_mean_deg", "evidence_status"] == "missing"
    absolute, differences, axis, _ = data.dssp(products, SYSTEMS[::-1], {})
    assert set(axis.sequence_position) == {1, 2, 4, 5}
    assert absolute.loc[absolute.sequence_position.eq(5) & absolute.system.eq("beta"),
                        "display_mean"].isna().all()
    assert differences.loc[differences.sequence_position.eq(5), "effect"].isna().all()
    row = differences.loc[differences.profile.eq("dssp_helix_occupancy")].iloc[0]
    np.testing.assert_allclose([row.effect, row.low, row.high], [-.2, -.25, -.15])
    assert row.position_label == "P:ALA11"


def test_matrix_symmetry_shared_scales_and_paging(saved):
    means, comp = data.lipid(data.SavedProducts(saved, synthetic=True), SYSTEMS)
    labels = ("Alpha", "Beta")
    _, fig = next(draw.lipid_pages(means, comp, SYSTEMS, labels, (draw.TEAL, draw.RUST), ["B", "A"]))
    try:
        axes = fig.axes
        assert axes[0].images[0].norm is axes[1].images[0].norm
        assert axes[0].get_xticklabels()[0].get_text() == "B"
        values = axes[0].images[0].get_array()
        assert values[0, 0] == 0 and values.mask[1, 0]
        assert axes[2].images[0].norm.vmin == -axes[2].images[0].norm.vmax
    finally:
        plt.close(fig)
    path = saved / "lipid_contacts/system_statistics.parquet"
    broken = pd.read_parquet(path)
    broken.loc[broken.species_a.eq("A") & broken.species_b.eq("B"), "mean"] = .3
    atomic_parquet(path, broken)
    with pytest.raises(ValueError, match="Asymmetric"):
        data.lipid(data.SavedProducts(saved, synthetic=True), SYSTEMS)
    forest = data.bilayer(data.SavedProducts(saved, synthetic=True), SYSTEMS)
    pages = list(draw.forest_pages(pd.concat([forest] * 10), labels))
    try:
        assert len(pages) == 3
        assert len({fig.axes[0].get_xlim() for _, fig in pages}) == 1
    finally:
        for _, fig in pages:
            plt.close(fig)
    # Eleven species are split into two diagonal tiles and one cross tile.
    order = list("ABCDEFGHIJK")
    big = pd.DataFrame(list(product(order, repeat=2)), columns=data.PAIR).assign(leaflet="upper")
    means = pd.concat([big.assign(system=s, mean=1.) for s in SYSTEMS])
    comp = big.assign(effect=0., low=np.nan, high=np.nan, ci_level=.95,
                      evidence_status="no_ci", adjusted=False)
    pages = list(draw.lipid_pages(means, comp, SYSTEMS, labels, (draw.TEAL, draw.RUST), order))
    try:
        assert len(pages) == 3
        assert all(fig.axes[0].images[0].norm is pages[0][1].axes[0].images[0].norm for _, fig in pages)
    finally:
        for _, fig in pages:
            plt.close(fig)


@pytest.mark.integration
def test_publication_exports_and_annotations(saved, tmp_path):
    cfg = {"systems": dict.fromkeys(SYSTEMS, {})}
    before = output_receipt(saved)
    out = publish_review(cfg, saved, tmp_path / "plain", SYSTEMS, synthetic=True)
    # The figure-review workflow retains this actual entry-point output as an artifact.
    import os
    import shutil

    review_artifact = os.environ.get("MDSCOPE_REVIEW_ARTIFACT")
    if review_artifact:
        shutil.copytree(out, review_artifact, dirs_exist_ok=True)
    expected_sizes = {"bilayer_normal_01.png": (2000, 850), "dssp_chain_01_01.png": (2200, 1360),
                      "lipid_enrichment_atlas_01.png": (2500, 1740)}
    for name, size in expected_sizes.items():
        with Image.open(out / name) as image:
            assert image.size == size
    annotations = {"sequence": [{"kind": "line", "chain": "P", "run": "dssp",
                                 "position": 2, "label": "Attachment site"}]}
    changed = {**cfg, "plots": {"annotations": annotations}}
    validate_plots(changed)
    annotated = publish_review(changed, saved, tmp_path / "annotated", SYSTEMS, synthetic=True)
    assert "Attachment site" in (annotated / "dssp_chain_01_01.svg").read_text()
    assert "Attachment site" not in (out / "dssp_chain_01_01.svg").read_text()
    for csv in out.glob("*.csv"):
        assert csv.read_bytes() == (annotated / csv.name).read_bytes()
    assert before == output_receipt(saved)
    assert json.loads((out / "dependencies.json").read_text())["outputs"] == output_receipt(out)
    reread = pd.read_csv(out / "bilayer_normal_values.csv")
    raw = pd.read_parquet(saved / "time_series/system_comparisons.parquet")
    for row in reread.loc[reread.effect.notna()].itertuples():
        assert row.effect == raw.iloc[int(row.source_row)]["mean_" + data.D]
    for family in ("profiles", "time_series", "lipid_contacts"):
        assert family_dependencies(DEFAULTS, family, {}) == family_dependencies(
            {**DEFAULTS, "plots": changed["plots"]}, family, {})
    annotations["sequence"][0]["position"] = 3
    with pytest.raises(ValueError, match="outside saved DSSP topology"):
        publish_review(changed, saved, tmp_path / "bad", SYSTEMS, synthetic=True)
    annotations["sequence"][0]["position"] = True
    with pytest.raises(ValueError, match="positive integers"):
        validate_plots(changed)

def test_replica_views_use_saved_identity_and_coverage(saved, tmp_path):
    cfg = {"systems": dict.fromkeys(SYSTEMS, {})}
    out = publish_review(cfg, saved, tmp_path / "replicas", SYSTEMS, synthetic=True, replica_views=True)
    assert (out / "bilayer_normal_replicas_mean_01.png").is_file()
    assert (out / "lipid_enrichment_replicas_02.png").is_file()
    assert "Replica profiles" in (out / "dssp_chain_01_01.svg").read_text()
    rows = pd.read_csv(out / "dssp_replica_values.csv")
    missing = rows.system.eq("beta") & rows.position_label.eq("P:ALA15")
    assert rows.loc[missing, "display_value"].isna().all()
    assert rows.loc[~missing, "display_value"].notna().all()


def test_dssp_sequence_pagination_keeps_shared_limits(saved):
    products = data.SavedProducts(saved, synthetic=True)
    means, comparisons, axis, regions = data.dssp(products, SYSTEMS, {})
    axis.loc[axis.residue.eq("P:ALA15"), "sequence_position"] = 205
    records = list(draw.dssp_pages(means, comparisons, axis, regions, SYSTEMS, SYSTEMS,
                                   (draw.TEAL, draw.RUST), []))
    try:
        assert [(chain, page) for chain, page, _ in records] == [(1, 1), (1, 2)]
        assert len({fig.axes[1].get_ylim() for _, _, fig in records}) == 1
    finally:
        for _, _, fig in records:
            plt.close(fig)



def test_review_requires_receipts_and_rejects_stale_evidence(saved, tmp_path):
    from mdscope.statistics.evidence import file_digest

    cfg = {"systems": dict.fromkeys(SYSTEMS, {})}
    destination = tmp_path / "strict"
    with pytest.raises(ValueError, match="complete"):
        publish_review(cfg, saved, destination, SYSTEMS)
    manifest = saved / "manifest.json"
    manifest.write_text(json.dumps({"status": "complete"}))
    with pytest.raises(ValueError, match="evidence manifest"):
        publish_review(cfg, saved, destination, SYSTEMS)
    extra = saved / "unrelated.parquet"
    atomic_parquet(extra, pd.DataFrame({"value": [1]}))
    receipt = saved / "evidence/manifest.json"
    name = "families/bilayer_normal.parquet"
    receipt.write_text(json.dumps({
        "schema_version": 1, "status": "complete",
        "statistics_manifest_sha256": file_digest(manifest),
        "sources": [{"path": extra.name, "sha256": file_digest(extra)}],
        "products": {name: file_digest(saved / "evidence" / name)},
    }))
    products = data.SavedProducts(saved)
    products.validate_evidence()
    assert products.digests[extra.name] == file_digest(extra)
    atomic_parquet(extra, pd.DataFrame({"value": [2]}))
    with pytest.raises(ValueError, match="Stale evidence source"):
        publish_review(cfg, saved, destination, SYSTEMS)
    assert not destination.exists()
    receipt.write_text(json.dumps({"schema_version": 1, "status": "disabled"}))
    with pytest.raises(ValueError, match="Unexpected evidence"):
        publish_review(cfg, saved, destination, SYSTEMS)
    (saved / "evidence" / name).unlink()
    products = data.SavedProducts(saved)
    assert products.read("evidence/" + name, optional=True).empty



def test_condition_colors_and_shared_replica_scale(saved):
    products = data.SavedProducts(saved, synthetic=True)
    forest = data.bilayer(products, SYSTEMS[::-1])
    colors = ("#123456", "#987654")
    _, fig = next(draw.forest_pages(forest, SYSTEMS[::-1], colors))
    try:
        from matplotlib.colors import to_rgba
        assert any(np.allclose(collection.get_facecolors()[0], to_rgba(colors[1]))
                   for collection in fig.axes[0].collections if len(collection.get_facecolors()))
    finally:
        plt.close(fig)
    means, comp = data.lipid(products, SYSTEMS)
    replica = means.assign(replicate="r1", mean=5.)
    norm = draw.enrichment_norm(means, replica)
    assert norm.vmax == 5.
    _, atlas = next(draw.lipid_pages(means, comp, SYSTEMS, SYSTEMS, colors, [], absolute_norm=norm))
    _, panel = next(draw.replica_lipid_pages(replica, SYSTEMS, SYSTEMS, colors, [], absolute_norm=norm))
    try:
        assert atlas.axes[0].images[0].norm is panel.axes[0].images[0].norm
    finally:
        plt.close(atlas)
        plt.close(panel)


def test_species_statistics_have_distinct_labels(saved):
    path = saved / "time_series/system_comparisons.parquet"
    rows = pd.read_parquet(path)
    species = pd.concat([rows.iloc[[0]].assign(metric=f"bilayer_normal_TEST_upper_{stat}_deg")
                         for stat in ("mean", "sd")])
    atomic_parquet(path, pd.concat([rows, species]))
    forest = data.bilayer(data.SavedProducts(saved, synthetic=True), SYSTEMS)
    labels = forest.loc[forest.panel.eq("Lipid-specific"), "label"]
    assert len(labels) == 2 and labels.is_unique



def test_mixed_interval_definitions_are_explicit(saved):
    forest = data.bilayer(data.SavedProducts(saved, synthetic=True), SYSTEMS)
    first = forest.index[forest.low.notna()][0]
    forest.loc[first, "ci_method"] = "method A"
    second = forest.index[forest.evidence_status.eq("no_ci")][0]
    forest.loc[second, ["low", "high", "ci_level", "ci_method", "evidence_status"]] = [
        -.2, .2, .9, "method B", "includes_zero"]
    _, fig = next(draw.forest_pages(forest, SYSTEMS))
    try:
        assert len(draw._ci_definitions(forest)) == 2
        assert any("method A" in text.get_text() and "method B" in text.get_text()
                   for text in fig.texts)
        assert all("[" in tick.get_text() for tick in fig.axes[0].get_yticklabels())
    finally:
        plt.close(fig)


def test_reference_catalog_selects_each_composition(saved, tmp_path):
    from mdscope.reporting.catalog import publish_catalog

    cfg = {"systems": dict.fromkeys(SYSTEMS, {})}
    ids = ["bilayer_normal.angle_effects", "dssp.state_profiles", "lipid_contacts.enrichment_atlas"]
    out = publish_catalog(cfg, saved, tmp_path / "selected", SYSTEMS, ids, synthetic=True)
    assert len(list(out.rglob("*.png"))) == 3


def test_dssp_replica_basic(saved, tmp_path):
    from mdscope.reporting.catalog import publish_catalog
    from mdscope.reporting.catalog_audit import legacy_dispositions

    cfg = {"systems": dict.fromkeys(SYSTEMS, {})}
    identifier = "dssp.replica_distributions"
    output = publish_catalog(cfg, saved, tmp_path / "dssp-replicas", SYSTEMS,
                             [identifier], synthetic=True)
    folder = output / "dssp" / identifier
    assert len(list(folder.glob("*.png"))) == 1
    data_values = pd.read_csv(folder / "dssp_replica_values.csv")
    assert set(data_values.profile) == {
        "dssp_helix_occupancy", "dssp_sheet_occupancy", "dssp_coil_occupancy"}
    assert (data_values.display_value.notna().sum()
            < data_values.value.notna().sum())
    source, = legacy_dispositions(cfg, ["profiles:dssp_helix_occupancy:distribution"])
    assert source["replacement_candidates"] == [identifier]
