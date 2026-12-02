"""Physical density bins, named targets and saved uncertainty in catalog review."""

import numpy as np
import pandas as pd
import pytest

from mdscope.config.defaults import DEFAULTS, merge
from mdscope.core.persistence import atomic_parquet
from mdscope.reporting.density_review import prepare_density, publish_density_review
from mdscope.reporting.prototype_data import D, LOW, HIGH, SavedProducts


@pytest.fixture
def density_project(tmp_path):
    """Use 160 physical bins and a four-target, two-unit non-SDC4 density run."""
    cfg = merge(DEFAULTS, {"systems": {"film": {}, "solution": {}}, "analyses": {
        "density_1d": {"enabled": True, "axis": "x", "bin_width_A": .5,
                       "runs": {"lab_frame": {"selections": {
                           "water": {"selection": "resname WAT"}, "membrane": {"selection": "resname P1"},
                           "sample": {"selection": "resname LIG"},
                           "mass": {"selection": "all", "mode": "mass"}}}}}
    }})
    statistics = tmp_path / "statistics"
    means, comparisons = [], []
    for target_index, target in enumerate(("water", "membrane", "sample", "mass")):
        for index, position in enumerate(np.arange(-39.75, 40, .5)):
            if index == 77:
                continue
            value = (4 + target_index) * np.exp(-((position - target_index * 3) / (5 + target_index)) ** 2)
            comparison = value * .1
            key = dict(profile=f"density_1d__lab_frame__{target}", position=position, position_label=str(position))
            for system, mean in (("film", value), ("solution", value * 1.1)):
                means.append(dict(**key, system=system, mean=mean, median=mean,
                                  n_replicates=3, n_replicates_observed=2 if index == 79 else 3,
                                  n_replicates_temporal_valid=2 if index == 79 else 3,
                                  mean_ci_low=mean * .9, mean_ci_high=mean * 1.1, bootstrap_draws=100, ci_level=.95))
            comparisons.append({**key, "system_1": "film", "system_2": "solution",
                                D: comparison, LOW: np.nan if index == 79 else comparison - .05,
                                HIGH: np.nan if index == 79 else comparison + .07,
                                "ci_level": .9 if index < 50 else .95, "bootstrap_draws": 100})
    atomic_parquet(statistics / "profiles/system_profiles.parquet", pd.DataFrame(means))
    atomic_parquet(statistics / "profiles/system_comparisons.parquet", pd.DataFrame(comparisons))
    return cfg, statistics


def test_density_review_extends_prototypes_with_physical_profiles(density_project, tmp_path):
    cfg, statistics = density_project
    forward = publish_density_review(cfg, statistics, tmp_path / "forward", ("film", "solution"), synthetic=True)
    reverse = publish_density_review(cfg, statistics, tmp_path / "reverse", ("solution", "film"), synthetic=True)
    assert len(list(forward.glob("*.png"))) == 2
    assert len(list(forward.glob("*.svg"))) == 2
    def read(path):
        return pd.read_csv(path / "density_contrast_values.csv").sort_values("source_row")
    first, second = read(forward), read(reverse)
    assert set(first.units) == {"1/A^3", "amu/A^3"}
    assert set(first.axis) == {"x"}
    assert not first.relative.any()
    np.testing.assert_array_equal(first.source_row, second.source_row)
    np.testing.assert_allclose(first[["effect", "low", "high"]],
                               -second[["effect", "high", "low"]].to_numpy(), equal_nan=True)
    assert first.evidence_status.eq("no_ci").sum() == 4
    page = (forward / "density_1d.profiles__lab_frame__page-1.svg").read_text()
    assert "CI definitions" in page and "x (Å)" in page


def test_density_grid_mismatch_is_rejected(density_project):
    cfg, statistics = density_project
    path = statistics / "profiles/system_comparisons.parquet"
    rows = pd.read_parquet(path)
    rows.loc[0, "position"] += .25
    atomic_parquet(path, rows)
    with pytest.raises(ValueError, match="Inconsistent saved density coordinates"):
        prepare_density(cfg, SavedProducts(statistics, synthetic=True), ("film", "solution"))



def test_absolute_profile_bounds_and_missing_support(density_project):
    from mdscope.reporting.prototype_data import absolute_profile_intervals

    cfg, statistics = density_project
    means, comparisons, _ = prepare_density(cfg, SavedProducts(statistics, synthetic=True), ("film", "solution"))
    means["incomplete_replica_support"] = means.n_replicates_observed.lt(3)
    prepared = absolute_profile_intervals(means)
    assert prepared.loc[means.incomplete_replica_support, "low"].isna().all()
    assert prepared.loc[~means.incomplete_replica_support, "low"].notna().all()
    paired = means.pivot(index=["profile", "position_label"], columns="system", values="mean")
    expected = paired.solution - paired.film
    actual = comparisons.set_index(["profile", "position_label"]).effect
    np.testing.assert_allclose(actual.sort_index(), expected.sort_index())


def test_catalog_resolves_exact_selection_and_preserves_previous_review(density_project, tmp_path):
    import json

    from mdscope.reporting.catalog import publish_catalog

    cfg, stats = density_project
    target = tmp_path / "catalog"
    chosen = "density_1d.profiles"
    publish_catalog(cfg, stats, target, ("film", "solution"), [chosen], synthetic=True)
    manifest = target / "catalog.json"
    assert json.loads(manifest.read_text())["figure_ids"] == [chosen]
    assert len(list(target.rglob("*.png"))) == 2
    with pytest.raises(ValueError, match="Unknown"):
        publish_catalog(cfg, stats, target, ("film", "solution"), ["density_1d"], synthetic=True)
    with pytest.raises(ValueError, match="Duplicate"):
        publish_catalog(cfg, stats, target, ("film", "solution"), [chosen, chosen], synthetic=True)
    assert json.loads(manifest.read_text())["figure_ids"] == [chosen]



def test_mixed_profile_intervals_use_bands_not_per_bin_labels():
    import matplotlib.pyplot as plt
    from mdscope.reporting import prototype_draw as draw

    x = np.arange(160.)
    table = pd.DataFrame({
        "low": np.sin(x / 8) - .2, "high": np.sin(x / 8) + .2,
        "ci_level": np.where(x < 50, .90, .95),
        "ci_method": np.where(x < 50, "bootstrap A", "bootstrap B"),
        "evidence_status": "includes_zero",
    })
    codes = draw._ci_codes(table)
    fig, ax = plt.subplots()
    try:
        draw.draw_profile_intervals(ax, x, table, codes=codes)
        assert len(codes) == 2
        assert len(ax.collections) == 2
        assert len(ax.texts) == 0
        assert all(collection.get_hatch() for collection in ax.collections)
        # Each band has a disjoint support region; different CI levels
        # are not interpolated into one misleading common envelope.
        ranges = []
        for collection in ax.collections:
            vertices = collection.get_paths()[0].vertices
            ranges.append((vertices[:, 0].min(), vertices[:, 0].max()))
        assert ranges[0][1] < ranges[1][0]
    finally:
        plt.close(fig)


def test_density_replica_distributions_use_saved_physical_bins(density_project, tmp_path):
    cfg, statistics = density_project
    means = pd.read_parquet(statistics / "profiles/system_profiles.parquet")
    reps = []
    for system in ("film", "solution"):
        for replicate in ("r1", "r2"):
            frame = means.loc[means.system.eq(system)]
            reps.append(frame[["system", "profile", "position", "position_label"]].assign(
                replicate=replicate,
                value=frame["mean"].to_numpy(float) + (.1 if replicate == "r2" else 0.)))
    atomic_parquet(statistics / "profiles/replicate_profiles.parquet", pd.concat(reps, ignore_index=True))
    output = publish_density_review(cfg, statistics, tmp_path / "replica-view",
                                    ("film", "solution"), synthetic=True)
    values = pd.read_csv(output / "density_replica_values.csv")
    assert values.replicate.nunique() == 2
    assert values.position.nunique() == 159
    svg = next(output.glob("density_1d.profiles__lab_frame__page-1.svg")).read_text()
    assert "Replica distribution across physical bins" in svg
    assert len(list(output.glob("*.png"))) == 2
