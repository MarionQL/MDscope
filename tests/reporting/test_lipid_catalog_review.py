"""Scientific pair orientation for the saved lipid atlas compositions."""

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pytest

from mdscope.reporting import prototype_data as data, prototype_draw as draw


def test_directed_neighbors_use_full_tiles_and_undirected_counts_keep_symmetry():
    identities = pd.DataFrame(
        [(a, b) for a in ("M1", "M2") for b in ("M1", "M2")],
        columns=["species_a", "species_b"],
    ).assign(level="class", leaflet="upper", metric="neighbors_per_molecule", ci_level=.95)
    means = pd.concat([
        identities.assign(system="film", mean=[0., 3., 6., np.nan]),
        identities.assign(system="solution", mean=[0., 4., 8., np.nan]),
    ]).assign(mean_ci_low=np.nan, mean_ci_high=np.nan)
    contrast = identities.assign(system_1="film", system_2="solution")
    contrast[data.D] = [0., 1., 2., np.nan]
    contrast[data.LOW] = contrast[data.HIGH] = np.nan
    with pytest.raises(ValueError, match="Asymmetric"):
        data.lipid_rows(means.assign(metric="pair_count_undirected"),
                        contrast.assign(metric="pair_count_undirected"), pd.DataFrame(),
                        ("film", "solution"), "class", "pair_count_undirected")
    means, values = data.lipid_rows(means, contrast, pd.DataFrame(),
                                  ("solution", "film"), "class", "neighbors_per_molecule")
    pages = draw.lipid_pages(means, values, ("solution", "film"), ("Solution", "Film"),
                            (draw.RUST, draw.TEAL), [], metric="neighbors_per_molecule", level="class")
    name, fig = next(pages)
    try:
        assert "neighbor_count_atlas" in name
        array = fig.axes[0].images[0].get_array()
        assert [array[0, 0], array[0, 1], array[1, 0]] == [0, 4, 8]
        # Only the unavailable cell is overlaid. Neither triangle is blanked.
        assert len(fig.axes[0].patches) == 1
        assert fig.axes[0].images[0].norm is fig.axes[1].images[0].norm
        assert [values.effect.iloc[1], values.effect.iloc[2]] == [-1, -2]
    finally:
        plt.close(fig)
    assert len(draw._tiles(set(f"M{i}" for i in range(11)), [], symmetric=False)[0]) == 4
    assert len(draw._tiles(set(f"M{i}" for i in range(11)), [], symmetric=True)[0]) == 3


def test_render_all_lipid_metric_and_level_pages(tmp_path):
    from mdscope.core.persistence import atomic_parquet
    from mdscope.reporting.catalog import publish_catalog
    from mdscope.statistics.lipid_contacts import METRICS

    root = tmp_path / "statistics"
    means, contrasts = [], []
    for level, cardinality in (("species", 11), ("class", 4)):
        for metric in METRICS:
            for leaflet in ("upper", "lower"):
                for i, j in np.ndindex(cardinality, cardinality):
                    identity = dict(level=level, metric=metric, leaflet=leaflet, ci_level=.95,
                                    species_a=f"M{i:02d}", species_b=f"M{j:02d}")
                    pairs = 3 * (i + j)
                    value = {"enrichment": pairs / 20, "pair_count_undirected": pairs,
                             "neighbors_per_molecule": pairs / (i + 8)}[metric]
                    absent = max(i, j) == cardinality - 1
                    for system, mean in (("film", value), ("solution", np.nan if absent else value)):
                        means.append(dict(**identity, system=system, mean=mean, n_replicates=3,
                                          mean_ci_low=np.nan, mean_ci_high=np.nan, bootstrap_draws=100))
                    contrasts.append({**identity, "system_1": "film", "system_2": "solution",
                                      data.D: np.nan if absent else 0., data.LOW: np.nan, data.HIGH: np.nan,
                                      "bootstrap_draws": 100})
    atomic_parquet(root / "lipid_contacts/system_statistics.parquet", pd.DataFrame(means))
    atomic_parquet(root / "lipid_contacts/system_comparisons.parquet", pd.DataFrame(contrasts))
    cfg = {"systems": {"film": {}, "solution": {}}}
    out = publish_catalog(cfg, root, tmp_path / "review", ("film", "solution"),
                          ["lipid_contacts.enrichment_atlas", "lipid_contacts.neighbor_count_atlas"], synthetic=True)
    assert len(list(out.rglob("*.png"))) == len(list(out.rglob("*.svg"))) == 13
    assert len(list(out.rglob("*.csv"))) == 12


def test_triangle_rejects_mixed_mirrored_uncertainty_methods():
    table = pd.DataFrame({"species_a": ["A", "B"], "species_b": ["B", "A"],
                          "value": [1., 1.], "ci_method": ["bootstrap", "permutation"]})
    with pytest.raises(ValueError, match="Asymmetric"):
        data.validate_symmetric(table, [], ["value"])
