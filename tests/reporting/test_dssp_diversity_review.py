"""Render the actual DSSP derived products across unequal synthetic sample grids."""

import numpy as np
import pandas as pd

from mdscope.core.persistence import atomic_parquet
from mdscope.reporting.dssp_diversity_review import prepare_diversity
from mdscope.reporting.prototype_data import SavedProducts
from mdscope.statistics.figure_inputs import DSSP, FRAME_GRID, _write_dssp


def test_dssp_review_preserves_unequal_grids_and_saved_regions(tmp_path):
    root = tmp_path / "statistics"
    folder = root / "figure_inputs/dssp"
    population = {"film": ["r1", "r2"], "solution": ["r1"]}
    records = []
    for system, replicas in population.items():
        for replicate in replicas:
            directory = tmp_path / system / replicate
            records.append((system, directory))
            grid = np.arange(11 if replicate == "r2" else 6, dtype=float)
            offset = 300 if system == "solution" else 0
            rows = [
                (time, offset + i, f"X:ALA{i + 11}",
                 "H" if i < 30 or replicate == "r2" or
                 (system == "solution" and time % 3 == 0) else "C")
                for time in grid for i in range(200)
                if (system, replicate, time, i) != ("film", "r2", 0., 50)
            ]
            atomic_parquet(directory / DSSP, pd.DataFrame(
                rows, columns=["time_ps", "topology_residue_index", "residue", "dssp"]))
            atomic_parquet(directory / FRAME_GRID, pd.DataFrame({"time_ps": grid}))
    assert _write_dssp(folder, records, population, {"min_region_length": 4}) == "complete"
    cfg = {"systems": dict.fromkeys(population, {}), "plots": {"annotations": {"sequence": [
        {"chain": "X", "position": 15, "kind": "line", "label": "Synthetic site"}
    ]}}}
    products = SavedProducts(root, synthetic=True)
    means, comparisons, regions = prepare_diversity(products, ("solution", "film"), cfg["plots"])
    result = means.loc[means.system.eq("film") & means.residue.eq("X:ALA61")].iloc[0]
    assert np.isnan(result.within_entropy)
    assert result.n_replicates_observed == 1
    assert np.isnan(comparisons.loc[comparisons.residue.eq("X:ALA61"), "display_within_entropy"].iloc[0])
    assert regions.display_start.min() == 1 and not regions.empty
    assert (comparisons.display_replica_disagreement.dropna()
            == -comparisons.replica_disagreement.dropna()).all()
    from mdscope.reporting.catalog import publish_catalog

    review = publish_catalog(cfg, root, tmp_path / "review", ("solution", "film"),
                             ["dssp.diversity_regions"], synthetic=True)
    assert len(list(review.rglob("*.png"))) == 2
    svg = next(review.rglob("dssp.diversity_regions__X__page-1.svg")).read_text()
    assert "Synthetic site" in svg and "Descriptive contrast" in svg
    assert "pointwise CI" not in svg



def test_derived_receipt_admission_and_tampering(tmp_path):
    import json
    import pytest
    from mdscope.statistics.dependencies import output_receipt

    root = tmp_path / "statistics"
    folder = root / "figure_inputs/dssp"
    path = folder / "condition_diversity.parquet"
    atomic_parquet(path, pd.DataFrame({"value": [1.]}))
    relative = "figure_inputs/dssp/condition_diversity.parquet"
    with pytest.raises(ValueError, match="Missing figure-input receipt"):
        SavedProducts(root, synthetic=True).read(relative)
    receipt = folder / "dependencies.json"
    receipt.write_text(json.dumps({"dependencies": {"schema_version": 2},
                                   "outputs": output_receipt(folder)}))
    products = SavedProducts(root, synthetic=True)
    assert products.read(relative).value.tolist() == [1.]
    assert "figure_inputs/dssp/dependencies.json" in products.digests
    atomic_parquet(path, pd.DataFrame({"value": [2.]}))
    with pytest.raises(ValueError, match="Invalid figure-input receipt"):
        SavedProducts(root).read(relative)
