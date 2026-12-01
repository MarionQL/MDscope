"""Check exact scalar ownership, independent units, and reversible raw exports."""

import numpy as np
import pandas as pd

from mdscope.config.defaults import DEFAULTS, merge
from mdscope.core.persistence import atomic_parquet
from mdscope.reporting.catalog import publish_catalog
from mdscope.reporting.prototype_data import D, LOW, HIGH


def test_scalar_catalog_renders_three_owners_and_keeps_null_findings(tmp_path):
    systems = ("film", "solution")
    cfg = merge(DEFAULTS, {"systems": dict.fromkeys(systems, {}), "analyses": {
        "rmsd": {"enabled": True}, "radius_of_gyration": {"enabled": True},
        "membrane": {"enabled": True},
    }})
    root = tmp_path / "statistics"
    metrics = {"rmsd_A": 1., "radius_of_gyration_A": 0., "area_per_lipid_A2": 4.,
               "membrane_thickness_A": np.nan}
    keys = [{"metric": metric, "group": None} for metric in metrics]
    replicates = [dict(**key, system=system, replicate=f"r{i}", mean=i + 10. + offset * (metrics[key["metric"]] if np.isfinite(metrics[key["metric"]]) else 0.))
                  for key in keys for offset, system in enumerate(systems) for i in range(4)]
    contrasts = [{**key, "system_1": systems[0], "system_2": systems[1], "ci_level": .95,
                  "mean_" + D: value, "mean_" + LOW: value - 1., "mean_" + HIGH: value + 2.}
                 for key, value in zip(keys, metrics.values())]
    atomic_parquet(root / "time_series/replicate_statistics.parquet", pd.DataFrame(replicates))
    atomic_parquet(root / "time_series/system_comparisons.parquet", pd.DataFrame(contrasts))
    ids = ["rmsd.distribution_effects", "radius_of_gyration.distribution_effects", "membrane.geometry"]
    out = publish_catalog(cfg, root, tmp_path / "scalar-review", systems[::-1], ids, synthetic=True)
    assert len(list(out.rglob("*.png"))) == 3
    rmsd = pd.read_csv(out / "rmsd" / ids[0] / "contrast_values.csv").iloc[0]
    assert (rmsd.effect, rmsd.low, rmsd.high, rmsd["mean_" + D]) == (-1., -3., 0., 1.)
    radius = pd.read_csv(out / "radius_of_gyration" / ids[1] / "contrast_values.csv").iloc[0]
    assert radius.effect == 0 and radius.evidence_status == "includes_zero"
    membrane = pd.read_csv(out / "membrane" / ids[2] / "contrast_values.csv").set_index("metric")
    assert membrane.loc["membrane_thickness_A", "evidence_status"] == "missing"
    assert set(membrane.units) == {"angstrom", "angstrom^2"}
