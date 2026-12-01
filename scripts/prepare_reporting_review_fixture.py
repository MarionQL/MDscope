#!/usr/bin/env python3
"""Translate approved v3 synthetic values into the saved #319 producer schemas."""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

from mdscope.core.persistence import atomic_parquet
from mdscope.reporting.prototype_data import D, HIGH, LOW
from mdscope.statistics.secondary_structure import METRICS

SYSTEMS = ("With glycolipids", "Without glycolipids")


def prepare(reference, destination):
    def read(name):
        return pd.read_csv(reference / (name + ".csv"))

    def save(path, table):
        atomic_parquet(destination / "statistics" / (path + ".parquet"), table)

    forest = read("bilayer_normal_values")
    metrics = []
    for row in forest.itertuples():
        left, right = row.label.split(" · ")
        suffix = f"{left.lower()}_{'sd' if right == 'angle SD' else 'mean'}" if row.panel == "Overall" else f"{left}_{right}_mean"
        metrics.append(f"bilayer_normal_{suffix}_deg")
    forest = forest.assign(group=None, metric=metrics, bootstrap_draws=2000).rename(
        columns={"effect": "mean_" + D, "low": "mean_" + LOW, "high": "mean_" + HIGH})
    forest = forest[["system_1", "system_2", "group", "metric", "bootstrap_draws", "ci_level",
                     "mean_" + D, "mean_" + LOW, "mean_" + HIGH]]
    forest["ci_level"] = forest.ci_level.mask(forest.metric.eq(metrics[1]), .9)
    forest["ci_method"] = "hierarchical bootstrap"
    save("time_series/system_comparisons", forest)
    first_hit = forest.iloc[0]
    save("evidence/families/bilayer_normal", pd.DataFrame([{
        "record_type": "contrast", "estimator": "mean", "system_1": SYSTEMS[0], "system_2": SYSTEMS[1],
        "observable": json.dumps({"group": "", "metric": first_hit.metric}),
        "source_table": "time_series/system_comparisons.parquet",
        "adjusted_supported": True, "evidence_id": "synthetic-adjusted-forest",
    }]))

    absolute = read("dssp_absolute_values")
    comparison = read("dssp_contrast_values")
    states = {"Helix": "H", "Sheet": "E", "Coil": "C"}
    for table in (absolute, comparison):
        table["profile"] = "dssp_" + table.state.str.lower() + "_occupancy"
        table["position_label"] = table.chain + ":ALA" + table.position.astype(str)
        table["topology_residue_index"] = table.position - 1 + table.chain.eq("B") * 198
    absolute["code"] = absolute.state.map(states)
    axis = absolute.pivot(index=["system", "chain", "topology_residue_index", "position_label"],
                          columns="code", values="mean").reset_index().rename(columns={"position_label": "residue"})
    axis = axis.assign(n_replicates_expected=3, n_replicates_observed=3, dominant_state=pd.NA)
    for metric in METRICS:
        axis[metric] = np.nan
    save("figure_inputs/dssp/condition_diversity", axis)

    absolute["position"] = absolute.pop("topology_residue_index").astype(float)
    absolute = absolute.assign(n_replicates=3, n_replicates_observed=3, n_replicates_temporal_valid=3,
                               median=absolute["mean"], ci_level=.95, bootstrap_draws=2000,
                               mean_ci_low=np.nan, mean_ci_high=np.nan)
    save("profiles/system_profiles", absolute.drop(columns=["chain", "state", "code"]))
    comparison["position"] = comparison.pop("topology_residue_index").astype(float)
    save("profiles/system_comparisons", comparison.drop(columns=["chain", "state", "evidence_status"])
         .assign(bootstrap_draws=2000))
    regions = []
    for index, row in enumerate(read("dssp_synthetic_regions").itertuples()):
        offset = 198 if row.chain == "B" else 0
        indices = list(range(row.start - 1 + offset, row.end + offset))
        regions.append(dict(pattern="contiguous_residue_response", system_1=SYSTEMS[0], system_2=SYSTEMS[1],
                            pattern_id=f"synthetic-region-{index}", identity=json.dumps({
                                "chain": row.chain, "metric": f"dssp_{row.state.lower()}_occupancy",
                                "direction": 1 if row.direction == "positive" else -1,
                                "topology_indices_1": indices, "topology_indices_2": indices,
                            })))
    save("evidence/patterns", pd.DataFrame(regions))

    lipid_absolute = read("lipid_absolute_values")
    lipid_contrast = read("lipid_contrast_values")
    for table in (lipid_absolute, lipid_contrast):
        table["leaflet"] = table.leaflet.str.lower()
    save("lipid_contacts/system_statistics", lipid_absolute.assign(
        mean_ci_low=np.nan, mean_ci_high=np.nan, n_replicates=3, ci_level=.95, bootstrap_draws=2000))
    save("lipid_contacts/system_comparisons", lipid_contrast.assign(
        probability_difference_gt_0=np.nan, bootstrap_draws=2000,
        ci_excludes_zero=lipid_contrast[LOW].gt(0) | lipid_contrast[HIGH].lt(0)))
    systems = {system: {"topology": "synthetic.pdb", "replicates": [{"trajectory": "synthetic.xtc",
                                      "label": f"rep{index}"} for index in range(1, 4)]}
               for system in SYSTEMS}
    config = {
        "project": {"name": "synthetic_review", "output": "results"}, "systems": systems,
        "analyses": {"bilayer_normal": {"species_selections": {
            species: f"resname {species}" for species in
            [metric.removeprefix("bilayer_normal_").rsplit("_", 3)[0] for metric in metrics[4:]]
        }}, "lipid_contacts": {
            "species_selections": {name: f"resname {name}" for name in lipid_absolute.species_a.unique()}
        }},
    }
    (destination / "review.yaml").write_text(yaml.safe_dump(config, sort_keys=False))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reference", type=Path, help="Extracted Session 3 v3 review ZIP")
    parser.add_argument("destination", type=Path)
    args = parser.parse_args()
    prepare(args.reference, args.destination)


if __name__ == "__main__":
    main()
