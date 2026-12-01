"""Pinned-release generic glycan hydration against exhaustive distance references.

Checks covalent attachments, per-sugar counts and chain/type unions. This is a
bounded numerical smoke check, not convergence or production performance.
"""
import os
from pathlib import Path

import MDAnalysis as mda
from MDAnalysis.lib.distances import distance_array
import numpy as np
import pandas as pd

from mdscope.config import load_config
from mdscope.core.glycans import glycan_definition, glycan_sugars
from mdscope.core.persistence import atomic_json
from mdscope.observables.hydration import HydrationObserver, temporal_hydration_profiles

FRAMES = 3
ATTACHMENTS = {"PROA_S39", "PROA_S61", "PROA_S63", "PROB_S309", "PROB_S331", "PROB_S333"}


def run():
    data = Path(os.environ.get("MDSCOPE_REAL_DATA", "examples/data")).resolve()
    root = Path(os.environ.get("MDSCOPE_REAL_OUTPUT", "real_test_results")).resolve() / "glycan_hydration"
    cfg = load_config("synd4_full_mechanisms.yaml", check_paths=False)
    spec = cfg["analyses"]["hydration"]
    compartment, = spec["glycans"]
    definition = glycan_definition(cfg["selections"]["glycans"], compartment)
    universe = mda.Universe(str(data / "carb-sdc4-step7_production.tpr"),
                           str(data / "carb-sdc4-rep1_test.xtc"))
    try:
        sugars, sites, owners, attachments = glycan_sugars(universe, definition)
        assert set(attachments) == ATTACHMENTS
        assert {atoms[0].name for atoms in attachments.values()} == {"OG"}
        observer = HydrationObserver(universe, cfg, root)
        water = universe.select_atoms(spec["water_oxygen_selection"])
        expected, expected_unions = [], []
        for frame, ts in enumerate(universe.trajectory[:FRAMES]):
            observer.update(ts, frame, float(ts.time))
            groups = {}
            for index, sugar in sugars.iterrows():
                distances = distance_array(sites[owners == index].positions, water.positions, box=ts.dimensions)
                identities = set(np.flatnonzero(np.any(distances <= float(spec["cutoff_A"]), axis=0)))
                expected.append(dict(time_ps=float(ts.time), target_id=f"{sugar.chain}:{int(sugar.sugar_position)}", water_count=len(identities)))
                for key in (("chain", sugar.chain), ("sugar_type", f"{sugar.chain}:{sugar.sugar_type}"), ("total", "all")):
                    groups.setdefault(key, set()).update(identities)
            expected_unions.extend(dict(time_ps=float(ts.time), level=level, group_id=group, water_count=len(identities))
                                   for (level, group), identities in groups.items())
        observer.flush(0)
        observer.finalize()
        directory = root / "extensions/hydration"
        for filename, reference, keys in (
            ("counts.parquet", expected, ["time_ps", "target_id"]),
            ("aggregate_counts.parquet", expected_unions, ["time_ps", "level", "group_id"]),
        ):
            actual = pd.read_parquet(directory / filename)
            actual = actual.loc[actual.compartment.eq(compartment), [*keys, "water_count"]]
            reference = pd.DataFrame(reference)[[*keys, "water_count"]]
            pd.testing.assert_frame_equal(actual.sort_values(keys).reset_index(drop=True),
                                          reference.sort_values(keys).reset_index(drop=True), check_exact=True)
        profiles = temporal_hydration_profiles(root, cfg)
        assert len(profiles) == 2 * len(ATTACHMENTS)
        atomic_json(root / "validation.json", {"frames": FRAMES, "sugars": len(sugars),
                    "attachments": sorted(attachments), "reference": "exhaustive periodic atom-water distances; unique-water set unions"})
        print(f"GLYCAN HYDRATION REAL REFERENCE: PASS ({len(sugars)} sugars, {FRAMES} frames)", flush=True)
    finally:
        universe.trajectory.close()


if __name__ == "__main__":
    run()
