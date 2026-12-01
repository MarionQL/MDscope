"""Exact saved interaction grain and reversal in the catalog."""

import pandas as pd
import numpy as np

from mdscope.config.defaults import DEFAULTS
from mdscope.core.persistence import atomic_parquet
from mdscope.reporting.catalog import publish_catalog
from mdscope.reporting.prototype_data import D, LOW, HIGH


def test_interaction_catalog_preserves_row_grains(tmp_path):
    kinds = ("salt_bridges", "lipid_hydrogen_bonds", "hydrogen_bonds",
             "ligand_residue", "ligand_atom_residue", "ligand_atom_atom")
    replicas, comparisons = [], []
    for kind in kinds:
        for index in range(5):
            key = dict(interaction_type=kind, interaction=f"X:{index}|Y:{index+10}", metric="occupancy")
            for system, point in (("first", .2), ("second", .3)):
                for replica in ("r1", "r2"):
                    replicas.append(dict(**key, system=system, replicate=replica, value=point))
            comparisons.append({**key, "system_1": "first", "system_2": "second", D: .1,
                                LOW: -.02, HIGH: .22, "ci_level": .95})
    root = tmp_path / "statistics"
    atomic_parquet(root / "interactions/replicate_interaction_metrics.parquet", pd.DataFrame(replicas))
    atomic_parquet(root / "interactions/system_interaction_comparisons.parquet", pd.DataFrame(comparisons))
    cfg = {**DEFAULTS, "systems": {"first": {}, "second": {}}}
    ids = ("salt_bridges.interaction_atlas", "lipid_hydrogen_bonds.interaction_atlas",
           "hydrogen_bonds.atomic_effects", "ligand_contacts.residue_atlas", "ligand_contacts.atom_atlas")
    out = publish_catalog(cfg, root, tmp_path / "review", ("second", "first"), ids, synthetic=True)
    assert len(list(out.rglob("*.png"))) == 12
    atomic = pd.read_csv(out / "ligand_contacts" / ids[-1] / "contrast_values.csv")
    assert set(atomic.interaction_type) == {"ligand_atom_residue", "ligand_atom_atom"}
    np.testing.assert_allclose(atomic.effect, -.1)
    np.testing.assert_allclose(atomic.low, -.22)
    np.testing.assert_allclose(atomic.high, .02)
