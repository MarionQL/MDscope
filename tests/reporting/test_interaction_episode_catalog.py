"""Canonical saved interaction occupancy and censored episode semantics."""

import numpy as np
import pandas as pd
import pytest

from mdscope.config.defaults import DEFAULTS, merge
from mdscope.core.persistence import atomic_json, atomic_parquet
from mdscope.reporting.catalog import publish_catalog


@pytest.fixture
def episode_project(tmp_path):
    root = tmp_path / "project_summary/statistics"
    systems = ("film", "solution")
    reps = ("r1", "r2")
    atomic_json(root / "manifest.json", {
        "status": "complete", "methods": {}, "families": {},
        "replica_population": {s: list(reps) for s in systems},
        "replicate_paths": [f"{s}/{r}" for s in systems for r in reps],
    })
    keys = {
        "salt_bridges": {"residue_1": "A:ASP4", "residue_2": "B:LYS10", "interaction_class": "salt_bridge"},
        "hydrogen_bonds": {"donor": "A:SER2:N", "hydrogen": "A:SER2:H",
                            "acceptor": "B:TYR5:O", "interaction_class": "backbone"},
        "lipid_hydrogen_bonds": {"donor_molecule_id": "lipid3", "acceptor_molecule_id": "protein",
                                 "donor": "lipid3:O", "hydrogen": "lipid3:H",
                                 "acceptor": "A:SER2:OG", "interaction_class": "lipid"},
    }
    for kind, identity in keys.items():
        for s in systems:
            for r in reps:
                folder = tmp_path / s / r / "interactions" / kind
                atomic_parquet(folder / "occupancy.parquet", pd.DataFrame([
                    {**identity, "occupancy": 0. if r == "r1" else .2},
                ]))
                atomic_parquet(folder / "lifetimes.parquet", pd.DataFrame([
                    {**identity, "event_index": 1, "lifetime_ps": 150.,
                     "left_censored": False, "right_censored": False, "completed": True},
                    {**identity, "event_index": 2, "lifetime_ps": 300.,
                     "left_censored": True, "right_censored": False, "completed": False},
                ]))
    return root, merge(DEFAULTS, {"systems": dict.fromkeys(systems, {})}), systems


def test_episode_basic(episode_project, tmp_path):
    from mdscope.reporting.catalog_audit import legacy_dispositions

    root, cfg, systems = episode_project
    figure_ids = [f"{kind}.{view}"
                  for kind in ("salt_bridges", "hydrogen_bonds", "lipid_hydrogen_bonds")
                  for view in ("occupancy_heatmap", "lifetime_distribution")]
    out = publish_catalog(cfg, root, tmp_path / "episodes", systems[::-1], figure_ids, synthetic=True)
    assert len(list(out.rglob("*.png"))) == 6
    for identifier in figure_ids:
        owner, view = identifier.split(".", 1)
        folder = out / owner / identifier
        csv = ("saved_occupancy_events.csv" if view == "occupancy_heatmap"
               else "saved_lifetimes_events.csv")
        values = pd.read_csv(folder / csv)
        assert set(values.system) == set(systems)
        if view == "occupancy_heatmap":
            assert values.occupancy.eq(0).any()
        else:
            assert values.completed.eq(False).sum() == 4
        source_id = f"interactions:{owner}:{view}"
        record, = legacy_dispositions(cfg, [source_id])
        assert record["replacement_candidates"] == [identifier]


def test_episode_rejects_invalid_censoring(episode_project, tmp_path):
    root, cfg, systems = episode_project
    source = tmp_path / "film/r1/interactions/salt_bridges/lifetimes.parquet"
    values = pd.read_parquet(source)
    values.loc[0, "completed"] = False
    atomic_parquet(source, values)
    with pytest.raises(ValueError, match="Inconsistent saved interaction event censoring"):
        publish_catalog(cfg, root, tmp_path / "invalid-episodes", systems,
                        ["salt_bridges.lifetime_distribution"], synthetic=True)
