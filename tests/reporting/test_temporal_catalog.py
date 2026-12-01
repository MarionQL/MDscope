"""Saved temporal catalog: time grids, identities and exact descriptive traces."""

import json

import numpy as np
import pandas as pd
import pytest

from mdscope.config.defaults import DEFAULTS, merge
from mdscope.core.persistence import atomic_json, atomic_parquet
from mdscope.reporting.catalog import publish_catalog


@pytest.fixture
def temporal_fixture(tmp_path):
    root = tmp_path / "project_summary/statistics"
    systems = ("film", "solution")
    population = {system: ["r1", "r2"] for system in systems}
    atomic_json(root / "manifest.json", {
        "status": "complete", "methods": {}, "families": {},
        "replica_population": population,
        "replicate_paths": [f"{system}/{rep}" for system in systems for rep in population[system]],
    })
    for index, system in enumerate(systems):
        for rep in population[system]:
            location = tmp_path / system / rep / "summary"
            times = [0., 1000., 2600., 4000.]
            atomic_parquet(location / "timeseries.parquet", pd.DataFrame({
                "time_ps": times,
                "rmsd_A": [0., .2 + index, np.nan, .4 + index],
                "radius_of_gyration_A": [12., 12.5, 12.8, 13. + index],
            }))
            atomic_parquet(location / "group_timeseries.parquet", pd.DataFrame({
                "time_ps": times * 2, "group": ["chain_A"] * 4 + ["chain_B"] * 4,
                "rmsd_A": [.1, .2, .3, .4, .2, .4, .6, .8],
            }))
    return root, merge(DEFAULTS, {"systems": dict.fromkeys(systems, {})}), systems


def test_temporal_catalog_renders_named_irregular_replica_traces(temporal_fixture, tmp_path):
    root, cfg, systems = temporal_fixture
    ids = ["rmsd.temporal", "radius_of_gyration.temporal"]
    out = publish_catalog(cfg, root, tmp_path / "temporal", systems[::-1], ids, synthetic=True)
    assert len(list(out.rglob("*.png"))) == 2
    frame = pd.read_csv(out / "rmsd/rmsd.temporal/saved_replica_traces.csv")
    assert set(frame.metric) == {"rmsd_A"}
    assert set(frame.group.dropna()) == {"chain_A", "chain_B"}
    assert set(frame.system) == set(systems)
    assert set(frame.time_ps) == {0., 1000., 2600., 4000.}
    assert frame.loc[frame.time_ps.eq(2600.) & frame.group.isna(), "value"].isna().all()
    assert set(pd.read_csv(out / "radius_of_gyration/radius_of_gyration.temporal/saved_replica_traces.csv").units) == {"angstrom"}


def test_temporal_catalog_rejects_corrupted_saved_time(temporal_fixture, tmp_path):
    root, cfg, systems = temporal_fixture
    source = tmp_path / "film/r1/summary/timeseries.parquet"
    rows = pd.read_parquet(source)
    rows.loc[1, "time_ps"] = rows.loc[0, "time_ps"]
    atomic_parquet(source, rows)
    with pytest.raises(ValueError, match="Duplicate or nonmonotonic saved replica time"):
        publish_catalog(cfg, root, tmp_path / "failed", systems, ["rmsd.temporal"], synthetic=True)
    assert not (tmp_path / "failed").exists()


def test_temporal_catalog_rejects_escaped_replica_path(temporal_fixture, tmp_path):
    root, cfg, systems = temporal_fixture
    manifest = root / "manifest.json"
    content = json.loads(manifest.read_text())
    content["replicate_paths"][0] = "../../foreign/film/r1"
    atomic_json(manifest, content)
    with pytest.raises(ValueError, match="Unsafe saved replica path"):
        publish_catalog(cfg, root, tmp_path / "failed", systems, ["rmsd.temporal"], synthetic=True)
