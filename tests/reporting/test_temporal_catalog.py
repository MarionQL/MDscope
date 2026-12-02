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


def test_temporal_basic(temporal_fixture, tmp_path):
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


def test_temporal_owners(tmp_path):
    root = tmp_path / "project_summary/statistics"
    systems = ("film", "solution")
    population = {system: ["r1"] for system in systems}
    atomic_json(root / "manifest.json", {
        "status": "complete", "methods": {}, "families": {},
        "replica_population": population,
        "replicate_paths": [f"{system}/r1" for system in systems],
    })
    for index, system in enumerate(systems):
        base = tmp_path / system / "r1"
        atomic_parquet(base / "summary/timeseries.parquet", pd.DataFrame({
            "time_ps": [0., 500., 1800.],
            "area_per_lipid_A2": [50., 51., 52. + index],
            "membrane_thickness_A": [34., 35., 36. + index],
            "helix_fraction": [.4, .5, .5 + index * .1],
            "sheet_fraction": [.2, .2, .1],
            "coil_fraction": [.4, .3, .4 - index * .1],
        }))
        atomic_parquet(base / "extensions/bilayer_normal/timeseries.parquet", pd.DataFrame({
            "time_ps": [0., 500., 1800.],
            "bilayer_normal_valid_fraction": [.9, .95, .96],
            "bilayer_normal_upper_mean_deg": [10., 12., 15.],
            "bilayer_normal_lower_sd_deg": [4., 5., 6.],
        }))
        atomic_parquet(base / "extensions/lipid_contacts/timeseries.parquet", pd.DataFrame({
            "time_ps": [0., 500., 1800.],
            "lipid_contact_pair_count": [15., 16., 17.],
            "lipid_contact_leaflet_changes": [0., 1., 1.],
        }))
    cfg = merge(DEFAULTS, {"systems": dict.fromkeys(systems, {}),
                           "analyses": {
                               "membrane": {"enabled": True},
                               "bilayer_normal": {"enabled": True},
                               "lipid_contacts": {"enabled": True},
                           }})
    ids = ["membrane.temporal", "bilayer_normal.temporal",
           "dssp.temporal", "lipid_contacts.temporal"]
    out = publish_catalog(cfg, root, tmp_path / "general-temporal", systems, ids,
                          synthetic=True)
    assert len(list(out.rglob("*.png"))) == len(ids)
    for identifier in ids:
        owner = identifier.split(".", 1)[0]
        folder = out / owner / identifier
        assert list(folder.glob("*.png"))
        values = pd.read_csv(folder / "saved_replica_traces.csv")
        assert set(values.system) == set(systems)
        assert set(values.time_ps) == {0., 500., 1800.}
    assert set(pd.read_csv(out / "membrane/membrane.temporal/saved_replica_traces.csv").metric) == {
        "area_per_lipid_A2", "membrane_thickness_A"}


def test_temporal_panels_preserve_descriptive_replica_distributions():
    import matplotlib.pyplot as plt
    from mdscope.reporting.temporal_review import temporal_pages

    rows = pd.DataFrame([
        dict(system=system, replicate=replica, metric="rmsd_A", group=None,
             time_ps=float(frame * 1000), value=float(frame + offset), units="angstrom")
        for offset, system in enumerate(("film", "solution"))
        for replica in ("r1", "r2")
        for frame in range(4)
    ])
    _, fig = next(temporal_pages(rows, ("film", "solution"), ("Film", "Solution"),
                                 ("#006971", "#aa4b26"), "rmsd.temporal"))
    try:
        assert len(fig.axes) == 2
        assert len(fig.axes[1].collections) >= 4
        assert "Within-replica frame distributions" in fig.axes[1].get_title(loc="left")
        assert "correlated" in fig._suptitle.get_text()
    finally:
        plt.close(fig)
