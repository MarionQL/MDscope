"""Canonical saved interaction occupancy and censored episode semantics."""

import json
from hashlib import sha256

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
                first_key = next(iter(identity))
                occupancies, episodes = [], []
                for suffix, value in (("", (.0 if s == "film" else np.nan) if r == "r1" else .2),
                                      ("_rare", .199), ("_unknown", np.nan)):
                    entry = {**identity, first_key: identity[first_key] + suffix}
                    occupancies.append({**entry, "occupancy": value})
                    episodes.extend([
                        {**entry, "event_index": 1, "lifetime_ps": 150.,
                         "left_censored": False, "right_censored": False, "completed": True},
                        {**entry, "event_index": 2, "lifetime_ps": 300.,
                         "left_censored": True, "right_censored": False, "completed": False},
                    ])
                atomic_parquet(folder / "occupancy.parquet", pd.DataFrame(occupancies))
                atomic_parquet(folder / "lifetimes.parquet", pd.DataFrame(episodes))
    # A third, unselected condition cannot qualify an otherwise rare identity.
    manifest = json.loads((root / "manifest.json").read_text())
    manifest["replica_population"]["outside"] = ["r1"]
    manifest["replicate_paths"].append("outside/r1")
    atomic_json(root / "manifest.json", manifest)
    for kind, identity in keys.items():
        key = next(iter(identity))
        atomic_parquet(tmp_path / "outside/r1/interactions" / kind / "occupancy.parquet",
                       pd.DataFrame([{**identity, key: identity[key] + "_rare", "occupancy": .9}]))
    return root, merge(DEFAULTS, {"systems": dict.fromkeys((*systems, "outside"), {}),
                                 "statistics": {"interaction_min_occupancy": .2}}), systems


def test_episode_basic(episode_project, tmp_path):
    from tests.oracles.legacy_reporting import legacy_dispositions

    root, cfg, systems = episode_project
    figure_ids = [f"{kind}.{view}"
                  for kind in ("salt_bridges", "hydrogen_bonds", "lipid_hydrogen_bonds")
                  for view in ("occupancy_heatmap", "lifetime_distribution")]
    originals = {p: sha256(p.read_bytes()).hexdigest() for p in tmp_path.rglob("*.parquet")}
    out = publish_catalog(cfg, root, tmp_path / "episodes", systems[::-1], figure_ids, synthetic=True)
    assert len(list(out.rglob("*.png"))) == 6
    for identifier in figure_ids:
        owner, view = identifier.split(".", 1)
        folder = out / owner / identifier
        csv = ("saved_occupancy_events.csv" if view == "occupancy_heatmap"
               else "saved_lifetimes_events.csv")
        values = pd.read_csv(folder / csv)
        assert set(values.system) == set(systems)
        selection = pd.read_csv(folder / "interaction_occupancy_selection.csv")
        assert selection.retained.sum() == 1
        assert selection.loc[selection.retained, "max_occupancy"].item() == .2
        assert selection.loc[selection.selection_status.eq("unavailable_occupancy"), "max_occupancy"].isna().all()
        assert selection.loc[selection.selection_status.eq("below_cutoff"), "max_occupancy"].item() == .199
        assert not values.astype(str).apply(lambda column: column.str.contains("_rare|_unknown")).any().any()
        receipt = json.loads((folder / "dependencies.json").read_text())["dependencies"]
        assert receipt["presentation"]["interaction_min_occupancy"] == .2
        assert any(name.endswith(f"film/r1/interactions/{owner}/occupancy.parquet")
                   for name in receipt["inputs"])
        if view == "occupancy_heatmap":
            assert values.occupancy.eq(0).any()
            assert values.occupancy.isna().any()
        else:
            assert values.completed.eq(False).sum() == 4
        source_id = f"interactions:{owner}:{view}"
        record, = legacy_dispositions(cfg, [source_id])
        assert record["replacement_candidates"] == [identifier]
    assert all(sha256(p.read_bytes()).hexdigest() == digest for p, digest in originals.items())


def test_episode_rejects_invalid_censoring(episode_project, tmp_path):
    root, cfg, systems = episode_project
    source = tmp_path / "film/r1/interactions/salt_bridges/lifetimes.parquet"
    values = pd.read_parquet(source)
    values.loc[0, "completed"] = False
    atomic_parquet(source, values)
    with pytest.raises(ValueError, match="Inconsistent saved interaction event censoring"):
        publish_catalog(cfg, root, tmp_path / "invalid-episodes", systems,
                        ["salt_bridges.lifetime_distribution"], synthetic=True)


@pytest.mark.parametrize('view', ['occupancy_heatmap', 'lifetime_distribution'])
def test_cutoff_empty_selection_publishes_explanatory_page(episode_project, tmp_path, view):
    from pypdf import PdfReader

    root, cfg, systems = episode_project
    cfg['statistics']['interaction_min_occupancy'] = .25
    identifier = f'salt_bridges.{view}'
    out = publish_catalog(cfg, root, tmp_path/'empty-selection', systems, [identifier], synthetic=True)
    folder = out/'salt_bridges'/identifier
    source = 'occupancy' if view == 'occupancy_heatmap' else 'lifetimes'
    assert pd.read_csv(folder/f'saved_{source}_events.csv').empty
    selection = pd.read_csv(folder/'interaction_occupancy_selection.csv')
    assert not selection.retained.any()
    page, = folder.glob('*.pdf')
    assert '25% occupancy screen' in PdfReader(page).pages[0].extract_text()


def test_disabled_screen_does_not_require_occupancy_for_lifetimes(episode_project, tmp_path):
    root, cfg, systems = episode_project
    cfg['statistics']['interaction_min_occupancy'] = 0
    for system in systems:
        for path in (tmp_path/system).rglob('occupancy.parquet'):
            path.unlink()
    identifier = 'salt_bridges.lifetime_distribution'
    out = publish_catalog(cfg, root, tmp_path/'unscreened', systems, [identifier], synthetic=True)
    values = pd.read_csv(out/'salt_bridges'/identifier/'saved_lifetimes_events.csv')
    assert len(values) == 24
    assert values.residue_1.str.endswith('_unknown').any()
    assert values.completed.eq(False).sum() == 12


def test_lifetime_reuse_tracks_occupancy_and_missing_inputs_preserve_publication(episode_project, tmp_path):
    root, cfg, systems = episode_project
    identifier = 'salt_bridges.lifetime_distribution'
    destination = tmp_path/'changing-occupancy'
    out = publish_catalog(cfg, root, destination, systems, [identifier], synthetic=True)
    csv = out/'salt_bridges'/identifier/'saved_lifetimes_events.csv'
    assert not pd.read_csv(csv).residue_1.str.endswith('_rare').any()
    source = tmp_path/'film/r1/interactions/salt_bridges/occupancy.parquet'
    values = pd.read_parquet(source)
    values.loc[values.residue_1.str.endswith('_rare'), 'occupancy'] = .2
    atomic_parquet(source, values)
    publish_catalog(cfg, root, destination, systems, [identifier], synthetic=True)
    # Re-eligibility from one replica keeps all of that identity's episodes.
    selected = pd.read_csv(csv)
    assert selected.residue_1.str.endswith('_rare').sum() == 8
    previous = csv.read_bytes()
    for system in systems:
        for path in (tmp_path/system).rglob('occupancy.parquet'):
            path.unlink()
    with pytest.raises(ValueError, match='No saved salt_bridges occupancy'):
        publish_catalog(cfg, root, destination, systems, [identifier], synthetic=True)
    assert csv.read_bytes() == previous


@pytest.mark.parametrize('defect', ['duplicate', 'out_of_range'])
def test_lifetime_screen_validates_occupancy_sources(episode_project, tmp_path, defect):
    root, cfg, systems = episode_project
    source = tmp_path/'film/r1/interactions/salt_bridges/occupancy.parquet'
    values = pd.read_parquet(source)
    if defect == 'duplicate':
        values = pd.concat([values, values.iloc[:1]], ignore_index=True)
        error = 'Duplicate or missing saved interaction occupancy identity'
    else:
        values.loc[0, 'occupancy'] = 1.01
        error = r'Saved occupancy fraction outside \[0,1\]'
    atomic_parquet(source, values)
    with pytest.raises(ValueError, match=error):
        publish_catalog(cfg, root, tmp_path/'invalid-occupancy', systems,
                        ['salt_bridges.lifetime_distribution'], synthetic=True)


def test_screen_does_not_hide_invalid_excluded_events(episode_project, tmp_path):
    root, cfg, systems = episode_project
    source = tmp_path/'film/r1/interactions/salt_bridges/lifetimes.parquet'
    values = pd.read_parquet(source)
    values.loc[values.residue_1.str.endswith('_rare'), 'lifetime_ps'] = -1
    atomic_parquet(source, values)
    with pytest.raises(ValueError, match='Negative saved interaction episode duration'):
        publish_catalog(cfg, root, tmp_path/'invalid-excluded-events', systems,
                        ['salt_bridges.lifetime_distribution'], synthetic=True)


@pytest.mark.parametrize('view', ['occupancy_heatmap', 'lifetime_distribution'])
def test_screen_preserves_replica_axes_when_only_excluded_rows_remain(episode_project, tmp_path, view):
    from pypdf import PdfReader

    root, cfg, systems = episode_project
    source = 'occupancy' if view == 'occupancy_heatmap' else 'lifetimes'
    file = tmp_path/f'film/r1/interactions/salt_bridges/{source}.parquet'
    values = pd.read_parquet(file)
    atomic_parquet(file, values.loc[values.residue_1.str.endswith(('_rare', '_unknown'))])
    identifier = f'salt_bridges.{view}'
    out = publish_catalog(cfg, root, tmp_path/'preserved-axes', systems, [identifier], synthetic=True)
    folder = out/'salt_bridges'/identifier
    page, = folder.glob('*.pdf')
    # Both conditions retain their independently observed r1 axis/cohort;
    # filtering never silently reduces the displayed replica population.
    assert PdfReader(page).pages[0].extract_text().count('r1') == 2
