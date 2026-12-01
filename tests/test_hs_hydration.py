"""Per-sugar hydration uses bond order, periodic distances and unique waters."""
import MDAnalysis as mda
import numpy as np
import pandas as pd
import pytest

from mdscope.observables import hydration as hs_hydration


def test_sugar_hydration_with_reversed_residue_ids_and_shared_water(tmp_path):
    u = mda.Universe.empty(7, n_residues=5, atom_resindex=[0, 1, 1, 2, 3, 4, 4],
                           trajectory=True)
    u.add_TopologyAttr("names", ["OG", "O1", "O2", "O3", "O4", "OH2", "H1"])
    u.add_TopologyAttr("resnames", ["SER", "BXYL", "BGAL", "BGAL", "TIP3"])
    u.add_TopologyAttr("resids", [39, 99, 40, 15, 102])
    u.add_TopologyAttr("chainIDs", ["PROA"] * 7)
    u.add_bonds([(0, 1), (1, 2), (2, 3), (3, 4), (5, 6)])
    u.atoms.positions = [[1, 0, 0], [1, 0, 0], [2, 0, 0], [3, 0, 0],
                         [8, 0, 0], [19, 0, 0], [18, 0, 0]]
    u.dimensions = [20, 20, 20, 90, 90, 90]
    cfg = {"selections": {"glycans": {"hs": {
        "glycan_selection": "resname BXYL BGAL", "attachment_selection": "name OG"}}},
        "analyses": {"hydration": {"enabled": True, "glycans": ["hs"],
            "water_oxygen_selection": "name OH2", "cutoff_A": 4.5,
            "include_protein": False, "include_membrane": False}}}
    observer = hs_hydration.HydrationObserver(u, cfg, tmp_path)
    observer.update(u.trajectory.ts, 0, 0.)
    observer.flush(0)
    observer.finalize()
    data = pd.read_parquet(tmp_path / "extensions/hydration/counts.parquet").merge(pd.read_parquet(tmp_path / "extensions/hydration/target_metadata.parquet"), on=["compartment", "target_id"])
    assert list(data.resid) == [99, 40, 15]
    assert list(data.water_count) == [1, 1, 0]
    profiles = hs_hydration.temporal_hydration_profiles(tmp_path, cfg, np.array([0.]))
    by_position = profiles["hydration_water_by_position__hs__PROA_S39"]
    by_type = profiles["hydration_water_by_sugar_type__hs__PROA_S39"]
    assert list(by_position["labels"]) == ["1:BXYL", "2:BGAL", "3:BGAL"]
    assert list(by_type["labels"]) == ["BGAL (2,3)", "BXYL (1)"]
    np.testing.assert_array_equal(by_type["values"], [[.5, 1.]])


@pytest.mark.parametrize("cfg", [
    {},
    {"statistics": {"bootstrap_draws": 32}},
    {"analyses": {"hydration": {"enabled": False}}},
])
def test_optional_hs_hydration_is_ignored_without_a_cutoff(tmp_path, cfg):
    # Other profile statistics must not require the optional hydration analysis.
    assert hs_hydration.temporal_hydration_profiles(tmp_path, cfg) == {}


def test_configured_hs_hydration_requires_saved_data(tmp_path):
    cfg = {"analyses": {"hydration": {"enabled": True, "glycans": ["hs"], "cutoff_A": 4.5}}}
    with pytest.raises(FileNotFoundError):
        hs_hydration.temporal_hydration_profiles(tmp_path, cfg)
