"""Tests for residue environment."""
import MDAnalysis as mda
import numpy as np
from mdscope.mechanisms.residue_occlusion import ResidueOcclusion


def test_residue_occlusion_counts_target_atoms_and_periodic_partners():
    u = mda.Universe.empty(
        9, n_residues=7, atom_resindex=[0, 0, 1, 2, 3, 4, 5, 5, 6],
        trajectory=True,
    )
    u.add_TopologyAttr("resnames", ["ALA"] * 7)
    u.add_TopologyAttr("resids", [1, 2, 3, 4, 1, 1, 1])
    u.add_TopologyAttr("chainIDs", ["A"] * 5 + ["B", "HS", "HS", "L"])
    u.atoms.positions = [
        [1, 0, 0], [10, 0, 0], [10, 1, 0], [10, 2, 0], [50, 0, 0],
        [99, 0, 0], [1, 0, 1], [1, 0, 2], [10, 0, 1],
    ]
    observer = ResidueOcclusion(u.atoms[:6], u.atoms[6:8], u.atoms[8:], 5.)
    frame = observer.frame([100., 100., 100., 90., 90., 90.])
    # A1's first atom contacts B1 across PBC and two HS atoms. Its second
    # atom contacts the lipid and only excluded same-chain protein neighbors.
    np.testing.assert_array_equal(frame[0], [.5, .5, .5, 1.])
    np.testing.assert_array_equal(frame[1], [0., 0., 1., 1.])
    np.testing.assert_array_equal(frame[3], [0., 0., 0., 0.])
    np.testing.assert_array_equal(frame[4], [1., 1., 0., 1.])


def test_residue_water_counts_unique_oxygen_and_bootstraps_conditioned_frames():
    from mdscope.statistics.profiles import _prepare_profile

    u = mda.Universe.empty(6, n_residues=5, atom_resindex=[0, 0, 1, 2, 3, 4], trajectory=True)
    u.add_TopologyAttr("names", ["N", "O", "CA", "OH2", "OH2", "OH2"])
    u.add_TopologyAttr("resnames", ["ALA", "ALA", "TIP3", "TIP3", "TIP3"])
    u.add_TopologyAttr("resids", [1, 2, 3, 4, 5])
    u.add_TopologyAttr("chainIDs", ["A", "A", "A", "W", "W", "W"])
    u.atoms.positions = [[1, 0, 0], [1, 1, 0], [25, 0, 0], [99, 0, 0], [4, 0, 0], [25, 0, 0]]
    box = [100., 100., 100., 90., 90., 90.]
    observer = ResidueOcclusion(u.atoms[:3], u.atoms[[]], u.atoms[[]], 5., u.atoms[3:], 3.5)
    frame = observer.frame(box)
    table = observer.table([0.], [frame])
    np.testing.assert_array_equal(table["polar_atom_count"], [2, 0])
    np.testing.assert_array_equal(table["water_count"], [2, 0])

    values = np.full((24, 3), np.nan)
    values[::2, 0] = 2.
    values[3, 1] = 4.
    result = _prepare_profile(
        {"times": np.arange(24.), "values": values, "positions": np.arange(3.),
         "labels": ["a", "b", "c"], "conditional": True},
        {"statistics": {"block": {"length": 2}}}, 32, np.random.default_rng(7),
    )
    np.testing.assert_array_equal(result["point"], [2., 4., np.nan])
    np.testing.assert_array_equal(result["temporal_valid"], [True, False, False])
    np.testing.assert_array_equal(result["draws"][:, 0], 2.)
