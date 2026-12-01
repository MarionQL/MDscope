"""Tests for mechanism geometry."""
import MDAnalysis as mda
import numpy as np
import pandas as pd
import pytest
from MDAnalysis.coordinates.memory import MemoryReader
from mdscope.mechanisms.geometry import (_angle, _backbone_axis, _contacts, _local_surface, _normal_order_setup, _order_by_residue)


def test_local_surface_recovers_quadratic_curvature():
    xy = np.array([[x, y] for x in range(-3, 4) for y in range(-3, 4)], float)
    z = .01*xy[:, 0]**2 + .02*xy[:, 1]**2 + .3*xy[:, 0]
    assert _local_surface(xy, z) == pytest.approx(.03, abs=1e-9)


def test_local_lipid_order_matches_minus_sch_convention():
    u = mda.Universe.empty(
        8, n_residues=2,
        atom_resindex=[0, 0, 0, 0, 1, 1, 1, 1],
        trajectory=True,
    )
    u.add_TopologyAttr("names", ["C21", "H21", "C22", "H22"] * 2)
    u.add_TopologyAttr("resnames", ["POPC", "POPC"])
    u.add_TopologyAttr("resids", [1, 2])
    u.add_TopologyAttr("bonds", [(0, 1), (2, 3), (4, 5), (6, 7)])
    xyz = np.asarray([
        [1, 1, 1], [1, 1, 2], [3, 1, 1], [3, 1, 2],
        [8, 1, 1], [9, 1, 1], [8, 3, 1], [9, 3, 1],
    ], np.float32)
    u.load_new(xyz[None], format=MemoryReader,
               dimensions=np.array([[100, 100, 100, 90, 90, 90]]))
    setup = _normal_order_setup(u, {
        "enabled": True, "lipid_selection": "resname POPC",
        "min_carbons_per_tail": 2,
        "tails": {"sn1": {"carbon_pattern": r"^C2(\d+)$"}},
    })
    ids, values = _order_by_residue(
        setup, np.array([100., 100., 100., 90., 90., 90.]), 2
    )
    assert len(ids) == 2
    np.testing.assert_allclose(values, [-1.0, 0.5], atol=1e-8)


def test_tm_contacts_independent_distance_oracle_and_periodic_boundary():
    """Heavy-atom contact pair indices must match brute-force minimum image."""
    u = mda.Universe.empty(6, n_residues=4,
                           atom_resindex=[0, 0, 1, 2, 2, 3],
                           trajectory=True)
    u.add_TopologyAttr("names", ["CA", "CB", "CA", "CA", "CB", "CA"])
    u.add_TopologyAttr("resnames", ["GLY", "ILE", "GLY", "VAL"])
    u.add_TopologyAttr("resids", [1, 2, 10, 11])
    u.atoms.positions = np.asarray([
        [1.0, 1, 1], [1.2, 1, 1], [6, 1, 1],
        [99, 1, 1], [98.5, 1, 1], [50, 1, 1],
    ], dtype=np.float32)
    box = np.array([100., 100., 100., 90., 90., 90.])
    left, right = u.atoms[:3], u.atoms[3:]
    observed = set(map(tuple, _contacts(left, right, 3., box)))
    expected = set()
    for i, a in enumerate(left.positions):
        for j, b in enumerate(right.positions):
            delta = a - b
            delta -= np.rint(delta / box[:3]) * box[:3]
            if np.linalg.norm(delta) <= 3.:
                expected.add((i, j))
    assert observed == expected == {(0, 0), (0, 1), (1, 0), (1, 1)}
    residue_pairs = {(int(left.resindices[i]), int(right.resindices[j]))
                     for i, j in observed}
    assert len(residue_pairs) == 1
    assert len(_contacts(left, right, 1.0, box)) == 0
    right.positions += [0, 20, 0]
    assert len(_contacts(left, right, 3., box)) == 0


def test_tm_axis_orientation_and_crossing_angle_oracle():
    u = mda.Universe.empty(6, n_residues=6, trajectory=True)
    u.add_TopologyAttr("names", ["CA"] * 6)
    u.add_TopologyAttr("resnames", ["GLY"] * 6)
    u.add_TopologyAttr("resids", list(range(1, 7)))
    u.atoms.positions = np.asarray([
        [99, 0, 0], [0, 0, 0], [1, 0, 0],
        [0, 0, 0], [0, 1, 0], [0, 2, 0],
    ], dtype=np.float32)
    box = np.array([100., 100., 100., 90., 90., 90.])
    a = _backbone_axis(u.atoms[:3], box)
    b = _backbone_axis(u.atoms[3:], box)
    np.testing.assert_allclose(a, [1, 0, 0], atol=1e-6)
    np.testing.assert_allclose(b, [0, 1, 0], atol=1e-6)
    assert _angle(a, b) == pytest.approx(90., abs=1e-6)


def test_lipid_composition_enrichment_independent_toy_denominators():
    from mdscope.mechanisms.geometry import _composition_enrichment
    # 1 GM1 out of 2 contacts, against 1 GM1 in 10 available lipids:
    # 0.5 / 0.1 == 5.0 enrichment. Other lipid: 0.5 / 0.9.
    table = pd.DataFrame({
        "time_ps": [0., 0., 0., 10., 10.],
        "region": ["TM_A"] * 5,
        "leaflet": ["upper"] * 5,
        "species": ["GM1a", "POPC", "GM1a", "GM1a", "POPC"],
        "moiety": ["any", "any", "glycan", "any", "any"],
        "contacted_molecules": [1, 1, 1, 0, 0],
        "available_molecules": [1, 9, 1, 0, 10],
        "locally_available_molecules": [1, 3, 1, 0, 4],
    })
    global_result = _composition_enrichment(table, "available_molecules")
    local_result = _composition_enrichment(table, "locally_available_molecules")
    assert global_result[0] == pytest.approx(5.0)
    assert global_result[1] == pytest.approx(5 / 9)
    assert np.isnan(global_result[2])
    assert local_result[0] == pytest.approx(2.)
    assert local_result[1] == pytest.approx(2 / 3)
    assert np.isnan(global_result[3]) and np.isnan(global_result[4])
    assert np.isnan(local_result[3]) and np.isnan(local_result[4])


def test_accessible_area_grid_pbc_and_excluded_protein_reference():
    from mdscope.core.lipid_geometry import accessible_area_grid
    values = np.arange(-2., 3., 1.)
    grid = np.stack(np.meshgrid(values, values), -1).reshape(-1, 2)
    grid = grid[np.sum(grid * grid, axis=1) <= 4.]
    box = np.array([100., 100., 100., 90., 90., 90.])
    assert len(grid) == 13
    full = accessible_area_grid([0., 0.], 0., [[20., 20., 0.]],
                                 box, grid, 1., .5, 1.)
    blocked = accessible_area_grid([0., 0.], 0., [[99.8, 0., 0.]],
                                    box, grid, 1., .5, 1.)
    assert full == pytest.approx(13.)
    assert blocked == pytest.approx(12.)
    assert accessible_area_grid(
        [0., 0.], 0., [[99.8, 0., 10.]], box, grid, 1., .5, 1.
    ) == pytest.approx(full)


def test_proline_ramachandran_region_reference_and_boundaries():
    from mdscope.mechanisms.geometry import _proline_rama_region
    assert _proline_rama_region(-75., 150.) == "PPII_like"
    assert _proline_rama_region(-130., 130.) == "beta_extended_like"
    assert _proline_rama_region(-65., -30.) == "alphaR_like"
    assert _proline_rama_region(-75., 50.) == "other"
    assert _proline_rama_region(np.nan, 150.) == "missing"
    assert _proline_rama_region(-105., 100.) == "PPII_like"
