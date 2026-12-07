"""Compatible numerical oracles extracted from reference revision 3d98d42 (#353).

Only the oracles are kept:

* ``fit_local_normals``, from ``src/mdscope/observables/bilayer_normal.py``. It
  is an independent capped-distance implementation of the local plane fit,
  copied verbatim (reformatted) below.
* The analytic CHARMM36 POPC acyl-chain −S_CH profile and the perpendicular
  sphingomyelin chains, from ``tests/observables/lipid_order_support.py``.
* Refusal of normal lattice shear and support of in-plane skew, from
  ``tests/core/test_planar_membrane_contracts.py``.

Where the historical observers raised on a sheared frame, the rebuild records
the frame as a missing observation.
"""

import MDAnalysis as mda
from MDAnalysis.coordinates.memory import MemoryReader
from MDAnalysis.lib.distances import capped_distance, minimize_vectors
from MDAnalysis.lib.mdamath import triclinic_vectors
import numpy as np
import pytest
import yaml

from mdscope.analyses.membrane import local_normal_deviation, periodic_face, resolve_leaflets
from mdscope.config.runs import measurement_requests
from mdscope.contracts.outputs import ObservationState
from mdscope.core.evidence_io import iter_evidence
from mdscope.core.periodic import PeriodicCell
from mdscope.pipeline import streaming
from mdscope.pipeline.observers import build_observers, evidence_root, plan_replica


def historical_fit_local_normals(xyz, upper, box, radius=15., min_neighbors=5, normal=2):
    """3d98d42 ``observables.bilayer_normal.fit_local_normals``."""
    xyz = np.asarray(xyz, float)
    upper = np.asarray(upper, bool)
    p = capped_distance(xyz, xyz, max_cutoff=radius, box=box, return_distances=False)
    if len(p) == 0:
        return np.full(len(xyz), np.nan), np.zeros(len(xyz), int)
    i, j = p[:, 0], p[:, 1]
    choose = (i != j) & (upper[i] == upper[j])
    i, j = i[choose], j[choose]
    delta = minimize_vectors(xyz[j] - xyz[i], box)
    tangent = [k for k in range(3) if k != normal]
    x, y, z = delta[:, tangent[0]].astype(float), delta[:, tangent[1]].astype(float), delta[:, normal].astype(float)
    n_points = len(xyz)

    def sums(v):
        return np.bincount(i, weights=v, minlength=n_points)

    n = np.bincount(i, minlength=n_points)
    safe = np.maximum(n, 1)
    sx, sy, sz = sums(x), sums(y), sums(z)
    a = sums(x * x) - sx * sx / safe
    b = sums(y * y) - sy * sy / safe
    c = sums(x * y) - sx * sy / safe
    d = sums(x * z) - sx * sz / safe
    e = sums(y * z) - sy * sz / safe
    det = a * b - c * c
    valid = (n >= min_neighbors) & (det > 1e-8) & np.isfinite(det)
    tilt = np.full(n_points, np.nan)
    slope_x, slope_y = np.zeros(n_points), np.zeros(n_points)
    slope_x[valid] = (b[valid] * d[valid] - c[valid] * e[valid]) / det[valid]
    slope_y[valid] = (a[valid] * e[valid] - c[valid] * d[valid]) / det[valid]
    tilt[valid] = np.degrees(np.arctan(np.hypot(slope_x[valid], slope_y[valid])))
    return tilt, n


@pytest.mark.parametrize("gamma", [90., 70.])
def test_local_normals_reproduce_the_historical_fit_across_periodic_faces_and_in_plane_skew(gamma):
    rng = np.random.default_rng(int(gamma))
    dimensions = np.array([80., 80., 120., 90., 90., gamma], dtype=np.float32)
    box = triclinic_vectors(dimensions).astype(float)
    lateral = rng.uniform(0, 1, (240, 2)) @ box[:2, :2]
    surface = 2.5 * np.sin(2 * np.pi * lateral[:, 0] / 80)
    upper = np.arange(240) >= 120
    xyz = np.c_[lateral, np.where(upper, 80., 40.) + surface + rng.normal(0, .4, 240)]
    xyz += [31., -17., 95.]  # drift across every periodic face
    xyz = (xyz @ np.linalg.inv(box) % 1) @ box
    expected, neighbors = historical_fit_local_normals(xyz, upper, dimensions, 14., 5)
    face = periodic_face(box, 2)
    leaflets = resolve_leaflets(face, xyz)
    np.testing.assert_equal(leaflets.upper, upper)
    frame = np.vstack([face.lateral, face.normal])
    for side in (False, True):
        angle, count = local_normal_deviation(PeriodicCell(box), xyz[upper == side], frame, 14., 5, block=17)
        np.testing.assert_allclose(angle, expected[upper == side], atol=1e-6)
        np.testing.assert_equal(count, neighbors[upper == side])
    assert np.isfinite(expected).mean() > .9


@pytest.mark.parametrize("axis,angles", [("x", [90., 75., 90.]), ("y", [90., 90., 75.]), ("z", [75., 90., 90.])])
def test_normal_lattice_shear_is_unsupported_for_every_axis(axis, angles):
    index = "xyz".index(axis)
    box = triclinic_vectors(np.array([100., 100., 100., *angles], dtype=np.float32)).astype(float)
    assert periodic_face(box, index) is None
    # The same cell is supported for an axis whose face contains the sheared vector.
    in_face = [k for k in range(3) if periodic_face(box, k) is not None]
    assert in_face and index not in in_face


# --- Analytic acyl chains (CHARMM36 naming) -------------------------------------------------------

CHAIN_LENGTH = {"sn1": 16, "sn2": 18}
DOUBLE_BOND = {"sn2": (9, 10)}


def _cos2(chain, position):
    return (0.05 if chain == "sn1" else 0.45) + 0.02 * position


def expected_minus_sch(chain):
    positions = np.arange(2, CHAIN_LENGTH[chain] + 1)
    return -0.5 * (3 * np.array([_cos2(chain, p) for p in positions]) - 1)


def _hydrogens(chain, position):
    n, suffix = CHAIN_LENGTH[chain], ("X", "Y", "Z") if chain == "sn1" else ("R", "S", "T")
    if position in DOUBLE_BOND.get(chain, ()):
        names = [f"H{position}1"]
    else:
        names = [f"H{position}{suffix[0]}", f"H{position}{suffix[1]}"]
    if position == n:
        names.append(f"H{position}{suffix[2]}")
    return [] if position == 1 else names


def bilayer():
    """3d98d42's two POPC per leaflet (upper tails down, lower up) plus one upper PSM with perpendicular C–H."""
    names, elements, residues, xyz, bonds, resnames = [], [], [], [], [], []

    def atom(residue, name, element, position, bonded_to=None):
        names.append(name)
        elements.append(element)
        residues.append(residue)
        xyz.append(position)
        if bonded_to is not None:
            bonds.append((bonded_to, len(names) - 1))
        return len(names) - 1

    for x, y, z, direction in ((10, 10, 70, -1), (30, 10, 70, -1), (10, 40, 30, 1), (30, 40, 30, 1)):
        residue = len(resnames)
        resnames.append("POPC")
        p = atom(residue, "P", "P", [x, y, z])
        previous = atom(residue, "O11", "O", [x, y, z + direction * .8], p)
        glycerol = []
        for k, (carbon, hs) in enumerate((("C1", ["HA", "HB"]), ("C2", ["HS"]), ("C3", ["HX", "HY"]))):
            c = atom(residue, carbon, "C", [x - 1 + k, y + 1.5, z + direction * 1.5], previous)
            for j, h in enumerate(hs):
                atom(residue, h, "H", [x - 1 + k, y + 2.5 + j * .3, z + direction * 1.5], c)
            glycerol.append(c)
            previous = c
        for chain, offset, root in (("sn1", -2., glycerol[2]), ("sn2", 2., glycerol[1])):
            previous = atom(residue, "O31" if chain == "sn1" else "O21", "O", [x + offset, y, z + direction * 2.2],
                            root)
            for position in range(1, CHAIN_LENGTH[chain] + 1):
                centre = np.array([x + offset, y, z + direction * (2.5 + 1.25 * position)])
                c = atom(residue, f"C{3 if chain == 'sn1' else 2}{position}", "C", centre, previous)
                if position == 1:
                    atom(residue, "O32" if chain == "sn1" else "O22", "O", centre + [0, 1.2, 0], c)
                cos = np.sqrt(_cos2(chain, position))
                sin = np.sqrt(1 - cos * cos)
                for phi, h in zip((0., np.pi, np.pi / 2), _hydrogens(chain, position)):
                    atom(residue, h, "H", centre + 1.09 * np.array([sin * np.cos(phi), sin * np.sin(phi), cos]), c)
                previous = c
    residue = len(resnames)
    resnames.append("PSM")
    p = atom(residue, "P", "P", [50, 25, 70])
    for prefix, count, x in (("S", 18, 48.), ("F", 16, 52.)):
        previous = p
        for k in range(1, count + 1):
            c = atom(residue, f"C{k}{prefix}", "C", [x, 25, 68 - 1.25 * k], previous)
            if not (prefix == "F" and k == 1):
                atom(residue, f"H{k}{prefix}", "H", [x + 1.09, 25, 68 - 1.25 * k], c)
            previous = c
    universe = mda.Universe.empty(len(names), n_residues=len(resnames), atom_resindex=residues, trajectory=True)
    for attribute, values in (("names", names), ("elements", elements), ("resnames", resnames),
                              ("resids", list(range(1, len(resnames) + 1))), ("chainIDs", ["M"] * len(names)),
                              ("bonds", bonds)):
        universe.add_TopologyAttr(attribute, values)
    frames = np.repeat(np.asarray(xyz, np.float32)[None], 3, axis=0)
    return universe, frames


def test_analytic_acyl_profiles_give_equal_site_molecule_means(tmp_path):
    universe, frames = bilayer()
    carbons = " ".join([f"C3{p}" for p in range(2, 17)] + [f"C2{p}" for p in range(2, 19)])
    psm = " ".join([f"C{k}S" for k in range(1, 19)] + [f"C{k}F" for k in range(2, 17)])
    request, = measurement_requests(yaml.safe_load(f"""
analyses: {{membrane: {{runs: {{order: {{estimator: lipid_order, leaflets: dynamic,
  carbons: '(resname POPC and name {carbons}) or (resname PSM and name {psm})'}}}}}}}}"""))
    phosphorus = universe.select_atoms("name P")
    species = {name: phosphorus[phosphorus.resnames == name].indices for name in ("POPC", "PSM")}
    plan = plan_replica((request,), universe, tmp_path, replica=("history", "popc", "r1"), trajectory_id="3d98d42",
                        species_anchors=species)

    def reader():
        return universe.copy().load_new(frames, format=MemoryReader,
                                        dimensions=np.tile([60., 60., 100., 90., 90., 90.], (3, 1)), dt=1.)

    manifest = streaming.run_replica(plan, build_observers(plan), reader, tmp_path, chunk_frames=2,
                                     encoding="npy")[request.key]
    root = evidence_root(tmp_path, request.key)
    values = {}
    for role in ("molecule_order_sum", "ordered_molecule_count", "ordered_site_count"):
        for group in sorted({stream.group for stream in manifest.streams}):
            batch, *rest = iter_evidence(manifest, root, replica=plan.replica, key=request.key,
                                         window=manifest.window, groups=(group,), roles=(role,), budget_bytes=1 << 24)
            values[role, group] = (np.r_[batch.values[:, 0].filled(0), *(b.values[:, 0].filled(0) for b in rest)],
                                   np.r_[batch.state[:, 0], *(b.state[:, 0] for b in rest)])
    # One POPC molecule weighs its 32 sites equally, whatever their one, two or three hydrogens.
    molecule = np.mean(np.r_[expected_minus_sch("sn1"), expected_minus_sch("sn2")])
    for leaflet in ("lower", "upper"):
        total, state = values["molecule_order_sum", ("POPC", leaflet)]
        count, _ = values["ordered_molecule_count", ("POPC", leaflet)]
        sites, _ = values["ordered_site_count", ("POPC", leaflet)]
        np.testing.assert_equal(state, ObservationState.OBSERVED)
        np.testing.assert_equal(count, 2)
        np.testing.assert_equal(sites, 64)
        np.testing.assert_allclose(total / count, molecule, atol=1e-5)
    total, _ = values["molecule_order_sum", ("PSM", "upper")]
    np.testing.assert_allclose(total, .5, atol=1e-5)  # every PSM C–H bond is perpendicular
    # The present PSM type has no lower-leaflet molecule: an invalid denominator, not zero.
    np.testing.assert_equal(values["molecule_order_sum", ("PSM", "lower")][1], ObservationState.INVALID_DENOMINATOR)
