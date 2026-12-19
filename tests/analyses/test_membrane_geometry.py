"""#353 membrane geometry and lipid order against independent, hand-derived references.

Expected values come from analytic geometry and per-molecule hand
calculation, or from brute-force references written here (explicit periodic
image enumeration and ``numpy.linalg.lstsq`` plane fits). None reuses the
implementation under test.
"""

from dataclasses import replace
import itertools

import MDAnalysis as mda
from MDAnalysis.coordinates.memory import MemoryReader
import numpy as np
import pytest
import yaml

from mdscope.analyses import membrane
from mdscope.analyses.membrane import (
    fixed_leaflet_cohort, grouped_ch_order, leaflet_thickness, local_normal_deviation, periodic_face,
    resolve_leaflets, signed_normal_distance,
)
from mdscope.config.runs import measurement_requests
from mdscope.contracts.outputs import ObservationState
from mdscope.core.coordinate_contracts import FrameView
from mdscope.core.evidence_io import iter_evidence, load_evidence_manifest
from mdscope.core.periodic import PeriodicCell
from mdscope.core.resources import Allowance, MemoryLimitError, flush_frames
from mdscope.pipeline import streaming
from mdscope.pipeline.observers import build_observers, evidence_root, plan_replica

OBSERVED, ABSENT = ObservationState.OBSERVED, ObservationState.ABSENT_POPULATION
MISSING, INVALID = ObservationState.MISSING_OBSERVATION, ObservationState.INVALID_DENOMINATOR
REPLICA = ("bilayer", "replica-1")

# C→H unit directions of each carbon site in a lipid's frame (normal along z).
# Hand-derived −S_CH = −(3cos²θ − 1)/2: parallel −1, perpendicular +1/2, magic angle 0.
SITES = {
    "DPPC": (((0, 0, 1), (0, 0, -1)), ((1, 0, 0), (0, 1, 0))),
    "POPC": (((0, 0, 1), (0, 0, -1)), ((1, 0, 0), (0, 1, 0)), ((np.sqrt(2 / 3), 0, np.sqrt(1 / 3)),)),
}
# Equal sites within the molecule: DPPC (−1 + ½)/2, POPC (−1 + ½ + 0)/3.
MOLECULE_ORDER = {"DPPC": -0.25, "POPC": -1 / 6}
NX, SPACING, LZ, HALF = 6, 10., 100., 20.
CENTER = 50.


def topology():
    """72 lattice lipids (alternating DPPC and POPC, lower leaflet first) and three two-atom ALA residues."""
    names, elements, residues, bonds, types = [], [], [], [], []
    for lipid in range(2 * NX * NX):
        kind = "POPC" if (lipid // NX + lipid % NX) % 2 else "DPPC"
        types.append(kind)
        base = len(names)
        names.append("P")
        elements.append("P")
        carbons = []
        for k, hydrogens in enumerate(SITES[kind]):
            carbons.append(len(names))
            names.append(f"C{k + 1}")
            elements.append("C")
            for h in range(len(hydrogens)):
                bonds.append((carbons[-1], len(names)))
                names.append(f"H{k + 1}{'ABC'[h]}")
                elements.append("H")
        bonds += [(base, carbons[0])] + list(zip(carbons, carbons[1:]))
        residues += [lipid] * (len(names) - base)
    for r in range(3):
        bonds.append((len(names), len(names) + 1))
        names += ["CA", "CB"]
        elements += ["C", "C"]
        residues += [2 * NX * NX + r] * 2
    n_res = 2 * NX * NX + 3
    universe = mda.Universe.empty(len(names), n_residues=n_res, atom_resindex=residues, trajectory=True)
    universe.add_TopologyAttr("names", names)
    universe.add_TopologyAttr("elements", elements)
    universe.add_TopologyAttr("resnames", types + ["ALA"] * 3)
    universe.add_TopologyAttr("resids", list(range(1, 2 * NX * NX + 1)) + [1, 2, 3])
    universe.add_TopologyAttr("chainIDs", ["L" if r < 2 * NX * NX else "A" for r in residues])
    universe.add_TopologyAttr("bonds", bonds)
    anchors = np.flatnonzero(np.asarray(names) == "P")
    types = np.asarray(types)
    species = {"DPPC": anchors[types == "DPPC"], "POPC": anchors[types == "POPC"],
               "CHOL": np.empty(0, dtype=np.int64)}
    return universe, species, types


UNIVERSE, SPECIES, TYPES = topology()
MARKERS = np.sort(np.r_[SPECIES["DPPC"], SPECIES["POPC"]])


def lattice(height=lambda x, y: 0., center=CENTER):
    """Anchor positions: lower leaflet (first 36 lipids) then upper, on a 10 Å square lattice."""
    xy = np.array([((i + .5) * SPACING, (j + .5) * SPACING) for i in range(NX) for j in range(NX)])
    surface = np.array([height(x, y) for x, y in xy])
    lower = np.c_[xy, center - HALF + surface]
    upper = np.c_[xy, center + HALF + surface]
    return np.r_[lower, upper], np.r_[np.zeros(NX * NX, bool), np.ones(NX * NX, bool)]


def coordinates(anchors, upper, targets):
    """Every atom from anchor positions: tails point toward the bilayer center, C–H bonds are 1.1 Å."""
    positions = []
    for anchor, top, kind in zip(anchors, upper, TYPES):
        inward = np.array([0., 0., -1. if top else 1.])
        positions.append(anchor)
        for k, hydrogens in enumerate(SITES[kind]):
            carbon = anchor + inward * 2 * (k + 1)
            positions.append(carbon)
            positions += [carbon + 1.1 * np.asarray(h) for h in hydrogens]
    for target in targets:
        positions += [target, target + (1.5, 0., 0.)]
    return np.asarray(positions)


# Target residue first atoms: upper surface + 5 Å, bilayer center, lower surface − 6 Å.
# Each residue's center is 0.75 Å along x from its first atom.
TARGETS = np.array([(20., 20., CENTER + 25.), (30., 30., CENTER), (40., 10., CENTER - 26.)])
BOX = [NX * SPACING, NX * SPACING, LZ, 90., 90., 90.]


def frames():
    """Six frames: planar, periodically translated, rough, invalid, normal-sheared, one flip-flop."""
    anchors, upper = lattice()
    planar = coordinates(anchors, upper, TARGETS)
    shift = np.array([13.7, -21.2, 61.3])
    translated = (planar + shift) % np.array(BOX[:3])
    rough, _ = lattice(lambda x, y: 3 * np.sin(2 * np.pi * x / 60) * np.cos(2 * np.pi * y / 60))
    rough = coordinates(rough, upper, TARGETS)
    invalid = planar.copy()
    invalid[0] = np.nan
    flipped_anchors, flipped = anchors.copy(), upper.copy()
    # Lipid 0 (DPPC, lower) moves into the upper band: dynamic leaflets follow, a fixed cohort does not.
    flipped_anchors[0, 2] = CENTER + HALF
    flipped[0] = True
    flip = coordinates(flipped_anchors, flipped, TARGETS)
    xyz = np.stack([planar, translated, rough, invalid, planar, flip]).astype(np.float32)
    dimensions = np.tile(BOX, (6, 1))
    dimensions[4, 3] = 87.  # alpha ≠ 90°: the normal cell vector leaves the face normal.
    return xyz, dimensions


CONFIG = """
analyses:
  membrane:
    enabled: true
    area_per_lipid:
      default: {anchors: 'name P'}
    thickness:
      thick: {anchors: 'name P'}
      thick_popc: {anchors: 'name P and resname POPC'}
      thick_lower_only: {anchors: 'name P and resid 1:36 and resname DPPC POPC'}
    bilayer_normal:
      tilt: {anchors: 'name P'}
      tilt_sparse: {anchors: 'name P', min_neighbors: 20}
    lipid_order:
      order: {carbons: 'name C1 C2 C3', leaflets: dynamic}
      order_fixed: {carbons: 'name C1 C2 C3', leaflets: fixed}
    signed_surface_distance:
      depth_upper: {anchors: 'name P', target: 'resname ALA', surface: upper, sign: outward}
      depth_lower: {anchors: 'name P', target: 'resname ALA', surface: lower, sign: outward}
      depth_mid: {anchors: 'name P', target: 'resname ALA and resid 1 2', surface: midplane, sign: axis,
                  grouping: selection}
"""


def requests(config=CONFIG):
    return measurement_requests(yaml.safe_load(config))


def cohort():
    xyz, dimensions = frames()
    box = mda.lib.mdamath.triclinic_vectors(dimensions[0])
    return fixed_leaflet_cohort(xyz[0], box, MARKERS, 2)


def plan(requested, root, **options):
    options.setdefault("species_anchors", SPECIES)
    options.setdefault("leaflet_cohort", cohort())
    return plan_replica(tuple(requested), UNIVERSE, root, replica=REPLICA, trajectory_id="membrane-fixture", **options)


def reader():
    xyz, dimensions = frames()
    return UNIVERSE.copy().load_new(xyz, format=MemoryReader, dimensions=dimensions, dt=5.)


def run(requested, root, **options):
    planned = plan(requested, root, **options)
    return planned, streaming.run_replica(planned, build_observers(planned), reader, root, chunk_frames=2,
                                          encoding="npy")


def read(manifest, root, role):
    """Values and states of one role as ``[frame, group]`` arrays, in published group order."""
    groups = sorted({stream.group for stream in manifest.streams})
    values, states = [], []
    for group in groups:
        batches = list(iter_evidence(manifest, root, replica=REPLICA, key=manifest.binding.key, window=manifest.window,
                                     groups=(group,), roles=(role,), budget_bytes=4 << 20))
        values.append(np.concatenate([b.values[:, 0].astype(float).filled(np.nan) for b in batches]))
        states.append(np.concatenate([b.state[:, 0] for b in batches]))
    return groups, np.stack(values, axis=1), np.stack(states, axis=1)


# ---------------------------------------------------------------------------
# Kernel references


def test_ch_order_weights_sites_within_molecules_then_molecules():
    # Molecule 0: two sites (parallel pair, perpendicular pair) -> (−1 + ½)/2 = −¼.
    # Molecule 1: one perpendicular site -> ½. Molecule 2: a magic-angle site -> a measured 0.
    # Molecule 3: only a zero-length bond -> undefined, contributes nothing.
    vectors = np.array([(0, 0, 1.1), (0, 0, -1.1), (1.1, 0, 0), (0, 1.1, 0), (0, 2., 0),
                        (np.sqrt(2 / 3), 0, np.sqrt(1 / 3)), (0, 0, 0)])
    site_ids = np.array([0, 0, 1, 1, 2, 3, 4])
    site_molecules = np.array([0, 0, 1, 2, 3])
    groups = np.array([0, 0, 1, 1])
    total, molecules, sites = grouped_ch_order(vectors, np.array([0, 0, 1.]), site_ids, site_molecules, groups, 2)
    np.testing.assert_allclose(total, [-.25 + .5, 0.], atol=1e-15)
    np.testing.assert_equal(molecules, [2, 1])
    np.testing.assert_equal(sites, [3, 1])
    # Group 0's equal-molecule mean (⅛) differs from the site-weighted (0) and bond-weighted (−0.1) means.
    assert total[0] / molecules[0] == pytest.approx(.125)
    assert np.mean([-1, .5, .5]) == 0 and np.mean([-1, -1, .5, .5, .5]) == pytest.approx(-.1)
    # A molecule outside every group (−1) is excluded; the sign of a bond is immaterial.
    total, molecules, _ = grouped_ch_order(-vectors, np.array([0, 0, 1.]), site_ids, site_molecules,
                                           np.array([0, -1, 1, 1]), 2)
    np.testing.assert_allclose(total, [-.25, 0.], atol=1e-15)
    np.testing.assert_equal(molecules, [1, 1])


def _reference_tilt(points, cell, radius, min_neighbors):
    """Brute-force reference: neighbors by 27-image enumeration, then an lstsq plane in the face frame."""
    images = np.array(list(itertools.product((-1, 0, 1), repeat=3))) @ cell
    angles = np.full(len(points), np.nan)
    for i, point in enumerate(points):
        offsets = (points[None, :, :] - point + images[:, None, :]).reshape(-1, 3)
        distance = np.linalg.norm(offsets, axis=1)
        keep = (distance <= radius) & (distance > 0)
        near = offsets[keep]
        if len(near) < min_neighbors:
            continue
        design = np.c_[near[:, :2], np.ones(len(near))]
        (a, b, _), *_ = np.linalg.lstsq(design, near[:, 2], rcond=None)
        angles[i] = np.degrees(np.arccos(1 / np.sqrt(1 + a * a + b * b)))
    return angles


def test_local_normals_match_analytic_tilt_and_an_independent_least_squares_reference():
    frame = np.eye(3)
    # An analytic plane tilted by 17° about y in a large orthorhombic cell: every interior fit is exact.
    cell = PeriodicCell(np.diag([500., 500., 500.]))
    grid = np.array([(x, y) for x in range(0, 100, 7) for y in range(0, 100, 7)], dtype=float) + 200
    tilted = np.c_[grid, 250 + np.tan(np.radians(17.)) * grid[:, 0]]
    angle, count = local_normal_deviation(cell, tilted, frame, 15., 5, block=13)
    np.testing.assert_allclose(angle, 17., atol=1e-9)
    assert count.min() >= 5
    # Planar: an exact, measured zero.
    flat = np.c_[grid, np.full(len(grid), 250.)]
    np.testing.assert_allclose(local_normal_deviation(cell, flat, frame, 15., 5, block=1000)[0], 0., atol=1e-12)
    # A rough periodic surface across the cell faces agrees with the brute-force image reference.
    rng = np.random.default_rng(353)
    box = np.diag([60., 60., 100.])
    points = rng.uniform(0, 60, (90, 3))
    points[:, 2] = 50 + 3 * np.sin(points[:, 0] / 60 * 2 * np.pi) + rng.normal(0, .3, 90)
    expected = _reference_tilt(points, box, 12., 4)
    angle, _ = local_normal_deviation(PeriodicCell(box), points, frame, 12., 4, block=7)
    np.testing.assert_allclose(angle, expected, atol=1e-9)
    assert np.isfinite(expected).sum() > 60
    # Collinear neighbors are degenerate and too few neighbors are insufficient: both undefined, never 0°.
    line = np.c_[np.arange(0, 100, 5.), np.full(20, 250.), np.full(20, 250.)] + (200, 0, 0)
    assert np.isnan(local_normal_deviation(cell, line, frame, 15., 3, block=4)[0]).all()
    assert np.isnan(local_normal_deviation(cell, flat, frame, 15., 30, block=4)[0]).all()


def _all_pairs_neighbors(cell, points, radius):
    """Each ordered pair within ``radius`` under the rounded minimum image, by comparing every pair."""
    delta = points[None, :, :] - points[:, None, :]
    delta -= np.rint(delta @ cell.inverse) @ cell.box
    near = np.einsum("ijk,ijk->ij", delta, delta) <= radius * radius
    np.fill_diagonal(near, False)
    return near


@pytest.mark.parametrize("shape", ["orthorhombic", "skewed", "rotated"])
def test_local_normal_cell_list_keeps_every_all_pairs_neighbor(shape):
    # The cell-list candidates must give the neighbor sets of an all-pairs comparison under the same
    # minimum-image arithmetic, for any query block, image and cell orientation, including a radius
    # at half the narrowest width (every pair a candidate) and pairs exactly at the cutoff.
    rng = np.random.default_rng({"orthorhombic": 11, "skewed": 12, "rotated": 13}[shape])
    box = np.diag([52., 47., 80.])
    if shape != "orthorhombic":
        box[1, 0], box[2, :2] = 14., (-6., 9.)
    if shape == "rotated":
        q, _ = np.linalg.qr(rng.normal(size=(3, 3)))
        box = box @ (q * np.sign(np.linalg.det(q))).T
    cell = PeriodicCell(box)
    points = np.c_[rng.uniform(-1, 2, (160, 2)), rng.normal(.5, .02, 160)] @ cell.box
    points[1], points[2] = points[0], points[0] + 6. * cell.box[0] / np.linalg.norm(cell.box[0])
    frame = np.linalg.qr(rng.normal(size=(3, 3)))[0].T
    for radius in (6., 11.5, cell.width / 2 * (1 - 1e-9)):
        near = _all_pairs_neighbors(cell, points, radius)
        for block in (1, 37, 1000):
            angle, count = local_normal_deviation(cell, points, frame, radius, 3, block=block)
            np.testing.assert_array_equal(count, near.sum(axis=1))
            assert np.isfinite(angle).sum() > 0
    assert near[0, 2] and near[2, 0] and not near[0, 0]


def test_periodic_face_supports_in_plane_shear_and_refuses_normal_shear():
    face = periodic_face(np.diag([60., 50., 100.]), 2)
    np.testing.assert_allclose(face.normal, [0, 0, 1])
    assert face.spacing == pytest.approx(100.)
    # A hexagonal in-plane cell keeps the normal and spacing; the lateral frame stays orthonormal.
    hexagonal = np.array([[60., 0, 0], [30., 30 * np.sqrt(3), 0], [0, 0, 100.]])
    face = periodic_face(hexagonal, 2)
    np.testing.assert_allclose(face.normal, [0, 0, 1], atol=1e-15)
    np.testing.assert_allclose(np.vstack([face.lateral, face.normal]) @ np.vstack([face.lateral, face.normal]).T,
                               np.eye(3), atol=1e-12)
    # The normal points along increasing fractional coordinate for every axis.
    for axis in range(3):
        face = periodic_face(np.diag([60., 70., 80.]), axis)
        np.testing.assert_allclose(face.normal, np.eye(3)[axis])
        assert face.spacing == pytest.approx([60., 70., 80.][axis])
    sheared = np.array([[60., 0, 0], [0, 60., 0], [5., 0, 100.]])
    assert periodic_face(sheared, 2) is None
    assert periodic_face(np.diag([60., 60., -100.]), 2) is None
    assert periodic_face(None, 2) is None


def test_leaflets_thickness_and_signed_distance_are_periodic_translation_invariant():
    anchors, upper = lattice()
    box = np.diag(BOX[:3])
    rng = np.random.default_rng(9)
    reference = None
    for shift in [np.zeros(3), *rng.uniform(-300, 300, (6, 3))]:
        moved = (anchors + shift) % BOX[:3]
        leaflets = resolve_leaflets(periodic_face(box, 2), moved)
        np.testing.assert_equal(leaflets.upper, upper)
        separation, counts = leaflet_thickness(leaflets.height, leaflets.upper, np.ones(len(upper), bool))
        assert separation == pytest.approx(2 * HALF) and counts == (36, 36)
        surface = leaflets.origin + leaflets.height[leaflets.upper].mean()
        distance = signed_normal_distance((TARGETS[:, 2] + shift[2]) % LZ, surface, LZ)
        np.testing.assert_allclose(distance, [5., -20., -46.], atol=1e-9)
        reference = reference or separation
        assert separation == pytest.approx(reference, abs=1e-12)
    # No eligible anchor in one leaflet leaves the separation undefined, not zero.
    separation, counts = leaflet_thickness(leaflets.height, leaflets.upper, ~upper)
    assert separation is None and counts == (36, 0)
    # Signed distances take the nearest periodic image along the normal.
    np.testing.assert_allclose(signed_normal_distance([95., 5.], 10., 100.), [-15., -5.])


def test_fixed_cohort_is_frame_resolved_or_refused():
    xyz, dimensions = frames()
    box = mda.lib.mdamath.triclinic_vectors(dimensions[0])
    fixed = fixed_leaflet_cohort(xyz[0], box, MARKERS, 2)
    np.testing.assert_equal(fixed["lower"], MARKERS[:36])
    np.testing.assert_equal(fixed["upper"], MARKERS[36:])
    with pytest.raises(ValueError, match="does not resolve"):
        fixed_leaflet_cohort(xyz[0], mda.lib.mdamath.triclinic_vectors(dimensions[4]), MARKERS, 2)


# ---------------------------------------------------------------------------
# Producer: named runs on the shared stream


def expected_normals():
    """Brute-force reference mean deviation per leaflet for the rough frame."""
    xyz, _ = frames()
    anchors = xyz[2][MARKERS].astype(float)
    return [np.nanmean(_reference_tilt(anchors[half], np.diag(BOX[:3]), 15., 5))
            for half in (slice(0, 36), slice(36, 72))]


def test_named_runs_reproduce_references_with_explicit_support(tmp_path):
    planned, result = run(requests(), tmp_path)
    by_run = {key.run_id: manifest for key, manifest in result.items()}
    assert set(by_run) == {"default", "thick", "thick_popc", "thick_lower_only", "tilt", "tilt_sparse", "order",
                           "order_fixed", "depth_upper", "depth_lower", "depth_mid"}
    root = lambda run_id: evidence_root(tmp_path, by_run[run_id].binding.key)
    supported = [OBSERVED, OBSERVED, OBSERVED, MISSING, MISSING, OBSERVED]

    groups, separation, state = read(by_run["thick"], root("thick"), "separation")
    assert groups == [("bilayer",)]
    np.testing.assert_allclose(separation[[0, 1, 2, 5], 0], 40., atol=1e-4)
    np.testing.assert_equal(state[:, 0], supported)
    _, lower, _ = read(by_run["thick"], root("thick"), "lower_anchor_count")
    _, upper, _ = read(by_run["thick"], root("thick"), "upper_anchor_count")
    np.testing.assert_equal(lower[[0, 1, 2, 5], 0], [36, 36, 36, 35])
    np.testing.assert_equal(upper[[0, 1, 2, 5], 0], [36, 36, 36, 37])
    _, popc, _ = read(by_run["thick_popc"], root("thick_popc"), "lower_anchor_count")
    np.testing.assert_equal(popc[[0, 1, 2], 0], 18)
    # Comparable anchors only in the lower leaflet: an invalid denominator, never 0 Å. After the
    # flip-flop, lipid 1 is a comparable anchor of the upper leaflet and supports a separation.
    _, separation, state = read(by_run["thick_lower_only"], root("thick_lower_only"), "separation")
    np.testing.assert_equal(state[:, 0], [INVALID, INVALID, INVALID, MISSING, MISSING, OBSERVED])
    assert separation[5, 0] == pytest.approx(40., abs=1e-4)

    groups, angle, state = read(by_run["tilt"], root("tilt"), "normal_deviation")
    assert groups == [("lower",), ("upper",)]
    np.testing.assert_allclose(angle[[0, 1, 5]], 0., atol=1e-3)  # planar: a measured zero
    np.testing.assert_allclose(angle[2], expected_normals(), atol=1e-3)
    assert angle[2].min() > 5
    np.testing.assert_equal(state, np.repeat(np.array(supported)[:, None], 2, 1))
    _, fitted, _ = read(by_run["tilt"], root("tilt"), "fitted_anchor_count")
    np.testing.assert_equal(fitted[[0, 1, 2]], 36)
    # Eight lattice neighbors within 15 Å cannot meet twenty: insufficient support, not 0°.
    _, _, state = read(by_run["tilt_sparse"], root("tilt_sparse"), "normal_deviation")
    np.testing.assert_equal(state[[0, 1, 2, 5]], INVALID)

    groups, total, state = read(by_run["order"], root("order"), "molecule_order_sum")
    assert groups == [("CHOL", "lower"), ("CHOL", "upper"), ("DPPC", "lower"), ("DPPC", "upper"),
                      ("POPC", "lower"), ("POPC", "upper")]
    _, molecules, _ = read(by_run["order"], root("order"), "ordered_molecule_count")
    _, sites, _ = read(by_run["order"], root("order"), "ordered_site_count")
    # A declared absent species is absent on every valid frame; the invalid frame is missing.
    np.testing.assert_equal(state[:, :2], [[ABSENT] * 2] * 3 + [[MISSING] * 2] + [[ABSENT] * 2] * 2)
    for frame in (0, 1, 2):
        np.testing.assert_equal(molecules[frame, 2:], 18)
        np.testing.assert_equal(sites[frame, 2:], [36, 36, 54, 54])
        np.testing.assert_allclose(total[frame, 2:] / molecules[frame, 2:],
                                   [-.25, -.25, -1 / 6, -1 / 6], atol=1e-5)
    # Dynamic leaflets follow the flip-flop; the fixed cohort keeps the frame-0 assignment.
    np.testing.assert_equal(molecules[5, 2:], [17, 19, 18, 18])
    _, fixed, fixed_state = read(by_run["order_fixed"], root("order_fixed"), "ordered_molecule_count")
    np.testing.assert_equal(fixed[5, 2:], [18, 18, 18, 18])
    np.testing.assert_equal(fixed_state[[3, 4], 2:], MISSING)

    groups, distance, state = read(by_run["depth_upper"], root("depth_upper"), "signed_surface_distance")
    assert groups == [("A:ALA:1", "upper"), ("A:ALA:2", "upper"), ("A:ALA:3", "upper")]
    for frame in (0, 1, 2, 5):
        np.testing.assert_allclose(distance[frame], [5., -20., -46.], atol=1e-4)
    _, distance, _ = read(by_run["depth_lower"], root("depth_lower"), "signed_surface_distance")
    np.testing.assert_allclose(distance[0], [-45., -20., 6.], atol=1e-4)  # outward from the lower surface
    groups, distance, state = read(by_run["depth_mid"], root("depth_mid"), "signed_surface_distance")
    assert groups == [("midplane",)]
    np.testing.assert_allclose(distance[[0, 1, 2], 0], 12.5, atol=1e-4)
    np.testing.assert_equal(state[:, 0], supported)
    _, anchors, _ = read(by_run["depth_mid"], root("depth_mid"), "surface_anchor_count")
    assert anchors[0, 0] == 72

    bindings = {key.run_id: binding for key, binding in planned.bindings.items()}
    assert bindings["order"].eligible_population == (("CHOL=", 0), ("DPPC=C1,C2", 36), ("POPC=C1,C2,C3", 36))
    assert bindings["thick_popc"].eligible_population == (("POPC", 36),)
    # The fixed cohort is part of the order run's bound identity; the dynamic run's is not.
    other = cohort()
    other["lower"], other["upper"] = other["lower"][1:], np.sort(np.r_[other["upper"], other["lower"][:1]])
    moved = plan(requests(), tmp_path / "other", leaflet_cohort=other)
    moved = {key.run_id: binding for key, binding in moved.bindings.items()}
    assert moved["order_fixed"].bound_scientific_id != bindings["order_fixed"].bound_scientific_id
    assert moved["order"] == bindings["order"]


def _streams(manifest):
    return {(stream.role, stream.group): stream.sha256 for stream in manifest.streams}


def test_combined_runs_equal_standalone_runs_and_leave_apl_unchanged(tmp_path):
    every = requests()
    _, combined = run(every, tmp_path / "combined")
    for request in every:
        _, alone = run((request,), tmp_path / request.key.run_id)
        assert _streams(alone[request.key]) == _streams(combined[request.key])
        if request.key.estimator_id == "area_per_lipid":
            # APL published alone and beside every membrane run is the same generation.
            assert (alone[request.key].scientific_id, alone[request.key].physical_id) == (
                combined[request.key].scientific_id, combined[request.key].physical_id)


def test_interrupted_stream_resumes_and_replays_only_missing_runs(tmp_path, monkeypatch):
    every = requests()
    first = tuple(r for r in every if r.key.run_id not in {"depth_mid", "order_fixed"})
    save = streaming.atomic_json

    def break_second_commit(path, data):
        if data["next_part"] == 2:
            raise RuntimeError("interrupted producer commit")
        save(path, data)

    with monkeypatch.context() as patch:
        patch.setattr(streaming, "atomic_json", break_second_commit)
        with pytest.raises(RuntimeError, match="interrupted producer"):
            run(first, tmp_path / "resumed")
    _, resumed = run(first, tmp_path / "resumed")
    _, clean = run(first, tmp_path / "clean")
    assert {k: _streams(m) for k, m in resumed.items()} == {k: _streams(m) for k, m in clean.items()}
    receipts = {key: load_evidence_manifest(evidence_root(tmp_path / "resumed", key)) for key in resumed}
    # Adding runs replays only those; published evidence is never rewritten.
    planned, added = run(every, tmp_path / "resumed")
    assert {key.run_id for key in added} == {"depth_mid", "order_fixed"}
    assert planned.ready == frozenset(resumed)
    for key, manifest in receipts.items():
        assert load_evidence_manifest(evidence_root(tmp_path / "resumed", key)) == manifest
    _, alone = run([r for r in every if r.key.run_id in {"depth_mid", "order_fixed"}], tmp_path / "alone")
    assert {k: _streams(m) for k, m in added.items()} == {k: _streams(m) for k, m in alone.items()}


def test_unsupported_membrane_configurations_are_refused_before_streaming(tmp_path):
    with pytest.raises(ValueError, match="needs leaflets .*dynamic, fixed"):
        requests("analyses: {membrane: {lipid_order: {o: {carbons: 'name C1'}}}}")
    with pytest.raises(ValueError, match="no outward side"):
        requests("analyses: {membrane: {signed_surface_distance: {d: {anchors: 'name P', "
                 "target: 'name CA', surface: midplane, sign: outward}}}}")
    with pytest.raises(ValueError, match="min_neighbors must be an integer ≥ 3"):
        requests("analyses: {membrane: {bilayer_normal: {t: {anchors: 'name P', min_neighbors: 2}}}}")
    with pytest.raises(ValueError, match="does not use"):
        requests("analyses: {membrane: {thickness: {t: {anchors: 'name P', radius_A: 3}}}}")

    def refused(config, match, **options):
        with pytest.raises(ValueError, match=match):
            build_observers(plan(requests(config), tmp_path, **options))

    def head(estimator):
        return f"analyses: {{membrane: {{{estimator}: {{r: "
    refused(head("thickness") + "{anchors: 'name C1'}}}}", "bound one-per-lipid markers")
    refused(head("thickness") + "{anchors: 'name P'}}}}", "bound one-per-lipid markers",
            species_anchors=None, leaflet_cohort=None)
    refused(head("lipid_order") + "{carbons: 'name C1 P', leaflets: dynamic}}}}", "carbon atoms")
    refused(head("lipid_order") + "{carbons: 'name CA', leaflets: dynamic}}}}", "bound bonded lipids")
    # A run whose frame cannot fit the process allowance is refused.
    with pytest.raises(MemoryLimitError, match="construction needs .* Run with more memory"):
        build_observers(plan(requests(head("thickness") + "{anchors: 'name P'}}}}"), tmp_path),
                        Allowance(6_144))
    with pytest.raises(ValueError, match="needs the replica's fixed leaflet_cohort"):
        plan(requests(head("lipid_order") + "{carbons: 'name C1', leaflets: fixed}}}}"), tmp_path,
             leaflet_cohort=None)
    bad = cohort()
    bad["upper"] = bad["upper"][1:]
    with pytest.raises(ValueError, match="partition every bound marker"):
        plan(requests(), tmp_path, leaflet_cohort=bad)
    # A carbon site without a bonded hydrogen is not a C–H site.
    bare = UNIVERSE.copy()
    bare.delete_bonds([b for b in bare.bonds if {a.name for a in b.atoms} == {"C1", "H1A"}
                       or {a.name for a in b.atoms} == {"C1", "H1B"}])
    with pytest.raises(ValueError, match="without a bonded hydrogen: DPPC:C1, POPC:C1"):
        build_observers(plan_replica(requests(head("lipid_order") + "{carbons: 'name C1', "
                                              "leaflets: dynamic}}}}"), bare, tmp_path, replica=REPLICA,
                                     trajectory_id="bare", species_anchors=SPECIES))


def test_frame_scratch_stays_within_the_preflight_bound():
    import tracemalloc

    xyz, dimensions = frames()
    planned = plan(requests(), "/nonexistent-membrane-root")
    allowance = Allowance(192 << 20)
    observer, = [o for o in build_observers(planned, allowance) if isinstance(o, membrane.MembraneGeometry)]
    box = mda.lib.mdamath.triclinic_vectors(dimensions[2]).astype(float)
    view = FrameView(0, 0, 0., xyz[2], box, "source", True)
    observer.update(view)  # warm caches outside the measurement
    for run_ in observer.runs:
        run_.retained()
    declared = allowance.batch
    tracemalloc.start()
    observer.update(view)
    _, peak = tracemalloc.get_traced_memory()
    tracemalloc.stop()
    # Every run's frame is one batch; their sequential peak is far below one batch.
    assert peak < declared
    tilt = next(r for r in observer.runs if r.key.run_id == "tilt")
    assert tilt.block() >= 36
    tiny = plan([r for r in requests() if r.key.run_id == "tilt"], "/nonexistent-membrane-root")
    small = Allowance(480_000)
    tilt, = build_observers(tiny, small)[0].runs
    assert 1 <= tilt.block() < 36  # blocked pair formation under a small allowance
    tracemalloc.start()
    build_observers(tiny, Allowance(480_000))[0].update(view)
    _, peak = tracemalloc.get_traced_memory()
    tracemalloc.stop()
    assert peak < small.batch


# ---------------------------------------------------------------------------
# Independent-review corrections (#391)


def _reference_signed(heights, surface, spacing, tolerance=1e-6):
    """Brute force over explicit periodic images: the nearest offset, NaN when two images tie."""
    out = []
    for height in heights:
        images = sorted((height - surface + k * spacing for k in range(-4, 5)), key=abs)
        tie = abs(abs(images[0]) - abs(images[1])) <= 2 * tolerance * spacing
        out.append(np.nan if tie else images[0])
    return np.array(out)


def test_signed_distance_refuses_half_period_images_and_is_periodic():
    spacing, half = 100., 50.
    # The review's case: 50, 150 and −50 Å are one periodic position half a period from the surface.
    assert np.isnan(signed_normal_distance([50., 150., -50., 250.], 0., spacing)).all()
    # Either side of the boundary keeps an unambiguous sign, equal for every periodic equivalent.
    for offset, expected in ((-.01, 49.99), (.01, -49.99), (-2e-4, 49.9998), (2e-4, -49.9998)):
        heights = half + offset + spacing * np.arange(-2, 3)
        np.testing.assert_allclose(signed_normal_distance(heights, 0., spacing), expected, atol=1e-9)
    # Within the float32-resolution tolerance the image is still ambiguous.
    assert np.isnan(signed_normal_distance([half + 5e-5, half - 5e-5], 0., spacing)).all()
    rng = np.random.default_rng(353)
    surface = 13.7
    heights = np.r_[rng.uniform(-300, 300, 200), surface + half + spacing * np.arange(-3, 3)]
    np.testing.assert_allclose(signed_normal_distance(heights, surface, spacing),
                               _reference_signed(heights, surface, spacing), atol=1e-9)
    # Unambiguous distances and the outward convention are unchanged.
    np.testing.assert_allclose(signed_normal_distance([75., -20., 175.], 70., spacing), [5., -90. + 100., 5.])


DEPTH = """
analyses:
  membrane:
    defaults: {anchors: 'name P'}
    signed_surface_distance:
      depth_all: {target: 'resname ALA', surface: upper, sign: outward}
      depth_r1: {target: 'resname ALA and resid 1', surface: upper, sign: outward}
      depth_r2: {target: 'resname ALA and resid 2', surface: upper, sign: outward}
      depth_r3: {target: 'resname ALA and resid 3', surface: upper, sign: outward}
"""


def mixed_targets():
    """Residue 1 valid; residue 2 broken (its CA–CB bond exceeds half the cell width) or valid; residue 3 half a period
    from the upper surface (z = 20 Å, surface 70 Å, spacing 100 Å), translated, or either side of it."""
    anchors, upper = lattice()
    out = []
    for z3, broken in ((20., True), (21., False), (20., True), (19.99, False), (20.01, False)):
        xyz = coordinates(anchors, upper, np.array([(20., 20., 75.), (30., 30., 60.), (40., 10., z3)]))
        if broken:
            xyz[-3] = xyz[-4] + (25., 25., 0.)  # 35.4 Å: beyond half the 60 Å width in every image
        out.append(xyz)
    out[2] = (out[2] + (13.7, -21.2, 61.3)) % np.array(BOX[:3])  # a periodic translation of frame 0
    return np.stack(out).astype(np.float32), np.tile(BOX, (5, 1))


def stream(requested, root, xyz, dimensions, chunk_frames=2, allowance=None, **options):
    planned = plan(requested, root, **options)

    def opened():
        return UNIVERSE.copy().load_new(xyz, format=MemoryReader, dimensions=dimensions, dt=5.)

    return planned, streaming.run_replica(planned, build_observers(planned, allowance), opened, root,
                                          chunk_frames=chunk_frames, encoding="npy", allowance=allowance)


def test_each_target_is_supported_independently_and_matches_its_standalone_run(tmp_path):
    xyz, dimensions = mixed_targets()
    every = requests(DEPTH)
    _, combined = stream(every, tmp_path / "combined", xyz, dimensions)
    by_run = {key.run_id: manifest for key, manifest in combined.items()}
    root = lambda run_id, base=tmp_path / "combined": evidence_root(base, by_run[run_id].binding.key)
    groups, distance, state = read(by_run["depth_all"], root("depth_all"), "signed_surface_distance")
    assert groups == [("A:ALA:1", "upper"), ("A:ALA:2", "upper"), ("A:ALA:3", "upper")]
    # Residue 1 is measured in every frame, whatever happens to the others.
    np.testing.assert_equal(state[:, 0], OBSERVED)
    np.testing.assert_allclose(distance[:, 0], 5., atol=1e-4)
    # Residue 2's own reconstruction fails in frames 0 and 2 (the same frame translated) only.
    np.testing.assert_equal(state[:, 1], [MISSING, OBSERVED, MISSING, OBSERVED, OBSERVED])
    np.testing.assert_allclose(distance[[1, 3, 4], 1], -10., atol=1e-4)
    # Residue 3 half a period away has no sign; just either side it does, with opposite signs.
    np.testing.assert_equal(state[:, 2], [MISSING, OBSERVED, MISSING, OBSERVED, OBSERVED])
    np.testing.assert_allclose(distance[[1, 3, 4], 2], [-49., 49.99, -49.99], atol=1e-4)
    _, anchors, _ = read(by_run["depth_all"], root("depth_all"), "surface_anchor_count")
    np.testing.assert_equal(anchors[state == OBSERVED], 36)
    # Every group equals its standalone residue run, run alone and beside the others.
    for number, group in enumerate(groups, start=1):
        request, = [r for r in every if r.key.run_id == f"depth_r{number}"]
        _, alone = stream((request,), tmp_path / f"alone{number}", xyz, dimensions)
        for manifest, base in ((alone[request.key], tmp_path / f"alone{number}"),
                               (by_run[f"depth_r{number}"], tmp_path / "combined")):
            single, value, single_state = read(manifest, evidence_root(base, request.key),
                                               "signed_surface_distance")
            assert single == [group]
            np.testing.assert_equal(single_state[:, 0], state[:, number - 1])
            np.testing.assert_equal(value[:, 0], distance[:, number - 1])


def test_fixed_cohort_is_bound_to_its_axis_and_exact_marker_identities(tmp_path):
    order_fixed = [r for r in requests() if r.key.run_id == "order_fixed"]
    along_x = cohort()
    along_x["axis"] = "x"
    with pytest.raises(ValueError, match="measures along z, but the fixed leaflet_cohort was resolved along x"):
        plan(order_fixed, tmp_path, leaflet_cohort=along_x)
    x_run = requests("analyses: {membrane: {lipid_order: {ox: {carbons: 'name C1', "
                     "leaflets: fixed, axis: x}}}}")
    with pytest.raises(ValueError, match="measures along x, but the fixed leaflet_cohort was resolved along z"):
        plan(x_run, tmp_path)
    for broken in ({"lower": cohort()["lower"].astype(float)},           # integral floats are not identities
                   {"upper": cohort()["upper"] + .5},
                   {"upper": np.ones(36, bool)},
                   {"lower": [False, *cohort()["lower"][1:]]},  # False would become the valid marker 0
                   {"upper": [*cohort()["upper"][:-1], np.bool_(True)]},
                   {"axis": "normal"}):
        with pytest.raises(ValueError, match="integer bound-marker indices|axis \\(x, y or z\\)"):
            plan(order_fixed, tmp_path, leaflet_cohort={**cohort(), **broken})
    with pytest.raises(ValueError, match="maps axis"):
        plan(order_fixed, tmp_path, leaflet_cohort={k: v for k, v in cohort().items() if k != "axis"})
    # Plain integer lists bind the same identity as arrays.
    listed = {"axis": "z", "lower": cohort()["lower"].tolist(), "upper": cohort()["upper"].tolist()}
    assert plan(order_fixed, tmp_path, leaflet_cohort=listed).bindings == plan(order_fixed, tmp_path).bindings
    assert plan(order_fixed, tmp_path).leaflet_cohort[0] == "z"

    # Recovery: the same cohort resumes as ready; another membership never reinterprets saved evidence.
    _, done = run(order_fixed, tmp_path / "saved")
    again = plan(order_fixed, tmp_path / "saved", leaflet_cohort=listed)
    assert again.ready == frozenset(done) and not again.pending
    moved = cohort()
    moved["lower"], moved["upper"] = moved["lower"][1:], np.sort(np.r_[moved["upper"], moved["lower"][:1]])
    receipt = load_evidence_manifest(evidence_root(tmp_path / "saved", order_fixed[0].key))
    with pytest.raises(ValueError, match="Published evidence is invalid .* left unchanged"):
        plan(order_fixed, tmp_path / "saved", leaflet_cohort=moved)
    assert load_evidence_manifest(evidence_root(tmp_path / "saved", order_fixed[0].key)) == receipt


@pytest.mark.parametrize("invalid", [
    lambda markers: markers.astype(float),
    lambda markers: markers + .5,
    lambda markers: np.asarray([2**64 - 1], dtype=np.uint64),
    lambda markers: [False, *markers[1:]],
    lambda markers: [-1, *markers[1:]],
    lambda markers: [100_000, *markers[1:]],
    lambda markers: [markers[1], *markers[1:]],
])
def test_fixed_leaflet_helper_refuses_inexact_or_invalid_marker_indices(invalid):
    xyz, dimensions = frames()
    box = mda.lib.mdamath.triclinic_vectors(dimensions[0])
    with pytest.raises(ValueError, match="marker indices|bound-marker indices"):
        fixed_leaflet_cohort(xyz[0], box, invalid(MARKERS), 2)
    result = fixed_leaflet_cohort(xyz[0], box, MARKERS.tolist(), np.int64(2))
    assert result["axis"] == "z"
    np.testing.assert_array_equal(result["lower"], MARKERS[:36])
    np.testing.assert_array_equal(result["upper"], MARKERS[36:])


def test_order_chemistry_uses_elements_or_an_explicit_bonded_name_fallback(tmp_path):
    head = "analyses: {membrane: {lipid_order: {o: {carbons: '%s', leaflets: dynamic}}}}"
    request = requests(head % "name C1 C2 C3")
    blank = UNIVERSE.copy()
    blank.atoms.elements = np.full(len(blank.atoms), "", dtype=object)
    xyz, dimensions = frames()
    view = FrameView(0, 0, 0., xyz[0], mda.lib.mdamath.triclinic_vectors(dimensions[0]).astype(float), "source",
                     True)
    outputs = []
    for universe in (UNIVERSE, blank):
        planned = plan_replica(request, universe, tmp_path, replica=REPLICA, trajectory_id="chem",
                               species_anchors=SPECIES)
        observer, = build_observers(planned)
        observer.update(view)
        run_, = observer.runs
        outputs.append((run_.carbon.tolist(), run_.hydrogen.tolist(), run_.retained().tolist()))
    assert outputs[0] == outputs[1]  # the name fallback binds exactly the element-verified C–H sites

    def refused(universe, carbons, match):
        with pytest.raises(ValueError, match=match):
            build_observers(plan_replica(requests(head % carbons), universe, tmp_path, replica=REPLICA,
                                         trajectory_id="chem", species_anchors=SPECIES))

    # A phosphorus without element metadata is not a carbon site, nor is an element-verified oxygen.
    refused(blank, "name C1 P", "must be carbon atoms")
    oxygen = UNIVERSE.copy()
    elements = oxygen.atoms.elements.copy()
    elements[oxygen.select_atoms("name C3").indices] = "O"
    oxygen.atoms.elements = elements
    refused(oxygen, "name C1 C3", "must be carbon atoms")
    # A hydrogen bonded to two atoms is not a C–H hydrogen.
    bridged = UNIVERSE.copy()
    first = bridged.select_atoms("resid 1 and name H1A")[0]
    bridged.add_bonds([(first.index, bridged.select_atoms("resid 1 and name P")[0].index)])
    refused(bridged, "name C1", "exactly one topology bond")


BUDGETS = {"thick": 60_000, "tilt": 120_000, "order": 400_000, "depth_upper": 100_000}


@pytest.mark.parametrize("run_id", BUDGETS)
def test_retained_frames_and_their_flush_stay_within_their_frame_bytes(run_id):
    import tracemalloc

    from mdscope.contracts.outputs import FrameGrid

    request, = [r for r in requests() if r.key.run_id == run_id]
    allowance = Allowance(4 * BUDGETS[run_id])
    observer, = build_observers(plan((request,), "/nonexistent-membrane-root"), allowance)
    run_, = observer.runs
    xyz, dimensions = frames()
    view = FrameView(0, 0, 0., xyz[2], mda.lib.mdamath.triclinic_vectors(dimensions[2]).astype(float),
                     "source", True)
    # The frames the stream retains between flushes under this allowance.
    n = flush_frames(allowance, observer.frame_bytes, 10 ** 6)
    assert n >= 64
    n -= n % membrane.FRAME_BLOCK  # whole row blocks, so the rows are exactly the retained frames
    grid = FrameGrid(REPLICA, np.arange(n), np.arange(n), np.arange(n) * 5., np.ones(n, bool), "membrane-fixture",
                     "source", "trajectory")
    one = FrameGrid(REPLICA, np.arange(1), np.arange(1), np.zeros(1), np.ones(1, bool), "membrane-fixture",
                    "source", "trajectory")
    for _ in range(2):  # warm every code path, flush included, then measure one full retained span
        observer.update(view)
        observer.flush(one)
    tracemalloc.start()
    for _ in range(n):
        observer.update(view)
    # Compact: the retained frames are exactly their cells, with no per-frame objects.
    rows = sum(block.nbytes for block in run_.blocks)
    assert rows == n * 8 * (len(run_.roles) + 1) * len(run_.groups)
    # Each update's own scratch is a batch; allocator caches it leaves are the interpreter's, so
    # the flush is measured from the memory live before it.
    before, _ = tracemalloc.get_traced_memory()
    tracemalloc.reset_peak()
    batches = observer.flush(grid)
    _, peak = tracemalloc.get_traced_memory()
    tracemalloc.stop()
    # Rows, joined rows and every role payload, held together, fit what the frames are charged.
    assert rows + (peak - before) <= n * run_.frame_bytes + membrane.FLUSH_OVERHEAD
    assert rows + (peak - before) <= allowance.retained
    assert all(len(batch.grid.ordinals) == n for batch in batches)


def test_many_frame_scalar_stream_is_flushed_within_its_chunk_or_refused_before_streaming(tmp_path, monkeypatch):
    xyz, dimensions = frames()
    n = 600
    many = np.repeat(xyz[:1], n, axis=0)
    thick, = [r for r in requests() if r.key.run_id == "thick"]
    staged = []
    stage = streaming._stage
    monkeypatch.setattr(streaming, "_stage", lambda *args: staged.append(args[2]) or stage(*args))
    probe = Allowance(50_000)
    flush = flush_frames(probe, build_observers(plan((thick,), tmp_path), probe)[0].frame_bytes, n)
    assert 1 < flush < n
    _, done = stream((thick,), tmp_path / "bounded", many, np.tile(BOX, (n, 1)), chunk_frames=n,
                     allowance=Allowance(50_000))
    # The rows are flushed within the one chunk as often as the allowance requires.
    assert len(staged) == -(-n // flush) - 1
    _, separation, state = read(done[thick.key], evidence_root(tmp_path / "bounded", thick.key), "separation")
    assert separation.shape == (n, 1) and (state == OBSERVED).all()
    np.testing.assert_allclose(separation, 40., atol=1e-4)
    # An allowance that cannot hold the run is refused before any frame is read or anything published.
    with pytest.raises(MemoryLimitError, match="Run with more memory"):
        stream((thick,), tmp_path / "small", many, np.tile(BOX, (n, 1)), chunk_frames=n,
               allowance=Allowance(6_250))
    assert not evidence_root(tmp_path / "small", thick.key).exists()


def test_order_and_target_setup_stay_within_their_selection(tmp_path, monkeypatch):
    import tracemalloc

    n = 40_000  # bonded solvent beside the membrane: three atoms and two bonds per molecule
    water = mda.Universe.empty(3 * n, n_residues=n, atom_resindex=np.repeat(np.arange(n), 3), trajectory=True)
    for attribute, values in (("names", ["OW", "HW1", "HW2"] * n), ("elements", ["O", "H", "H"] * n),
                              ("resnames", ["SOL"] * n), ("resids", np.arange(n) + 1), ("chainIDs", ["W"] * (3 * n)),
                              ("bonds", [(3 * i, 3 * i + k) for i in range(n) for k in (1, 2)])):
        water.add_TopologyAttr(attribute, values)
    solvated = mda.Merge(UNIVERSE.atoms, water.atoms)
    peaks = {}
    for name, universe in (("bilayer", UNIVERSE), ("solvated", solvated)):
        for run_id in ("order", "depth_upper"):
            request, = [r for r in requests() if r.key.run_id == run_id]
            batch = 300_000 if run_id == "order" else 24 << 20
            planned = plan_replica((request,), universe, tmp_path, replica=REPLICA, trajectory_id=name,
                                   species_anchors=SPECIES)
            entries = [(request, planned.bindings[request.key], planned.bound[request.key])]
            membrane.MembraneGeometry(entries, planned.table, Allowance(4 * batch))
            tracemalloc.start()
            observer = membrane.MembraneGeometry(entries, planned.table, Allowance(4 * batch))
            _, peaks[name, run_id] = tracemalloc.get_traced_memory()
            tracemalloc.stop()
            run_, = observer.runs
            assert peaks[name, run_id] <= batch
            if name == "solvated" and run_id == "depth_upper":
                with monkeypatch.context() as patch:
                    def forbidden(*args, **kwargs):
                        pytest.fail("an oversized surface-distance run must refuse before allocating its graph")

                    patch.setattr(membrane, "coo_matrix", forbidden)
                    with pytest.raises(MemoryLimitError,
                                       match="topology graph construction needs .* Run with more memory"):
                        membrane.MembraneGeometry(entries, planned.table, Allowance(300_000))
            if run_id == "depth_upper":
                # Images and every frame's gather hold only the targets' own bonded fragments.
                assert len(run_.fragment_atoms) == 6
    # Order binds C–H vectors from blocked bond scans: its scratch does not follow the 120,000 solvent atoms.
    assert peaks["solvated", "order"] < 64 * membrane.BOND_BLOCK
    # The target fragments come from one labeling of the topology at construction, not one per target.
    assert peaks["solvated", "depth_upper"] < 64 * len(solvated.atoms)


def test_oversized_bonded_partner_array_refuses_before_allocation(tmp_path, monkeypatch):
    request, = [r for r in requests() if r.key.run_id == "order"]
    planned = plan((request,), tmp_path)
    bound = planned.bound[request.key]
    carbons = bound.selections[0].atom_indices
    # The number of incident bonds can greatly exceed the number of selected
    # atoms. Use distinct ordered atom pairs with exactly one selected end.
    others = np.setdiff1d(planned.table.atom_index, carbons)
    bonds = np.array(list(itertools.islice(itertools.product(carbons, others), 50_000)))
    bonds.sort(axis=1)
    with monkeypatch.context() as patch:
        empty = np.empty

        def guarded_empty(shape, *args, **kwargs):
            if isinstance(shape, tuple) and shape == (len(bonds), 2):
                pytest.fail("an oversized matched-bond array must be refused before allocation")
            return empty(shape, *args, **kwargs)

        patch.setattr(membrane.np, "empty", guarded_empty)
        table = replace(planned.table, bonds=bonds)
        with pytest.raises(MemoryLimitError, match="bond scan construction needs .* Run with more memory"):
            membrane.MembraneGeometry([(request, planned.bindings[request.key], bound)], table, Allowance(300_000))


def test_construction_refusal_preserves_ready_sibling_and_allows_missing_only_retry(tmp_path):
    thick, depth = (next(r for r in requests() if r.key.run_id == key) for key in ("thick", "depth_upper"))
    _, published = run((thick,), tmp_path)
    saved = evidence_root(tmp_path, thick.key) / "manifest.json"
    bytes_before = saved.read_bytes()
    planned = plan((thick, depth), tmp_path)
    assert planned.ready == frozenset(published) and planned.pending == {depth.key}
    with pytest.raises(MemoryLimitError, match="topology graph construction needs .* Run with more memory"):
        build_observers(planned, Allowance(63_000))
    assert saved.read_bytes() == bytes_before
    assert not evidence_root(tmp_path, depth.key).exists()

    replanned, replayed = run((thick, depth), tmp_path)
    assert replanned.ready == frozenset(published) and replayed.keys() == {depth.key}
    assert saved.read_bytes() == bytes_before
