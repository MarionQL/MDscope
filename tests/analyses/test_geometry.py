"""Independent periodic geometry references extracted from bc10d53."""

from itertools import product
from math import sqrt

import MDAnalysis as mda
from MDAnalysis.coordinates.memory import MemoryReader
import numpy as np
import pytest

from mdscope.analyses.geometry import dihedral, nearest_distance, projected_displacement, signed_crossing
from mdscope.config.runs import measurement_requests
from mdscope.contracts.outputs import ObservationState, PhysicalWindow
from mdscope.contracts.statistics import InferencePolicy, ReplicaSource
from mdscope.core.evidence_io import iter_evidence
from mdscope.core.molecules import residue_number
from mdscope.core.periodic import RECONSTRUCTION, PeriodicCell, SelectionImage
from mdscope.pipeline import streaming
from mdscope.pipeline.observers import build_observers, evidence_root, plan_replica
from mdscope.statistics.circular import circular_mean, circular_offsets
from mdscope.statistics.dispatch import infer_configured
from tests.system_definitions import census_definition
from mdscope.statistics.scalar import infer_scalar, ordered_contrast
from analysis_runs import nested


def test_exact_periodic_geometry_and_degeneracy():
    cell = PeriodicCell(np.eye(3) * 10)
    partners = np.array([[4.2, 5, 5], [.2, 5, 5]])
    assert nearest_distance(cell, [[9.7, 5, 5], [8, 9, 5]], partners, scratch_bytes=256) == pytest.approx(.5)
    assert nearest_distance(cell, [[.2, 0, 5]], partners, scratch_bytes=256) == pytest.approx(5.)
    assert nearest_distance(cell, [], partners, scratch_bytes=256) is None
    assert nearest_distance(cell, [[.2, 0, 5]], [], scratch_bytes=256) is None
    delta = cell.minimum_image([-8, 3, 4])
    assert np.linalg.norm(delta) == pytest.approx(sqrt(29))
    # Indexed sites gather coordinates one tile at a time from the frame, with the same minimum.
    frame = np.vstack([[[9.7, 5, 5], [8, 9, 5]], partners])
    assert nearest_distance(cell, [0, 1], [2, 3], scratch_bytes=256, positions=frame) == pytest.approx(.5)
    assert projected_displacement(delta, np.array([0, 0, 1.])) == pytest.approx(4)
    assert projected_displacement(delta, np.array([0, 0, -1.])) == pytest.approx(-4)
    assert projected_displacement(delta, np.array([0, 0, 1.]), planar=True) == pytest.approx(sqrt(13))
    u, v = np.eye(3)[:2]
    for dz, expected in ((4, 90), (-4, -90), (0, None)):
        assert signed_crossing(u, v, np.array([0., 0., dz])) == expected
    assert signed_crossing(u, u, v) is None
    assert dihedral(cell, [[1, 0, 0], [0, 0, 0], [0, 1, 0], [0, 1, -1]]) == pytest.approx(90)
    assert dihedral(cell, [[1, 0, 0], [0, 0, 0], [0, 0, 0], [0, 1, -1]]) is None


def test_skew_minimum_image_against_exhaustive_images():
    box = np.array([[10, 0, 0], [9, 3, 0], [8, 2, 4.]])
    cell = PeriodicCell(box)
    shifts = np.array(list(product(range(-4, 5), repeat=3))) @ box
    vectors = np.array([[.5, .49, -.48], [-.46, .4, .45], [.3, .25, .45]]) @ box
    expected = np.array([min(np.linalg.norm(vector - shifts, axis=1)) for vector in vectors])
    actual = np.linalg.norm(cell.minimum_image(vectors), axis=1)
    assert np.any(expected < np.linalg.norm(vectors, axis=1) - 1e-6)
    np.testing.assert_allclose(actual, expected)
    np.testing.assert_allclose(cell.minimum_image(vectors + np.array([5, -4, 6]) @ box),
                               cell.minimum_image(vectors), atol=1e-12)


def test_skew_minimum_image_fast_path_and_wrap_match_exhaustive_images():
    """Rounded images shorter than half the width are kept unsearched; longer ones are searched exactly."""
    rng = np.random.default_rng(11)
    for box in (np.array([[10, 0, 0], [9, 3, 0], [8, 2, 4.]]), np.array([[20, 0, 0], [10, 17.3, 0], [-6, 4, 19.]]),
                np.array([[30, 0, 0], [-14, 26, 0], [3, -12, 22.]])):
        cell = PeriodicCell(box)
        shifts = np.array(list(product(range(-5, 6), repeat=3))) @ box
        vectors = rng.uniform(-3, 3, (4000, 3)) @ box
        found = cell.minimum_image(vectors)
        exhaustive = vectors - (vectors @ np.linalg.inv(box)).round() @ box
        exhaustive = exhaustive[:, None] - shifts[None]
        nearest = np.sqrt(np.einsum("ijk,ijk->ij", exhaustive, exhaustive).min(axis=1))
        np.testing.assert_allclose(np.linalg.norm(found, axis=1), nearest, rtol=1e-12, atol=1e-12)
        # Every result differs from its vector by a whole lattice translation.
        lattice = (vectors - found) @ np.linalg.inv(box)
        np.testing.assert_allclose(lattice, lattice.round(), atol=1e-9)
        # Wrapping is a lattice translation into the primary cell, the same for every image of a point.
        points = rng.uniform(0, 1, (50, 3)) @ box
        images = points + rng.integers(-4000, 4001, (50, 3)) @ box
        wrapped = cell.wrap(images)
        fractions = wrapped @ np.linalg.inv(box)
        assert np.all(fractions > -1e-9) and np.all(fractions < 1 + 1e-9)
        np.testing.assert_allclose(cell.minimum_image(wrapped - points), 0, atol=1e-7)


def test_circular_scalar_canonical_draws_and_reversal():
    assert circular_mean(np.array([179., -179.])) == -180
    assert np.isnan(circular_mean(np.array([0., 180.])))
    request, = measurement_requests({"analyses": {"geometry": {"dihedral_angle": {"turn": {
        "sites": [f"index {i}" for i in range(4)],
    }}}}})
    systems = ("left", "right")
    times = np.arange(48, dtype=float)
    series = [((system, str(replica)), times, np.full(len(times), constant), np.zeros(len(times), np.uint8),
               f"grid-{system}-{replica}", f"receipt-{system}-{replica}")
              for system, angle in zip(systems, [179., -179.])
              for replica, constant in enumerate([angle - .25, angle + .25])]
    policy = InferencePolicy(draws=64, block_frames=2)
    rows = list(infer_scalar(request.key, ("turn",), "°", PhysicalWindow(0, 47), series,
                             policy, "seam-oracle", (systems,), circular=True))
    contrast = rows[-1]
    assert contrast.value == pytest.approx(2)
    assert contrast.circular_period == 360
    assert contrast.confidence_interval == pytest.approx((-.5, .5))
    reverse = ordered_contrast(contrast, reference=systems[1], target=systems[0])
    assert reverse.value == pytest.approx(-2)
    low, high = contrast.confidence_interval
    assert reverse.confidence_interval == (-high, -low)


def _series(systems, replica_values, times=np.arange(48, dtype=float)):
    return [((system, str(replica)), times, np.asarray(values(times), dtype=float), np.zeros(len(times), np.uint8),
             f"grid-{system}-{replica}", f"receipt-{system}-{replica}")
            for system, replicas in zip(systems, replica_values) for replica, values in enumerate(replicas)]


def _circular_rows(series, systems, contrasts=()):
    request, = measurement_requests({"analyses": {"geometry": {"dihedral_angle": {"turn": {
        "sites": [f"index {i}" for i in range(4)],
    }}}}})
    return list(infer_scalar(request.key, ("turn",), "°", PhysicalWindow(0, 47), series,
                             InferencePolicy(draws=64, block_frames=2), "circular-oracle", contrasts, circular=True))


def test_circular_wrapped_arc_ambiguous_resultant_and_exact_reversal():
    # Offsets are lifted around the point estimate, never around zero.
    np.testing.assert_allclose(circular_offsets(-180., np.array([179., -179., 178.5])), [-1, 1, -1.5])
    assert circular_offsets(0., np.array([-90., 90.])) is None
    assert circular_offsets(0., np.array([-100., 100.])) is None
    assert circular_offsets(0., np.array([1., np.nan])) is None
    assert circular_offsets(0., np.array([180.])) is None
    # A single system whose frames alternate across the branch cut keeps a short arc at -180.
    systems = ("left", "right")
    alternating = [lambda t, a=a: np.where(t % 2, a, -a) for a in (179.5, 178.5)]
    row = _circular_rows(_series(systems[:1], [alternating]), systems[:1])[-1]
    assert row.value == pytest.approx(-180)
    low, high = row.confidence_interval
    assert -1.5 <= low <= 0 <= high <= 1.5 and row.uncertainty_status == "supported"
    # Opposite replica directions have no resultant: no point estimate and no arc.
    opposite = [lambda t: np.zeros_like(t), lambda t: np.full_like(t, 180.)]
    row = _circular_rows(_series(systems[:1], [opposite]), systems[:1])[-1]
    assert row.value is None and row.confidence_interval is None
    assert row.observation_status == ObservationState.MISSING_OBSERVATION
    assert row.uncertainty_status == "unsupported"
    # A half-period contrast is its own reversal; bounds negate and swap exactly.
    half = [[lambda t, v=v: np.full_like(t, v) for v in (base - .25, base + .25)] for base in (-90., 90.)]
    contrast = _circular_rows(_series(systems, half), systems, contrasts=(systems,))[-1]
    assert contrast.value == -180 and contrast.circular_period == 360
    reverse = ordered_contrast(contrast, reference=systems[1], target=systems[0])
    low, high = contrast.confidence_interval
    assert reverse.value == -180 and reverse.confidence_interval == (-high, -low)
    again = ordered_contrast(reverse, reference=systems[0], target=systems[1])
    assert (again.value, again.confidence_interval) == (contrast.value, contrast.confidence_interval)


def test_bonded_reconstruction_policy_on_skew_lattice():
    box = np.array([[10, 0, 0], [3, 9, 0], [2, 1, 8.]])
    cell = PeriodicCell(box)
    chain = np.c_[np.arange(9.), np.zeros(9), np.full(9, 4.)] @ np.array([[.9, .3, .1], [0, 1, 0], [0, 0, 1]])
    loose = np.array([[4., 3., 6.]])
    true = np.r_[chain, loose]
    rng = np.random.default_rng(7)
    wrapped = true + rng.integers(-2, 3, size=(len(true), 3)) @ box
    bonds = [(i, i + 1) for i in range(8)]
    image = SelectionImage(bonds, [0, 4, 8, 9], len(true))
    placed = image.place(cell, wrapped)
    # The first site anchors the image; the rest follow bonds and the certified assembly.
    np.testing.assert_allclose(placed - placed[0], true[[0, 4, 8, 9]] - true[0], atol=1e-9)
    # Only the tree paths joining selected sites are traversed.
    assert sorted(image.nodes.tolist()) == list(range(10))
    assert SelectionImage(bonds, [2, 3], len(true)).nodes.tolist() == [2, 3]
    # A bond or an assembly offset at half the narrowest width has no unique image.
    stretched = true.copy()
    stretched[1] = stretched[0] + [cell.width / 2 * 1.001, 0, 0]
    assert SelectionImage(bonds, [0, 1], len(true)).place(cell, stretched) is None
    far = np.r_[true[:1], true[:1] + [0, 0, cell.width / 2 * 1.001]]
    assert SelectionImage([], [0, 1], 2).place(cell, far) is None
    assert SelectionImage([], [0, 1], 2).place(cell, far * [1, 1, .995]) is not None


def _ring(n, radius, center):
    angles = 2 * np.pi * np.arange(n) / n
    return center + radius * np.c_[np.cos(angles), np.sin(angles), np.zeros(n)]


def test_cyclic_bonded_reconstruction_closes_every_relevant_ring():
    box = np.array([[11, 0, 0], [2, 10, 0], [1, 3, 9.]])
    cell = PeriodicCell(box)
    rng = np.random.default_rng(11)
    # Fused rings A (0-5) and B (5, 4, 6-9) with a tail 10-11 and a remote ring C (12-16) on the tail.
    a = _ring(6, 1.4, np.array([5., 5., 5.]))
    b = np.r_[a[[5, 4]] * 0, _ring(6, 1.4, a[4] + a[5] - np.array([5., 5., 5.]))[[2, 3, 4, 5]]]
    true = np.r_[a, b[2:], [[8.5, 5., 5.], [9.9, 5., 5.]], _ring(5, 1.2, np.array([9.9, 6.3, 5.]))]
    bonds = ([(i, (i + 1) % 6) for i in range(6)] + [(4, 6), (6, 7), (7, 8), (8, 9), (9, 5)]
             + [(0, 10), (10, 11)] + [(12 + i, 12 + (i + 1) % 5) for i in range(5)] + [(11, 12)])
    wrapped = true + rng.integers(-2, 3, size=(len(true), 3)) @ box
    # Sites across ring A: the tree path is one side; the other side closes the ring.
    image = SelectionImage(bonds, [0, 3], len(true))
    placed = image.place(cell, wrapped)
    np.testing.assert_allclose(placed - placed[0], true[[0, 3]] - true[0], atol=1e-9)
    # Ring B shares a bond with ring A, so the fixed point traverses it too; ring C shares none.
    assert sorted(image.nodes.tolist()) == list(range(10))
    assert len(image.closures) == 2
    # Ring C joins the traversal only when a selected path uses one of its bonds.
    assert set(SelectionImage(bonds, [11, 14], len(true)).nodes.tolist()) == {11, 12, 13, 14, 15, 16}


def test_ring_spanning_a_periodic_image_is_unsupported():
    cell = PeriodicCell(np.diag([12., 12., 12.]))
    # A bonded loop whose every bond is short but which winds once around x:
    # its tree path and its closing bond disagree by one lattice vector.
    n = 8
    loop = np.c_[np.arange(n) * 12. / n, np.zeros(n), np.zeros(n)]
    bonds = [(i, (i + 1) % n) for i in range(n)]
    assert SelectionImage(bonds, [0, 3], n).place(cell, loop) is None
    # The same open chain (no closing bond) is a valid unwrapped image.
    open_chain = SelectionImage(bonds[:-1], [0, 3], n).place(cell, loop)
    np.testing.assert_allclose(open_chain[1] - open_chain[0], [4.5, 0, 0])
    # A winding ring that the selected paths never use does not affect the selection.
    tail = np.r_[loop, [[0., 3., 0.], [0., 4.4, 0.]]]
    side = SelectionImage(bonds + [(0, n), (n, n + 1)], [n, n + 1], n + 2)
    np.testing.assert_allclose(np.diff(side.place(cell, tail), axis=0), [[0., 1.4, 0.]])


def test_geometry_reconstructs_wrapped_bonded_selection(tmp_path):
    chain = np.c_[(6 + np.arange(9)) % 10, np.full(9, 5), np.full(9, 5)]
    coords = np.r_[chain, [[3, 5, 5], [0, 0, 0], [3, 4.5, 0]]].astype(np.float32)
    topology = mda.Universe.empty(12, n_residues=12, atom_resindex=np.arange(12), trajectory=True)
    topology.add_TopologyAttr("names", ["X"] * 12)
    topology.add_TopologyAttr("masses", [1.] * 12)
    topology.add_TopologyAttr("bonds", [(i, i + 1) for i in range(8)] + [(10, 11)])
    runs = {
        "span": {"estimator": "spatial_span", "sites": ["index 0:8"], "axis": [1, 0, 0]},
        "center": {"estimator": "endpoint_distance", "sites": ["index 0:8", "index 9"]},
        "stretched": {"estimator": "endpoint_distance", "sites": ["index 10 11", "index 9"]},
    }
    requests = measurement_requests({"analyses": nested("geometry", runs)})
    assert all(dict(request.criterion_values)["reconstruction"] == f'"{RECONSTRUCTION}"' for request in requests)
    replica = ("system", "replica")
    plan = plan_replica(requests, topology, tmp_path, replica=replica, trajectory_id="bonded")

    def opener():
        return topology.copy().load_new(coords[None], format=MemoryReader, dimensions=[[10, 10, 10, 90, 90, 90]])

    manifests = streaming.run_replica(plan, build_observers(plan), opener, tmp_path, chunk_frames=1, encoding="npy")
    values = {}
    for key, manifest in manifests.items():
        stream, = manifest.streams
        stripe, = iter_evidence(manifest, evidence_root(tmp_path, key), replica=replica, key=key,
                                window=manifest.window, groups=(stream.group,), roles=(stream.role,),
                                budget_bytes=4 << 20)
        values[key.run_id] = stripe.values[0, 0]
    # The chain spans 8 Å across the boundary; its center is 3 Å from the loose site.
    assert values["span"] == pytest.approx(8)
    assert values["center"] == pytest.approx(3)
    assert values["stretched"] is np.ma.masked


def test_geometry_options_follow_the_approved_scope():
    for run, match in (({"estimator": "spatial_span", "sites": ["index 0 1"], "endpoints": ["cog"]}, "does not use"),
                       ({"estimator": "endpoint_distance", "sites": ["index 0", "index 1"], "axis": [0, 0, 1]},
                        "does not use"),
                       ({"estimator": "dihedral_angle", "sites": [f"index {i}" for i in range(4)],
                         "endpoints": ["cog"] * 4}, "invalid endpoint modes"),
                       ({"estimator": "orientation_relative_to_reference", "sites": ["index 0", "index 1"],
                         "axis": [0, 0, 0]}, "nonzero source-frame axis"),
                       ({"estimator": "relative_position", "sites": ["index 0", "index 1"], "axis": [0, 0, 1]},
                        "does not use"),
                       ({"estimator": "relative_position", "sites": ["index 0", "index 1"],
                         "frame": [["a", [1, 0, 0]], ["b", [1, 1, 0]]]}, "orthogonal"),
                       ({"estimator": "relative_position", "sites": ["index 0", "index 1"],
                         "frame": [["a", [1, 0, 0]], ["a", [0, 1, 0]]]}, "orthogonal"),
                       ({"estimator": "orientation_relative_to_reference", "sites": ["index 0", "index 1"],
                         "reference": "sites"}, "expected 4 ordered site selections"),
                       ({"estimator": "orientation_relative_to_reference",
                         "sites": ["index 0", "index 1", "index 2", "index 3"], "reference": "sites",
                         "axis": [1, 0, 0]}, "takes no fixed axis"),
                       ({"estimator": "signed_axis_crossing_angle", "sites": ["index 0:3", "index 4:7"],
                         "vector": "principal", "endpoints": ["atom", "cog"]}, "principal axis weighs"),
                       ({"estimator": "projected_endpoint_displacement", "sites": ["index 0", "index 1"],
                         "planar": 1}, "planar must be true or false")):
        with pytest.raises(ValueError, match=match):
            measurement_requests({"analyses": nested("geometry", {"bad": run})})
    atom, = measurement_requests({"analyses": {"geometry": {"endpoint_distance": {"ok": {
        "sites": ["index 0", "index 1"], "endpoints": ["atom", "atom"]}}}}})
    assert "reconstruction" not in dict(atom.criterion_values)


def test_geometry_producer_config_evidence_and_checkpoint(tmp_path, monkeypatch):
    runs = {
        "length": {"estimator": "endpoint_distance", "sites": ["index 0", "index 1"]},
        "vertical": {"estimator": "projected_endpoint_displacement", "sites": ["index 0", "index 1"]},
        "span": {"estimator": "spatial_span", "sites": ["index 2 3"], "axis": [1, 0, 0]},
        "ambiguous": {"estimator": "spatial_span", "sites": ["index 0 1"]},
        "relative": {"estimator": "relative_position", "sites": ["index 0", "index 1"]},
        "com": {"estimator": "endpoint_distance", "sites": ["index 2 3", "index 4"], "endpoints": ["com", "atom"]},
        "axial": {"estimator": "orientation_relative_to_reference", "sites": ["index 1", "index 0"],
                  "output": "cosine", "convention": "axial"},
        "cross": {"estimator": "signed_axis_crossing_angle", "sites": [f"index {i}" for i in (2, 3, 5, 6)]},
        "torsion": {"estimator": "dihedral_angle", "sites": [f"index {i}" for i in (3, 2, 4, 5)]},
        "state": {"estimator": "conformational_categories", "sites": [f"index {i}" for i in (3, 2, 4, 5)],
                  "bins": [["negative", -180, 0], ["positive", 0, 180]]},
        "near": {"estimator": "minimum_distance_proximity", "sites": ["index 7 8", "index 9 10"],
                 "budget_bytes": 256},
        "absent": {"estimator": "minimum_distance_proximity", "sites": ["index 99", "index 9"]},
    }
    requests = measurement_requests({"analyses": nested("geometry", runs)})
    bad = {**runs["state"], "bins": [["gap", -179, 180]]}
    with pytest.raises(ValueError, match="bins must partition"):
        measurement_requests({"analyses": nested("geometry", {"bad": bad})})
    topology = mda.Universe.empty(11, n_residues=11, atom_resindex=np.arange(11), trajectory=True)
    topology.add_TopologyAttr("names", ["X"] * 11)
    topology.add_TopologyAttr("resnames", ["RES"] * 11)
    topology.add_TopologyAttr("resids", np.arange(1, 12))
    topology.add_TopologyAttr("masses", [1, 1, 1, 3, 1, 1, 1, 1, 1, 1, 1])
    coords = np.array([[9, 0, 0], [1, 3, 4], [0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 1, -1],
                       [0, 2, -1], [9.7, 5, 5], [.2, 0, 5], [4.2, 5, 5], [.2, 5, 5]], dtype=np.float32)
    replica = ("system", "replica")
    plan = plan_replica(requests, topology, tmp_path, replica=replica, trajectory_id="geometry")

    def opener():
        return topology.copy().load_new(np.tile(coords, (3, 1, 1)), format=MemoryReader,
                                        dimensions=np.tile([10, 10, 10, 90, 90, 90], (3, 1)))

    save = streaming.atomic_json

    def interruption(path, checkpoint):
        if checkpoint["next_part"] == 2:
            raise RuntimeError("injected geometry checkpoint failure")
        save(path, checkpoint)

    with monkeypatch.context() as patch:
        patch.setattr(streaming, "atomic_json", interruption)
        with pytest.raises(RuntimeError, match="checkpoint failure"):
            streaming.run_replica(plan, build_observers(plan), opener, tmp_path, chunk_frames=2, encoding="npy")
    manifests = streaming.run_replica(plan, build_observers(plan), opener, tmp_path, chunk_frames=2, encoding="npy")
    values = {}
    for key, manifest in manifests.items():
        all_values = []
        for stream in manifest.streams:
            stripes = list(iter_evidence(manifest, evidence_root(tmp_path, key), replica=replica, key=key,
                                         window=manifest.window, groups=(stream.group,), roles=(stream.role,),
                                         budget_bytes=4 << 20))
            assert np.concatenate([stripe.grid.ordinals for stripe in stripes]).tolist() == [0, 1, 2]
            data = np.ma.concatenate([stripe.values[:, 0] for stripe in stripes])
            if key.run_id in {"absent", "ambiguous"}:
                assert data.mask.all()
                assert all((stripe.state == ObservationState.MISSING_OBSERVATION).all() for stripe in stripes)
            else:
                np.testing.assert_allclose(data, data[0])
                all_values.append(float(data[0]))
        values[key.run_id] = sorted(all_values)
    assert values["near"] == pytest.approx([.5, 5], abs=1e-6)
    assert values["length"] == pytest.approx([sqrt(29)])
    assert values["com"] == pytest.approx([1.25])
    assert values["axial"] == pytest.approx([4 / sqrt(29)])
    assert values["vertical"] == pytest.approx([4])
    # Selection (9, 0, 0) relative to its reference (1, 3, 4): the nearest image of (8, -3, -4).
    assert values["relative"] == pytest.approx([-4, -3, -2])
    assert values["span"] == pytest.approx([1])
    assert values["cross"] == pytest.approx([-90])
    assert values["torsion"] == pytest.approx([90])
    assert values["state"] == [0, 1]

    # The projected saved routes preserve every analytic group and excluded frame.
    system = census_definition((("RES", 11),))
    for request in requests:
        key = request.key
        source = ReplicaSource(evidence_root(tmp_path, key), manifests[key].binding, system)
        records = list(infer_configured(request, {key: {replica: source}}))
        points = [row.value for row in records if row.record_kind == "system"]
        if key.run_id in {"absent", "ambiguous"}:
            assert points == [None]
        else:
            assert sorted(points) == pytest.approx(values[key.run_id])


def test_principal_axes_site_references_and_explicit_frames():
    from mdscope.analyses.geometry import principal_axis

    rng = np.random.default_rng(5)
    direction = np.array([2., 1., 2.]) / 3.
    # A rod of sites along `direction`, in sequence order, with small transverse noise.
    rod = np.outer(np.linspace(-6, 6, 25), direction) + rng.normal(scale=.05, size=(25, 3))
    np.testing.assert_allclose(principal_axis(rod), direction, atol=2e-3)
    # Sequence orientation: reversing the site order reverses the axis.
    np.testing.assert_allclose(principal_axis(rod[::-1]), -direction, atol=2e-3)
    # An isotropic cloud has no principal axis; neither has a single site.
    square = np.array([[1., 0, 0], [0, 1, 0], [-1, 0, 0], [0, -1, 0]])
    assert principal_axis(square) is None and principal_axis(rod[:1]) is None


def test_orientation_and_crossing_from_principal_axes_and_site_references(tmp_path):
    # Helix-like rods: H1 along +x (atoms 0-5), H2 along +y at z = 3 (atoms 6-11); a reference
    # vector from atom 12 to atom 13 along +z; everything wrapped across a 30 Å cell.
    h1 = np.c_[np.linspace(-4, 4, 6), np.zeros(6), np.zeros(6)] + [15, 15, 15]
    h2 = np.c_[np.zeros(6), np.linspace(-4, 4, 6), np.full(6, 3.)] + [15, 15, 15]
    reference = np.array([[2., 2, 28], [2, 2, 31]])
    coords = np.r_[h1, h2, reference] + [16, 0, 0]
    n = len(coords)
    topology = mda.Universe.empty(n, n_residues=n, atom_resindex=np.arange(n), trajectory=True)
    topology.add_TopologyAttr("names", ["CA"] * n)
    topology.add_TopologyAttr("bonds", [(i, i + 1) for i in range(5)] + [(i, i + 1) for i in range(6, 11)])
    runs = {"tilt": {"estimator": "orientation_relative_to_reference", "sites": ["index 0:5", "index 12", "index 13"],
                     "vector": "principal", "reference": "sites", "endpoints": ["cog", "atom", "atom"]},
            "fixed": {"estimator": "orientation_relative_to_reference", "sites": ["index 6:11"],
                      "vector": "principal", "endpoints": ["cog"], "axis": [0, 1, 0]},
            "cross": {"estimator": "signed_axis_crossing_angle", "sites": ["index 0:5", "index 6:11"],
                      "vector": "principal", "endpoints": ["cog", "cog"]},
            "frame": {"estimator": "relative_position", "sites": ["index 6:11", "index 0:5"],
                      "frame": [["normal", [0, 0, 2]], ["along", [1, 0, 0]]]}}
    requests = measurement_requests({"analyses": nested("geometry", runs)})
    replica = ("system", "replica")
    plan = plan_replica(requests, topology, tmp_path, replica=replica, trajectory_id="axes")

    def opener():
        return topology.copy().load_new(coords[None].astype(np.float32), format=MemoryReader,
                                        dimensions=np.array([[30, 30, 30, 90, 90, 90]]))

    manifests = streaming.run_replica(plan, build_observers(plan), opener, tmp_path, chunk_frames=1, encoding="npy")
    values = {}
    for key, manifest in manifests.items():
        for stream in manifest.streams:
            batch, = iter_evidence(manifest, evidence_root(tmp_path, key), replica=replica, key=key,
                                   window=manifest.window, groups=(stream.group,), roles=(stream.role,),
                                   budget_bytes=1 << 24)
            values[key.run_id, stream.group[-1]] = float(batch.values[0, 0])
    # H1 (+x) against the +z reference vector, and H2 (+y) against a fixed +y axis.
    assert values["tilt", "tilt"] == pytest.approx(90, abs=1e-6)
    assert values["fixed", "fixed"] == pytest.approx(0, abs=1e-6)
    # (+x) × (+y) = +z points along the H1 → H2 separation (+z): right-handed, positive.
    assert values["cross", "cross"] == pytest.approx(90, abs=1e-6)
    # H2's center relative to H1's in the explicit frame: 3 Å along the normal, 0 along H1.
    assert values["frame", "normal"] == pytest.approx(3, abs=1e-6)
    assert values["frame", "along"] == pytest.approx(0, abs=1e-6)


def _labelled_topology(prefix):
    """Two residues A:RES5/A:RES6 after ``prefix`` unrelated leading residues."""
    n = prefix + 2
    topology = mda.Universe.empty(n, n_residues=n, atom_resindex=np.arange(n), trajectory=True)
    topology.add_TopologyAttr("names", ["X"] * n)
    topology.add_TopologyAttr("resnames", ["SOL"] * prefix + ["RES", "RES"])
    topology.add_TopologyAttr("resids", [*range(100, 100 + prefix), 5, 6])
    topology.add_TopologyAttr("chainIDs", ["W"] * prefix + ["A", "A"])
    return topology


def test_resources_stay_outside_identity_and_groups_use_canonical_residues(tmp_path):
    def request(budget):
        return measurement_requests({"analyses": {"geometry": {"minimum_distance_proximity": {"near": {
            "sites": ["resname RES and resid 5", "resname RES and resid 6"],
            "budget_bytes": budget}}}}})

    small, = request(256)
    large, = request(4096)
    # A retired scratch budget is accepted and changes neither the request nor its identity.
    assert small == large and small.resources == ()
    groups = []
    for prefix in (0, 3):
        plan = plan_replica((small,), _labelled_topology(prefix), tmp_path / str(prefix),
                            replica=("system", str(prefix)), trajectory_id="labels")
        observer, = build_observers(plan)
        groups.append(observer.groups)
    # Independently built topologies with different local indices correspond by biological identity.
    assert groups[0] == groups[1] == (("A:RES:5", "near"),)
    assert (residue_number("A:RES:5"), residue_number("A:NA1:-2B")) == (5, -2)
    ambiguous = _labelled_topology(2)
    ambiguous.add_TopologyAttr("chainIDs", ["A"] * 4)
    ambiguous.add_TopologyAttr("resids", [5, 5, 5, 6])
    ambiguous.add_TopologyAttr("resnames", ["RES"] * 4)
    plan = plan_replica((small,), ambiguous, tmp_path / "ambiguous", replica=("system", "x"),
                        trajectory_id="labels")
    with pytest.raises(ValueError, match="Residue identity A:RES:5 is not unique"):
        build_observers(plan)


def test_nearest_distance_holds_one_partner_tile_not_the_whole_selection():
    # 400,000 partner atoms (9.6 MB of coordinates): the frame is borrowed, and only one tile of
    # partners is gathered at a time, so the traced peak is a few tiles, not a copy of the selection.
    import tracemalloc

    rng = np.random.default_rng(3)
    positions = rng.uniform(0, 50, (400_001, 3))
    cell = PeriodicCell(np.eye(3) * 50)
    partner = np.arange(1, len(positions))
    expected = np.sqrt(np.min(np.sum(cell.minimum_image(positions[1:] - positions[0]) ** 2, axis=1)))
    tracemalloc.start()
    found = nearest_distance(cell, np.array([0]), partner, scratch_bytes=1 << 16, positions=positions)
    _, peak = tracemalloc.get_traced_memory()
    tracemalloc.stop()
    assert found == pytest.approx(expected)
    assert peak < 8 * (1 << 16) < positions[1:].nbytes
