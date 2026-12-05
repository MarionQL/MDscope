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
from mdscope.contracts.statistics import InferencePolicy
from mdscope.core.evidence_io import iter_evidence
from mdscope.core.periodic import PeriodicCell
from mdscope.pipeline import streaming
from mdscope.pipeline.observers import build_observers, evidence_root, plan_replica
from mdscope.statistics.circular import circular_mean
from mdscope.statistics.scalar import infer_scalar, ordered_contrast


def test_exact_periodic_geometry_and_degeneracy():
    cell = PeriodicCell(np.eye(3) * 10)
    partners = np.array([[4.2, 5, 5], [.2, 5, 5]])
    assert nearest_distance(cell, [[9.7, 5, 5], [8, 9, 5]], partners, budget_bytes=256) == pytest.approx(.5)
    assert nearest_distance(cell, [[.2, 0, 5]], partners, budget_bytes=256) == pytest.approx(5.)
    assert nearest_distance(cell, [], partners, budget_bytes=256) is None
    assert nearest_distance(cell, [[.2, 0, 5]], [], budget_bytes=256) is None
    delta = cell.minimum_image([-8, 3, 4])
    assert np.linalg.norm(delta) == pytest.approx(sqrt(29))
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


def test_circular_scalar_canonical_draws_and_reversal():
    assert circular_mean(np.array([179., -179.])) == -180
    assert np.isnan(circular_mean(np.array([0., 180.])))
    request, = measurement_requests({"analyses": {"geometry": {"runs": {"turn": {
        "estimator": "dihedral_angle", "sites": [f"index {i}" for i in range(4)],
    }}}}})
    systems = (("p", "left"), ("q", "right"))
    times = np.arange(48, dtype=float)
    series = [((*system, str(replica)), times, np.full(len(times), constant), np.zeros(len(times), np.uint8),
               f"grid-{system}-{replica}", f"receipt-{system}-{replica}")
              for system, angle in zip(systems, [179., -179.])
              for replica, constant in enumerate([angle - .25, angle + .25])]
    policy = InferencePolicy(draws=64, block_frames=2)
    rows = list(infer_scalar(request.key, ("turn",), "°", PhysicalWindow(0, 47), series,
                             policy, "seam-oracle", systems, circular=True))
    contrast = rows[-1]
    assert contrast.value == pytest.approx(2)
    assert contrast.circular_period == 360
    assert contrast.confidence_interval == pytest.approx((-.5, .5))
    reverse = ordered_contrast(contrast, reference=systems[1], target=systems[0])
    assert reverse.value == pytest.approx(-2)
    low, high = contrast.confidence_interval
    assert reverse.confidence_interval == (-high, -low)


def test_geometry_producer_config_evidence_and_checkpoint(tmp_path, monkeypatch):
    runs = {
        "length": {"estimator": "endpoint_distance", "sites": ["index 0", "index 1"]},
        "vertical": {"estimator": "projected_endpoint_displacement", "sites": ["index 0", "index 1"]},
        "span": {"estimator": "spatial_span", "sites": ["index 0 1"], "axis": [1, 0, 0]},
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
    requests = measurement_requests({"analyses": {"geometry": {"runs": runs}}})
    bad = {**runs["state"], "bins": [["gap", -179, 180]]}
    with pytest.raises(ValueError, match="bins must partition"):
        measurement_requests({"analyses": {"geometry": {"runs": {"bad": bad}}}})
    topology = mda.Universe.empty(11, n_residues=11, atom_resindex=np.arange(11), trajectory=True)
    topology.add_TopologyAttr("names", ["X"] * 11)
    topology.add_TopologyAttr("masses", [1, 1, 1, 3, 1, 1, 1, 1, 1, 1, 1])
    coords = np.array([[9, 0, 0], [1, 3, 4], [0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 1, -1],
                       [0, 2, -1], [9.7, 5, 5], [.2, 0, 5], [4.2, 5, 5], [.2, 5, 5]], dtype=np.float32)
    replica = ("fixture", "system", "replica")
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
            if key.run_id == "absent":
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
    assert values["relative"] == pytest.approx([4])
    assert values["span"] == pytest.approx([2])
    assert values["cross"] == pytest.approx([-90])
    assert values["torsion"] == pytest.approx([90])
    assert values["state"] == [0, 1]
