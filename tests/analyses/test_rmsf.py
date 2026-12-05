"""Nonlinear RMSF draw references adapted from bc10d53."""

from math import sqrt

import MDAnalysis as mda
from MDAnalysis.coordinates.memory import MemoryReader
import numpy as np
import pytest

from mdscope.analyses.structure.rmsf import residue_rmsf
from mdscope.config.runs import measurement_requests
from mdscope.contracts.statistics import InferencePolicy
from mdscope.pipeline.observers import FitReference, build_observers, evidence_root, plan_replica
from mdscope.pipeline.streaming import run_replica
from mdscope.statistics.rmsf import RMSFSource, infer_rmsf


def test_site_first_weighted_draws_match_explicit_positions():
    points = np.zeros((4, 3, 3))
    points[:, :, 0] = [[0, 0, 7], [2, 0, 7], [0, 4, 7], [2, np.nan, 7]]
    for indices, expected in [([0, 1, 2, 3], (1 + 4 * sqrt(2) / 3) / 2),
                              ([0, 0, 0, 0], 0), ([0, 1, 1, 3], sqrt(3) / 4)]:
        counts = np.bincount(indices, minlength=4)
        np.testing.assert_allclose(residue_rmsf(points[indices], [0, 0, 1]), [expected, 0])
        np.testing.assert_allclose(residue_rmsf(points, [0, 0, 1], weights=counts), [expected, 0])
    assert np.isnan(residue_rmsf(points[[3]], [0, 0, 1])[0])


def test_saved_aligned_rmsf_chain_profiles_and_temporal_ci(tmp_path):
    topology = mda.Universe.empty(5, n_residues=3, atom_resindex=[0, 0, 0, 1, 2], trajectory=True)
    topology.add_TopologyAttr("names", ["N", "CA", "C", "CA", "CA"])
    topology.add_TopologyAttr("chainIDs", ["FIT", "FIT", "FIT", "A", "B"])
    topology.add_TopologyAttr("resnames", ["ALA", "GLY", "ALA"])
    fit = FitReference(np.arange(3), np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0.]]))
    request, = measurement_requests({"analyses": {"rmsf": {"runs": {"backbone": {"selection": "index 3 4"}}}}})
    replica = ("p", "condition", "r1")
    plan = plan_replica((request,), topology, tmp_path, replica=replica, trajectory_id="aligned", fit=fit)
    xyz = np.zeros((42, 5, 3))
    xyz[:, :3] = fit.positions
    xyz[:, 3, 0] = np.arange(len(xyz)) % 2 * 2
    xyz[:, 4, 0] = 7

    def reader():
        return topology.copy().load_new(xyz, format=MemoryReader, dt=1.)

    manifest = run_replica(plan, build_observers(plan), reader, tmp_path, chunk_frames=8,
                           encoding="npy")[request.key]
    assert manifest.fit_reference_id == plan.fit_reference_id
    root = evidence_root(tmp_path, request.key)
    assert {(s.group, s.intrinsic_axes) for s in manifest.streams} == {
        (("A", "1"), (("GLY:CA",), ("x", "y", "z"))),
        (("B", "2"), (("ALA:CA",), ("x", "y", "z"))),
    }
    policy = InferencePolicy(draws=64, block_frames=2)
    for group, value in [(("A", "1"), 1.), (("B", "2"), 0.)]:
        source = RMSFSource(root, plan.bindings[request.key], group, "fixture", "matched fit")
        temporal, system = infer_rmsf(request, {replica: source}, group, policy)
        assert temporal.value == pytest.approx(value)
        assert temporal.confidence_interval == pytest.approx((value, value))
        assert system.value == pytest.approx(value) and system.confidence_interval is None
