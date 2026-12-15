"""Nonlinear RMSF draw references adapted from bc10d53."""

from math import sqrt

import MDAnalysis as mda
from MDAnalysis.coordinates.memory import MemoryReader
import numpy as np
import pytest

from mdscope.analyses.structure.rmsf import residue_rmsf
from mdscope.config.runs import measurement_requests
from mdscope.contracts.statistics import InferencePolicy, ReplicaSource
from mdscope.pipeline.observers import FitReference, build_observers, evidence_root, plan_replica
from mdscope.pipeline.streaming import run_replica
from tests.system_definitions import census_definition
from mdscope.statistics.rmsf import infer_rmsf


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
    topology.add_TopologyAttr("resids", [1, 2, 2])
    fit = FitReference(np.arange(3), np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0.]]))
    request, = measurement_requests({"fits": {"core": {"selection": "chainID FIT"}}, "analyses": {"structure": {
        "rmsf": {"backbone": {"selection": "index 3 4", "fit": "core"}}}}})
    replica = ("condition", "r1")
    plan = plan_replica((request,), topology, tmp_path, replica=replica, trajectory_id="aligned", fits=fit)
    xyz = np.zeros((42, 5, 3))
    xyz[:, :3] = fit.positions
    xyz[:, 3, 0] = np.arange(len(xyz)) % 2 * 2
    xyz[:, 4, 0] = 7

    def reader():
        return topology.copy().load_new(xyz, format=MemoryReader, dt=1.)

    manifest = run_replica(plan, build_observers(plan), reader, tmp_path, chunk_frames=8,
                           encoding="npy")[request.key]
    assert manifest.fit_reference_id == plan.fit_ids[request.key]
    root = evidence_root(tmp_path, request.key)
    assert {(s.group, s.intrinsic_axes) for s in manifest.streams} == {
        (("A", "A:GLY:2"), (("GLY:CA",), ("x", "y", "z"))),
        (("B", "B:ALA:2"), (("ALA:CA",), ("x", "y", "z"))),
    }
    policy = InferencePolicy(draws=64, block_frames=2)
    for group, value in [(("A", "A:GLY:2"), 1.), (("B", "B:ALA:2"), 0.)]:
        source = ReplicaSource(root, plan.bindings[request.key], PROTEIN)
        temporal, system = infer_rmsf(request, {replica: source}, group, policy, fit_definition="matched fit")
        assert temporal.value == pytest.approx(value)
        assert temporal.confidence_interval == pytest.approx((value, value))
        assert system.value == pytest.approx(value) and system.confidence_interval is None


PROTEIN = census_definition((("protein", 1),))


def _rmsf_replica(root, request, replica, amplitude, *, offset=0., resname="GLY", fit_positions=None, leading=0,
                  fit_chain="FIT"):
    """Save one aligned replica whose Cα alternates by 2·amplitude, so its RMSF is amplitude.

    ``leading`` unrelated water residues shift every topology index.
    """
    n = leading + 4
    topology = mda.Universe.empty(n, n_residues=leading + 2, atom_resindex=[*range(leading), *[leading] * 3, leading + 1],
                                  trajectory=True)
    topology.add_TopologyAttr("names", ["OW"] * leading + ["N", "CA", "C", "CA"])
    topology.add_TopologyAttr("chainIDs", ["W"] * leading + [fit_chain] * 3 + ["A"])
    topology.add_TopologyAttr("resnames", ["HOH"] * leading + ["ALA", resname])
    topology.add_TopologyAttr("resids", [*range(100, 100 + leading), 1, 2])
    reference = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0.]]) if fit_positions is None else fit_positions
    fit = FitReference(np.arange(leading, leading + 3), reference)
    plan = plan_replica((request,), topology, root, replica=replica, trajectory_id="-".join(replica), fits=fit)
    xyz = np.zeros((40, n, 3))
    xyz[:, leading:leading + 3] = reference
    xyz[:, -1, 0] = offset + np.arange(len(xyz)) % 2 * 2 * amplitude
    run_replica(plan, build_observers(plan),
                lambda: topology.copy().load_new(xyz, format=MemoryReader, dt=1.), root,
                chunk_frames=16, encoding="npy")
    return ReplicaSource(evidence_root(root, request.key), plan.bindings[request.key],
                         census_definition((("protein", 1),)))


GROUP = ("A", "A:GLY:2")


def fitted(run):
    """One RMSF run fitted on the three-atom residue before the measured chain, wherever water shifts it."""
    return {"fits": {"core": {"selection": "not chainID A W"}},
            "analyses": {"structure": {"rmsf": {"ca": {**run, "fit": "core"}}}}}


def test_saved_multi_replica_nonlinear_direct_contrast_oracle(tmp_path):
    request, = measurement_requests(fitted({"selection": "index 3"}))
    # Replica RMSF values are exact under every two-frame moving-block draw.
    # The second P replica is displaced by 5 Å: pooling coordinates across
    # replicas would add that offset, but the system estimate averages replica RMSF.
    design = {("P", "1"): (1., 0.), ("P", "2"): (2., 5.),
              ("Q", "1"): (2., 0.), ("Q", "2"): (4., 0.)}
    sources = {replica: _rmsf_replica(tmp_path / "-".join(replica), request, replica, amplitude, offset=offset)
               for replica, (amplitude, offset) in design.items()}
    policy = InferencePolicy(draws=200, block_frames=2)
    systems = ("P", "Q")
    rows = list(infer_rmsf(request, sources, GROUP, policy, fit_definition="matched fit", contrasts=(systems,)))
    replicas = {row.replica: row for row in rows if row.record_kind == "replica"}
    for replica, (amplitude, _) in design.items():
        assert replicas[replica].value == pytest.approx(amplitude)
    estimates = {row.system: row for row in rows if row.record_kind == "system"}
    assert estimates[systems[0]].value == pytest.approx(1.5)
    assert estimates[systems[1]].value == pytest.approx(3.)
    # Hierarchical system draws can only be replica means: {1, 1.5, 2} and {2, 3, 4}.
    for system, support in ((systems[0], (1., 2.)), (systems[1], (2., 4.))):
        low, high = estimates[system].confidence_interval
        assert support[0] - 1e-12 <= low <= estimates[system].value <= high <= support[1] + 1e-12
    contrast, = (row for row in rows if row.record_kind == "contrast")
    assert (contrast.reference_system, contrast.system) == systems
    assert contrast.value == pytest.approx(1.5)
    assert contrast.interval_method == "direct_hierarchical_moving_block"
    low, high = contrast.confidence_interval
    assert 0 - 1e-12 <= low <= 1.5 <= high <= 3 + 1e-12 and low < high
    reverse = list(infer_rmsf(request, sources, GROUP, policy, fit_definition="matched fit",
                              contrasts=(systems[::-1],)))[-1]
    assert reverse.value == pytest.approx(-1.5) and reverse.confidence_interval == pytest.approx((-high, -low))


def test_rmsf_admission_refuses_site_and_fit_mismatches(tmp_path):
    request, = measurement_requests(fitted({"selection": "chainID A"}))
    base = _rmsf_replica(tmp_path / "a", request, ("P", "1"), 1.)
    mutant = _rmsf_replica(tmp_path / "b", request, ("Q", "1"), 1., resname="ALA")
    # A substituted residue is a different canonical identity, never an implicit match.
    with pytest.raises(ValueError, match="publishes no RMSF evidence for canonical residue"):
        list(infer_rmsf(request, {("P", "1"): base, ("Q", "1"): mutant}, GROUP,
                        fit_definition="matched fit"))
    # One topology must use one exact fit reference across replicas.
    shifted = _rmsf_replica(tmp_path / "c", request, ("P", "2"), 1.,
                            fit_positions=np.array([[0, 0, 0], [2, 0, 0], [0, 1, 0.]]))
    with pytest.raises(ValueError, match="fit correspondence"):
        list(infer_rmsf(request, {("P", "1"): base, ("P", "2"): shifted}, GROUP,
                        fit_definition="matched fit"))
    # Equal residue identity in a differently indexed topology corresponds; the site mode must match.
    shifted_index = _rmsf_replica(tmp_path / "d", request, ("P", "3"), 1., leading=2)
    rows = list(infer_rmsf(request, {("P", "1"): base, ("P", "3"): shifted_index}, GROUP,
                           InferencePolicy(draws=16, block_frames=2), fit_definition="matched fit"))
    assert [row.value for row in rows if row.record_kind == "replica"] == pytest.approx([1., 1.])
    # Across topologies the canonical fit sites and their reference coordinates must
    # correspond, whatever fit label the caller supplies.
    other_sites = _rmsf_replica(tmp_path / "e", request, ("P", "4"), 1., leading=2, fit_chain="FIX")
    other_reference = _rmsf_replica(tmp_path / "f", request, ("P", "5"), 1., leading=2,
                                    fit_positions=np.array([[0, 0, 0], [2, 0, 0], [0, 1, 0.]]))
    for replica, other in ((("P", "4"), other_sites), (("P", "5"), other_reference)):
        assert other.binding.fit_correspondence and other.binding.topology_id != base.binding.topology_id
        with pytest.raises(ValueError, match="fit correspondence"):
            list(infer_rmsf(request, {("P", "1"): base, replica: other}, GROUP,
                            InferencePolicy(draws=16, block_frames=2), fit_definition="matched fit"))
