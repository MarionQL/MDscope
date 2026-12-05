"""RMSD, tensor and DSSP reference cases adapted from bc10d53."""

import shutil
import subprocess

import MDAnalysis as mda
from MDAnalysis.coordinates.memory import MemoryReader
import numpy as np
import pytest

from mdscope.analyses.structure.dssp import DSSP_STATES, dssp_fractions, parse_assignments
from mdscope.analyses.structure.gyration import weighted_tensor
from mdscope.config.runs import measurement_requests
from mdscope.contracts.outputs import ObservationState
from mdscope.core.evidence_io import iter_evidence
from mdscope.core.periodic import PeriodicCell
from mdscope.pipeline.observers import FitReference, build_observers, evidence_root, plan_replica
from mdscope.pipeline.streaming import run_replica

ROTATED = np.array([[5, -3, 4], [5, -1, 4], [4, -3, 4], [5, -3, 5], [5, -3, 8.]])
REFERENCE = np.array([[0, 0, 0], [2, 0, 0], [0, 1, 0], [0, 0, 1], [0, 0, 2.]])


def _read(root, manifest, group):
    stripes = list(iter_evidence(manifest, evidence_root(root, manifest.binding.key), replica=manifest.replica,
                                 key=manifest.binding.key, window=manifest.window, groups=(group,),
                                 roles=(manifest.streams[0].role,), budget_bytes=4 << 20))
    return np.ma.concatenate([b.values[:, 0] for b in stripes]), np.concatenate([b.state[:, 0] for b in stripes])


def test_fitted_rmsd_in_two_local_topology_orders(tmp_path):
    request, = measurement_requests({"analyses": {"rmsd": {"runs": {"domain": {"selection": "name M"}}}}})
    for index, order in enumerate((np.arange(5), np.array([4, 2, 3, 0, 1]))):
        topology = mda.Universe.empty(5, trajectory=True)
        topology.add_TopologyAttr("names", np.array(["F", "F", "F", "M", "M"])[order])
        atoms = np.flatnonzero(order < 3)
        fit = FitReference(atoms, REFERENCE[order][atoms], REFERENCE[order])
        root = tmp_path / str(index)
        replica = ("fixture", "rmsd", str(index))
        plan = plan_replica((request,), topology, root, replica=replica, trajectory_id=str(index), fit=fit)
        xyz = np.stack((ROTATED[order], np.zeros((5, 3)))).astype(np.float32)

        def reader():
            return topology.copy().load_new(xyz, format=MemoryReader)

        result = run_replica(plan, build_observers(plan), reader, root, chunk_frames=1, encoding="npy")
        values, states = _read(root, result[request.key], ("domain",))
        assert float(values[0]) == pytest.approx(np.sqrt(2), abs=1e-6)
        assert states.tolist() == [ObservationState.OBSERVED, ObservationState.MISSING_OBSERVATION]


def test_periodic_gyration_weights_and_collapsed_tensor(tmp_path):
    xyz = np.array([[9, 0, 0], [1, 0, 0], [9, 2, 0.]])
    points = PeriodicCell(np.eye(3) * 10).reconstruct(xyz)
    np.testing.assert_allclose(weighted_tensor(points, np.array([2, 1, 1])),
                               [[.75, -.25, 0], [-.25, .75, 0], [0, 0, 0]], atol=1e-12)
    topo = mda.Universe.empty(3, trajectory=True)
    topo.add_TopologyAttr("masses", [2, 1, 1])
    opts = {"selection": "all"}
    requests = measurement_requests({"analyses": {
        "radius_of_gyration": {"runs": {"mass": opts, "equal": {**opts, "weights": "equal"}}},
        "shape_anisotropy": {"runs": {"shape": opts}},
    }})
    plan = plan_replica(requests, topo, tmp_path, replica=("p", "s", "r"), trajectory_id="gyration")

    def reader():
        return topo.copy().load_new(np.stack([xyz, np.zeros_like(xyz)]), format=MemoryReader,
                                    dimensions=np.tile([10, 10, 10, 90, 90, 90], (2, 1)))

    result = run_replica(plan, build_observers(plan), reader, tmp_path, chunk_frames=2, encoding="npy")
    expected = {"mass": np.sqrt(1.5), "equal": 4/3, "shape": 1/3}
    for key, manifest in result.items():
        values, states = _read(tmp_path, manifest, (key.run_id,))
        assert float(values[0]) == pytest.approx(expected[key.run_id])
        if key.run_id == "shape":
            assert states[1] == ObservationState.MISSING_OBSERVATION
        else:
            assert values[1] == 0


def test_full_dssp_states_and_chain_local_identity():
    def line(chain, residue, code):
        return f"{1:5d}{residue:5d} {chain} A  {code}"

    identities = {("A", 8): 0, ("B", 8): 1}
    a, b = "HGT ", "EBSC"
    out = np.zeros((4, 2), dtype=np.uint8)
    valid = np.ones_like(out, dtype=bool)
    valid[3, 0] = False
    for i, (left, right) in enumerate(zip(a, b)):
        records = ["  #  RESIDUE AA STRUCTURE", line("B", 8, right)]
        if i != 3:
            records.append(line("A", 8, left))
        for group, code in parse_assignments(records, identities).items():
            out[i, group] = code
    assert [DSSP_STATES[c] for c in out[:3, 0]] == list("HGT")
    assert [DSSP_STATES[c] for c in out[:, 1]] == list(b)
    np.testing.assert_allclose(dssp_fractions(out, valid, {"helix": "HGI"})["helix"], [2/3, 0])


def test_mkdssp_backend_keeps_missing_backbone_explicit(tmp_path):
    backend = shutil.which("mkdssp")
    if backend is None:
        pytest.skip("Needs exact full-state mkdssp executable")
    version = subprocess.check_output([backend, "--version"], text=True).split()[-1]
    request, = measurement_requests({"analyses": {"dssp": {"runs": {"backbone": {
        "selection": "all", "backend_version": version,
    }}}}})
    topology = mda.Universe.empty(17, n_residues=5, atom_resindex=np.r_[np.repeat(np.arange(4), 4), 4],
                                  trajectory=True)
    topology.add_TopologyAttr("names", ["N", "CA", "C", "O"] * 4 + ["CA"])
    topology.add_TopologyAttr("resnames", ["ALA"] * 5)
    topology.add_TopologyAttr("chainIDs", ["A"] * 16 + ["B"])
    xyz = np.concatenate([np.array([[0, 0, 0], [1.46, 0, 0], [2.05, 1.38, 0], [1.51, 2.42, 0]])
                          + [3.25 * i, 0.7 * i, 0] for i in range(4)] + [[[0, 12, 0]]])
    plan = plan_replica((request,), topology, tmp_path, replica=("p", "s", "r"), trajectory_id="dssp")

    def reader():
        return topology.copy().load_new(xyz[None], format=MemoryReader)

    manifest = run_replica(plan, build_observers(plan), reader, tmp_path, chunk_frames=1,
                           encoding="npy")[request.key]
    values, states = _read(tmp_path, manifest, ("A", "0"))
    assert states[0] == ObservationState.OBSERVED and DSSP_STATES[int(values[0])] == "C"
    _, states = _read(tmp_path, manifest, ("B", "4"))
    assert states[0] == ObservationState.MISSING_OBSERVATION
