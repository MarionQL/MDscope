"""RMSD, tensor and DSSP reference cases adapted from bc10d53."""

import shutil
import subprocess

import MDAnalysis as mda
from MDAnalysis.coordinates.memory import MemoryReader
import numpy as np
import pytest

from mdscope.analyses.structure.dssp import DSSP_STATES, parse_assignments
from mdscope.analyses.structure.gyration import weighted_tensor
from mdscope.config.runs import measurement_requests
from mdscope.contracts.outputs import ObservationState
from mdscope.core.evidence_io import iter_evidence
from mdscope.core.periodic import PeriodicCell, SelectionImage
from mdscope.pipeline.observers import FitReference, build_observers, evidence_root, plan_replica
from tests.system_definitions import census_definition
from mdscope.pipeline.streaming import run_replica

ROTATED = np.array([[5, -3, 4], [5, -1, 4], [4, -3, 4], [5, -3, 5], [5, -3, 8.]])
REFERENCE = np.array([[0, 0, 0], [2, 0, 0], [0, 1, 0], [0, 0, 1], [0, 0, 2.]])


def fitted(runs, **structure):
    """RMSD runs fitted on the three F sites, beside any other structure estimators."""
    return {"fits": {"sites": {"selection": "name F"}},
            "analyses": {"structure": {"rmsd": {run: {**spec, "fit": "sites"} for run, spec in runs.items()},
                                       **structure}}}


def _read(root, manifest, group):
    stripes = list(iter_evidence(manifest, evidence_root(root, manifest.binding.key), replica=manifest.replica,
                                 key=manifest.binding.key, window=manifest.window, groups=(group,),
                                 roles=(manifest.streams[0].role,), budget_bytes=4 << 20))
    return np.ma.concatenate([b.values[:, 0] for b in stripes]), np.concatenate([b.state[:, 0] for b in stripes])


def test_fitted_rmsd_in_two_local_topology_orders(tmp_path):
    request, = measurement_requests(fitted({"domain": {"selection": "name M"}}))
    for index, order in enumerate((np.arange(5), np.array([4, 2, 3, 0, 1]))):
        topology = mda.Universe.empty(5, trajectory=True)
        topology.add_TopologyAttr("names", np.array(["F", "F", "F", "M", "M"])[order])
        atoms = np.flatnonzero(order < 3)
        fit = FitReference(atoms, REFERENCE[order][atoms], REFERENCE[order])
        root = tmp_path / str(index)
        replica = ("rmsd", str(index))
        plan = plan_replica((request,), topology, root, replica=replica, trajectory_id=str(index), fits=fit)
        xyz = np.stack((ROTATED[order], np.zeros((5, 3)))).astype(np.float32)

        def reader():
            return topology.copy().load_new(xyz, format=MemoryReader)

        result = run_replica(plan, build_observers(plan), reader, root, chunk_frames=1, encoding="npy")
        values, states = _read(root, result[request.key], ("domain",))
        assert float(values[0]) == pytest.approx(np.sqrt(2), abs=1e-6)
        assert states.tolist() == [ObservationState.OBSERVED, ObservationState.MISSING_OBSERVATION]


def test_periodic_gyration_weights_and_collapsed_tensor(tmp_path):
    xyz = np.array([[9, 0, 0], [1, 0, 0], [9, 2, 0.]])
    points = SelectionImage([], [0, 1, 2], 3).place(PeriodicCell(np.eye(3) * 10), xyz)
    np.testing.assert_allclose(weighted_tensor(points, np.array([2, 1, 1])),
                               [[.75, -.25, 0], [-.25, .75, 0], [0, 0, 0]], atol=1e-12)
    topo = mda.Universe.empty(3, trajectory=True)
    topo.add_TopologyAttr("masses", [2, 1, 1])
    opts = {"selection": "all"}
    requests = measurement_requests({"analyses": {"structure": {"radius_of_gyration": {"mass": opts, "equal": {**opts, "weights": "equal"}}, "shape_anisotropy": {"shape": opts}}}})
    plan = plan_replica(requests, topo, tmp_path, replica=("s", "r"), trajectory_id="gyration")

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
    a, b = "HGT ", "EBS "
    out = np.zeros((4, 2), dtype=np.uint8)
    for i, (left, right) in enumerate(zip(a, b)):
        records = ["  #  RESIDUE AA STRUCTURE", line("B", 8, right)]
        if i != 3:
            records.append(line("A", 8, left))
        for group, code in parse_assignments(records, identities).items():
            out[i, group] = code
    assert [DSSP_STATES[c] for c in out[:3, 0]] == list("HGT")
    assert [DSSP_STATES[c] for c in out[:, 1]] == list("EBSC")
    # Only the blank and the letters mkdssp emits are admitted; "C" is a saved code, not an output.
    for code in "CXK":
        with pytest.raises(ValueError, match="Unknown or repeated DSSP residue/state"):
            parse_assignments(["  #  RESIDUE AA STRUCTURE", line("A", 8, code)], identities)


def _backbone_bonds(chains):
    """N-CA, CA-C and C-O within residues and C-N peptide bonds along chains of N, CA, C, O residues."""
    bonds, base = [], 0
    for residues in chains:
        for index in range(residues):
            atom = base + 4 * index
            bonds += [(atom, atom + 1), (atom + 1, atom + 2), (atom + 2, atom + 3)]
            if index:
                bonds.append((atom - 2, atom))
        base += 4 * residues
    return bonds


def _short_backbone(root, version, *, bonds=None, resids=(1, 2, 3, 4)):
    """Four ALA backbone residues of chain A and one incomplete residue of chain B."""
    request, = measurement_requests({"analyses": {"structure": {"dssp": {"backbone": {
        "selection": "all", "backend_version": version,
    }}}}})
    topology = mda.Universe.empty(17, n_residues=5, atom_resindex=np.r_[np.repeat(np.arange(4), 4), 4],
                                  trajectory=True)
    topology.add_TopologyAttr("names", ["N", "CA", "C", "O"] * 4 + ["CA"])
    topology.add_TopologyAttr("resnames", ["ALA"] * 5)
    topology.add_TopologyAttr("chainIDs", ["A"] * 16 + ["B"])
    topology.add_TopologyAttr("resids", [*resids, 1])
    topology.add_TopologyAttr("bonds", _backbone_bonds([4]) if bonds is None else bonds)
    xyz = np.concatenate([np.array([[0, 0, 0], [1.46, 0, 0], [2.05, 1.38, 0], [1.51, 2.42, 0]])
                          + [3.25 * i, 0.7 * i, 0] for i in range(4)] + [[[0, 12, 0]]])
    plan = plan_replica((request,), topology, root, replica=("s", "r"), trajectory_id="dssp")

    def reader():
        return topology.copy().load_new(xyz[None], format=MemoryReader)

    return request, plan, reader


def _mkdssp_version():
    backend = shutil.which("mkdssp")
    if backend is None:
        pytest.skip("Needs exact full-state mkdssp executable")
    return subprocess.check_output([backend, "--version"], text=True).split()[-1]


def test_dssp_segments_follow_topology_peptide_bonds(tmp_path):
    version = _mkdssp_version()
    # Consecutive residue numbers without a C-N bond are a chain break ...
    broken = [bond for bond in _backbone_bonds([4]) if bond != (6, 8)]
    _, plan, _ = _short_backbone(tmp_path / "break", version, bonds=broken)
    observer, = build_observers(plan)
    assert observer.segment.tolist() == [0, 0, 1, 1]
    # ... and bonded residues with an insertion-numbering gap stay one segment.
    _, plan, _ = _short_backbone(tmp_path / "gap", version, resids=(1, 2, 7, 8))
    observer, = build_observers(plan)
    assert observer.segment.tolist() == [0, 0, 0, 0]
    with pytest.raises(ValueError, match="DSSP needs topology bonds"):
        build_observers(_short_backbone(tmp_path / "none", version, bonds=[])[1])


def test_saved_dssp_codes_outside_the_canonical_domain_are_refused(tmp_path, monkeypatch):
    import mdscope.analyses.structure.dssp as dssp
    import mdscope.core.evidence_io as evidence_io

    version = _mkdssp_version()
    monkeypatch.setattr(dssp, "parse_assignments", lambda lines, identities: {0: len(DSSP_STATES)})
    request, plan, reader = _short_backbone(tmp_path / "write", version)
    with pytest.raises(ValueError, match="residue_state.*requires code observed values"):
        run_replica(plan, build_observers(plan), reader, tmp_path / "write", chunk_frames=1, encoding="npy")
    # Evidence saved without the code check (as by an older writer) is refused at admission.
    root = tmp_path / "saved"
    monkeypatch.setattr(evidence_io, "validate_evidence_batch", lambda batch, definition: None)
    request, plan, reader = _short_backbone(root, version)
    manifest = run_replica(plan, build_observers(plan), reader, root, chunk_frames=1, encoding="npy")[request.key]
    monkeypatch.undo()
    with pytest.raises(ValueError, match="Published evidence is invalid.*requires code observed values"):
        _short_backbone(root, version)
    with pytest.raises(ValueError, match="requires code observed values"):
        _read(root, manifest, ("A", "A:ALA:1"))


def test_mkdssp_backend_keeps_missing_backbone_explicit(tmp_path):
    backend = shutil.which("mkdssp")
    if backend is None:
        pytest.skip("Needs exact full-state mkdssp executable")
    version = subprocess.check_output([backend, "--version"], text=True).split()[-1]
    request, plan, reader = _short_backbone(tmp_path, version)
    automatic, = measurement_requests({"analyses": {"structure": {"dssp": {"backbone": {
        "selection": "all",
    }}}}})
    assert automatic == request
    manifest = run_replica(plan, build_observers(plan), reader, tmp_path, chunk_frames=1,
                           encoding="npy")[request.key]
    values, states = _read(tmp_path, manifest, ("A", "A:ALA:1"))
    assert states[0] == ObservationState.OBSERVED and DSSP_STATES[int(values[0])] == "C"
    _, states = _read(tmp_path, manifest, ("B", "B:ALA:1"))
    assert states[0] == ObservationState.MISSING_OBSERVATION

    # A changed pin cannot reuse evidence of the same named run.
    with pytest.raises(ValueError, match="Published evidence is invalid"):
        _short_backbone(tmp_path, "0.0.0")
    with pytest.raises(ValueError, match="DSSP backend version differs"):
        build_observers(_short_backbone(tmp_path / "new", "0.0.0")[1])


def test_dssp_calls_in_flight_fill_their_own_frames(tmp_path, monkeypatch):
    """Calls finishing out of order fill their own rows; a failure names its frame and leaves no files."""
    import gc
    import sys
    import tempfile

    import mdscope.analyses.structure.dssp as dssp

    # The fake backend reads its frame from the first N x coordinate (0.01 Å per frame), finishes later frames
    # first, assigns frame k the k-th state to every residue and fails on frame FAIL.
    fake = tmp_path / "mkdssp"
    fake.write_text(f"""#!{sys.executable}
import os, sys, time
source, result = sys.argv[-2:]
atoms = [line for line in open(source) if line.startswith("ATOM")]
frame = round(float(atoms[0][30:38]) * 100)
time.sleep(0.04 * (6 - frame))
if frame == int(os.environ["FAIL"]):
    sys.exit("refused")
with open(result, "w") as out:
    out.write("  #  RESIDUE AA STRUCTURE\\n")
    for line in atoms[1::4]:
        out.write(f"{{0:5d}}{{int(line[22:26]):5d}} {{line[21]}} A  {{'HBEGIT'[frame]}}\\n")
""")
    fake.chmod(0o755)
    monkeypatch.setattr(dssp, "mkdssp_backend", lambda: (str(fake), "4.2.2"))
    monkeypatch.setattr(dssp, "_concurrent_calls", lambda: 4)
    monkeypatch.setattr(tempfile, "tempdir", str(tmp_path))
    request, plan, reader = _short_backbone(tmp_path / "ordered", "4.2.2")
    xyz = reader().atoms.positions.astype(float)
    frames = np.stack([xyz + [0.01 * k, 0, 0] for k in range(6)])

    def moving():
        return reader().load_new(frames, format=MemoryReader)

    monkeypatch.setenv("FAIL", "-1")
    manifest = run_replica(plan, build_observers(plan), moving, tmp_path / "ordered", chunk_frames=6,
                           encoding="npy")[request.key]
    values, states = _read(tmp_path / "ordered", manifest, ("A", "A:ALA:3"))
    assert [DSSP_STATES[int(code)] for code in values] == list("HBEGIT")
    assert states.tolist() == [ObservationState.OBSERVED] * 6

    monkeypatch.setenv("FAIL", "3")
    request, plan, _ = _short_backbone(tmp_path / "failed", "4.2.2")
    observers = build_observers(plan)
    with pytest.raises(ValueError, match="mkdssp failed on source frame 3: refused") as raised:
        run_replica(plan, observers, moving, tmp_path / "failed", chunk_frames=6, encoding="npy")
    del raised, observers
    gc.collect()
    assert not list(tmp_path.glob("mdscope-dssp-*"))


def _wrapped_reader(topology, frames, box):
    return lambda: topology.copy().load_new(np.asarray(frames, dtype=np.float32), format=MemoryReader,
                                            dimensions=np.tile([box, box, box, 90, 90, 90], (len(frames), 1)))


def test_fitted_and_gyration_reconstruct_wrapped_bonded_sites(tmp_path):
    # RMSD and gyration see the same bonded molecule split across the boundary.
    topology = mda.Universe.empty(5, n_residues=5, atom_resindex=np.arange(5), trajectory=True)
    topology.add_TopologyAttr("resids", np.arange(1, 6))
    topology.add_TopologyAttr("resnames", ["ALA"] * 5)
    topology.add_TopologyAttr("chainIDs", ["A"] * 5)
    topology.add_TopologyAttr("names", ["F", "F", "F", "M", "M"])
    topology.add_TopologyAttr("masses", [1.] * 5)
    topology.add_TopologyAttr("bonds", [(0, 1), (0, 2), (0, 3), (3, 4)])
    requests = measurement_requests(fitted({"domain": {"selection": "name M"}}, **{"radius_of_gyration": {"whole": {"selection": "all", "weights": "equal"}}, "shape_anisotropy": {"shape": {"selection": "all", "weights": "equal"}}}))
    fit = FitReference(np.arange(3), REFERENCE[:3], REFERENCE)
    split = ROTATED + [[0, 0, 0], [-20, 0, 0], [0, 20, 0], [0, 0, -20], [20, 20, 20]]
    stretched = ROTATED.copy()
    stretched[4] = stretched[3] + [7.5, 7.5, 0]
    plan = plan_replica(requests, topology, tmp_path, replica=("s", "r"), trajectory_id="wrapped", fits=fit)
    result = run_replica(plan, build_observers(plan), _wrapped_reader(topology, [ROTATED, split, stretched], 20),
                         tmp_path, chunk_frames=3, encoding="npy")
    rmsd, states = _read(tmp_path, result[requests[0].key], ("domain",))
    np.testing.assert_allclose(rmsd[:2], np.sqrt(2), atol=1e-6)
    assert states.tolist() == [ObservationState.OBSERVED] * 2 + [ObservationState.MISSING_OBSERVATION]
    rg, states = _read(tmp_path, result[requests[1].key], ("whole",))
    assert float(rg[1]) == pytest.approx(float(rg[0]))
    assert states[2] == ObservationState.MISSING_OBSERVATION

    from mdscope.contracts.statistics import ReplicaSource
    from mdscope.statistics.dispatch import infer_configured

    system = census_definition((("molecule", 1),))
    distances = np.linalg.norm(ROTATED[:, None] - ROTATED[None, :], axis=2)
    trace = np.mean(distances ** 2) / 2
    covariance = np.cov(ROTATED, rowvar=False, bias=True)
    eigenvalues = np.linalg.eigvalsh(covariance)
    expected = {"rmsd": np.sqrt(2), "radius_of_gyration": np.sqrt(trace),
                "shape_anisotropy": 1.5 * np.sum((eigenvalues / trace) ** 2) - .5}
    for request in requests:
        key = request.key
        source = ReplicaSource(evidence_root(tmp_path, key), result[key].binding, system)
        replica = result[key].replica
        record, _ = infer_configured(request, {key: {replica: source}})
        assert record.value == pytest.approx(expected[key.estimator_id], abs=1e-6)
        assert record.eligible_count == 2 and record.confidence_interval is None


def test_fitted_measurement_is_independent_of_unrelated_fitted_measurements(tmp_path):
    # Atoms 0-1: an unrelated bonded pair U; 2-4: three unbonded fit sites F; 5-6: the bonded domain M.
    topology = mda.Universe.empty(7, trajectory=True)
    topology.add_TopologyAttr("names", ["U", "U", "F", "F", "F", "M", "M"])
    topology.add_TopologyAttr("bonds", [(0, 1), (5, 6)])
    reference = np.r_[[[-3, 0, 0], [-4, 0, 0.]], REFERENCE]
    fit = FitReference(np.arange(2, 5), REFERENCE[:3], reference)
    # The frame is the reference turned by +90° about z (M's last atom displaced by 2 Å) in a 20 Å cell.
    compact = np.r_[[[0, -3, 0], [0, -4, 0.]] + ROTATED[0], ROTATED] + [5, 10, 5]
    stretched = compact.copy()
    stretched[1] = stretched[0] + [7.5, 7.5, 0]
    # U's center lies 9.5 Å along x from two fit sites and 10.5 Å from the third, so an
    # image placed around U would split the fit sites across the cell.
    remote = compact.copy()
    remote[:2] = compact[2] + [[9.5, .5, 0], [9.5, -.5, 0]]
    frames = [compact, stretched, remote]
    config = {"domain": {"selection": "name M"}, "other": {"selection": "name U"}}

    def measure(root, runs):
        requests = measurement_requests(fitted({run: config[run] for run in runs}))
        plan = plan_replica(requests, topology, root, replica=("s", "r"), trajectory_id="isolation", fits=fit)
        result = run_replica(plan, build_observers(plan), _wrapped_reader(topology, frames, 20), root,
                             chunk_frames=3, encoding="npy")
        return {key.run_id: _read(root, manifest, (key.run_id,)) for key, manifest in result.items()}, plan

    alone, _ = measure(tmp_path / "alone", ["domain"])
    together, _ = measure(tmp_path / "together", ["domain", "other"])
    observed, missing = ObservationState.OBSERVED, ObservationState.MISSING_OBSERVATION
    for values, states in (alone["domain"], together["domain"]):
        np.testing.assert_allclose(values, np.sqrt(2), atol=1e-6)
        assert states.tolist() == [observed] * 3
    np.testing.assert_array_equal(alone["domain"][0], together["domain"][0])
    values, states = together["other"]
    assert float(values[0]) == pytest.approx(0, abs=1e-6)
    assert states.tolist() == [observed, missing, missing]
    # Missing-only replay: the published domain is kept and only the other measurement runs.
    replay, plan = measure(tmp_path / "alone", ["domain", "other"])
    assert {key.run_id for key in plan.ready} == {"domain"} and {key.run_id for key in plan.pending} == {"other"}
    np.testing.assert_array_equal(replay["other"][0], together["other"][0])
    np.testing.assert_array_equal(replay["other"][1], together["other"][1])


def test_fitted_views_are_released_before_the_next_site_set_is_fitted(tmp_path):
    # Four fitted measurements on distinct site sets of one frame: each is built from its own
    # full fitted coordinate array, which must be released before the next set is fitted.
    import gc
    import weakref

    topology = mda.Universe.empty(11, trajectory=True)
    topology.add_TopologyAttr("names", ["F", "F", "F", "A", "A", "B", "B", "C", "C", "D", "D"])
    fit = FitReference(np.arange(3), REFERENCE[:3], np.r_[REFERENCE[:3], np.arange(24.).reshape(8, 3)])
    runs = {name: {"selection": f"name {name}"} for name in "ABCD"} | {"again": {"selection": "name A"}}
    requests = measurement_requests(fitted(runs))
    plan = plan_replica(requests, topology, tmp_path, replica=("s", "r"), trajectory_id="lifetime", fits=fit)
    observers = build_observers(plan)
    alive, shared = [], {}

    def watch(observer):
        update = observer.update

        def checked(frame):
            gc.collect()
            # Every earlier fitted array of this frame is gone, except the one now in use.
            assert all(ref() is None or ref() is frame.positions for ref in alive)
            if not alive or alive[-1]() is not frame.positions:
                shared[frame.ordinal] = shared.get(frame.ordinal, 0) + 1
            alive.append(weakref.ref(frame.positions))
            update(frame)
        observer.update = checked

    for observer in observers:
        if observer.coordinate_role == "fitted":
            watch(observer)
    frames = [np.r_[ROTATED[:3], np.arange(24.).reshape(8, 3) + f] for f in range(3)]
    run_replica(plan, observers, _wrapped_reader(topology, frames, 60), tmp_path, chunk_frames=3, encoding="npy")
    # The two measurements of A share one site set, hence one view; B, C and D have their own.
    assert shared == {0: 4, 1: 4, 2: 4}


def _strand(count, phi=-139., psi=135.):
    """Ideal backbone by natural-extension reference frames (Å, degrees)."""
    def place(a, b, c, bond, angle, torsion):
        bc = (c - b) / np.linalg.norm(c - b)
        normal = np.cross(b - a, bc)
        normal /= np.linalg.norm(normal)
        angle, torsion = np.radians(angle), np.radians(torsion)
        return c + bond * (-np.cos(angle) * bc + np.sin(angle) * (
            np.cos(torsion) * np.cross(normal, bc) + np.sin(torsion) * normal))

    n, ca = np.zeros(3), np.array([1.458, 0, 0])
    c = place(np.array([0, 1., 0]), n, ca, 1.525, 111.2, -60)
    residues = []
    for _ in range(count):
        following = place(n, ca, c, 1.329, 116.2, psi)
        residues.append([n, ca, c, place(following, ca, c, 1.231, 120.5, 180.)])
        next_ca = place(ca, c, following, 1.458, 121.7, 180.)
        n, ca, c = following, next_ca, place(c, following, next_ca, 1.525, 111.2, phi)
    return np.array(residues).reshape(-1, 3)


def test_mkdssp_interchain_sheet_is_invariant_to_periodic_chain_images(tmp_path):
    backend = shutil.which("mkdssp")
    if backend is None:
        pytest.skip("Needs exact full-state mkdssp executable")
    version = subprocess.check_output([backend, "--version"], text=True).split()[-1]
    first = _strand(6)
    axis = (first[-1] - first[0]) / np.linalg.norm(first[-1] - first[0])
    across = np.cross(axis, [0, 0, 1.])
    across /= np.linalg.norm(across)
    turn = 2 * np.outer(across, across) - np.eye(3)
    second = (first - first.mean(0)) @ turn.T + first.mean(0) + 4.4 * np.cross(axis, across) + .5 * axis
    whole = np.r_[first, second] - np.r_[first, second].mean(0) + 15
    topology = mda.Universe.empty(48, n_residues=12, atom_resindex=np.repeat(np.arange(12), 4), trajectory=True)
    topology.add_TopologyAttr("names", ["N", "CA", "C", "O"] * 12)
    topology.add_TopologyAttr("resnames", ["ALA"] * 12)
    topology.add_TopologyAttr("chainIDs", ["A"] * 24 + ["B"] * 24)
    topology.add_TopologyAttr("resids", [*range(1, 7)] * 2)
    topology.add_TopologyAttr("bonds", _backbone_bonds([6, 6]))
    request, = measurement_requests({"analyses": {"structure": {"dssp": {"sheet": {
        "selection": "all", "backend_version": version}}}}})
    # The second chain lies one cell away and the first is split across a face.
    wrapped = whole + np.r_[np.zeros((10, 3)), np.tile([[0, 0, -30.]], (14, 1)), np.tile([[30., 0, 0]], (24, 1))]
    plan = plan_replica((request,), topology, tmp_path, replica=("s", "r"), trajectory_id="sheet")
    manifest = run_replica(plan, build_observers(plan), _wrapped_reader(topology, [whole, wrapped], 30),
                           tmp_path, chunk_frames=2, encoding="npy")[request.key]
    codes = {}
    for chain, residue in [(chain, f"{chain}:ALA:{i}") for chain in "AB" for i in range(1, 7)]:
        values, states = _read(tmp_path, manifest, (chain, residue))
        # Frame support and every assigned state agree between the two images.
        assert states[0] == states[1]
        codes.setdefault(chain, []).append(tuple(DSSP_STATES[int(v)] if state == ObservationState.OBSERVED
                                                 else None for v, state in zip(values.data, states)))
    for chain, rows in codes.items():
        unwrapped, image = zip(*rows)
        assert unwrapped == image
        assert unwrapped.count("E") >= 3, f"chain {chain} must pair across chains: {unwrapped}"

    from mdscope.contracts.statistics import InferencePolicy, ReplicaSource
    from mdscope.statistics.dispatch import infer_configured

    system = census_definition((("chain", 2),))
    source = ReplicaSource(evidence_root(tmp_path, request.key), manifest.binding, system)
    with pytest.MonkeyPatch.context() as patch:
        def forbid_backend(*args, **kwargs):
            pytest.fail("Saved DSSP inference must not run mkdssp")
        patch.setattr(subprocess, "run", forbid_backend)
        rows = list(infer_configured(request, {request.key: {manifest.replica: source}}, InferencePolicy(draws=16)))
    for chain in ("A", "B"):
        sheet = [row.value for row in rows if row.record_kind == "system"
                 and row.group[0] == chain and row.group[2] == "E"]
        assert sum(value == 1 for value in sheet) >= 3


@pytest.mark.parametrize("variant", ["equivalent", "fit", "measurement", "ambiguous"])
def test_saved_rmsd_compares_canonical_fit_and_measured_reference_sites(tmp_path, monkeypatch, variant):
    from mdscope.contracts.statistics import ReplicaSource
    from mdscope.core.provenance import file_digest
    from mdscope.statistics.dispatch import infer_configured

    request, = measurement_requests(fitted({"domain": {"selection": "name M"}}))
    specs = ((np.arange(5), 0), (np.array([4, 2, 3, 0, 1]), 2))

    def build(systems):
        sources = {}
        for index, (order, solvent) in enumerate(specs):
            topology = mda.Universe.empty(5 + solvent, n_residues=5 + solvent,
                                          atom_resindex=np.arange(5 + solvent), trajectory=True)
            topology.add_TopologyAttr("names", list(np.array(["F"] * 3 + ["M"] * 2)[order]) + ["OW"] * solvent)
            topology.add_TopologyAttr("resnames", ["ALA"] * 5 + ["SOL"] * solvent)
            resids = order + 1
            if index and variant == "ambiguous":
                resids[resids == 5] = 4
            topology.add_TopologyAttr("resids", list(resids) + [100, 101][:solvent])
            topology.add_TopologyAttr("chainIDs", ["A"] * 5 + ["W"] * solvent)
            coords = np.vstack((REFERENCE[order], np.full((solvent, 3), 12.)))
            if index and variant in {"fit", "measurement"}:
                changed, = np.flatnonzero(order == (1 if variant == "fit" else 4))
                coords[changed, 2] += .25
            fit_atoms = np.flatnonzero(order < 3)
            fit = FitReference(fit_atoms, coords[fit_atoms], coords)
            replica = (systems[index], f"r{index}")
            root = tmp_path / "-".join(replica)
            plan = plan_replica((request,), topology, root, replica=replica, trajectory_id=str(index), fits=fit)
            xyz = np.vstack((ROTATED[order], np.full((solvent, 3), 14.))).astype(np.float32)
            manifests = run_replica(plan, build_observers(plan),
                                    lambda: topology.copy().load_new(xyz[None], format=MemoryReader),
                                    root, chunk_frames=1, encoding="npy")
            sources[replica] = ReplicaSource(evidence_root(root, request.key), manifests[request.key].binding,
                                             census_definition((("peptide", 1),)))
        return sources

    # The two topologies as replicas of one system, and as two systems.
    within, between = build(("S", "S")), build(("P", "Q"))
    before = {path: file_digest(path) for path in tmp_path.rglob("*") if path.is_file()}
    monkeypatch.setattr(mda, "Universe", lambda *a, **k: pytest.fail("saved RMSD opened raw inputs"))
    if variant == "equivalent":
        rows = list(infer_configured(request, {request.key: within}))
        assert [row.value for row in rows] == pytest.approx([np.sqrt(2)] * 3, abs=1e-6)
        rows = list(infer_configured(request, {request.key: between}, contrasts=(("P", "Q"),)))
        assert [row.value for row in rows] == pytest.approx([np.sqrt(2)] * 4 + [0], abs=1e-6)
    elif variant == "ambiguous":
        for sources in (within, between):
            with pytest.raises(ValueError, match="canonical fit and measurement reference"):
                list(infer_configured(request, {request.key: sources}))
    else:
        # Within a system the correspondence is strict.
        with pytest.raises(ValueError, match="canonical fit and measurement reference sites within S"):
            list(infer_configured(request, {request.key: within}))
        # Between systems each keeps its estimate; only their direct comparison is unsupported.
        rows = list(infer_configured(request, {request.key: between}))
        assert [(row.record_kind, row.system) for row in rows] == [
            ("replica", "P"), ("replica", "Q"), ("system", "P"), ("system", "Q")]
        reported = []
        assert list(infer_configured(request, {request.key: between}, contrasts=(("P", "Q"),),
                                     incompatible=lambda pair, reason: reported.append((pair, reason)))) == rows
        assert reported == [(("P", "Q"), "RMSD needs both systems to publish one canonical fit and measurement "
                                         "correspondence")]
        with pytest.raises(ValueError, match="canonical fit and measurement correspondence"):
            list(infer_configured(request, {request.key: between}, contrasts=(("P", "Q"),)))
    assert before == {path: file_digest(path) for path in tmp_path.rglob("*") if path.is_file()}


def test_fitted_and_source_rows_flushed_within_a_chunk_publish_identical_evidence(tmp_path, monkeypatch):
    # The fitted RMSD and the source-frame gyration rows are flushed every frame within one chunk (#411).
    from mdscope.core.resources import Allowance, flush_frames
    from mdscope.pipeline import streaming

    topology = mda.Universe.empty(5, n_residues=5, atom_resindex=np.arange(5), trajectory=True)
    topology.add_TopologyAttr("names", ["F", "F", "F", "M", "M"])
    topology.add_TopologyAttr("masses", [1.] * 5)
    topology.add_TopologyAttr("bonds", [(0, 1), (0, 2), (0, 3), (3, 4)])
    requests = measurement_requests(fitted({"domain": {"selection": "name M"}}, **{"radius_of_gyration": {
        "whole": {"selection": "all", "weights": "equal"}}}))
    fit = FitReference(np.arange(3), REFERENCE[:3], REFERENCE)
    frames = [ROTATED, ROTATED + 1, ROTATED * 1.5, ROTATED - 2]
    staged = []
    stage = streaming._stage
    monkeypatch.setattr(streaming, "_stage", lambda *args: staged.append(args[2]) or stage(*args))

    def measure(root, allowance):
        plan = plan_replica(requests, topology, root, replica=("s", "r"), trajectory_id="flushed", fits=fit)
        return run_replica(plan, build_observers(plan, allowance), _wrapped_reader(topology, frames, 20), root,
                           chunk_frames=4, encoding="npy", allowance=allowance)

    whole = measure(tmp_path / "whole", Allowance(1 << 30))
    assert not staged
    from mdscope.pipeline import streaming

    probe = Allowance(1 << 30)
    planned = plan_replica(requests, topology, tmp_path / "probe", replica=("s", "r"), trajectory_id="flushed",
                           fits=fit)
    observers = build_observers(planned, probe)
    frame_bytes = sum(observer.frame_bytes for observer in observers)
    # The stream also claims one fitted frame's working set before it sizes the rows.
    probe.needed = max(probe.needed, streaming._fitted_bytes(
        len(planned.table.atom_index), streaming._fitted_images(planned, [o for o in observers
                                                                         if o.coordinate_role == "fitted"])))
    # Retained rows are half of what the reserved tables and the claimed batch leave: one frame here.
    one = Allowance(2 * frame_bytes + probe.reserved + probe.needed + 1)
    assert flush_frames(Allowance(one.total, reserved=probe.reserved, needed=probe.needed), frame_bytes, 4) == 1
    flushed = measure(tmp_path / "flushed", one)
    assert len(staged) == 3
    assert ({key: (m.scientific_id, m.physical_id) for key, m in flushed.items()}
            == {key: (m.scientific_id, m.physical_id) for key, m in whole.items()})


@pytest.mark.parametrize("selection", ["name M", "name W"], ids=["two-sites", "whole-solvent"])
def test_fitted_frame_working_set_is_claimed_before_rows_are_sized(tmp_path, selection):
    # An RMSD of two sites on a 100,000-atom topology: each fitted view still builds one float64
    # matrix for the whole topology (2.4 MB). It is claimed from the allowance before retained rows
    # are sized, so a 1 MiB allowance is refused before any frame is read, and one fitted frame's
    # traced peak stays within the claim, for a small and a topology-wide measured selection.
    import tracemalloc

    from mdscope.core.coordinate_contracts import FrameView
    from mdscope.core.resources import Allowance, MemoryLimitError
    from mdscope.pipeline import streaming

    n = 100_000
    topology = mda.Universe.empty(n, n_residues=n, atom_resindex=np.arange(n), trajectory=True)
    topology.add_TopologyAttr("names", ["F", "F", "F", "M", "M"] + ["W"] * (n - 5))
    topology.add_TopologyAttr("bonds", [(0, 1), (0, 2), (0, 3), (3, 4)])
    request, = measurement_requests(fitted({"domain": {"selection": selection}}))
    reference = np.zeros((n, 3))
    reference[:5] = REFERENCE
    fit = FitReference(np.arange(3), REFERENCE[:3], reference)
    plan = plan_replica((request,), topology, tmp_path, replica=("s", "r"), trajectory_id="big", fits=fit)
    xyz = np.zeros((2, n, 3), dtype=np.float32)
    xyz[:, :5] = ROTATED
    reader = _wrapped_reader(topology, xyz, 40)
    with pytest.raises(MemoryLimitError, match="One fitted frame of 100000 topology atoms"):
        allowance = Allowance(1 << 20)
        run_replica(plan, build_observers(plan, allowance), reader, tmp_path, chunk_frames=2, encoding="npy",
                    allowance=allowance)
    assert not evidence_root(tmp_path, request.key).exists()
    observers = build_observers(plan, Allowance(1 << 26))
    images = streaming._fitted_images(plan, observers)
    claim = streaming._fitted_bytes(n, images)
    box = np.eye(3) * 40
    positions = xyz[0].copy()
    view = FrameView(0, 0, 0., positions, box, "source", True)
    tracemalloc.start()
    for fitted_view, _ in streaming._fitted_views(plan, images, view):
        del fitted_view
    _, peak = tracemalloc.get_traced_memory()
    tracemalloc.stop()
    assert 24 * n <= peak <= claim
    manifests = run_replica(plan, observers, reader, tmp_path, chunk_frames=2, encoding="npy",
                            allowance=Allowance(1 << 26))
    values, states = _read(tmp_path, manifests[request.key], ("domain",))
    assert (states == ObservationState.OBSERVED).all()
