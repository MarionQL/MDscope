"""Alignment isolation in a periodic homodimer: every fit starts from source coordinates.

Two identical five-residue protomers, A and B, form a C2 dimer. The trajectory
combines four motions, each with a closed form:

* the whole dimer turns and translates rigidly, crossing every periodic face;
* B turns and slides rigidly relative to A, with no internal deformation;
* from frame ``DEFORMED`` on, one site of A moves, deforming A alone;
* coordinates are stored wrapped atom by atom, so protomers are split by faces.

Oracles use the generating (unwrapped) coordinates and an independent
least-squares superposition, so they owe nothing to the stream's
reconstruction. A fit on B alone sees a rigid B (zero RMSD and RMSF) while B
moves relative to A; a dimer fit sees that relative motion; source-frame
geometry is unchanged by any fit; and runs and fits declared in another order
produce identical evidence.
"""
import MDAnalysis as mda
from MDAnalysis.analysis.align import rotation_matrix
from MDAnalysis.coordinates.memory import MemoryReader
import numpy as np
import pytest

from mdscope.contracts.outputs import ObservationState
from mdscope.config.runs import measurement_path, measurement_requests
from mdscope.core.evidence_io import iter_evidence
from mdscope.pipeline.observers import build_observers, evidence_root, plan_replica
from mdscope.pipeline.runner import fit_reference
from mdscope.pipeline.streaming import run_replica

BOX, FRAMES, DEFORMED = 40., 12, 6
PROTOMER = np.array([[0., 0., 0.], [3.8, 0., 0.], [5.2, 3.5, 0.], [4.1, 6.4, 2.1], [1.0, 7.0, 3.9]])
CENTER = np.array([12., 6., 4.])
# B is A turned by π about the z axis through the dimer center: an exact C2 homodimer.
REFERENCE = np.r_[PROTOMER + [10., 2., 2.], (PROTOMER + [10., 2., 2.] - CENTER) @ np.diag([-1., -1., 1.]) + CENTER]
A, B = np.arange(5), np.arange(5, 10)
FITS = {"protomer_a": "chainID A and name CA", "protomer_b": "chainID B and name CA", "dimer": "name CA"}
RUNS = {
    "rmsd": {"a_self": ("chainID A", "protomer_a"), "b_self": ("chainID B", "protomer_b"),
             "b_in_dimer": ("chainID B", "dimer"), "b_in_a": ("chainID B", "protomer_a")},
    "rmsf": {"b_self": ("chainID B and name CA", "protomer_b"), "b_in_dimer": ("chainID B and name CA", "dimer")},
}
SOURCE = {"radius_of_gyration": {"b_source": {"selection": "chainID B", "weights": "equal"}}}
GEOMETRY = {"endpoint_distance": {"protomer_separation": {"sites": ["chainID A", "chainID B"]}}}


def turn(angle, axis):
    """Rotation by ``angle`` about a unit ``axis`` (Rodrigues)."""
    axis = np.asarray(axis, dtype=float) / np.linalg.norm(axis)
    k = np.array([[0, -axis[2], axis[1]], [axis[2], 0, -axis[0]], [-axis[1], axis[0], 0]])
    return np.eye(3) + np.sin(angle) * k + (1 - np.cos(angle)) * k @ k


def generating(frame):
    """The unwrapped dimer: B's rigid motion relative to A, A's deformation, then the global rigid motion."""
    x = REFERENCE.copy()
    b_center = x[B].mean(axis=0)
    x[B] = (x[B] - b_center) @ turn(.15 * frame, [.3, .2, 1.]).T + b_center + [.5 * frame, -.2 * frame, .1 * frame]
    if frame >= DEFORMED:
        x[2] += [0., 0., .3 * (frame - DEFORMED + 1)]
    center = x.mean(axis=0)
    return (x - center) @ turn(.4 * frame, [1., 1., .5]).T + center + [7.3 * frame, -5.1 * frame, 3.7 * frame]


def stored(frame):
    """Each atom wrapped into the primary cell on its own: protomers straddle faces."""
    return generating(frame) % BOX


def superposed(frame, fit, measured):
    """Measured sites after an independent least-squares superposition of the fit sites onto the reference."""
    x = generating(frame)
    mobile_center, target_center = x[fit].mean(axis=0), REFERENCE[fit].mean(axis=0)
    rotation, _ = rotation_matrix(x[fit] - mobile_center, REFERENCE[fit] - target_center)
    return (x[measured] - mobile_center) @ rotation.T + target_center


def rms(delta):
    return float(np.sqrt(np.mean(np.sum(delta ** 2, axis=-1))))


def topology():
    universe = mda.Universe.empty(10, n_residues=10, atom_resindex=np.arange(10), trajectory=True)
    universe.add_TopologyAttr("names", ["CA"] * 10)
    universe.add_TopologyAttr("chainIDs", ["A"] * 5 + ["B"] * 5)
    universe.add_TopologyAttr("resnames", ["ALA", "GLY", "SER", "LEU", "VAL"] * 2)
    universe.add_TopologyAttr("resids", [1, 2, 3, 4, 5] * 2)
    universe.add_TopologyAttr("masses", [1.] * 10)
    universe.add_TopologyAttr("bonds", [(i, i + 1) for i in (0, 1, 2, 3, 5, 6, 7, 8)])
    universe.atoms.positions = REFERENCE
    return universe


def document(runs=RUNS, fits=FITS, *, reverse=False):
    """The study's fits and runs; ``reverse`` declares every mapping in the opposite order."""
    order = (lambda items: list(items)[::-1]) if reverse else list
    structure = {estimator: {run: {"selection": selection, "fit": fit}
                             for run, (selection, fit) in order(named.items())}
                 for estimator, named in order(runs.items())}
    structure.update(SOURCE)
    return {"fits": {name: {"selection": selection} for name, selection in order(fits.items())},
            "analyses": dict(order({"structure": dict(order(structure.items())), "geometry": GEOMETRY}.items()))}


def execute(root, configured, chunk_frames=5, dimensions=None):
    """One replica bound as the runner binds it; every measurement's decoded values and states by path."""
    universe = topology()
    requests = {measurement_path(request): request for request in measurement_requests(configured)}
    by_name = {name: fit_reference(spec["selection"], universe, None, f"fits.{name}")
               for name, spec in configured["fits"].items()}
    named = {(estimator, run): spec["fit"] for estimator, runs in configured["analyses"]["structure"].items()
             for run, spec in runs.items() if "fit" in spec}
    fits = {request.key: by_name[named[request.key.estimator_id, request.key.run_id]]
            for request in requests.values() if request.coordinate_role == "fitted"}
    plan = plan_replica(tuple(requests.values()), universe, root, replica=("dimer", "r1"),
                        trajectory_id="dimer", fits=fits)
    coordinates = np.stack([stored(frame) for frame in range(FRAMES)])

    def reader():
        cells = np.tile([BOX] * 3 + [90.] * 3, (FRAMES, 1)) if dimensions is None else dimensions
        return topology().load_new(coordinates, format=MemoryReader, dimensions=cells, dt=10.)

    manifests = run_replica(plan, build_observers(plan), reader, root, chunk_frames=chunk_frames, encoding="npy")
    out = {}
    for path, request in requests.items():
        manifest = manifests[request.key]
        for stream in manifest.streams:
            stripes = list(iter_evidence(manifest, evidence_root(root, request.key), replica=manifest.replica,
                                         key=request.key, window=manifest.window, groups=(stream.group,),
                                         roles=(stream.role,), budget_bytes=4 << 20))
            out[path, stream.role, stream.group] = (
                np.ma.concatenate([batch.values[:, 0] for batch in stripes]).filled(np.nan),
                np.concatenate([batch.state[:, 0] for batch in stripes]))
    return requests, plan, out


def series(values, path):
    """The single-group series of one measurement."""
    found = [value for (name, _, _), value in values.items() if name == path]
    assert len(found) == 1, path
    return found[0][0]


def rmsf_sites(values, path):
    """Per residue fitted site coordinates of one RMSF run, frames × residues × xyz."""
    rows = sorted((int(group[1].rsplit(":", 1)[1]), value[0]) for (name, _, group), value in values.items()
                  if name == path)
    return np.stack([np.asarray(value, dtype=float).reshape(FRAMES, 3) for _, value in rows], axis=1)


@pytest.fixture(scope="module")
def measured(tmp_path_factory):
    return execute(tmp_path_factory.mktemp("dimer"), document())


def test_the_fixture_crosses_faces_and_separates_relative_motion_from_deformation():
    for frame in range(1, FRAMES):
        x = generating(frame)
        assert not np.allclose(x % BOX, x), "the dimer leaves the primary cell"
        # B stays rigid: its internal distances never change.
        np.testing.assert_allclose(np.linalg.norm(x[B][:, None] - x[B][None], axis=2),
                                   np.linalg.norm(REFERENCE[B][:, None] - REFERENCE[B][None], axis=2), atol=1e-9)
    # Some stored frame splits each protomer across a face.
    assert any(np.ptp(stored(frame)[chain], axis=0).max() > BOX / 2 for frame in range(FRAMES) for chain in (A, B))


def test_each_fit_measures_its_own_closed_form(measured):
    _, plan, values = measured
    assert len(plan.fits) == 3
    expected = {
        "a_self": [rms(superposed(f, A, A) - REFERENCE[A]) for f in range(FRAMES)],
        "b_self": [0.] * FRAMES,
        "b_in_dimer": [rms(superposed(f, np.r_[A, B], B) - REFERENCE[B]) for f in range(FRAMES)],
        "b_in_a": [rms(superposed(f, A, B) - REFERENCE[B]) for f in range(FRAMES)],
    }
    for run, oracle in expected.items():
        np.testing.assert_allclose(series(values, f"structure.rmsd.{run}"), oracle, atol=2e-4, err_msg=run)
    # A is rigid before DEFORMED: its own fit sees nothing, the dimer fit sees B's relative motion.
    assert np.allclose(expected["a_self"][:DEFORMED], 0, atol=1e-9)
    assert min(expected["a_self"][DEFORMED:]) > .01
    assert min(expected["b_in_dimer"][1:]) > .1
    # Relative protomer motion with no deformation is invisible to the protomer's own fit only.
    assert min(expected["b_in_a"][1:]) > .1


def test_per_protomer_and_dimer_relative_rmsf_differ_as_the_motions_require(measured):
    _, _, values = measured
    own = rmsf_sites(values, "structure.rmsf.b_self")
    np.testing.assert_allclose(own, np.broadcast_to(REFERENCE[B], own.shape), atol=2e-4)
    dimer = rmsf_sites(values, "structure.rmsf.b_in_dimer")
    oracle = np.stack([superposed(f, np.r_[A, B], B) for f in range(FRAMES)])
    np.testing.assert_allclose(dimer, oracle, atol=2e-4)
    assert np.sqrt(np.sum(np.var(dimer, axis=0), axis=1)).min() > .1


def test_source_frame_measurements_ignore_every_fit(tmp_path, measured):
    _, _, together = measured
    _, _, source_only = execute(tmp_path, document(runs={}, fits={}))
    for path in ("structure.radius_of_gyration.b_source", "geometry.endpoint_distance.protomer_separation"):
        np.testing.assert_array_equal(series(source_only, path), series(together, path))
    gyration = [float(np.sqrt(np.mean(np.sum((x[B] - x[B].mean(axis=0)) ** 2, axis=1))))
                for x in map(generating, range(FRAMES))]
    np.testing.assert_allclose(series(together, "structure.radius_of_gyration.b_source"), gyration, atol=2e-4)
    separation = [float(np.linalg.norm(x[B].mean(axis=0) - x[A].mean(axis=0))) for x in map(generating, range(FRAMES))]
    np.testing.assert_allclose(series(together, "geometry.endpoint_distance.protomer_separation"), separation,
                               atol=2e-4)


def test_one_fit_alone_equals_the_same_fit_among_others(tmp_path, measured):
    _, _, together = measured
    alone = document({"rmsd": {"b_self": RUNS["rmsd"]["b_self"]}}, {"protomer_b": FITS["protomer_b"]})
    _, _, single = execute(tmp_path, alone, chunk_frames=3)
    np.testing.assert_array_equal(series(single, "structure.rmsd.b_self"), series(together, "structure.rmsd.b_self"))


def test_declaration_order_changes_neither_identity_nor_evidence(tmp_path, measured):
    requests, plan, values = measured
    swapped_requests, swapped_plan, swapped = execute(tmp_path, document(reverse=True), chunk_frames=4)
    assert {path: request.key for path, request in swapped_requests.items()} == {
        path: request.key for path, request in requests.items()}
    assert {key: swapped_plan.fit_ids[key] for key in swapped_plan.fit_ids} == dict(plan.fit_ids)
    assert swapped.keys() == values.keys()
    for name, (series_values, states) in values.items():
        np.testing.assert_array_equal(swapped[name][0], series_values, err_msg=str(name))
        np.testing.assert_array_equal(swapped[name][1], states, err_msg=str(name))


def test_a_degenerate_recorded_cell_leaves_only_its_frame_unsupported(tmp_path, measured):
    """Valid lengths with impossible angles give MDAnalysis a zero cell: no fit can place an image in it."""
    _, _, intact = measured
    dimensions = np.tile([BOX] * 3 + [90.] * 3, (FRAMES, 1))
    dimensions[4, 3:] = [90., 90., 0.]
    _, _, damaged = execute(tmp_path, document(), dimensions=dimensions)
    assert damaged.keys() == intact.keys()
    others = np.arange(FRAMES) != 4
    for name, (values, states) in damaged.items():
        assert np.all(states[4] == ObservationState.MISSING_OBSERVATION), name
        np.testing.assert_array_equal(values[others], intact[name][0][others], err_msg=str(name))
        np.testing.assert_array_equal(states[others], intact[name][1][others], err_msg=str(name))
