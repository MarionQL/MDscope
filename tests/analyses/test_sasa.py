"""Surface and burial oracles adapted from the reviewed bc10d53 cases."""

from dataclasses import replace
from math import pi

import MDAnalysis as mda
from MDAnalysis.coordinates.memory import MemoryReader
import numpy as np
import pytest

from mdscope.analyses.structure.burial import burial_difference, publish_burial
from mdscope.analyses.structure.sasa import surface_areas
from mdscope.config.runs import bind_measurement_selections, measurement_requests
from mdscope.contracts.outputs import ObservationState
from mdscope.core.evidence_io import iter_evidence, write_evidence
from mdscope.pipeline import streaming
from mdscope.pipeline.observers import build_observers, evidence_root, plan_replica


def test_source_sasa_periodic_sphere_and_matched_burial(tmp_path, monkeypatch):
    topology = mda.Universe.empty(2, n_residues=2, atom_resindex=[0, 1], trajectory=True)
    topology.add_TopologyAttr("names", ["C1", "C2"])
    topology.add_TopologyAttr("elements", ["C", "C"])
    topology.add_TopologyAttr("chainIDs", ["A", "B"])
    topology.add_TopologyAttr("resnames", ["GLC", "GLC"])
    topology.add_TopologyAttr("resids", [1, 1])
    configured = {"analyses": {"structure": {
        "defaults": {"target_selection": "index 0", "n_points": 10000, "probe_radius_A": 1.4},
        "sasa": {"isolated": {"occluder_selection": "index 0"}, "environment": {"occluder_selection": "all"}},
        "sasa_burial": {"environment": {"isolated": "structure.sasa.isolated",
                                        "environment": "structure.sasa.environment"}}}}}
    requests = measurement_requests(configured)
    parents = tuple(next(r for r in requests if r.key.run_id == name and r.key.estimator_id == "sasa")
                    for name in ("isolated", "environment"))
    burial = next(request for request in requests if request.key.estimator_id == "sasa_burial")
    replica = ("case", "replica")
    coords = np.array([[[1, 0, 0], [11, 0, 0]], [[1, 0, 0], [17.9, 0, 0]]], dtype=np.float32)
    opens = []

    def open_reader():
        opens.append(True)
        return topology.copy().load_new(coords, format=MemoryReader,
                                         dimensions=np.tile([20, 20, 20, 90, 90, 90], (2, 1)), dt=10.)

    plan = plan_replica(parents, topology, tmp_path, replica=replica, trajectory_id="cap")
    original = streaming.atomic_json

    def crash(path, checkpoint):
        if checkpoint["next_part"] == 2:
            raise RuntimeError("interrupted SASA stream")
        original(path, checkpoint)

    with monkeypatch.context() as patch:
        patch.setattr(streaming, "atomic_json", crash)
        with pytest.raises(RuntimeError, match="interrupted"):
            streaming.run_replica(plan, build_observers(plan), open_reader, tmp_path, chunk_frames=1, encoding="npy")
    manifests = streaming.run_replica(plan, build_observers(plan), open_reader, tmp_path,
                                      chunk_frames=1, encoding="npy")
    assert len(opens) == 2
    roots = tuple(evidence_root(tmp_path, p.key) for p in parents)
    table, bound = bind_measurement_selections(topology, requests)
    destination = tmp_path / "burial"
    derived = publish_burial(destination, burial, parents, roots, table, bound, encoding="npy")
    assert derived.dependencies == tuple((p.key, manifests[p.key].scientific_id) for p in parents)
    roles = ("isolated_sasa", "environment_sasa")
    values = {role: [] for role in roles}
    for batch in iter_evidence(derived, destination, replica=replica, key=burial.key, window=derived.window,
                               groups=(("A", "A:GLC:1"),), roles=roles, budget_bytes=4 << 20):
        values[batch.role].extend(batch.values[:, 0])
    np.testing.assert_allclose(values["isolated_sasa"], [.3844 * pi] * 2, atol=1e-10)
    np.testing.assert_allclose(burial_difference(np.array(values["isolated_sasa"]),
                                                values["environment_sasa"]), [0, .0961 * pi], atol=.006)
    environment = manifests[parents[1].key]
    original_rows = list(iter_evidence(environment, roots[1], replica=replica, key=parents[1].key,
                                       window=environment.window, groups=(("A", "A:GLC:1"),),
                                       roles=("residue_or_lipid_area",), budget_bytes=4 << 20))
    fields = ("ordinals", "source_indices", "time_ps", "valid")
    merged_grid = replace(original_rows[0].grid, **{
        field: np.concatenate([getattr(b.grid, field) for b in original_rows]) for field in fields})
    one_stripe = replace(original_rows[0], grid=merged_grid, **{
        field: np.ma.concatenate([getattr(b, field) for b in original_rows])
        for field in ("values", "state", "eligible")})
    repacked = tmp_path / "repacked-parent"
    write_evidence(repacked, (one_stripe,), parents[1], encoding="npy")
    assert publish_burial(tmp_path / "repacked-burial", burial, parents, (roots[0], repacked),
                          table, bound, encoding="npy").scientific_id == derived.scientific_id

    shifted = tmp_path / "shifted-parent"
    changed = replace(one_stripe, grid=replace(merged_grid, time_ps=merged_grid.time_ps + .25))
    write_evidence(shifted, (changed,), parents[1], encoding="npy")
    with pytest.raises(ValueError, match="exact source frame and time coverage"):
        publish_burial(tmp_path / "shifted-burial", burial, parents, (roots[0], shifted),
                       table, bound, encoding="npy")
    assert not (tmp_path / "shifted-burial").exists()

    for wrong in ((parents[1], parents[0]), (burial, parents[1]), (parents[0], parents[0])):
        with pytest.raises(ValueError, match="exact isolated and environment SASA parents"):
            publish_burial(tmp_path / "wrong-parent", burial, wrong, roots, table, bound, encoding="npy")
    with pytest.raises(ValueError, match="exact isolated and environment SASA parents"):
        publish_burial(tmp_path / "wrong-parent", replace(burial, key=replace(burial.key, run_id="isolated")),
                       parents, roots, table, bound, encoding="npy")
    assert not (tmp_path / "wrong-parent").exists()

    invalid_options = tuple((key, "1.5" if key == "probe_radius_A" else value)
                            for key, value in parents[0].criterion_values)
    with pytest.raises(ValueError, match="radii and probe"):
        publish_burial(tmp_path / "mismatched", burial,
                       (replace(parents[0], criterion_values=invalid_options), parents[1]), roots, table, bound,
                       encoding="npy")
    assert not (tmp_path / "mismatched").exists()


def test_bonded_lipid_weighting_and_incomplete_residue(tmp_path):
    topology = mda.Universe.empty(4, n_residues=4, atom_resindex=[0, 1, 2, 3], trajectory=True)
    # Two fragments of unequal size, each composed of distinct residues.
    topology.add_TopologyAttr("names", ["C"] * 4)
    topology.add_TopologyAttr("elements", ["C"] * 4)
    topology.add_TopologyAttr("bonds", [(0, 1), (1, 2)])
    topology.add_TopologyAttr("chainIDs", ["sugar"] * 4)
    replica = ("case", "r")
    request, = measurement_requests({"analyses": {"structure": {"sasa": {"default": {"target_selection": "all",
                                                           "grouping": "molecular_type"}}}}})
    plan = plan_replica((request,), topology, tmp_path, replica=replica, trajectory_id="groups",
                        species_anchors={"lipid": np.array([0, 3]), "sterol": np.array([], dtype=np.int64)})
    coords = np.array([[[0., 0, 0], [10, 0, 0], [20, 0, 0], [30, 0, 0]]], dtype=np.float32)

    def reader():
        return topology.copy().load_new(coords, format=MemoryReader)

    result = streaming.run_replica(plan, build_observers(plan), reader, tmp_path, chunk_frames=1, encoding="npy")
    manifest = result[request.key]
    batch, = iter_evidence(manifest, evidence_root(tmp_path, request.key), replica=replica, key=request.key,
                           window=manifest.window, groups=(("lipid",),), roles=("residue_or_lipid_area",),
                           budget_bytes=4 << 20)
    assert float(batch.values[0, 0]) == pytest.approx(2 * .3844 * pi)
    # A declared lipid type without molecules is an absent population, not a missing observation.
    assert [stream.group for stream in manifest.streams] == [("lipid",), ("sterol",)]
    absent, = iter_evidence(manifest, evidence_root(tmp_path, request.key), replica=replica, key=request.key,
                            window=manifest.window, groups=(("sterol",),), roles=("residue_or_lipid_area",),
                            budget_bytes=4 << 20)
    assert absent.state[0, 0] == ObservationState.ABSENT_POPULATION and not absent.eligible[0, 0]

    incomplete = mda.Universe.empty(2, n_residues=1, atom_resindex=[0, 0], trajectory=True)
    incomplete.add_TopologyAttr("names", ["C1", "O5"])
    incomplete.add_TopologyAttr("elements", ["C", "O"])
    incomplete.add_TopologyAttr("chainIDs", ["sugar"] * 2)
    incomplete.add_TopologyAttr("resnames", ["GLC"])
    incomplete.add_TopologyAttr("resids", [1])
    single, = measurement_requests({"analyses": {"structure": {"sasa": {"default": {"target_selection": "name C1"}}}}})
    root = tmp_path / "incomplete"
    missing = plan_replica((single,), incomplete, root, replica=replica, trajectory_id="partial")

    def incomplete_reader():
        return incomplete.copy().load_new(coords[:, :2], format=MemoryReader)

    manifest = streaming.run_replica(missing, build_observers(missing), incomplete_reader, root,
                                     chunk_frames=1, encoding="npy")[single.key]
    batch, = iter_evidence(manifest, evidence_root(root, single.key), replica=replica, key=single.key,
                           window=manifest.window, groups=(("sugar", "sugar:GLC:1"),), roles=("residue_or_lipid_area",),
                           budget_bytes=4 << 20)
    assert batch.state[0, 0] == ObservationState.MISSING_OBSERVATION


def test_empty_targets_and_eligible_atom_policy(tmp_path):
    residue = mda.Universe.empty(3, n_residues=1, atom_resindex=[0, 0, 0], trajectory=True)
    residue.add_TopologyAttr("names", ["C1", "O5", "H1"])
    residue.add_TopologyAttr("elements", ["C", "O", "H"])
    residue.add_TopologyAttr("chainIDs", ["sugar"] * 3)
    residue.add_TopologyAttr("resnames", ["GLC"])
    residue.add_TopologyAttr("resids", [1])
    coords = np.array([[[0., 0, 0], [1.4, 0, 0], [-1, 0, 0]]], dtype=np.float32)
    replica = ("case", "r")

    def run(policy, selection):
        request, = measurement_requests({"analyses": {"structure": {"sasa": {"default": {
            "target_selection": selection, "eligible_atoms": policy}}}}})
        root = tmp_path / f"{policy}-{len(selection)}"
        plan = plan_replica((request,), residue, root, replica=replica, trajectory_id="policy")
        manifest = streaming.run_replica(plan, build_observers(plan),
                                         lambda: residue.copy().load_new(coords, format=MemoryReader),
                                         root, chunk_frames=1, encoding="npy")[request.key]
        batch, = iter_evidence(manifest, evidence_root(root, request.key), replica=replica, key=request.key,
                               window=manifest.window, groups=(("sugar", "sugar:GLC:1"),),
                               roles=("residue_or_lipid_area",), budget_bytes=4 << 20)
        return batch.state[0, 0]

    # Hydrogens excluded by policy are not required; omitted required atoms stay unavailable.
    assert run("heavy", "not element H") == ObservationState.OBSERVED
    assert run("all", "not element H") == ObservationState.MISSING_OBSERVATION
    assert run("heavy", "name C1") == ObservationState.MISSING_OBSERVATION
    with pytest.raises(ValueError, match="'heavy' eligible-atom policy"):
        run("heavy", "all")
    with pytest.raises(ValueError, match="eligible_atoms must be one of"):
        measurement_requests({"analyses": {"structure": {"sasa": {"default": {"target_selection": "all", "eligible_atoms": "polar"}}}}})
    # An empty target population is refused before any frame is read.
    with pytest.raises(ValueError, match="'target' matched zero atoms"):
        run("all", "name ZZZ")


def test_one_frame_scan_over_every_occluder_is_claimed_from_the_allowance(tmp_path):
    # 20,000 one-atom occluders in a triclinic cell, the target crowded by 300 of them: one frame's
    # scan (gathered coordinates, displacements and their minimum-image temporaries, the FreeSASA
    # lists) stays within the batch SASA claims, and an allowance that cannot hold it is refused
    # before the observer is built.
    import tracemalloc

    from mdscope.analyses.structure import sasa
    from mdscope.core.coordinate_contracts import FrameView
    from mdscope.core.resources import Allowance, MemoryLimitError

    n = 20_000
    topology = mda.Universe.empty(n, n_residues=n, atom_resindex=np.arange(n), trajectory=True)
    for attribute, values in (("names", ["C1"] * n), ("elements", ["C"] * n), ("chainIDs", ["A"] * n),
                              ("resnames", ["GLC"] * n), ("resids", np.arange(1, n + 1))):
        topology.add_TopologyAttr(attribute, values)
    configured = {"analyses": {"structure": {"sasa": {"crowd": {
        "target_selection": "index 0", "occluder_selection": "all", "n_points": 100}}}}}
    request, = (r for r in measurement_requests(configured) if r.key.estimator_id == "sasa")
    plan = plan_replica((request,), topology, tmp_path, replica=("case", "replica"), trajectory_id="crowd")
    with pytest.raises(MemoryLimitError, match="SASA scan of one frame over 20000 occluders.*occluder selection"):
        build_observers(plan, Allowance(sasa.OCCLUDER_BYTES * n))
    allowance = Allowance(1 << 26)
    observer, = build_observers(plan, allowance)
    rng = np.random.default_rng(0)
    positions = rng.uniform(0, 60, (n, 3))
    positions[1:301] = positions[0] + rng.uniform(-2, 2, (300, 3))
    box = np.array([[95., 0, 0], [30, 90, 0], [10, 20, 90]])
    view = FrameView(0, 0, 0., positions, box, "source", True)
    tracemalloc.start()
    observer.update(view)
    _, peak = tracemalloc.get_traced_memory()
    tracemalloc.stop()
    assert observer.rows[-1][0] is not None
    assert peak <= sasa.OCCLUDER_BYTES * n <= allowance.needed


def test_a_stream_without_an_explicit_allowance_flushes_against_the_observers_own(tmp_path):
    # SASA charges its scan to the allowance its observers were built from; a stream started without
    # one must hold its rows within that same allowance, not a freshly detected one.
    from mdscope.core.resources import Allowance

    topology = mda.Universe.empty(2, n_residues=2, atom_resindex=[0, 1], trajectory=True)
    for attribute, values in (("names", ["C1", "C2"]), ("elements", ["C", "C"]), ("chainIDs", ["A", "B"]),
                              ("resnames", ["GLC", "GLC"]), ("resids", [1, 2])):
        topology.add_TopologyAttr(attribute, values)
    configured = {"analyses": {"structure": {"sasa": {"pair": {
        "target_selection": "all", "occluder_selection": "all", "n_points": 100}}}}}
    request, = (r for r in measurement_requests(configured) if r.key.estimator_id == "sasa")
    plan = plan_replica((request,), topology, tmp_path, replica=("case", "replica"), trajectory_id="own")
    coords = np.array([[[1, 0, 0], [11, 0, 0]]] * 6, dtype=np.float32)
    allowance = Allowance(1 << 20)
    observers = build_observers(plan, allowance)
    assert all(observer.allowance is allowance for observer in observers)
    streaming.run_replica(plan, observers, lambda: topology.copy().load_new(
        coords, format=MemoryReader, dimensions=np.tile([20, 20, 20, 90, 90, 90], (6, 1))), tmp_path,
        chunk_frames=3, encoding="npy")
    assert allowance.held == 3 * sum(observer.frame_bytes for observer in observers)


def _cap_exposed(radius, other, distance):
    """Analytic exposed area of a sphere overlapped by one other sphere."""
    height = radius - (distance ** 2 + radius ** 2 - other ** 2) / (2 * distance)
    return 4 * pi * radius ** 2 - 2 * pi * radius * height


@pytest.mark.parametrize("box", ([20., 20., 20., 90., 90., 90.], [20., 20., 24., 70., 80., 60.]))
def test_surface_areas_across_a_periodic_face_match_the_analytic_cap_in_every_image(box):
    """A target and an occluder on opposite sides of a face occlude as in the whole configuration.

    Each atom is moved by arbitrary, unrelated lattice translations, including thousands of cells: the
    area depends only on the minimum-image neighborhood, never on the stored image or its magnitude.
    """
    import freesasa

    from MDAnalysis.lib.mdamath import triclinic_vectors

    from mdscope.core.periodic import PeriodicCell

    parameters = freesasa.Parameters()
    parameters.setAlgorithm(freesasa.ShrakeRupley)
    parameters.setNPoints(20000)
    parameters.setProbeRadius(1.4)
    cell = PeriodicCell(triclinic_vectors(box).astype(float))
    radii = np.array([1.7, 1.52])
    inflated = radii + 1.4
    # Whole pair straddling the first face; the reference is the same pair with no cell at all.
    bond = np.array([3.4, .7, -.4])
    target = np.array([.02, .4, .4]) @ cell.box
    whole = np.array([target, target - bond])
    assert (whole[0] @ cell.inverse)[0] > 0 > (whole[1] @ cell.inverse)[0]
    distance = float(np.linalg.norm(bond))
    expected = [_cap_exposed(inflated[0], inflated[1], distance), _cap_exposed(inflated[1], inflated[0], distance)]
    isolated = surface_areas(whole, radii, np.array([0, 1]), parameters)
    np.testing.assert_allclose(isolated, expected, rtol=4e-3)
    rng = np.random.default_rng(7)
    for scale in (0, 1, 3, 4000):
        images = rng.integers(-scale, scale + 1, size=(2, 3)) @ cell.box
        stored = whole + images
        periodic = surface_areas(stored, radii, np.array([0, 1]), parameters, cell)
        np.testing.assert_allclose(periodic, isolated, rtol=1e-6, atol=1e-6)
        # The occluder is across the face from the target in the wrapped representation.
        wrapped = cell.wrap(stored)
        assert np.linalg.norm(wrapped[0] - wrapped[1]) > 3 * distance
        np.testing.assert_allclose(surface_areas(wrapped, radii, np.array([0, 1]), parameters, cell),
                                   isolated, rtol=1e-6, atol=1e-6)
    # Without a cell the stored wrapped pair is two isolated spheres, which is what a nonperiodic frame means.
    np.testing.assert_allclose(surface_areas(cell.wrap(whole), radii, np.array([0, 1]), parameters),
                               4 * pi * inflated ** 2)


def test_sasa_observer_derives_periodicity_from_the_recorded_cell(tmp_path):
    """The observer has no periodicity switch: a recorded cell makes neighborhoods periodic."""
    topology = mda.Universe.empty(2, n_residues=2, atom_resindex=[0, 1], trajectory=True)
    topology.add_TopologyAttr("names", ["C1", "C2"])
    topology.add_TopologyAttr("elements", ["C", "C"])
    topology.add_TopologyAttr("chainIDs", ["A", "B"])
    topology.add_TopologyAttr("resnames", ["GLC", "GLC"])
    topology.add_TopologyAttr("resids", [1, 1])
    request, = measurement_requests({"analyses": {"structure": {"sasa": {"environment": {
        "target_selection": "index 0", "occluder_selection": "all", "n_points": 10000}}}}})
    with pytest.raises(ValueError, match="no longer accepted"):
        measurement_requests({"analyses": {"structure": {"sasa": {"environment": {
            "target_selection": "index 0", "periodic": True}}}}})
    replica = ("case", "replica")
    # The same physical pair, 3.1 Å apart across x = 0, stored whole, split and lattice-translated.
    coords = np.array([[[1, 0, 0], [-2.1, 0, 0]], [[1, 0, 0], [17.9, 0, 0]], [[-199, 40, 0], [17.9, -60, 20]]],
                      dtype=np.float32)
    values = {}
    for name, dimensions in (("cell", np.tile([20, 20, 20, 90, 90, 90], (3, 1))), ("none", None)):
        root = tmp_path / name
        plan = plan_replica((request,), topology, root, replica=replica, trajectory_id=name)

        def reader(dimensions=dimensions):
            return topology.copy().load_new(coords, format=MemoryReader, dimensions=dimensions, dt=10.)

        manifest = streaming.run_replica(plan, build_observers(plan), reader, root, chunk_frames=2,
                                         encoding="npy")[request.key]
        values[name] = np.concatenate([batch.values[:, 0] for batch in iter_evidence(
            manifest, evidence_root(root, request.key), replica=replica, key=request.key, window=manifest.window,
            groups=(("A", "A:GLC:1"),), roles=("residue_or_lipid_area",), budget_bytes=4 << 20)])
    occluded = _cap_exposed(3.1, 3.1, 3.1) / 100
    np.testing.assert_allclose(values["cell"], occluded, rtol=5e-3)
    np.testing.assert_allclose(values["cell"], values["cell"][0], rtol=1e-6)
    # Without a cell only the whole frame overlaps; the split frames are isolated configurations.
    np.testing.assert_allclose(values["none"], [values["cell"][0], .3844 * pi, .3844 * pi], rtol=1e-6)
