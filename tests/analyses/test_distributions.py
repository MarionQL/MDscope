"""Independent Cartesian and radial reference arithmetic on canonical saved evidence."""

from dataclasses import asdict, replace
import json
from math import pi

import MDAnalysis as mda
from MDAnalysis.coordinates.memory import MemoryReader
import numpy as np
import pytest

from mdscope.analyses.distributions.density import CartesianDensity, weighted_cartesian_bins
from mdscope.analyses.distributions.rdf import radial_exposure
from mdscope.config.runs import measurement_requests
from mdscope.contracts.outputs import ObservationState
from mdscope.contracts.statistics import InferencePolicy, ReplicaSource
from mdscope.core import evidence_io
from mdscope.core.evidence_io import iter_evidence, verify_evidence, write_evidence
from mdscope.core.resources import Allowance, MemoryLimitError
from mdscope.pipeline.observers import build_observers, evidence_root, plan_replica
from mdscope.pipeline import streaming
from mdscope.pipeline.persisted_inputs import validate_saved_evidence
from mdscope.pipeline.streaming import run_replica
from mdscope.statistics.common import draw_key, draw_rng
from mdscope.statistics.distributions import infer_distributions
from tests.system_definitions import census_definition
from tests.core.test_evidence_bounds import _forge, _resign_manifest
from analysis_runs import nested

OBSERVED = ObservationState.OBSERVED
ABSENT = ObservationState.ABSENT_POPULATION
MISSING = ObservationState.MISSING_OBSERVATION
INVALID = ObservationState.INVALID_DENOMINATOR
REPLICA = ("one", "r1")
BOX = [20., 20., 20., 90., 90., 90.]
POSITIONS = np.array([
    [10, 10, 10], [11, 10, 10], [10, 13, 10], [10, 15, 10],
    [3, 3, 8], [17, 3, 8], [3, 17, 12], [17, 17, 12],
], dtype=np.float32)


def fixture():
    u = mda.Universe.empty(len(POSITIONS), n_residues=len(POSITIONS), atom_resindex=np.arange(len(POSITIONS)),
                           trajectory=True)
    u.add_TopologyAttr("names", ["T", "W1", "W2", "W3", "P", "P", "P", "P"])
    u.add_TopologyAttr("masses", [12., 1., 2., 3., 31., 31., 31., 31.])
    u.atoms.positions = POSITIONS
    u.dimensions = BOX
    return u


def requests(**runs):
    return measurement_requests({"analyses": nested("distributions", runs)})


def density(estimator, edges, **options):
    return {"estimator": estimator, "edges_A": edges, "population": "name W*", **options}


def rdf(**options):
    return {"estimator": "rdf", "edges_A": [[0, 2, 4, 6, 8]], "target": "name T", "partner": "name W*",
            "reference": "bulk", "partner_name": "water", **options}


def stream(reqs, root, *, xyz=None, boxes=None, planned=None, topology=fixture, species=None, chunk=2,
           replica=REPLICA, encoding="npy", allowance=None):
    xyz = np.asarray([POSITIONS] if xyz is None else xyz)
    boxes = np.asarray([BOX] * len(xyz) if boxes is None else boxes)
    plan = planned or plan_replica(reqs, topology(), root, replica=replica, trajectory_id="synthetic",
                                  species_anchors=species)
    opened = lambda: topology().load_new(xyz, format=MemoryReader, dimensions=boxes, dt=5.)
    return plan, run_replica(plan, build_observers(plan, allowance), opened, root, chunk_frames=chunk,
                             encoding=encoding, allowance=allowance)


def read(root, manifest, role, group=None):
    group = group or manifest.streams[0].group
    batches = list(iter_evidence(manifest, evidence_root(root, manifest.binding.key), replica=manifest.replica,
                                 key=manifest.binding.key, window=manifest.window,
                                 groups=(group,), roles=(role,), budget_bytes=8 << 20))
    return np.ma.concatenate([batch.values[:, 0] for batch in batches]), np.concatenate(
        [batch.state[:, 0] for batch in batches])


@pytest.mark.parametrize("rank", [1, 2, 3])
def test_nonuniform_bins_exposures_mass_and_wrapping(tmp_path, rank):
    edges = [[-4, 0, 2, 4], [-4, 1, 6], [-2, 1, 3]][:rank]
    name = f"density_{rank}d"
    subset = "name W1 W2 W3"
    options = {"axis": "x"} if rank == 1 else {}
    reqs = requests(number=density(name, edges, population=subset, **options),
                    mass=density(name, edges, population=subset, weighting="mass", **options))
    xyz = np.stack([POSITIONS, POSITIONS + [20, -40, 20]])
    _, done = stream(reqs, tmp_path, xyz=xyz)
    # Independent bin reference from exact centered coordinates (1,0,0), (0,3,0), (0,5,0).
    indexes = [(1,), (1,), (1,)] if rank == 1 else (
        [(1, 0), (1, 1), (1, 1)] if rank == 2 else [(1, 0, 0), (1, 1, 0), (1, 1, 0)])
    expected_shape = tuple(len(edge) - 1 for edge in edges)
    widths = [[4, 2, 2], [5, 5], [3, 2]][:rank]
    for req in reqs:
        manifest = done[req.key]
        values, state = read(tmp_path, manifest, "bin_weight")
        measures, _ = read(tmp_path, manifest, "bin_measure")
        expected = np.zeros(expected_shape)
        for ix, w in zip(indexes, [1, 2, 3] if req.key.run_id == "mass" else [1, 1, 1], strict=True):
            expected[ix] += w
        physical = np.array([np.prod([widths[i][j] for i, j in enumerate(ix)])
                             for ix in np.ndindex(expected_shape)]).reshape(expected_shape)
        physical = physical * (0.4 if rank == 1 else .01 if rank == 2 else .001)
        np.testing.assert_array_equal(values, [expected, expected])
        np.testing.assert_array_equal(state, OBSERVED)
        np.testing.assert_allclose(measures, [physical, physical])


def test_framewise_density_mean_and_support(tmp_path):
    req, = requests(d=density("density_1d", [[-2, 2, 4, 12]], axis="x", population="name W1"))
    boxes = [BOX, [20, 40, 20, 90, 90, 90], BOX, BOX]
    xyz = np.stack([POSITIONS] * len(boxes))
    xyz[2, 1, 0] = 16  # supported analysis frame, selected particle outside both complete bins
    xyz[3, 2, 0] = np.nan
    _, done = stream((req,), tmp_path, boxes=boxes, xyz=xyz)
    manifest = done[req.key]
    weights, states = read(tmp_path, manifest, "bin_weight")
    np.testing.assert_array_equal(weights[:3, 0], [1, 1, 0])
    np.testing.assert_array_equal(states[:3, 2], INVALID)
    np.testing.assert_array_equal(states[3], MISSING)
    sources = {REPLICA: ReplicaSource(evidence_root(tmp_path, req.key), manifest.binding, census_definition((("fixture", 1),)))}
    records = list(infer_distributions(req, sources))
    first = next(r for r in records if r.record_kind == "replica" and r.metric_coordinate == (0.,))
    assert first.value == pytest.approx((1 / 1.6 + 1 / 3.2) / 3)
    assert first.eligible_count == 3 and first.uncertainty_status == "unsupported"
    assert next(r for r in records if r.record_kind == "replica" and r.metric_coordinate == (8.,)).value is None


def test_cartesian_membrane_translation_and_rotated_projection(tmp_path):
    reqs = requests(mid=density("density_1d", [[-5, -1, 1, 5]], reference="membrane", membrane="name P"),
                    rot=density("density_2d", [[-4, 0, 4], [-4, 0, 4]], population="name W1", direction_xy=[0, 1]))
    shift = POSITIONS.copy()
    shift[:, 2] = (shift[:, 2] + 11) % 20
    xyz = np.stack([POSITIONS, shift])
    _, done = stream(reqs, tmp_path, xyz=xyz)
    mid = next(m for k, m in done.items() if k.run_id == "mid")
    rot = next(m for k, m in done.items() if k.run_id == "rot")
    mid_values, mid_state = read(tmp_path, mid, "bin_weight")
    np.testing.assert_array_equal(mid_values, [[0, 3, 0], [0, 3, 0]])
    np.testing.assert_array_equal(mid_state, OBSERVED)
    rot_values, _ = read(tmp_path, rot, "bin_weight")
    # A +x site projects onto -Y when the +Y direction defines the first grid axis.
    np.testing.assert_array_equal(rot_values, [[[0, 0], [1, 0]]] * 2)


def test_molecular_leaflet_and_declared_absence(tmp_path):
    def topology():
        u = fixture()
        u.add_TopologyAttr("bonds", [(0, 4), (1, 5), (2, 6), (3, 7)])
        return u

    req, = requests(d=density("density_2d", [[-10, 10], [-10, 10]], population="name P",
                              grouping="molecular_type", leaflets=True))
    species = {"alpha": np.array([4, 5]), "beta": np.array([6, 7]), "absent": np.empty(0, np.int64)}
    _, done = stream((req,), tmp_path, topology=topology, species=species)
    for side in ("lower", "upper"):
        values, states = read(tmp_path, done[req.key], "bin_weight", ("alpha", side))
        assert values.item() == (2 if side == "lower" else 0) and states.item() == OBSERVED
        _, states = read(tmp_path, done[req.key], "bin_weight", ("absent", side))
        assert states.item() == ABSENT


def test_known_radial_shells_pair_weights_and_aqueous_reference(tmp_path):
    shifted = POSITIONS.copy()
    shifted[1, 0] += 20
    reqs = requests(bulk=rdf(), water=rdf(reference="aqueous", membrane="name P", half_width_A=1.),
                    self=rdf(target="name W*", partner_name="same sites", edges_A=[[0, 4, 8]]),
                    absent=rdf(partner="name NO_SUCH_ATOM"))
    _, done = stream(reqs, tmp_path, xyz=np.stack([POSITIONS, shifted]))
    for req in reqs:
        m = done[req.key]
        verify_evidence(m, evidence_root(tmp_path, req.key))
        values, states = read(tmp_path, m, "radial_pair_count")
        if req.key.run_id == "absent":
            np.testing.assert_array_equal(states, ABSENT)
        elif req.key.run_id == "self":
            # Distances 2, sqrt(10), sqrt(26). The ideal reference excludes the same three diagonals.
            np.testing.assert_array_equal(values, [[4, 2], [4, 2]])
            rho, _ = read(tmp_path, m, "radial_reference_density")
            np.testing.assert_allclose(rho, 2 / 8000)
        elif req.key.run_id == "water":
            # All three partners lie in the slab itself, leaving zero reference density.
            np.testing.assert_array_equal(states, INVALID)
        else:
            np.testing.assert_array_equal(values, [[1, 1, 1, 0], [1, 1, 1, 0]])
            np.testing.assert_array_equal(states, OBSERVED)
            exposure, _ = read(tmp_path, m, "radial_expected_pairs")
            np.testing.assert_allclose(exposure, [[4 * pi / 3 * (b ** 3 - a ** 3) * 3 / 8000
                                                  for a, b in [(0, 2), (2, 4), (4, 6), (6, 8)]]] * 2)

    # Move only one partner out of the slab. Pair search uses the full histogram;
    # its denominator is the geometric reference volume, with a full spherical shell.
    xyz = POSITIONS.copy()
    xyz[1, 2] += 2
    water, = [req for req in reqs if req.key.run_id == "water"]
    _, done = stream((water,), tmp_path / "water", xyz=xyz[None])
    exposure, _ = read(tmp_path / "water", done[water.key], "radial_expected_pairs")
    np.testing.assert_allclose(exposure[0], radial_exposure([0, 2, 4, 6, 8], 1 / (20 * 20 * 18), 1))


def test_half_shell_reference_is_not_accessibility_corrected(tmp_path):
    # Hold the aqueous census fixed while removing one hemisphere of
    # independent spatial contributions to the otherwise supported shell.
    def topology():
        u = mda.Universe.empty(11, n_residues=11, atom_resindex=np.arange(11), trajectory=True)
        u.add_TopologyAttr("names", ["T", *["W"] * 6, *["P"] * 4])
        return u

    req, = requests(half=rdf(edges_A=[[0, 2]], reference="aqueous", membrane="name P", half_width_A=1.))
    near = np.array([[10, 10, 11.5], [11, 10, 11.5], [10, 11, 11.5],
                     [10, 10, 12.5], [11, 10, 12.5], [10, 11, 12.5]])
    full = np.vstack(([10, 10, 12], near, POSITIONS[4:]))
    half = full.copy()
    half[1:4, 0] += 5
    _, done = stream((req,), tmp_path, xyz=np.stack([full, half]).astype(np.float32), topology=topology)
    counts, _ = read(tmp_path, done[req.key], "radial_pair_count")
    exposure, _ = read(tmp_path, done[req.key], "radial_expected_pairs")
    expected_full_shell = (4 * pi / 3 * 8) * (6 / (20 * 20 * 18))
    np.testing.assert_array_equal(counts[:, 0], [6, 3])
    np.testing.assert_allclose(exposure, expected_full_shell)
    assert counts[1, 0] / exposure[1, 0] == pytest.approx((counts[0, 0] / exposure[0, 0]) / 2)


def test_oversized_grid_chunk_search_and_incompatible_inputs(tmp_path):
    with pytest.raises(ValueError, match="grid exceeds"):
        requests(over=density("density_3d", [list(range(100))] * 3, budget_bytes=65_536))
    with pytest.raises(ValueError, match="strictly increasing"):
        requests(over=density("density_1d", [[0, 1, 1]]))
    with pytest.raises(ValueError, match="disjoint"):
        req, = requests(over=rdf(reference="aqueous", membrane="name P", half_width_A=3, target="name W*"))
        build_observers(plan_replica((req,), fixture(), tmp_path, replica=REPLICA, trajectory_id="synthetic"))
    # 27³ bins fit one evidence row, but one stored stripe holds only two of their frames: a longer
    # chunk is refused before any frame is read, whatever the memory.
    req, = requests(over=density("density_3d", [list(range(28))] * 3, budget_bytes=80_000))
    plan = plan_replica((req,), fixture(), tmp_path, replica=REPLICA, trajectory_id="synthetic")
    assert build_observers(plan)[0].stripe_frames == 2
    with pytest.raises(ValueError, match="lower trajectory.chunk_frames to at most 2"):
        stream((req,), tmp_path, planned=plan, xyz=np.repeat(POSITIONS[None], 3, axis=0), chunk=3)
    assert not evidence_root(tmp_path, req.key).exists()
    # No checkpoint is left with the refused chunk: lowering chunk_frames as directed runs.
    assert not (tmp_path / "stream" / "checkpoint.json").exists()
    _, done = stream((req,), tmp_path, xyz=np.repeat(POSITIONS[None], 3, axis=0), chunk=2)
    assert evidence_root(tmp_path, req.key).exists() and not (tmp_path / "stream").exists()
    # A selection shorter than the stripe limit is not refused for its configured chunk.
    _, done = stream((req,), tmp_path / "short", xyz=np.repeat(POSITIONS[None], 2, axis=0), chunk=100)
    assert read(tmp_path / "short", done[req.key], "bin_weight")[0].shape[0] == 2


def test_independent_histogram_boundary():
    points = np.array([[-1, 0], [0, 0], [2, 1], [3, 1]])
    np.testing.assert_array_equal(weighted_cartesian_bins(points, ([-1, 0, 2], [0, 1]), [3, 5, 7, 11]),
                                  [[3], [12]])


def test_pooled_radial_draws_and_direct_contrasts(tmp_path):
    req, = requests(r=rdf(edges_A=[[0, 2]], partner_name="solvent"))
    sources, expected, data, manifests = {}, {}, {}, {}
    n = 24
    for s, system in enumerate(("one", "two")):
        for i in range(2):
            replica = (system, str(i))
            xyz = np.stack([POSITIONS] * n)
            boxes = [BOX if (k + i) % 2 else [20., 30., 20., 90., 90., 90.] for k in range(n)]
            xyz[::2, 1, 0] += 3
            if s:
                xyz[::3, 2, 1] = 11
            counts = (np.arange(n) % 2 == 1).astype(float) + s * (np.arange(n) % 3 == 0)
            exposures = [4 * pi / 3 * 8 * 3 / (20 * box[1] * 20) for box in boxes]
            expected[replica] = sum(counts) / sum(exposures)
            data[replica] = (counts, np.asarray(exposures))
            root = tmp_path / system / str(i)
            _, done = stream((req,), root, xyz=xyz, boxes=boxes, replica=replica, chunk=8)
            manifests[replica] = done[req.key]
            sources[replica] = ReplicaSource(evidence_root(root, req.key), done[req.key].binding,
                                             census_definition((("fixture", 1),)))
    policy = InferencePolicy(draws=31, block_frames=2, min_effective=1, min_blocks=2)
    ordered = ("one", "two")
    records = list(infer_distributions(req, sources, policy, contrasts=(ordered,)))
    for record in records:
        if record.replica:
            assert record.value == pytest.approx(expected[record.replica])
            counts, exposure = data[record.replica]
            # Keyed by the replica's own system's replicas, then its system's window.
            identity = (asdict(req.key), asdict(policy),
                        [(r, m.scientific_id, asdict(sources[r].system)) for r, m in sorted(manifests.items())
                         if r[0] == record.replica[0]])
            stream_key = draw_key(policy.seed, identity, asdict(record.window), record.group, record.replica,
                                  "temporal")
            draws = []
            for ordinal in range(policy.draws):
                starts = draw_rng(stream_key, ordinal).integers(0, n - 1, size=n // 2)
                indices = np.column_stack((starts, starts + 1)).ravel()
                draws.append(counts[indices].sum() / exposure[indices].sum())
            np.testing.assert_allclose(record.confidence_interval, np.quantile(draws, [.025, .975]))
    contrast = next(r for r in records if r.record_kind == "contrast")
    means = [np.mean([v for r, v in expected.items() if r[0] == system]) for system in ordered]
    assert contrast.value == pytest.approx(means[1] - means[0])
    reverse = list(infer_distributions(req, dict(reversed(tuple(sources.items()))), policy, contrasts=(ordered[::-1],)))
    reverse_contrast = next(r for r in reverse if r.record_kind == "contrast")
    assert reverse_contrast.value == -contrast.value
    assert reverse_contrast.confidence_interval == tuple(-x for x in contrast.confidence_interval[::-1])
    with pytest.raises(ValueError, match="share no physical coverage"):
        list(infer_distributions(req, sources, replace(policy, window_ps=(10_000., 11_000.))))

def test_density_rdf_combined_standalone_and_missing_only_recovery(tmp_path, monkeypatch):
    reqs = requests(d=density("density_3d", [[-4, 4]] * 3), r=rdf())
    xyz = np.repeat(POSITIONS[None], 6, axis=0)
    interrupted = tmp_path / "interrupted"
    save = streaming.atomic_json

    def interrupt(path, data):
        if data.get("next_part") == 2:
            raise RuntimeError("interrupted evidence commit")
        return save(path, data)

    with monkeypatch.context() as patch:
        patch.setattr(streaming, "atomic_json", interrupt)
        with pytest.raises(RuntimeError, match="interrupted evidence"):
            stream(reqs, interrupted, xyz=xyz, encoding="parquet-zstd-3")
    _, resumed = stream(reqs, interrupted, xyz=xyz, encoding="parquet-zstd-3")
    _, first = stream(reqs[:1], tmp_path / "alone", xyz=xyz)
    receipt = (evidence_root(tmp_path / "alone", reqs[0].key) / "manifest.json").read_bytes()
    planned, missing = stream(reqs, tmp_path / "alone", xyz=xyz)
    assert planned.ready == {reqs[0].key} and planned.pending == {reqs[1].key}
    assert (evidence_root(tmp_path / "alone", reqs[0].key) / "manifest.json").read_bytes() == receipt
    assert {k: m.scientific_id for k, m in resumed.items()} == {
        k: m.scientific_id for k, m in (first | missing).items()
    }


def test_radial_receipts_and_configured_edges_reject_contradictions(tmp_path):
    req, = requests(r=rdf())
    _, done = stream((req,), tmp_path)
    manifest = done[req.key]
    root = evidence_root(tmp_path, req.key)
    groups = (manifest.streams[0].group,)
    batches = list(iter_evidence(manifest, root, replica=REPLICA, key=req.key, window=manifest.window,
                                 groups=groups, roles=tuple(s.role for s in manifest.streams), budget_bytes=8 << 20))
    # An internally contiguous but different physical grid must not publish under the old request.
    wrong = ((float(0).hex() + ":" + float(1).hex(), float(1).hex() + ":" + float(4).hex(),
              float(4).hex() + ":" + float(6).hex(), float(6).hex() + ":" + float(8).hex()),)
    with pytest.raises(ValueError, match="configured physical bin edges"):
        write_evidence(tmp_path / "wrong-grid", (replace(b, intrinsic_axes=wrong) for b in batches),
                       req, encoding="npy")
    assert not (tmp_path / "wrong-grid").exists()
    with pytest.raises(ValueError, match="exposure contradicts"):
        write_evidence(tmp_path / "wrong-exposure",
                       (replace(b, values=b.values * 2) if b.role == "radial_expected_pairs" else b for b in batches),
                       req, encoding="npy")
    assert not (tmp_path / "wrong-exposure").exists()

    def mutate(rows):
        rows["value"][0, 0] *= 2

    forged = _forge(root, manifest, "radial_expected_pairs", groups[0], 0, mutate)
    with pytest.raises(ValueError, match="exposure contradicts"):
        verify_evidence(forged, root)


def test_too_wide_shell_and_incompatible_aqueous_reference_are_unavailable(tmp_path):
    reqs = requests(wide=rdf(edges_A=[[0, 10]]),
                    aqueous=rdf(reference="aqueous", half_width_A=1., membrane="name P"),
                    tilted=rdf())
    _, done = stream(reqs, tmp_path, boxes=[[20., 20., 20., 90., 90., 70.]])
    for req in reqs:
        _, state = read(tmp_path, done[req.key], "radial_pair_count")
        np.testing.assert_array_equal(state, OBSERVED if req.key.run_id == "tilted" else MISSING)

def test_bounded_pair_candidates_refuse_before_search_and_retry(tmp_path, monkeypatch):
    from mdscope.analyses.contacts import pairs

    n = 1600

    def topology():
        u = mda.Universe.empty(n + 1, n_residues=n + 1, atom_resindex=np.arange(n + 1), trajectory=True)
        u.add_TopologyAttr("names", ["T", *["W"] * n])
        return u

    xyz = np.full((1, n + 1, 3), 10., dtype=np.float32)
    xyz[:, 1:, 0] = 11.
    request, = requests(r=rdf(edges_A=[[0, 2]]))
    with monkeypatch.context() as patch:
        def forbidden(*args, **kwargs):
            pytest.fail("FastNS allocated before the candidate census refusal")

        patch.setattr(pairs, "FastNS", forbidden)
        with pytest.raises(MemoryLimitError, match="grid candidates.*Run with more memory"):
            stream((request,), tmp_path, xyz=xyz, topology=topology, allowance=Allowance(800_000))
    assert not evidence_root(tmp_path, request.key).exists()
    # The target's 1,600 candidates (256 kB) cannot be divided: they exceed the half of the batch that
    # divisible chunks take, but get a chunk of their own within the whole batch.
    _, done = stream((request,), tmp_path, xyz=xyz, topology=topology, allowance=Allowance(1 << 20))
    counts, state = read(tmp_path, done[request.key], "radial_pair_count")
    assert counts.item() == n and state.item() == OBSERVED


def test_grid_stripe_projected_byte_budget(tmp_path):
    req, = requests(grid=density("density_3d", [np.linspace(-10, 10, 21).tolist()] * 3))
    xyz = np.repeat(POSITIONS[None], 4, axis=0)
    _, done = stream((req,), tmp_path, xyz=xyz, chunk=2)
    manifest = done[req.key]
    root = evidence_root(tmp_path, req.key)
    assert max(part.decoded_bytes for part in manifest.parts if part.role) == 160_000
    projection = dict(replica=REPLICA, key=req.key, window=manifest.window,
                      groups=(("population",),), roles=("bin_weight",))
    with pytest.raises(ValueError, match="exceeds byte budget"):
        next(iter_evidence(manifest, root, **projection, budget_bytes=2 << 20))
    batch = next(iter_evidence(manifest, root, **projection, budget_bytes=4 << 20))
    assert batch.values.shape == (2, 1, 20, 20, 20)
    np.testing.assert_array_equal(batch.values.sum(axis=(1, 2, 3, 4)), [3, 3])


def _batches(root, request, manifest, *, budget_bytes=12 << 20):
    return list(iter_evidence(manifest, evidence_root(root, request.key), replica=manifest.replica, key=request.key,
                              window=manifest.window, groups=tuple(sorted({s.group for s in manifest.streams})),
                              roles=tuple(sorted({s.role for s in manifest.streams})), budget_bytes=budget_bytes))


def _changed(batches, group, role, change):
    for batch in batches:
        if batch.role == role and batch.groups == (group,):
            values = batch.values.copy()
            change(values[:, 0])
            yield replace(batch, values=values)
        else:
            yield batch


@pytest.mark.parametrize(("role", "new_value", "message"), [
    ("radial_pair_count", 3, "ordered non-self population"),
    ("radial_target_count", 2, "Repeated radial target count"),
    ("radial_reference_density", .005, "Repeated radial reference density"),
    ("radial_reference_count", 4, "Repeated radial reference count"),
    ("radial_reference_volume", 12_000., "Repeated radial reference volume"),
])
def test_radial_population_and_scalar_receipts(tmp_path, role, new_value, message):
    req, = requests(r=rdf())
    _, done = stream((req,), tmp_path)
    before = done[req.key]
    group = ("bulk", "water")

    def change(values):
        values[0, 0] = new_value

    with pytest.raises(ValueError, match=message):
        write_evidence(tmp_path / "bad", _changed(_batches(tmp_path, req, before), group, role, change),
                       req, encoding="npy")
    assert not (tmp_path / "bad").exists()
    root = evidence_root(tmp_path, req.key)
    forged = _forge(root, before, role, group, 0, lambda rows: change(rows["value"]))
    with pytest.raises(ValueError, match=message):
        verify_evidence(forged, root)


def test_rdf_static_target_count_and_partial_pair_support(tmp_path):
    req, = requests(r=rdf(target="name W*", partner_name="same sites"))
    _, done = stream((req,), tmp_path, chunk=1)
    before = done[req.key]
    assert before.binding.radial_population == (3, 3, 3)
    batches = _batches(tmp_path, req, before)
    group = ("bulk", "same sites")
    with pytest.raises(ValueError, match="bound target selection"):
        write_evidence(tmp_path / "bad", _changed(batches, group, "radial_target_count",
                                                 lambda values: values.fill(4)), req, encoding="npy")

    def extra(values):
        values[0, 0] += 1

    # Seven would fit the Cartesian product of nine sites, but there are
    # only six physical ordered pairs after removing the three same-site pairs.
    with pytest.raises(ValueError, match="ordered non-self population"):
        write_evidence(tmp_path / "extra", _changed(batches, group, "radial_pair_count", extra), req, encoding="npy")

    def partial(batch):
        state, eligible = batch.state.copy(), batch.eligible.copy()
        state[..., -1] = INVALID
        eligible[..., -1] = False
        return replace(batch, state=state, eligible=eligible)

    root = tmp_path / "partial"
    saved = write_evidence(root, map(partial, batches), req, encoding="npy")
    verify_evidence(saved, root)  # Observed pairs need only stay within the possible population.


def test_replicas_keep_their_own_rdf_partner_census(tmp_path):
    req, = requests(r=rdf())
    sources = {}
    for n, names in enumerate((["T", "W1", "W2", "W3", "P", "P", "P", "P"],
                               ["T", "W1", "Q", "W3", "P", "P", "P", "P"])):
        rep = ("one", str(n))
        root = tmp_path / str(n)

        def topology():
            u = fixture()
            u.atoms.names = names
            return u

        _, done = stream((req,), root, topology=topology, replica=rep)
        assert done[req.key].binding.radial_population == (1, 3 - n, 0)
        sources[rep] = ReplicaSource(evidence_root(root, req.key), done[req.key].binding,
                                     census_definition((("fixture", 1),)))
    records = list(infer_distributions(req, sources, InferencePolicy(draws=7)))
    assert len([r for r in records if r.record_kind == "system"]) == 4
    assert {r.replica for r in records if r.replica is not None} == set(sources)


@pytest.mark.parametrize(("rank", "role", "mode", "message"), [
    (1, "bin_cross_section", "number", "Repeated density cross-section"),
    (1, "bin_measure", "number", "Cartesian bin measure contradicts"),
    (2, "bin_measure", "number", "Cartesian bin measure contradicts"),
    (3, "bin_measure", "number", "Cartesian bin measure contradicts"),
    (2, "bin_weight", "number", "weights exceed the bound"),
    (2, "bin_weight", "mass", "weights exceed the bound"),
])
def test_cartesian_measure_and_population_receipts(tmp_path, rank, role, mode, message):
    edges = [[-5, 0, 5], [-5, 2, 6], [-4, 2, 4]][:rank]
    req, = requests(d=density(f"density_{rank}d", edges, weighting=mode))
    _, done = stream((req,), tmp_path)
    manifest = done[req.key]
    assert manifest.binding.profile_population == (("population", 3, 6. if mode == "mass" else 0.),)

    def corrupt(values):
        if role == "bin_weight":
            # Individually plausible weights, collectively impossible.
            values.fill(2. if mode == "number" else 4.)
        else:
            values[(0,) * values.ndim] *= 2

    with pytest.raises(ValueError, match=message):
        write_evidence(tmp_path / "bad", _changed(_batches(tmp_path, req, manifest), ("population",), role, corrupt),
                       req, encoding="npy")
    assert not (tmp_path / "bad").exists()
    root = evidence_root(tmp_path, req.key)
    forged = _forge(root, manifest, role, ("population",), 0, lambda rows: corrupt(rows["value"]))
    with pytest.raises(ValueError, match=message):
        verify_evidence(forged, root)


@pytest.mark.parametrize("mode", ["number", "mass"])
def test_disjoint_leaflet_population_and_unavailable_group_identity(tmp_path, mode):
    def topology():
        u = fixture()
        u.add_TopologyAttr("bonds", [(0, 4), (1, 5), (2, 6), (3, 7)])
        return u

    req, = requests(d=density("density_2d", [[-10, 10], [-10, 10]], population="name P",
                              grouping="molecular_type", leaflets=True, weighting=mode))
    species = {"alpha": np.array([4, 5]), "beta": np.array([6, 7]), "absent": np.empty(0, np.int64)}
    _, done = stream((req,), tmp_path, topology=topology, species=species)
    before = done[req.key]
    batches = _batches(tmp_path, req, before)

    def extra(values):
        values.fill(1. if mode == "number" else 31.)

    group = ("alpha", "upper")
    with pytest.raises(ValueError, match="disjoint leaflets"):
        write_evidence(tmp_path / "both", _changed(batches, group, "bin_weight", extra), req, encoding="npy")
    root = evidence_root(tmp_path, req.key)
    forged = _forge(root, before, "bin_weight", group, 0, lambda rows: extra(rows["value"]))
    with pytest.raises(ValueError, match="disjoint leaflets"):
        verify_evidence(forged, root)

    unavailable = [replace(b, groups=(("unknown", "lower"),)) if b.groups == (("absent", "lower"),) else b
                   for b in batches]
    with pytest.raises(ValueError, match="Unknown density population"):
        write_evidence(tmp_path / "group", unavailable, req, encoding="npy")


@pytest.mark.parametrize(("expression", "duplicate", "bound", "message"), [
    ("name P", True, False, "one atom per topology residue"),
    ("name P W1", False, False, "comparable markers"),
    ("name P W1", False, True, "bound one-per-lipid markers"),
])
def test_incompatible_membrane_reference_membership(tmp_path, expression, duplicate, bound, message):
    def topology():
        if not duplicate:
            u = fixture()
            if bound:
                u.add_TopologyAttr("bonds", [(0, 4), (1, 5), (2, 6), (3, 7)])
            return u
        u = mda.Universe.empty(8, n_residues=7, atom_resindex=[0, 1, 2, 3, 4, 4, 5, 6], trajectory=True)
        u.add_TopologyAttr("names", ["T", "W1", "W2", "W3", "P", "P", "P", "P"])
        return u

    req, = requests(d=density("density_1d", [[-5, 5]], reference="membrane", membrane=expression))
    species = {"alpha": np.array([4, 5, 6, 7])} if bound else None
    planned = plan_replica((req,), topology(), tmp_path, replica=REPLICA, trajectory_id="markers",
                           species_anchors=species)
    with pytest.raises(ValueError, match=message):
        build_observers(planned)
    assert not evidence_root(tmp_path, req.key).exists()


def test_ordered_protein_projection_invariance_and_refusal(tmp_path):
    def topology():
        u = mda.Universe.empty(5, n_residues=5, atom_resindex=np.arange(5), trajectory=True)
        u.add_TopologyAttr("names", ["A", "A", "B", "B", "W"])
        return u

    # The first center is at (0, 10), across the periodic seam, the
    # second is at (5, 10). The site projects to (2, 1) from their midpoint.
    base = np.array([[19, 10, 10], [1, 10, 10], [4, 10, 10], [6, 10, 10], [4.5, 11, 10]])
    translated = (base + [9.5, 4.5, 6.5]) % 20
    translated[1] += [20, -20, 0]
    rotated = base.copy()
    rotated[:, :2] = np.column_stack((20 - base[:, 1], base[:, 0]))
    rotated %= 20
    half = base.copy()
    half[2:4, 0] += 5
    coincident = base.copy()
    coincident[2:4] = base[:2] + [0, 0, 4]
    diffuse = base.copy()
    diffuse[1, 0] = 9
    xyz = np.stack((base, translated, rotated, half, coincident, diffuse, base))
    boxes = [BOX] * 6 + [[20, 20, 20, 90, 90, 70]]
    reqs = requests(
        ordered=density("density_2d", [[-4, 0, 4], [-4, 0, 4]], reference="domain_pair",
                        domain_pair=["name A", "name B"]),
        reversed=density("density_2d", [[-4, 0, 4], [-4, 0, 4]], reference="domain_pair",
                         domain_pair=["name B", "name A"]),
    )
    assert reqs[0].key.scientific_id != reqs[1].key.scientific_id
    _, done = stream(reqs, tmp_path, xyz=xyz, boxes=boxes, topology=topology)
    for req in reqs:
        values, states = read(tmp_path, done[req.key], "bin_weight")
        measures, _ = read(tmp_path, done[req.key], "bin_measure")
        expectation = [[0, 0], [0, 1]] if req.key.run_id == "ordered" else [[1, 0], [0, 0]]
        np.testing.assert_array_equal(values[:3], [expectation] * 3)
        np.testing.assert_allclose(measures[:3], .16)
        np.testing.assert_array_equal(states[:3], OBSERVED)
        np.testing.assert_array_equal(states[3:], MISSING)


def test_large_grid_metadata_refused_before_observer_or_saved_decode(tmp_path, monkeypatch):
    from mdscope.analyses import distributions
    from mdscope.statistics import common

    edges = [np.linspace(-10, 10, 513).tolist()]
    high, = requests(d=density("density_1d", edges))
    planned = plan_replica((high,), fixture(), tmp_path, replica=REPLICA, trajectory_id="synthetic")

    def forbidden(*args, **kwargs):
        pytest.fail("Grid metadata was allocated before checking its budget")

    with monkeypatch.context() as patch:
        patch.setattr(distributions, "profile_axes", forbidden)
        with pytest.raises(MemoryLimitError, match="the profile grid .*needs"):
            build_observers(planned, Allowance(40_000))
    _, done = stream((high,), tmp_path)
    root = evidence_root(tmp_path, high.key)
    sources = {REPLICA: ReplicaSource(root, done[high.key].binding, census_definition((("fixture", 1),)))}
    with monkeypatch.context() as patch:
        patch.setattr(common, "load_evidence_manifest", forbidden)
        with pytest.raises(ValueError, match="inference metadata exceeds"):
            next(infer_distributions(high, sources, budget_bytes=160_000))
    with pytest.raises(ValueError, match="exceeds byte budget"):
        next(infer_distributions(high, sources, InferencePolicy(draws=7), budget_bytes=9 << 20))
    record = next(infer_distributions(high, sources, InferencePolicy(draws=7), budget_bytes=12 << 20))
    assert record.metric_coordinate == pytest.approx((-10 + 10 / 512,))
    assert record.value == 0

def test_cross_section_must_match_between_density_groups_on_same_frame(tmp_path):
    def topology():
        u = fixture()
        u.add_TopologyAttr("bonds", [(0, 4), (1, 5), (2, 6), (3, 7)])
        return u

    req, = requests(d=density("density_1d", [[-5, 0, 5]], population="name P", grouping="molecular_type"))
    species = {"alpha": np.array([4, 5]), "beta": np.array([6, 7])}
    _, done = stream((req,), tmp_path, topology=topology, species=species)
    before = done[req.key]

    def double(rows):
        rows["value"] *= 2

    root = evidence_root(tmp_path, req.key)
    forged = _forge(root, before, "bin_cross_section", ("alpha",), 0, double)
    forged = _forge(root, forged, "bin_measure", ("alpha",), 0, double)
    with pytest.raises(ValueError, match="cross-section differs across groups"):
        verify_evidence(forged, root)

def _bonded_density_fixture():
    u = fixture()
    u.add_TopologyAttr("bonds", [(0, 4), (1, 5), (2, 6), (3, 7)])
    return u


@pytest.mark.parametrize(("leaflets", "omitted"), [
    (False, (("beta",),)),
    (True, (("alpha", "upper"),)),
    (True, (("declared", "lower"), ("declared", "upper"))),
])
def test_density_inventory_refuses_entire_missing_groups(tmp_path, leaflets, omitted):
    req, = requests(d=density("density_2d", [[-10, 10], [-10, 10]], population="name P",
                              grouping="molecular_type", leaflets=leaflets))
    species = {"alpha": np.array([4, 5]), "beta": np.array([6, 7]), "declared": np.empty(0, np.int64)}
    _, done = stream((req,), tmp_path, topology=_bonded_density_fixture, species=species)
    manifest = done[req.key]
    root = evidence_root(tmp_path, req.key)
    absent_group = ("declared", "lower") if leaflets else ("declared",)
    _, state = read(tmp_path, manifest, "bin_weight", absent_group)
    np.testing.assert_array_equal(state, ABSENT)
    if leaflets:
        zero, state = read(tmp_path, manifest, "bin_weight", ("alpha", "upper"))
        np.testing.assert_array_equal(zero, 0)
        np.testing.assert_array_equal(state, OBSERVED)
    original = (root / "manifest.json").read_bytes()
    retained = [b for b in _batches(tmp_path, req, manifest) if b.groups[0] not in omitted]
    destination = tmp_path / "refused"
    with pytest.raises(ValueError, match="Missing required density groups"):
        write_evidence(destination, retained, req, encoding="npy")
    assert not destination.exists()
    assert (root / "manifest.json").read_bytes() == original

    forged = _resign_manifest(root, replace(
        manifest, streams=tuple(s for s in manifest.streams if s.group not in omitted),
        parts=tuple(p for p in manifest.parts if p.group not in omitted),
    ))
    with pytest.raises(ValueError, match="Missing required density groups"):
        verify_evidence(forged, root)
    with pytest.raises(ValueError, match="Missing required density groups"):
        evidence_io.load_evidence_manifest(root, key=req.key)
    sources = {REPLICA: ReplicaSource(root, forged.binding, census_definition((("alpha", 2), ("beta", 2))))}
    with pytest.raises(ValueError, match="Missing required density groups"):
        next(infer_distributions(req, sources))


@pytest.mark.parametrize("radial", [False, True])
def test_false_absence_refused_on_entirely_unavailable_stripes(tmp_path, radial):
    spec = rdf() if radial else density("density_1d", [[-10, 0, 10]])
    req, = requests(p=spec)
    _, done = stream((req,), tmp_path)
    manifest = done[req.key]
    root = evidence_root(tmp_path, req.key)

    def absent_batches():
        for batch in _batches(tmp_path, req, manifest):
            yield replace(batch, state=np.full_like(batch.state, ABSENT), eligible=np.zeros_like(batch.eligible))

    with pytest.raises(ValueError, match="Nonempty distribution population.*cannot be absent"):
        write_evidence(tmp_path / "refused", absent_batches(), req, encoding="npy")
    assert not (tmp_path / "refused").exists()

    def mutate(rows):
        rows["state"] = ABSENT
        rows["eligible"] = False
        rows["value"] = 0

    forged = manifest
    for stripe in manifest.streams:
        forged = _forge(root, forged, stripe.role, stripe.group, 0, mutate)
    with pytest.raises(ValueError, match="Nonempty distribution population.*cannot be absent"):
        verify_evidence(forged, root)


def test_density_inference_allows_species_to_differ_between_systems(tmp_path):
    req, = requests(d=density("density_2d", [[-10, 10], [-10, 10]], population="name P",
                              grouping="molecular_type", leaflets=True))
    sources = {}
    for system, unique in (("one", "alpha"), ("two", "beta")):
        replica = (system, "1")
        root = tmp_path / system
        species = {unique: np.array([4, 5]), "shared": np.array([6, 7])}
        _, done = stream((req,), root, topology=_bonded_density_fixture, replica=replica, species=species)
        sources[replica] = ReplicaSource(evidence_root(root, req.key), done[req.key].binding,
                                         census_definition(((unique, 2), ("shared", 2))))
    records = list(infer_distributions(req, sources, InferencePolicy(draws=7)))
    systems = {(r.system, r.group): r for r in records if r.record_kind == "system"}
    assert systems["one", ("alpha", "lower")].value == pytest.approx(.5)
    assert systems["two", ("alpha", "lower")].observation_status == ABSENT
    assert systems["one", ("beta", "lower")].observation_status == ABSENT
    assert systems["two", ("beta", "upper")].value == 0


def _enlarge_manifest(path):
    """Use legal JSON whitespace to exceed the default byte budget with the same logical receipts."""
    content = path.read_bytes()
    path.write_bytes(content + b" " * 720_000)
    return content


def _forbid_manifest_decode(monkeypatch, root):
    decode = evidence_io._load_manifest

    def guarded(path):
        if path == root:
            pytest.fail(f"decoded {path} before checking the manifest budget")
        return decode(path)

    monkeypatch.setattr(evidence_io, "_load_manifest", guarded)


def test_saved_planning_preflights_manifest_and_preserves_ready_evidence(tmp_path, monkeypatch):
    req, = requests(d=density("density_1d", [[-10, 0, 10]]))
    _, done = stream((req,), tmp_path)
    root = evidence_root(tmp_path, req.key)
    plan = plan_replica((req,), fixture(), tmp_path, replica=REPLICA, trajectory_id="synthetic")
    assert plan.ready == {req.key}
    path = root / "manifest.json"
    original = _enlarge_manifest(path)
    oversized = path.read_bytes()
    assert evidence_io.load_evidence_manifest(root, key=req.key, budget_bytes=32 << 20) == done[req.key]
    with monkeypatch.context() as patch:
        _forbid_manifest_decode(patch, root)
        with pytest.raises(ValueError, match="metadata exceeds byte budget"):
            plan_replica((req,), fixture(), tmp_path, replica=REPLICA, trajectory_id="synthetic")
    assert path.read_bytes() == oversized
    path.write_bytes(original)
    assert plan_replica((req,), fixture(), tmp_path, replica=REPLICA, trajectory_id="synthetic").ready == {req.key}


def test_reload_and_conversion_preflight_use_explicit_budget(tmp_path, monkeypatch):
    req, = requests(d=density("density_1d", [np.linspace(-10, 10, 513).tolist()]))
    _, done = stream((req,), tmp_path)
    root = evidence_root(tmp_path, req.key)
    manifest = done[req.key]
    original = (root / "manifest.json").read_bytes()
    destination = tmp_path / "converted"
    decode_cost = evidence_io.profile_manifest_read_bytes(root)
    reload_cost = decode_cost + evidence_io.profile_metadata_bytes(manifest)
    with monkeypatch.context() as patch:
        _forbid_manifest_decode(patch, root)
        # A manifest would fit on its own. The retained manifest makes the reload exceed the budget.
        with pytest.raises(ValueError, match=f"needs {reload_cost} bytes"):
            validate_saved_evidence(manifest, req, root, budget_bytes=reload_cost - 1)
        with pytest.raises(ValueError, match=f"needs {decode_cost} bytes"):
            evidence_io.convert_evidence(root, destination, req, encoding="parquet-zstd-3",
                                         budget_bytes=decode_cost - 1)
    assert not destination.exists()
    assert (root / "manifest.json").read_bytes() == original
    validate_saved_evidence(manifest, req, root, budget_bytes=12 << 20)
    converted = evidence_io.convert_evidence(root, destination, req, encoding="parquet-zstd-3", budget_bytes=12 << 20)
    assert converted.scientific_id == manifest.scientific_id
    assert (root / "manifest.json").read_bytes() == original


def test_publication_refuses_a_manifest_too_large_to_reload(tmp_path):
    req, = requests(d=density("density_1d", [np.linspace(-10, 10, 2049).tolist()]))
    _, done = stream((req,), tmp_path)
    root = evidence_root(tmp_path, req.key)
    manifest = done[req.key]
    reload_cost = evidence_io.profile_manifest_read_bytes(root) + evidence_io.profile_metadata_bytes(manifest)
    original = (root / "manifest.json").read_bytes()
    destination = tmp_path / "unreloadable"
    batches = _batches(tmp_path, req, manifest, budget_bytes=16 << 20)
    with pytest.raises(ValueError, match=f"metadata exceeds byte budget: needs {reload_cost} bytes"):
        write_evidence(destination, batches, req, encoding="npy", admission_budget_bytes=reload_cost - 1)
    assert not destination.exists()
    assert not list(tmp_path.glob(".evidence-*"))
    assert (root / "manifest.json").read_bytes() == original


@pytest.mark.recovery
def test_combined_profile_recovery_uses_the_normal_part_budget(tmp_path, monkeypatch):
    edges = [np.linspace(-10, 10, 2049).tolist()]
    pending = requests(**{f"wide{i}": density("density_1d", edges) for i in range(4)})
    sibling, = requests(ready=rdf())
    requested = (*pending, sibling)
    xyz = np.repeat(POSITIONS[None], 6, axis=0)
    _, uninterrupted = stream(requested, tmp_path / "uninterrupted", xyz=xyz)
    recovering = tmp_path / "recovering"
    stream((sibling,), recovering, xyz=xyz)

    def snapshot(root):
        return {path.relative_to(root): path.read_bytes() for path in root.rglob("*") if path.is_file()}

    sibling_root = evidence_root(recovering, sibling.key)
    original_sibling = snapshot(sibling_root)
    checkpoint_root = recovering / "stream"
    save = streaming.atomic_json

    def interrupt(path, data):
        save(path, data)
        if data.get("next_part") == 2:
            raise RuntimeError("interrupted after checkpoint commit")

    with monkeypatch.context() as patch:
        patch.setattr(streaming, "atomic_json", interrupt)
        with pytest.raises(RuntimeError, match="interrupted after checkpoint commit"):
            stream(requested, recovering, xyz=xyz)

    checkpoint = json.loads((checkpoint_root / "checkpoint.json").read_bytes())
    assert checkpoint["next_part"] == 2 and checkpoint["n_parts"] == 3
    for req in pending:
        for part, receipt in enumerate(checkpoint["parts"][streaming._label(req.key)]):
            root = streaming._part_root(recovering, req.key, part)
            manifest = evidence_io.load_evidence_manifest(root, key=req.key)
            assert manifest.physical_id == receipt
            verify_evidence(manifest, root)
    original_checkpoint = snapshot(checkpoint_root)
    update = CartesianDensity.update
    ordinals = []

    def record_update(observer, frame):
        ordinals.append(frame.ordinal)
        return update(observer, frame)

    def open_remaining():
        assert snapshot(checkpoint_root) == original_checkpoint
        assert snapshot(sibling_root) == original_sibling
        return fixture().load_new(xyz, format=MemoryReader, dimensions=np.repeat([BOX], len(xyz), axis=0), dt=5.)

    planned = plan_replica(requested, fixture(), recovering, replica=REPLICA, trajectory_id="synthetic")
    assert planned.ready == {sibling.key}
    monkeypatch.setattr(CartesianDensity, "update", record_update)
    resumed = run_replica(planned, build_observers(planned), open_remaining, recovering, chunk_frames=2, encoding="npy")
    assert ordinals == [4] * len(pending) + [5] * len(pending)
    assert resumed == {req.key: uninterrupted[req.key] for req in pending}
    assert not checkpoint_root.exists()
    assert snapshot(sibling_root) == original_sibling


@pytest.mark.parametrize("retained", [False, True])
def test_recovery_preflight_preserves_checkpoint_and_sibling(tmp_path, monkeypatch, retained):
    sibling, pending = requests(sibling=density("density_1d", [[-10, 10]]), pending=rdf())
    refused_part = int(retained)
    xyz = np.repeat(POSITIONS[None], 2 * (refused_part + 2), axis=0)
    stream((sibling,), tmp_path, xyz=xyz)
    save = streaming.atomic_json

    def interrupt(path, data):
        if data.get("next_part") == refused_part + 2:
            raise RuntimeError("interrupted evidence commit")
        return save(path, data)

    with monkeypatch.context() as patch:
        patch.setattr(streaming, "atomic_json", interrupt)
        with pytest.raises(RuntimeError, match="interrupted evidence"):
            stream((sibling, pending), tmp_path, xyz=xyz)
    part_root = streaming._part_root(tmp_path, pending.key, refused_part)
    part_manifest = part_root / "manifest.json"
    if retained:
        previous = evidence_io.load_evidence_manifest(streaming._part_root(tmp_path, pending.key, 0))
        original = part_manifest.read_bytes()
        budget = evidence_io.DEFAULT_ADMISSION_BYTES
        padding = (budget - evidence_io.profile_manifest_read_bytes(part_root)) // 24 - 1
        part_manifest.write_bytes(original + b" " * padding)
        assert (evidence_io.profile_manifest_read_bytes(part_root) < budget
                <= evidence_io.profile_manifest_read_bytes(part_root) + evidence_io.profile_metadata_bytes(previous))
    else:
        original = _enlarge_manifest(part_manifest)
    planned = plan_replica((sibling, pending), fixture(), tmp_path, replica=REPLICA, trajectory_id="synthetic")

    def snapshot():
        return {path: path.read_bytes() for path in tmp_path.rglob("*") if path.is_file()}

    before = snapshot()

    def forbidden_trajectory():
        pytest.fail("opened trajectory before admitting the checkpoint")

    with monkeypatch.context() as patch:
        _forbid_manifest_decode(patch, part_root)
        with pytest.raises(ValueError, match="Committed evidence part.*metadata exceeds byte budget"):
            run_replica(planned, build_observers(planned), forbidden_trajectory, tmp_path,
                        chunk_frames=2, encoding="npy")
    assert snapshot() == before
    part_manifest.write_bytes(original)
    before_sibling = (evidence_root(tmp_path, sibling.key) / "manifest.json").read_bytes()
    _, resumed = stream((sibling, pending), tmp_path, xyz=xyz)
    assert set(resumed) == {pending.key}
    assert (evidence_root(tmp_path, sibling.key) / "manifest.json").read_bytes() == before_sibling


def test_one_batch_uses_whatever_the_tables_and_rows_do_not_hold(tmp_path):
    # A 2-D grid's per-frame projection is one indivisible batch. It may use whatever the reserved
    # profile grid and the retained rows leave, not a fixed share of the allowance: the smallest
    # allowance that runs it gives it over half (it was once limited to a quarter).
    edges = [np.linspace(-10, 10, 101).tolist()] * 2
    req, = requests(grid=density("density_2d", edges))
    xyz = np.repeat(POSITIONS[None], 4, axis=0)

    def runs(total, root):
        try:
            return stream((req,), root, xyz=xyz, chunk=2, allowance=Allowance(total))[1]
        except MemoryLimitError:
            return None

    low, high = 1 << 12, 1 << 26
    while high - low > 1 << 10:
        middle = (low + high) // 2
        low, high = (low, middle) if runs(middle, tmp_path / f"probe-{middle}") else (middle, high)
    smallest = Allowance(high)
    probe = Allowance(high)
    build_observers(plan_replica((req,), fixture(), tmp_path / "size", replica=REPLICA, trajectory_id="synthetic"),
                    probe)
    assert probe.needed > smallest.total // 2
    done = runs(high, tmp_path / "smallest")
    reference = stream((req,), tmp_path / "ample", xyz=xyz, chunk=2)[1]
    for path, manifest in ((tmp_path / "smallest", done[req.key]), (tmp_path / "ample", reference[req.key])):
        assert manifest.scientific_id == reference[req.key].scientific_id
    np.testing.assert_array_equal(read(tmp_path / "smallest", done[req.key], "bin_weight")[0],
                                  read(tmp_path / "ample", reference[req.key], "bin_weight")[0])
