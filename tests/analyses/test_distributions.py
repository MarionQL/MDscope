"""Independent Cartesian and radial reference arithmetic on canonical saved evidence."""

from dataclasses import asdict, replace
from math import pi

import MDAnalysis as mda
from MDAnalysis.coordinates.memory import MemoryReader
import numpy as np
import pytest

from mdscope.analyses.distributions.density import weighted_cartesian_bins
from mdscope.analyses.distributions.rdf import radial_exposure
from mdscope.config.runs import measurement_requests
from mdscope.contracts.outputs import ObservationState
from mdscope.contracts.statistics import InferencePolicy, ReplicaSource, SystemDefinition
from mdscope.core.evidence_io import iter_evidence, verify_evidence, write_evidence
from mdscope.pipeline.observers import build_observers, evidence_root, plan_replica
from mdscope.pipeline import streaming
from mdscope.pipeline.streaming import run_replica
from mdscope.statistics.common import draw_key, draw_rng
from mdscope.statistics.distributions import infer_distributions
from tests.core.test_evidence_bounds import _forge

OBSERVED = ObservationState.OBSERVED
ABSENT = ObservationState.ABSENT_POPULATION
MISSING = ObservationState.MISSING_OBSERVATION
INVALID = ObservationState.INVALID_DENOMINATOR
REPLICA = ("fixture", "one", "r1")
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
    return measurement_requests({"analyses": {"distributions": {"runs": runs}}})


def density(estimator, edges, **options):
    return {"estimator": estimator, "edges_A": edges, "population": "name W*", **options}


def rdf(**options):
    return {"estimator": "rdf", "edges_A": [[0, 2, 4, 6, 8]], "target": "name T", "partner": "name W*",
            "reference": "bulk", "partner_name": "water", **options}


def stream(reqs, root, *, xyz=None, boxes=None, planned=None, topology=fixture, species=None, chunk=2,
           replica=REPLICA, encoding="npy"):
    xyz = np.asarray([POSITIONS] if xyz is None else xyz)
    boxes = np.asarray([BOX] * len(xyz) if boxes is None else boxes)
    plan = planned or plan_replica(reqs, topology(), root, replica=replica, trajectory_id="synthetic",
                                  species_anchors=species)
    opened = lambda: topology().load_new(xyz, format=MemoryReader, dimensions=boxes, dt=5.)
    return plan, run_replica(plan, build_observers(plan), opened, root, chunk_frames=chunk, encoding=encoding)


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
    sources = {REPLICA: ReplicaSource(evidence_root(tmp_path, req.key), manifest.binding, SystemDefinition((("fixture", 1),), "x", "d"))}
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
    req, = requests(over=density("density_3d", [[-5, 5]] * 3, budget_bytes=80_000))
    plan = plan_replica((req,), fixture(), tmp_path, replica=REPLICA, trajectory_id="synthetic")
    limit = build_observers(plan)[0].limit
    with pytest.raises(ValueError, match="Lower chunk_frames"):
        stream((req,), tmp_path, planned=plan, xyz=np.repeat(POSITIONS[None], limit + 1, axis=0), chunk=limit + 1)
    assert not evidence_root(tmp_path, req.key).exists()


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
            replica = ("fixture", system, str(i))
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
                                             SystemDefinition((("fixture", 1),), "x", system))
    policy = InferencePolicy(draws=31, block_frames=2, min_effective=1, min_blocks=2)
    ordered = (("fixture", "one"), ("fixture", "two"))
    records = list(infer_distributions(req, sources, policy, contrast=ordered))
    for record in records:
        if record.replica:
            assert record.value == pytest.approx(expected[record.replica])
            counts, exposure = data[record.replica]
            identity = (asdict(req.key), asdict(record.window), asdict(policy),
                        [(r, m.scientific_id, asdict(sources[r].system)) for r, m in sorted(manifests.items())])
            stream_key = draw_key(policy.seed, identity, record.group, record.replica, "temporal")
            draws = []
            for ordinal in range(policy.draws):
                starts = draw_rng(stream_key, ordinal).integers(0, n - 1, size=n // 2)
                indices = np.column_stack((starts, starts + 1)).ravel()
                draws.append(counts[indices].sum() / exposure[indices].sum())
            np.testing.assert_allclose(record.confidence_interval, np.quantile(draws, [.025, .975]))
    contrast = next(r for r in records if r.record_kind == "contrast")
    means = [np.mean([v for r, v in expected.items() if r[:2] == system]) for system in ordered]
    assert contrast.value == pytest.approx(means[1] - means[0])
    reverse = list(infer_distributions(req, dict(reversed(tuple(sources.items()))), policy, contrast=ordered[::-1]))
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
    tight, = requests(r=rdf(edges_A=[[0, 2]], budget_bytes=1 << 20))
    roomy, = requests(r=rdf(edges_A=[[0, 2]], budget_bytes=2 << 20))
    assert tight.key == roomy.key
    with monkeypatch.context() as patch:
        def forbidden(*args, **kwargs):
            pytest.fail("FastNS allocated before the candidate census refusal")

        patch.setattr(pairs, "FastNS", forbidden)
        with pytest.raises(ValueError, match="grid candidates.*Raise budget_bytes"):
            stream((tight,), tmp_path, xyz=xyz, topology=topology)
    assert not evidence_root(tmp_path, tight.key).exists()
    _, done = stream((roomy,), tmp_path, xyz=xyz, topology=topology)
    counts, state = read(tmp_path, done[roomy.key], "radial_pair_count")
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
