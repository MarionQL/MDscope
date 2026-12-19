"""Independent references for displacement under constant-pressure (fluctuating) periodic cells.

Stored frames are generated the way a constant-pressure engine writes them: the barostat rescales the stored
(wrapped) coordinates affinely with the cell about its origin, x H_{i-1}^{-1} H_i, a thermal step follows, and
the result is wrapped into the new primary cell and stored in float32. The displacement-preserving
("toroidal", TOR) displacement of every step is then the move itself, known from the generating process alone
with no minimum image: the references below are sums of those moves and direct O(n²) averages over them.
Every representation of one frame by other lattice images (per atom, per frame, far away, or the
lattice-preserving unwrapping a no-jump tool writes) must give the same evidence.
"""

import MDAnalysis as mda
from MDAnalysis.analysis.msd import EinsteinMSD
from MDAnalysis.coordinates.memory import MemoryReader
from MDAnalysis.lib.mdamath import triclinic_vectors
from MDAnalysis.transformations import NoJump
import numpy as np
import pytest

from mdscope.pipeline import streaming
from mdscope.pipeline.observers import evidence_root
from mdscope.statistics.displacement import infer_displacement
from tests.analyses.test_native_displacement import (
    curve, decoded, measure, multi_reference, request, single_reference, universe,
)


def cells(dims):
    """Stored cell dimensions (float32, as a trajectory holds them) and their row-vector cell matrices."""
    dims = np.asarray(dims, dtype=np.float32)
    return dims, np.array([triclinic_vectors(d) for d in dims], dtype=float)


def fluctuating(n, base, scale, seed=1, gamma=0., tilt=0.):
    """Cells fluctuating about ``base`` by a relative ``scale`` per length (independently along each axis),
    ``gamma`` degrees in the in-plane angle and ``tilt`` degrees in the out-of-plane angles."""
    rng = np.random.default_rng(seed)
    dims = np.repeat(np.asarray(base, dtype=float)[None], n, axis=0)
    dims[:, :3] *= 1 + scale * (np.sin(np.arange(n) / 7.)[:, None] + rng.normal(0, .5, (n, 3)))
    dims[:, 5] += gamma * rng.normal(0, 1, n)
    dims[:, 3:5] += tilt * rng.normal(0, 1, (n, 2))
    return cells(dims)


def primary(x, cell):
    """Coordinates in the primary cell of ``cell`` (fractions in [0, 1)), stored in float32."""
    fractions = x @ np.linalg.inv(cell)
    return ((fractions - np.floor(fractions)) @ cell).astype(np.float32).astype(float)


def engine(matrices, start, thermal):
    """Stored frames of a constant-pressure engine and the displacement of every step.

    Step i rescales the previous stored coordinates with the cell, adds ``thermal[i]`` and wraps into the new
    primary cell. Returns the stored frames [frame, lipid, 3] and the cumulative displacement since frame 0.
    """
    stored = np.empty((len(matrices), *start.shape))
    moves = np.zeros_like(stored)
    stored[0] = primary(start, matrices[0])
    for i in range(1, len(matrices)):
        moved = stored[i - 1] @ np.linalg.inv(matrices[i - 1]) @ matrices[i] + thermal[i]
        stored[i] = primary(moved, matrices[i])
        moves[i] = moved - stored[i - 1]
    return stored, np.cumsum(moves, axis=0)


def translated(stored, matrices, spread, seed=4):
    """The same frames with every atom moved by its own random lattice vector of its own frame's cell."""
    shifts = np.random.default_rng(seed).integers(-spread, spread + 1, stored.shape)
    return (stored + np.einsum("fak,fkj->faj", shifts, matrices)).astype(np.float32).astype(float)


def no_jump(stored, dims):
    """The lattice-preserving unwrapping of an external tool (MDAnalysis ``NoJump``, Kulke & Vermaas 2022)."""
    u = universe(stored, dims)
    u.trajectory.add_transformations(NoJump())
    anchors = u.select_atoms("name P")
    return np.array([anchors.positions.astype(float) for _ in u.trajectory])


def membrane(n, count, seed=7, sigma=.5, drift=(0., 0.)):
    """Start positions in two leaflets and thermal steps with an optional collective drift per step."""
    rng = np.random.default_rng(seed)
    start = np.zeros((count, 3))
    start[:, :2] = rng.uniform(0, 20., (count, 2))
    start[:, 2] = np.where(np.arange(count) < count // 2, 8., 12.)
    thermal = np.zeros((n, count, 3))
    thermal[:, :, :2] = rng.normal(0, sigma, (n, count, 2)) + np.asarray(drift)
    return start, thermal


LOWER, UPPER = ("lower",), ("upper",)


@pytest.mark.parametrize("first_image", [0., 10., -20.])
def test_stationary_anchor_in_a_changing_cell_does_not_move_in_any_image(tmp_path, first_image):
    """The reported counterexample: an anchor stored at 1 Å in a 10 Å cell and at 1 Å in the next, 11 Å cell
    has not moved. Storing the first frame's image at 11 Å (or -19 Å) must not change that; the superseded
    reconstruction, which took the destination cell's minimum image of the stored change, reported 1 Å."""
    anchors = np.zeros((3, 2, 3))
    anchors[:, :, :2] = 1.
    anchors[:, :, 2] = [4., 6.]
    anchors[0, :, 0] += first_image
    dims = [[length, length, 30., 90., 90., 90.] for length in (10., 11., 10.5)]
    req = request("single_origin_msd")
    sources, _ = measure(req, lambda: universe(anchors, dims), 2, tmp_path)
    for group in (LOWER, UPPER):
        _, values = curve(req, sources, group)
        np.testing.assert_allclose(values, 0., atol=1e-10)
    superseded = anchors[1, 0, 0] - anchors[0, 0, 0]
    superseded -= 11. * np.rint(superseded / 11.)
    assert superseded == pytest.approx({0.: 0., 10.: 1., -20.: -2.}[first_image])


def npt_frames(n=600, count=16, scale=.01, base=(20., 20., 30., 90., 90., 90.), **cell):
    dims, matrices = fluctuating(n, base, scale, **cell)
    start, thermal = membrane(n, count)
    stored, displaced = engine(matrices, start, thermal)
    return dims, matrices, stored, displaced


@pytest.mark.parametrize("representation", ["translated", "far", "no_jump"])
def test_one_npt_trajectory_is_one_measurement_in_every_image_representation(tmp_path, representation):
    """Primary-cell storage, per-atom per-frame lattice translations, a far offset and an external no-jump
    unwrapping of the same constant-pressure frames give the same evidence, equal to the generating process."""
    dims, matrices, stored, displaced = npt_frames()
    other = {"translated": lambda: translated(stored, matrices, 3),
             "far": lambda: translated(stored, matrices, 0) + np.einsum("k,fkj->fj", [40, -30, 2], matrices)[:, None],
             "no_jump": lambda: no_jump(stored, dims)}[representation]()
    req = request("multi_origin_msd")
    results = {}
    for name, frames in (("primary", stored), (representation, other)):
        _, manifest = measure(req, lambda frames=frames: universe(frames, dims), 16, tmp_path / name,
                              frames=slice(0, None, 10), chunk=7)
        results[name] = decoded(manifest, evidence_root(tmp_path / name, req.key), req)
        sources, _ = measure(req, lambda frames=frames: universe(frames, dims), 16, tmp_path / f"{name}_curve",
                             frames=slice(0, None, 10), chunk=7)
        for group, members in ((LOWER, slice(0, 8)), (UPPER, slice(8, 16))):
            _, values = curve(req, sources, group)
            np.testing.assert_allclose(values, multi_reference(displaced[::10, members]), rtol=1e-4, atol=1e-3)
    # float32 storage far from the origin (800 Å) carries about 1e-4 Å of rounding per coordinate.
    tolerance = 2e-3 if representation == "far" else 2e-4
    for group, (values, state) in results["primary"].items():
        np.testing.assert_array_equal(results[representation][group][1], state)
        np.testing.assert_allclose(results[representation][group][0], values, atol=tolerance)


def test_brownian_diffusion_is_recovered_under_a_fluctuating_cell(tmp_path):
    """Known D = 0.5 nm²/ns (σ² = 2·D·Δt per lateral axis, Δt = 10 ps) with 0.5 % box fluctuations, stored in
    randomly translated images. Single-origin and multi-origin MSD equal direct references over the generated
    displacement; the coefficient equals an independent fit of the reference MSD and recovers D."""
    n, count, dt, coefficient = 801, 200, 10., .5
    sigma = np.sqrt(2 * coefficient * .1 * dt)          # Å per step and axis: 1 nm²/ns is 0.1 Å²/ps
    dims, matrices = fluctuating(n, (60., 60., 80., 90., 90., 90.), .005, seed=11)
    start, thermal = membrane(n, count, seed=12, sigma=sigma)
    start[:, :2] *= 3.
    stored, displaced = engine(matrices, start, thermal)
    frames = translated(stored, matrices, 2)
    sampled = displaced[::5]
    lags = dt * 5 * np.arange(len(sampled))
    for estimator, reference in (("single_origin_msd", single_reference), ("multi_origin_msd", multi_reference)):
        req = request(estimator)
        sources, _ = measure(req, lambda: universe(frames, dims, dt=dt), count, tmp_path / estimator,
                             frames=slice(0, None, 5), chunk=40)
        for group, members in ((LOWER, slice(0, 100)), (UPPER, slice(100, 200))):
            times, values = curve(req, sources, group)
            np.testing.assert_allclose(times, lags)
            np.testing.assert_allclose(values, reference(sampled[:, members]), rtol=1e-4, atol=1e-3)
    req = request("diffusion_coefficient", fit_window_ps=[100, 1000])
    sources, _ = measure(req, lambda: universe(frames, dims, dt=dt), count, tmp_path / "fit",
                         frames=slice(0, None, 5), chunk=40)
    rows = {r.group: r for r in infer_displacement(req, sources) if r.record_kind == "replica"}
    window = (lags >= 100) & (lags <= 1000)
    for group, members in ((LOWER, slice(0, 100)), (UPPER, slice(100, 200))):
        msd = multi_reference(sampled[:, members])
        slope = np.polyfit(lags[window], msd[window], 1)[0]
        # D = slope / 4 in two lateral dimensions; 1 Å²/ps = 10 nm²/ns.
        assert rows[group].diffusion_fit.status == "fit"
        assert rows[group].value == pytest.approx(2.5 * slope, rel=1e-4)
        assert rows[group].value == pytest.approx(coefficient, rel=.15)


@pytest.mark.parametrize("trend", ["expanding", "contracting", "oscillating"])
def test_repeated_crossings_while_the_cell_expands_or_contracts(tmp_path, trend):
    """Fast anchors cross the faces several times between retained frames while the cell changes by up to 20 %."""
    n, count = 61, 4
    t = np.arange(n) / (n - 1)
    scale = {"expanding": 1 + .2 * t, "contracting": 1.2 - .2 * t, "oscillating": 1 + .1 * np.sin(6 * np.pi * t)}[trend]
    dims, matrices = cells([[20. * s, 18. * s, 30., 90., 90., 90.] for s in scale])
    start = np.array([[19., 1., 8.], [5., 17., 8.], [10., 10., 12.], [2., 2., 12.]])
    thermal = np.zeros((n, count, 3))
    thermal[1:, 0, :2] = (3.9, .7)                       # crosses x every ~5 frames: several per retained interval
    thermal[1:, 1, :2] = (-4.3, 4.1)                     # crosses both faces backwards in x, forwards in y
    thermal[1:, 2, 0] = 6. * np.cos(np.pi * np.arange(1, n) / 3)   # out and back across a face
    stored, displaced = engine(matrices, start, thermal)
    req = request("single_origin_msd")
    sources, _ = measure(req, lambda: universe(translated(stored, matrices, 2, seed=8), dims), count, tmp_path,
                         frames=slice(0, None, 6), chunk=3)
    for group, members in ((LOWER, [0, 1]), (UPPER, [2, 3])):
        _, values = curve(req, sources, group)
        np.testing.assert_allclose(values, single_reference(displaced[::6, members]), rtol=1e-5, atol=1e-3)


@pytest.mark.parametrize(("gamma", "tilt"), [(2., 0.), (2., 1.5)])
def test_triclinic_cell_with_changing_vectors(tmp_path, gamma, tilt):
    """A hexagonal cell (γ = 60°) whose lengths and in-plane angle fluctuate, optionally with tilted out-of-plane
    vectors (α, β ≠ 90°), stored in random images of each frame's own cell vectors."""
    dims, matrices = fluctuating(400, (24., 24., 40., 90., 90., 60.), .01, seed=5, gamma=gamma, tilt=tilt)
    start, thermal = membrane(400, 8, seed=6, sigma=1.4)
    stored, displaced = engine(matrices, start, thermal)
    req = request("multi_origin_msd")
    sources, _ = measure(req, lambda: universe(translated(stored, matrices, 2, seed=9), dims), 8, tmp_path,
                         frames=slice(0, None, 8), chunk=5)
    for group, members in ((LOWER, slice(0, 4)), (UPPER, slice(4, 8))):
        _, values = curve(req, sources, group)
        np.testing.assert_allclose(values, multi_reference(displaced[::8, members]), rtol=1e-4, atol=1e-3)


@pytest.mark.parametrize("frame", ["laboratory", "membrane"])
def test_collective_translation_on_lipid_diffusion_under_a_fluctuating_cell(tmp_path, frame):
    """A whole-membrane drift of (0.6, -0.4) Å per frame adds v²t² in the laboratory frame; the membrane frame
    subtracts the equal-weight mean displacement of every bound marker (both leaflets) and nothing else."""
    dims, matrices = fluctuating(300, (20., 20., 30., 90., 90., 90.), .01, seed=3)
    start, thermal = membrane(300, 24, seed=4, drift=(.6, -.4))
    stored, displaced = engine(matrices, start, thermal)
    expected = displaced[::3].copy()
    if frame == "membrane":
        expected[:, :, :2] -= expected[:, :, :2].mean(axis=1, keepdims=True)
    req = request("multi_origin_msd", reference_frame=frame)
    sources, _ = measure(req, lambda: universe(translated(stored, matrices, 1), dims), 24, tmp_path,
                         frames=slice(0, None, 3))
    for group, members in ((LOWER, slice(0, 12)), (UPPER, slice(12, 24))):
        _, values = curve(req, sources, group)
        np.testing.assert_allclose(values, multi_reference(expected[:, members]), rtol=1e-4, atol=1e-3)


def test_native_reconstruction_is_independent_of_the_analysis_sampling_interval(tmp_path):
    """Every stride follows every stored frame: at the frames two strides share, their displacements agree."""
    dims, matrices, stored, displaced = npt_frames(n=241, count=8, scale=.02)
    frames = translated(stored, matrices, 2)
    req = request("single_origin_msd")
    shared = {}
    for stride in (1, 3, 8, 24, 40):
        sources, _ = measure(req, lambda: universe(frames, dims), 8, tmp_path / str(stride),
                             frames=slice(0, None, stride), chunk=4)
        times, values = curve(req, sources)
        np.testing.assert_allclose(values, single_reference(displaced[::stride, :4]), rtol=1e-5, atol=1e-3)
        shared[stride] = dict(zip(times.tolist(), values.tolist(), strict=True))
    for stride in (3, 8, 24, 40):
        for time, value in shared[stride].items():
            assert value == pytest.approx(shared[1][time], rel=1e-9, abs=1e-9)


@pytest.mark.recovery
@pytest.mark.parametrize("chunk", [1, 4, 7])
def test_chunked_interrupted_and_resumed_npt_execution_equals_one_pass(tmp_path, monkeypatch, chunk):
    dims, matrices, stored, _ = npt_frames(n=181, count=8)
    frames = translated(stored, matrices, 3)
    req = request("multi_origin_msd")

    def opener():
        return universe(frames, dims)

    _, whole = measure(req, opener, 8, tmp_path / "whole", frames=slice(0, None, 6), chunk=181)
    atomic = streaming.atomic_json

    def interrupt(path, data):
        atomic(path, data)
        if data.get("next_part") == 2:
            raise RuntimeError("interrupted")

    root = tmp_path / "resumed"
    with monkeypatch.context() as patch:
        patch.setattr(streaming, "atomic_json", interrupt)
        with pytest.raises(RuntimeError, match="interrupted"):
            measure(req, opener, 8, root, frames=slice(0, None, 6), chunk=chunk)
    _, resumed = measure(req, opener, 8, root, frames=slice(0, None, 6), chunk=chunk)
    expected = decoded(whole, evidence_root(tmp_path / "whole", req.key), req)
    actual = decoded(resumed, evidence_root(root, req.key), req)
    assert expected.keys() == actual.keys()
    for group, (values, state) in expected.items():
        np.testing.assert_array_equal(actual[group][0], values)
        np.testing.assert_array_equal(actual[group][1], state)


@pytest.mark.parametrize("damage", ["position", "cell", "flattened", "rewound", "duplicated"])
def test_unusable_native_frames_under_a_fluctuating_cell_split_blocks_and_nothing_else(tmp_path, damage):
    """Non-finite coordinates, a missing or flattened cell (no unique image of any step), and a stored time that
    does not advance (segments joined with an overlap) each break continuity at frame 5 only."""
    dims, matrices, stored, displaced = npt_frames(n=13, count=4)
    frames = translated(stored, matrices, 2)
    dims = dims.copy()
    times = np.arange(13.)
    if damage == "position":
        frames[5, 0, 0] = np.nan
    elif damage == "cell":
        dims[5, :3] = 0
    elif damage == "flattened":
        dims[5, 5] = 1e-3                                # γ → 0: a cell of almost no width
    elif damage == "rewound":
        times[5] = 3.5
    else:
        times[5] = times[4]
    req = request("multi_origin_msd")
    sources, _ = measure(req, lambda: universe(frames, dims, times=times), 4, tmp_path, frames=slice(0, None, 4))
    rows = [r for r in infer_displacement(req, sources) if r.group == LOWER and r.record_kind == "replica"]
    assert [r.eligible_count for r in rows] == [4, 2, 0, 0]
    # Within the blocks [0, 4] and [8, 12] the displacement is still the generated one.
    blocks = np.stack([displaced[4] - displaced[0], displaced[12] - displaced[8]])[:, :2, :2]
    assert rows[1].value == pytest.approx(np.mean(np.sum(blocks ** 2, axis=-1)), rel=1e-5)


def test_external_msd_in_a_fixed_cell_and_the_external_unwrapping_convention_under_npt(tmp_path):
    """In a fixed cell every unwrapping convention agrees: the multi-origin MSD equals MDAnalysis EinsteinMSD
    (lateral, every origin) of the MDAnalysis NoJump trajectory. Under a fluctuating cell NoJump preserves the
    lattice image count (``LAT``: u_i = (s_i + n_i) H_i), which differs from the displacement-preserving steps
    measured here by the barostat rescaling of the image vectors n_i H_i; it matches its own LAT reference."""
    n, count = 400, 8
    start, thermal = membrane(n, count, seed=21, sigma=1.2)
    fixed_dims, fixed = cells(np.repeat([[20., 20., 30., 90., 90., 90.]], n, axis=0))
    stored, _ = engine(fixed, start, thermal)
    req = request("multi_origin_msd")
    sources, _ = measure(req, lambda: universe(stored, fixed_dims), count, tmp_path / "fixed", frames=slice(0, None, 4))
    _, values = curve(req, sources)
    unwrapped = no_jump(stored, fixed_dims)[::4, :count // 2]
    external = mda.Universe.empty(count // 2, trajectory=True).load_new(
        unwrapped.astype(np.float32), format=MemoryReader)
    external.add_TopologyAttr("names", ["P"] * (count // 2))
    msd = EinsteinMSD(external, select="name P", msd_type="xy", fft=False).run()
    np.testing.assert_allclose(values, msd.results.timeseries, rtol=1e-5, atol=1e-3)

    dims, matrices = fluctuating(n, (20., 20., 30., 90., 90., 90.), .05, seed=22)
    stored, displaced = engine(matrices, start, thermal)
    fractions = stored[0] @ np.linalg.inv(matrices[0]) + np.cumsum(
        np.concatenate([np.zeros((1, count, 3)), np.einsum("fak,fkj->faj", thermal[1:], np.linalg.inv(matrices[1:]))]),
        axis=0)
    lattice = np.einsum("fak,fkj->faj", fractions, matrices)
    nojump = no_jump(stored, dims)
    np.testing.assert_allclose(nojump[:, :, :2], lattice[:, :, :2], atol=2e-3)
    tor = stored[0] + displaced
    assert np.max(np.abs(nojump[-1, :, :2] - tor[-1, :, :2])) > .1


def test_evidence_of_the_superseded_reconstruction_is_refused_not_reused(tmp_path, monkeypatch):
    """The reconstruction policy is part of the bound scientific identity: evidence written by the earlier
    policy (stored images differenced directly) is refused and left in place, never resumed or reused."""
    from mdscope.pipeline import observers

    dims, matrices, stored, _ = npt_frames(n=25, count=4)
    req = request("multi_origin_msd")
    with monkeypatch.context() as patch:
        patch.setattr(observers, "DISPLACEMENT_RECONSTRUCTION", "native-frame-minimum-image-steps/destination-cell")
        _, earlier = measure(req, lambda: universe(stored, dims), 4, tmp_path, frames=slice(0, None, 4))
    with pytest.raises(ValueError, match="left unchanged; move it aside"):
        measure(req, lambda: universe(stored, dims), 4, tmp_path, frames=slice(0, None, 4))
    assert (evidence_root(tmp_path, req.key) / "manifest.json").is_file()
    _, current = measure(req, lambda: universe(stored, dims), 4, tmp_path / "new", frames=slice(0, None, 4))
    assert current.binding.bound_scientific_id != earlier.binding.bound_scientific_id
