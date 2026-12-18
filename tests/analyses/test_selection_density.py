"""Selection-centered Cartesian densities: the grid's origin is a selection's periodic geometric center.

Expectations are computed by hand from the unwrapped sites: the center is the
plain centroid of the selection's coherent image, and every population site
is binned at its minimum-image offset from it.
"""

import MDAnalysis as mda
import numpy as np
import pytest

from mdscope.analyses.distributions.density import selection_center
from mdscope.config.runs import measurement_requests
from mdscope.contracts.measurements import SELECTION_CENTER
from mdscope.contracts.outputs import ObservationState
from mdscope.core.grids import GridSupport
from mdscope.analyses.distributions.support import SupportScan
from tests.analyses.test_distributions import read, stream
from analysis_runs import nested

OBSERVED, MISSING = ObservationState.OBSERVED, ObservationState.MISSING_OBSERVATION
L = 20.
BOX = [L, L, L, 90., 90., 90.]
# Two protein sites straddling the x = 0 face, then four water sites.
NAMES = ["CA", "CA", "OW", "OW", "OW", "OW"]


def topology():
    u = mda.Universe.empty(len(NAMES), n_residues=len(NAMES), atom_resindex=np.arange(len(NAMES)), trajectory=True)
    u.add_TopologyAttr("names", NAMES)
    u.add_TopologyAttr("masses", [12., 12., 16., 16., 16., 16.])
    u.atoms.positions = np.zeros((len(NAMES), 3))
    u.dimensions = BOX
    return u


def requests(estimator, edges, **options):
    run = {"estimator": estimator, "population": "name OW", "reference": "selection", "center": "name CA",
           "edges_A": edges, **options}
    return measurement_requests({"analyses": nested("distributions", {"hyd": run})})


def frame(center, offsets):
    """Protein sites 1 Å either side of ``center`` along x; waters at ``offsets`` from it; all wrapped."""
    sites = np.vstack([center + [-1, 0, 0], center + [1, 0, 0], center + np.asarray(offsets, dtype=float)])
    return (sites % L).astype(np.float32)


# Offsets away from bin edges, where rounding of the centered coordinate could move a site across.
OFFSETS = [[1.5, .3, .7], [-2.5, .5, -.4], [.5, 3.5, -1], [-7, -7, 7]]
EDGES = [-8, -4, -2, 0, 2, 4, 8]


def histogram(offsets, rank):
    """The independent reference: counts of the offsets on ``EDGES`` per axis."""
    return np.histogramdd(np.asarray(offsets)[:, :rank], bins=[EDGES] * rank)[0]


def test_the_center_is_the_centroid_of_the_coherent_image():
    # Sites at x = 19.5 and 0.5 (one image: -0.5 and 0.5) are centered on the face, not at 10 Å.
    center = selection_center(np.array([[19.5, 4, 6], [.5, 6, 6]]), np.array([L, L, L]))
    np.testing.assert_allclose(center % L, [0, 5, 6], atol=1e-12)
    # Unequal spreads: the plain centroid of the unwrapped sites (18, 19 and 23 → 20), not a circular mean.
    center = selection_center(np.array([[18., 0, 0], [19, 0, 0], [3, 0, 0]]), np.array([L, L, L]))
    assert (center[0] + 1e-9) % L == pytest.approx(0, abs=1e-6)
    # No unique image: sites spread over the period have no center.
    assert selection_center(np.array([[0., 0, 0], [5, 0, 0], [10, 0, 0], [15, 0, 0]]), np.array([L, L, L])) is None
    assert selection_center(np.array([[0., 0, 0], [10, 0, 0]]), np.array([L, L, L])) is None


@pytest.mark.parametrize("rank", [1, 2, 3])
def test_densities_are_binned_about_the_selection_center_across_periodic_boundaries(tmp_path, rank):
    name = f"density_{rank}d"
    options = {"axis": "x"} if rank == 1 else {}
    req, = requests(name, [EDGES] * rank, **options)
    assert dict(req.criterion_values)["center_policy"] == f'"{SELECTION_CENTER}"'
    assert [item.id for item in req.selections] == ["population", "center"]
    # The protein crosses x = 0 in the first frame and sits mid-box in the second.
    xyz = np.stack([frame(np.array([0., 10, 10]), OFFSETS), frame(np.array([9., 3, 17]), OFFSETS)])
    _, done = stream((req,), tmp_path, xyz=xyz, boxes=[BOX] * 2, topology=topology)
    values, state = read(tmp_path, done[req.key], "bin_weight")
    expected = histogram(OFFSETS, rank)
    np.testing.assert_array_equal(values, [expected, expected])
    np.testing.assert_array_equal(state, OBSERVED)


def test_centering_removes_translation_not_rotation(tmp_path):
    req, = requests("density_2d", [EDGES] * 2)
    rng = np.random.default_rng(7)
    shifts = rng.uniform(-50, 50, (5, 3))
    xyz = np.stack([frame(np.array([4., 4, 4]) + shift, OFFSETS) for shift in shifts])
    _, done = stream((req,), tmp_path / "moved", xyz=xyz, boxes=[BOX] * len(xyz), topology=topology)
    values, _ = read(tmp_path / "moved", done[req.key], "bin_weight")
    np.testing.assert_array_equal(values, [histogram(OFFSETS, 2)] * len(xyz))
    # A rotation of the whole system about the center turns the map with it: the grid never rotates.
    turn = np.array([[0., -1, 0], [1, 0, 0], [0, 0, 1]])
    rotated = frame(np.array([10., 10, 10]), np.asarray(OFFSETS) @ turn.T)
    _, done = stream((req,), tmp_path / "turned", xyz=rotated[None], topology=topology)
    values, _ = read(tmp_path / "turned", done[req.key], "bin_weight")
    np.testing.assert_array_equal(values[0], histogram(np.asarray(OFFSETS) @ turn.T, 2))
    assert not np.array_equal(values[0], histogram(OFFSETS, 2))


def test_an_ambiguous_center_makes_its_frame_unavailable(tmp_path):
    req, = requests("density_3d", [EDGES] * 3)
    good = frame(np.array([10., 10, 10]), OFFSETS)
    spread = good.copy()
    spread[0, 0], spread[1, 0] = 0., 10.  # half a period apart: no unique image
    _, done = stream((req,), tmp_path, xyz=np.stack([good, spread, good]), boxes=[BOX] * 3, topology=topology)
    values, state = read(tmp_path, done[req.key], "bin_weight")
    assert [bool(np.all(item == OBSERVED)) for item in state] == [True, False, True]
    assert np.all(state[1] == MISSING) and values.mask[1].all()


def test_analytical_density_of_a_lattice_about_a_moving_center(tmp_path):
    """A 1 Å cubic lattice around the center fills each 2 Å³ bin with 8 sites: 8/(8 Å³) = 1 Å⁻³."""
    lattice = np.array([[x, y, z] for x in np.arange(-3.5, 4) for y in np.arange(-3.5, 4) for z in np.arange(-3.5, 4)])
    names = ["CA", "CA"] + ["OW"] * len(lattice)

    def universe():
        u = mda.Universe.empty(len(names), n_residues=len(names), atom_resindex=np.arange(len(names)),
                               trajectory=True)
        u.add_TopologyAttr("names", names)
        u.add_TopologyAttr("masses", [12.] * len(names))
        u.atoms.positions = np.zeros((len(names), 3))
        u.dimensions = BOX
        return u

    req, = requests("density_3d", [[-4, -2, 0, 2, 4]] * 3)
    xyz = np.stack([frame(np.array(center), lattice) for center in ([19.7, .2, 10], [3., 15, 1.5])])
    _, done = stream((req,), tmp_path, xyz=xyz, boxes=[BOX] * 2, topology=universe)
    values, _ = read(tmp_path, done[req.key], "bin_weight")
    measures, _ = read(tmp_path, done[req.key], "bin_measure")
    np.testing.assert_array_equal(values, 8)
    # Saved measures are nm³ (2 Å = 0.2 nm): 8 sites per 0.008 nm³.
    np.testing.assert_allclose(values / measures, 8 / .008)


def test_automatic_selection_centered_grid_resolves_like_any_cartesian_grid():
    scan = SupportScan()
    scan.add(np.diag([30., 34, 41]))
    run = {"population": "name OW", "reference": "selection", "center": "name CA", "bins": {"width": 2}}
    records = {}
    measurement_requests({"analyses": {"distributions": {"density_3d": {"hyd": run}}}},
                         grids=GridSupport({"s/r1": scan.receipt()}), records=records)
    assert [axis[-1] for axis in records["distributions.density_3d.hyd"]["edges_A"]] == [14.0, 16.0, 20.0]


@pytest.mark.parametrize("run,message", [
    ({"reference": "selection"}, "requires a center selection"),
    ({"center": "name CA"}, r"reference 'box_center' does not use \['center'\]"),
    ({"reference": "selection", "center": "name CA", "membrane": "name P"},
     r"reference 'selection' does not use \['membrane'\]"),
    ({"reference": "selection", "center": "name CA", "domain_pair": ["resid 1", "resid 2"]},
     r"reference 'selection' does not use \['domain_pair'\]"),
])
def test_incompatible_center_combinations_are_refused(run, message):
    with pytest.raises(ValueError, match=message):
        measurement_requests({"analyses": {"distributions": {"density_2d": {"hyd": {
            "population": "name OW", "edges_A": [[-2, 0, 2]] * 2, **run}}}}})
