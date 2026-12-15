"""Automatic distribution boundaries: the configuration hierarchy and the periodic support they resolve to.

Expected grids are worked out by hand from the cells (half a cell length,
rounded inward to whole widths about the origin) and written as the explicit
configuration a user would author; a resolved run must be that exact
measurement.
"""
import copy
import json

from MDAnalysis.lib.mdamath import triclinic_vectors
import numpy as np
import pytest

from mdscope.analyses.distributions.support import SupportScan
from mdscope.config.options import ANALYSES
from mdscope.config.runs import automatic_grid, measurement_requests
from mdscope.core.grids import POLICY, GridSupport
from tests.contracts.test_analysis_hierarchy import without_face_spacing

BULK = {"target": "name T", "partner": "name W*", "reference": "bulk"}


def cell(*dimensions):
    return triclinic_vectors(np.array(dimensions, dtype=np.float32)).astype(np.float64)


def support(*boxes):
    scan = SupportScan()
    for box in boxes:
        scan.add(None if box is None else cell(*box) if len(box) == 6 else np.asarray(box, dtype=float))
    return scan.receipt()


def study(**runs):
    return {"analyses": {"distributions": runs}}


def resolve(document, supports):
    records = {}
    requests = measurement_requests(document, grids=GridSupport(supports), records=records)
    return requests, records


def regular(start, stop, width):
    return {"start": start, "stop": stop, "width": width}


# One orthorhombic cell: half-lengths 23.65, 25.55 and 31.95 Å.
CELL = [47.3, 51.1, 63.9, 90, 90, 90]
ONE = {"s/r1": support(CELL)}


# The configuration hierarchy ----------------------------------------------------------------------------------------

def test_omitted_bins_are_automatic_at_each_estimators_declared_width():
    document = study(density_1d={"z": {"population": "name P"}}, density_2d={"xy": {"population": "name P"}},
                     density_3d={"xyz": {"population": "name P"}}, rdf={"g": BULK})
    provisional = measurement_requests(document)
    assert all(map(automatic_grid, provisional))
    widths = {request.key.estimator_id: json.loads(dict(request.criterion_values)["grid"]) for request in provisional}
    assert {name: [axis["automatic"]["width"] for axis in spec["axes"]] for name, spec in widths.items()} == {
        "density_1d": [1.0], "density_2d": [2.0, 2.0], "density_3d": [2.0, 2.0, 2.0], "rdf": [.1]}
    # The declared defaults are those of the configuration authority.
    assert [ANALYSES["distributions"].estimators[name]["bins"].fields["width"].default
            for name in ("density_1d", "density_2d", "density_3d", "rdf")] == [1.0, 2.0, 2.0, .1]
    resolved, records = resolve(document, ONE)
    assert not any(map(automatic_grid, resolved))
    explicit = measurement_requests(study(
        density_1d={"z": {"population": "name P", "bins": {"z": regular(-31, 31, 1)}}},
        density_2d={"xy": {"population": "name P", "bins": {"x": regular(-22, 22, 2), "y": regular(-24, 24, 2)}}},
        density_3d={"xyz": {"population": "name P", "bins": {"x": regular(-22, 22, 2), "y": regular(-24, 24, 2),
                                                              "z": regular(-30, 30, 2)}}},
        rdf={"g": {**BULK, "edges_A": [[round(.1 * i, 1) for i in range(151)]]}}))
    assert [request.key for request in resolved] == [request.key for request in explicit]
    assert records["distributions.rdf.g"]["limits"][0]["constraint"] == "RDF periodic search radius"
    assert records["distributions.density_1d.z"]["widths_A"] == [1.0]


def test_a_shared_width_and_per_axis_overrides():
    resolved, records = resolve(study(density_2d={"m": {"population": "name P", "bins": {
        "width": 1.0, "y": {"width": .5}}}}), ONE)
    expected, = measurement_requests(study(density_2d={"m": {"population": "name P", "bins": {
        "x": regular(-23, 23, 1), "y": regular(-25.5, 25.5, .5)}}}))
    assert resolved[0].key == expected.key
    # One axis explicit, the other automatic at the shared width.
    resolved, records = resolve(study(density_2d={"m": {"population": "name P", "bins": {
        "width": 2, "x": {"start": -10, "stop": 10}}}}), ONE)
    expected, = measurement_requests(study(density_2d={"m": {"population": "name P", "bins": {
        "x": regular(-10, 10, 2), "y": regular(-24, 24, 2)}}}))
    assert resolved[0].key == expected.key
    assert [limit["axis"] for limit in records["distributions.density_2d.m"]["limits"]] == ["y"]
    assert records["distributions.density_2d.m"]["authored"]["axes"][0] == {"regular": regular(-10., 10., 2.)}


def test_extent_is_a_symmetric_explicit_grid_and_never_needs_trajectories():
    request, = measurement_requests(study(density_3d={"h": {"population": "name OW", "bins": {"extent": 20,
                                                                                               "width": 2}}}))
    assert not automatic_grid(request)
    edges = [list(range(-20, 21, 2))] * 3
    explicit, = measurement_requests(study(density_3d={"h": {"population": "name OW", "edges_A": edges}}))
    assert request.key == explicit.key
    # A per-axis extent overrides the shared one.
    request, = measurement_requests(study(density_2d={"h": {"population": "name OW", "bins": {
        "extent": 4, "width": 2, "y": {"extent": 2}}}}))
    explicit, = measurement_requests(study(density_2d={"h": {"population": "name OW",
                                                             "edges_A": [[-4, -2, 0, 2, 4], [-2, 0, 2]]}}))
    assert request.key == explicit.key


def test_explicit_regular_and_nonuniform_grids_keep_their_identities():
    """Identities of explicit grids are those of the base revision this change was made on."""
    cases = {
        "1ef30866522f0dc37612dec4820c49be88a227fc47f376bffef2daf8ad700098": {
            "density_1d": {"a": {"population": "name P", "edges_A": [[-40, -20, 0, 20, 40]]}}},
        "ea667eb6c337b910b7500e5fc138a1bc24216b727836e85ebd6d6c820560076f": {
            "density_1d": {"a": {"population": "name P", "reference": "membrane", "membrane": "name P",
                                 "bins": {"z": regular(-40, 40, 10)}}}},
        "81a6ccee45027f0905dacbd4f80111b6e5e7c2d7a3c12dd9fd93cd8fa192e71b": {
            "density_2d": {"a": {"population": "name P", "bins": {"x": regular(0, 80, 20),
                                                                   "y": regular(0, 80, 20)}}}},
        "1aa9fc10126506cc52f91dc96646f9e2c4bfb218b211105e2a66ff5b2f247ba2": {
            "density_2d": {"a": {"population": "name P", "direction_xy": [1, 2],
                                 "edges_A": [[-10, -1, 0, 3, 10], [-5, 5]]}}},
        "ef26b4203a75c23f98e7fa38863e4e0cf533584327129cc3fecaf9d36d293b12": {
            "density_3d": {"a": {"population": "name OW", "edges_A": [[-20, 0, 20]] * 3}}},
        "500a1dd068082e09eb57649eaa2789f3499d04bdee937c5ae7cafbc3f84c3638": {
            "rdf": {"a": {"target": "name P", "partner": "name OW", "reference": "bulk",
                          "bins": regular(0, 12, 2)}}},
        "89dc1c443b6f2305ee3de8bde112bcb1195d39b37242b1348a83a8da973b33f2": {
            "rdf": {"a": {"target": "name P", "partner": "name OW", "reference": "aqueous", "membrane": "name P",
                          "half_width_A": 15, "axis": "z", "edges_A": [[0, .5, 1, 2, 4, 8]]}}},
    }
    # Runs whose observations use the periodic face spacing (both density_1d cases) carry the face-spacing
    # policy: their identities differ from the base by that criterion alone. Every other identity is unchanged.
    spacing = {"1ef30866522f0dc37612dec4820c49be88a227fc47f376bffef2daf8ad700098":
               "1e66c8b92a41abe334e080428c6bcbb6503e83457f50e514c712df300d655ee2",
               "ea667eb6c337b910b7500e5fc138a1bc24216b727836e85ebd6d6c820560076f":
               "0ed3924aeb6d61417fa1ce978458e56e6f1d6577bdf7ac609aac1a7903c7dd5e"}
    for base, runs in cases.items():
        request, = measurement_requests(study(**runs))
        assert ("face_spacing" in dict(request.criterion_values)) == (base in spacing)
        assert without_face_spacing(request) == base
        assert request.key.scientific_id == spacing.get(base, base)
        # Expansion with a support summary never touches an explicit grid.
        assert resolve(study(**runs), ONE)[0][0].key.scientific_id == request.key.scientific_id


@pytest.mark.parametrize("run,message", [
    ({"bins": {"width": 1}, "edges_A": [[0, 1]]}, r"set bins .* or edges_A .*not both"),
    ({"bins": {"z": {"start": -4}}}, r"bins\.z needs both start and stop"),
    ({"bins": {"z": {"start": -4, "stop": 4, "extent": 4}}}, r"bins\.z: set start and stop or extent, not both"),
    ({"bins": {"x": {"extent": 4}}}, r"bins sets x, but the grid's axes are z"),
    ({"bins": {"width": 0}}, r"bins\.width must be a finite number > 0"),
    ({"bins": {"z": {"start": -4, "stop": 4, "width": 3}}}, r"not a whole number of 3(\.0)? Å widths"),
])
def test_ambiguous_or_conflicting_grids_are_refused(run, message):
    with pytest.raises(ValueError, match=message):
        measurement_requests(study(density_1d={"z": {"population": "name P", **run}}))


def test_a_rotated_grid_is_automatic_on_both_axes_or_neither():
    document = study(density_2d={"r": {"population": "name P", "direction_xy": [1, 1],
                                       "bins": {"x": {"extent": 10}}}})
    with pytest.raises(ValueError, match="rotated 2D grid has automatic boundaries on both axes or on neither"):
        resolve(document, ONE)


# Inward rounding and the limiting geometry ----------------------------------------------------------------------

def test_boundaries_round_inward_to_whole_widths_and_keep_exact_multiples():
    # 23.65 Å by 1.5 Å widths: 15 widths reach 22.5 Å; a 16th would pass the cell.
    resolved, records = resolve(study(density_2d={"m": {"population": "name P", "bins": {"width": 1.5}}}), ONE)
    assert records["distributions.density_2d.m"]["edges_A"][0][-1] == 22.5
    assert records["distributions.density_2d.m"]["edges_A"][1][-1] == 25.5  # 25.55 Å: 17 widths
    # A half-length that is an exact multiple is kept: a 44 Å cell holds ±22 Å of 2 Å bins.
    _, records = resolve(study(density_2d={"m": {"population": "name P"}}),
                         {"s/r1": support([44, 48, 60, 90, 90, 90])})
    assert records["distributions.density_2d.m"]["edges_A"][0][::11] == [-22.0, 0.0, 22.0]
    # A width wider than the supported half-extent has no bin, and resolution says why.
    with pytest.raises(ValueError, match=r"supported ±23\.65 Å .* holds no 30(\.0)? Å bin"):
        resolve(study(density_2d={"m": {"population": "name P", "bins": {"width": 30}}}), ONE)


def test_one_grid_for_every_system_and_replica_limited_by_the_smallest_cell():
    supports = {"plain/r1": support([50, 50, 80, 90, 90, 90]),
                "plain/r2": support([49, 52, 80, 90, 90, 90]),
                "enriched/r1": support([51, 46.5, 90, 90, 90, 90])}
    resolved, records = resolve(study(density_3d={"m": {"population": "name P", "bins": {"width": 2}}}), supports)
    record = records["distributions.density_3d.m"]
    assert [axis[-1] for axis in record["edges_A"]] == [24.0, 22.0, 40.0]
    assert [(item["axis"], item["replica"], item["supported_A"]) for item in record["limits"]] == [
        ("x", "plain/r2", 24.5), ("y", "enriched/r1", 23.25), ("z", "plain/r1", 40.0)]
    # The study's resolution is independent of the order replicas are listed in.
    again = resolve(study(density_3d={"m": {"population": "name P", "bins": {"width": 2}}}),
                    dict(reversed(list(supports.items()))))
    assert again[0] == resolved and again[1] == records


def test_npt_cells_after_the_first_frame_limit_the_grid():
    frames = [[50, 50, 80, 90, 90, 90], [48.5, 50.2, 79, 90, 90, 90], [49, 47.9, 81, 90, 90, 90]]
    scanned = support(*frames)
    assert scanned["orthorhombic_A"] == pytest.approx([48.5, 47.9, 79], abs=1e-5)
    _, records = resolve(study(density_2d={"m": {"population": "name P"}}), {"s/r1": scanned})
    assert [axis[-1] for axis in records["distributions.density_2d.m"]["edges_A"]] == [24.0, 22.0]
    # The first frame alone would have supported ±24 Å on y.
    _, first = resolve(study(density_2d={"m": {"population": "name P"}}), {"s/r1": support(frames[0])})
    assert first["distributions.density_2d.m"]["edges_A"][1][-1] == 24.0


def test_triclinic_cells_support_unsheared_faces_and_the_rdf_search():
    # a = (24, 0, 0), b = (6, 23, 0), c = (0, 0, 40): z keeps its face; x is sheared; widths 23.22, 23, 40 Å.
    box = np.array([[24., 0, 0], [6., 23, 0], [0, 0, 40.]])
    scanned = support(box)
    assert scanned["orthorhombic_A"] is None and scanned["spacing_A"][0] is None
    assert scanned["spacing_A"][2] == pytest.approx(40)
    _, records = resolve(study(density_1d={"z": {"population": "name P", "bins": {"width": .7}}}),
                         {"s/r1": scanned})
    assert records["distributions.density_1d.z"]["edges_A"][0][-1] == pytest.approx(19.6)  # 28 × 0.7 ≤ 20
    with pytest.raises(ValueError, match="no sampled frame has a periodic face normal to x"):
        resolve(study(density_1d={"x": {"population": "name P", "axis": "x"}}), {"s/r1": scanned})
    with pytest.raises(ValueError, match="no sampled frame has an orthorhombic cell"):
        resolve(study(density_2d={"m": {"population": "name P"}}), {"s/r1": scanned})
    # Half the narrowest width is 11.5 Å; the search's candidate band takes a few thousandths of an Å.
    assert 11.49 < scanned["rdf_radius_A"] < 11.5
    _, records = resolve(study(rdf={"g": BULK}), {"s/r1": scanned})
    assert records["distributions.rdf.g"]["edges_A"][0][-1] == 11.4


def test_rdf_cutoff_is_the_periodic_radius_or_fifteen_angstrom():
    # 40 Å cubes: the search admits nearly 20 Å, so the automatic stop is the 15 Å cap.
    cube = {"s/r1": support([40, 40, 40, 90, 90, 90])}
    _, records = resolve(study(rdf={"g": BULK}), cube)
    assert records["distributions.rdf.g"]["edges_A"][0][-1] == 15.0
    # A custom stop is explicit and is not limited here (its frames are checked by the search).
    request, = measurement_requests(study(rdf={"g": {**BULK, "bins": {"stop": 20, "width": .2}}}))
    assert not automatic_grid(request) and json.loads(dict(request.criterion_values)["edges_A"])[0][-1] == 20.0
    # A 24 Å cube admits just under 12 Å: the last 0.25 Å shell ending below it.
    _, records = resolve(study(rdf={"g": {**BULK, "bins": {"start": 2, "width": .25}}}),
                         {"s/r1": support([24, 24, 24, 90, 90, 90])})
    edges = records["distributions.rdf.g"]["edges_A"][0]
    assert (edges[0], edges[-1], len(edges)) == (2.0, 11.75, 40)
    with pytest.raises(ValueError, match=r"no 0\.5 Å shell from 11\.9 Å fits below"):
        resolve(study(rdf={"g": {**BULK, "bins": {"start": 11.9, "width": .5}}}),
                {"s/r1": support([24, 24, 24, 90, 90, 90])})


def aqueous(axis="z", half_width=10.):
    return {"target": "name T", "partner": "name W*", "reference": "aqueous", "membrane": "name P",
            "axis": axis, "half_width_A": half_width}


# The review's fixture: a 60 × 60 × 80 Å orthorhombic cell and a 24 × 24 × 80 Å cell sheared to γ = 75°.
ORTHORHOMBIC, SHEARED = [60, 60, 80, 90, 90, 90], [24, 24, 80, 90, 90, 75]


def test_bulk_and_aqueous_rdf_resolve_on_the_cells_their_normalizations_measure():
    mixed = {"s/r1": support(ORTHORHOMBIC, SHEARED, ORTHORHOMBIC)}
    # Bulk: every admitted cell. The sheared cell is 24 sin 75° = 23.18 Å wide; half of it, less the search's
    # few-thousandths-of-an-Å candidate band, holds 115 shells of 0.1 Å.
    width = 24 * np.sin(np.radians(75))
    assert np.floor((width / 2 - .01) / .1) * .1 == pytest.approx(11.5)
    _, records = resolve(study(rdf={"g": BULK}), mixed)
    assert records["distributions.rdf.g"]["edges_A"][0][-1] == 11.5
    assert records["distributions.rdf.g"]["limits"][0]["constraint"] == "RDF periodic search radius"
    # Aqueous: only orthorhombic cells hold a slab, so the smaller sheared frame does not limit it.
    _, records = resolve(study(rdf={"g": aqueous()}), mixed)
    assert records["distributions.rdf.g"]["edges_A"][0][-1] == 15.0
    assert "orthorhombic" in records["distributions.rdf.g"]["limits"][0]["constraint"]
    # Both in one study, each on its own support.
    _, records = resolve(study(rdf={"bulk": BULK, "water": aqueous()}), mixed)
    assert [records[f"distributions.rdf.{run}"]["edges_A"][0][-1] for run in ("bulk", "water")] == [11.5, 15.0]


def test_an_aqueous_rdf_needs_an_orthorhombic_cell_thicker_than_its_slab_in_every_replica():
    supports = {"s/r1": support(ORTHORHOMBIC), "s/r2": support(SHEARED)}
    with pytest.raises(ValueError, match=r"s/r2: no sampled frame has an orthorhombic cell the RDF search admits"):
        resolve(study(rdf={"g": aqueous()}), supports)
    _, records = resolve(study(rdf={"g": BULK}), supports)  # bulk is measured in both
    assert records["distributions.rdf.g"]["edges_A"][0][-1] == 11.5
    one = {"s/r1": support(ORTHORHOMBIC)}
    # The slab must leave water along its own axis: 80 Å along z, 60 Å along x.
    for axis, half_width, admitted in (("z", 39.9, True), ("z", 40., False), ("x", 29.9, True), ("x", 30., False)):
        if admitted:
            _, records = resolve(study(rdf={"g": aqueous(axis, half_width)}), one)
            assert records["distributions.rdf.g"]["edges_A"][0][-1] == 15.0
        else:
            with pytest.raises(ValueError, match=rf"s/r1: no sampled orthorhombic cell is thicker than the "
                                                 rf"{2 * half_width:g} Å aqueous slab along {axis}"):
                resolve(study(rdf={"g": aqueous(axis, half_width)}), one)
    # An explicit aqueous grid needs no support at all and keeps its identity.
    explicit = study(rdf={"g": {**aqueous(), "bins": {"stop": 20, "width": .2}}})
    request, = measurement_requests(explicit)
    assert resolve(explicit, supports)[0][0].key == request.key


def test_an_impossible_automatic_rdf_is_refused_before_any_trajectory_is_read():
    with pytest.raises(ValueError, match=r"no 0\.1 Å shell from 14\.95 Å fits below the 15 Å automatic cutoff"):
        measurement_requests(study(rdf={"g": {**BULK, "bins": {"start": 14.95, "width": .1}}}))
    with pytest.raises(ValueError, match="rotated 2D grid has automatic boundaries on both axes or on neither"):
        measurement_requests(study(density_2d={"r": {"population": "name P", "direction_xy": [1, 1],
                                                     "bins": {"x": {"extent": 10}}}}))


def test_a_direction_along_a_cell_axis_keeps_each_axis_extent():
    # CELL is 47.3 × 51.1 Å: a grid turned onto the y axis spans ±25 Å along its x and ±23 Å along its y.
    for direction, halves in (([0, 1], [25.0, 23.0]), ([1, 0], [23.0, 25.0]), ([-1, 0], [23.0, 25.0])):
        document = study(density_2d={"r": {"population": "name P", "direction_xy": direction, "bins": {"width": 1}}})
        _, records = resolve(document, ONE)
        assert [axis[-1] for axis in records["distributions.density_2d.r"]["edges_A"]] == halves
    # Such a grid may mix an explicit axis with an automatic one.
    document = study(density_2d={"r": {"population": "name P", "direction_xy": [0, 1],
                                       "bins": {"width": 1, "y": {"extent": 5}}}})
    _, records = resolve(document, ONE)
    assert [axis[-1] for axis in records["distributions.density_2d.r"]["edges_A"]] == [25.0, 5.0]


def test_a_1d_grid_keeps_the_outermost_bin_of_an_exact_multiple():
    # A 60 × 60 × 100 Å cell: the face spacing is 100 Å exactly, so 2 Å bins reach ±50 Å.
    _, records = resolve(study(density_1d={"z": {"population": "name P", "bins": {"width": 2}}}),
                         {"s/r1": support([60, 60, 100, 90, 90, 90])})
    assert records["distributions.density_1d.z"]["edges_A"][0][::25] == [-50.0, 0.0, 50.0]



def test_a_width_whose_boundaries_cannot_be_written_exactly_is_refused_by_name():
    # 1 + 0.36 is 1.3599999999999999: 29 of them, 39.4399999999999971 Å, reads back as 39.44, which no whole
    # number of those widths reaches; a short width (1.36) resolves to the same cell exactly.
    cell = {"s/r1": support([60, 61, 80, 90, 90, 90])}
    with pytest.raises(ValueError, match=r"density_1d.z.bins.z: the automatic boundary 39.4399999999999971 Å is not "
                                         r"exactly representable.*write bins.width with fewer digits"):
        resolve(study(density_1d={"z": {"population": "name P", "bins": {"width": 1 + .01 * 36}}}), cell)
    _, records = resolve(study(density_1d={"z": {"population": "name P", "bins": {"width": 1.36}}}), cell)
    assert records["distributions.density_1d.z"]["edges_A"][0][::29] == [-39.44, 0.0, 39.44]
    # An RDF stop is start + k·width: a start written with 17 digits (0.1 + 0.2) is named with the width.
    with pytest.raises(ValueError, match=r"rdf.g.bins: the automatic boundary 0.30000000000000004 Å \+ 14.6 Å = "
                                         r"14.90000000000000004 Å is not exactly representable.*from "
                                         r"0.30000000000000004 Å; write bins.start and bins.width with fewer digits"):
        resolve(study(rdf={"g": {**BULK, "bins": {"start": .1 + .2, "width": .1}}}), cell)
    with pytest.raises(ValueError, match=r"rdf.g.bins: the automatic boundary .* not exactly representable.*"
                                         r"write bins.width with fewer digits"):
        resolve(study(rdf={"g": {"target": "name P", "partner": "name P", "reference": "bulk",
                                 "bins": {"width": 1 + .01 * 36}}}), cell)


@pytest.mark.parametrize("direction,half", [([1, 0], 20.0), ([1, 1], 14.0), ([3, -4], 14.0)])
def test_rotated_grids_stay_inside_both_cell_axes(direction, half):
    # A square grid rotated by a unit direction (x, y) reaches |x|·h + |y|·h ≤ L/2 at its corners.
    document = study(density_2d={"r": {"population": "name P", "direction_xy": direction}})
    _, records = resolve(document, {"s/r1": support([40, 40, 60, 90, 90, 90])})
    assert [axis[-1] for axis in records["distributions.density_2d.r"]["edges_A"]] == [half, half]
    # A domain frame turns every frame: the corners must fit at 45°, L/(2√2) = 14.14 Å.
    document = study(density_2d={"d": {"population": "name P", "reference": "domain_pair",
                                       "domain_pair": ["resid 1", "resid 2"]}})
    _, records = resolve(document, {"s/r1": support([40, 40, 60, 90, 90, 90])})
    assert records["distributions.density_2d.d"]["edges_A"][0][-1] == 14.0


def test_missing_cells_are_never_a_support():
    assert support(None, None)["orthorhombic_A"] is None
    with pytest.raises(ValueError, match="s/r2: no sampled frame has an orthorhombic cell"):
        resolve(study(density_2d={"m": {"population": "name P"}}),
                {"s/r1": support(CELL), "s/r2": support(None, None)})
    # A frame without a box does not limit a replica whose other frames have one.
    assert support(None, CELL) == {**support(CELL), "frames": 2}


def test_supports_are_validated():
    with pytest.raises(ValueError, match="invalid periodic support"):
        GridSupport({"s/r1": {**support(CELL), "orthorhombic_A": [47.3, -1., 63.9]}})
    with pytest.raises(ValueError, match="invalid periodic support"):
        GridSupport({"s/r1": {**support(CELL), "extra": 1}})


# Resources --------------------------------------------------------------------------------------------------------

def test_an_oversized_automatic_grid_is_refused_before_any_edge_is_built():
    # 0.01 Å bins over a 47–64 Å cell would be ~10¹¹ cells: sized from counts alone. The float32 cell of
    # 47.3 Å is 47.29999924 Å, so x holds 2 × 2364 bins.
    document = study(density_3d={"m": {"population": "name P", "bins": {"width": .01}}})
    with pytest.raises(ValueError, match=r"exceeds the fixed 1 MiB limit of one evidence row \(4728 × 5108 × 6390 "
                                         r"bins × 2 values\); budget_bytes does not change it\. Its automatic "
                                         r"boundaries are never narrowed: set a coarser bins\.width") as refused:
        resolve(document, ONE)
    assert "raise budget_bytes" not in str(refused.value)


def test_the_row_limit_and_the_scratch_budget_are_told_apart():
    # 300 × 300 bins of 2D density: 1.8 MB per row, over the fixed limit whatever budget_bytes allows.
    edges = [[x / 10 for x in range(-1500, 1501, 10)]] * 2
    with pytest.raises(ValueError, match="fixed 1 MiB limit of one evidence row") as refused:
        measurement_requests(study(density_2d={"m": {"population": "name P", "edges_A": edges}}))
    assert "budget_bytes does not change it" in str(refused.value) and "raise budget_bytes" not in str(refused.value)
    # 50 × 50 bins fit a row, but need more scratch than a quarter of a 64 KiB budget.
    edges = [[float(x) for x in range(-25, 26)]] * 2
    with pytest.raises(ValueError, match=r"more profile scratch \(50 × 50 bins\) than a quarter of budget_bytes "
                                         r"\(65536\)\. Use fewer bins, or raise budget_bytes"):
        measurement_requests(study(density_2d={"m": {"population": "name P", "edges_A": edges,
                                                     "budget_bytes": 65536}}))
    request, = measurement_requests(study(density_2d={"m": {"population": "name P", "edges_A": edges}}))
    assert [len(axis) for axis in json.loads(dict(request.criterion_values)["edges_A"])] == [51, 51]


def test_resolution_is_deterministic_and_records_its_authored_grid():
    document = study(density_1d={"z": {"population": "name P", "bins": {"width": 2.5}}})
    first = resolve(copy.deepcopy(document), ONE)
    assert resolve(copy.deepcopy(document), ONE) == first
    record = first[1]["distributions.density_1d.z"]
    assert record["authored"] == {"policy": POLICY, "axes": [{"automatic": {"width": 2.5}}]}
    assert record["edges_A"][0][0] == -30.0 and record["edges_A"][0][-1] == 30.0
    assert record["limits"] == [{"axis": "z", "supported_A": pytest.approx(31.95), "constraint":
                                 "periodic face spacing", "replica": "s/r1"}]


# Analytical references on resolved grids ------------------------------------------------------------------------

def test_an_automatic_rdf_and_density_measure_their_analytical_references(tmp_path):
    from math import pi

    from tests.analyses.test_distributions import BOX as FIXTURE_BOX, read, stream

    # The 20 Å cube admits radii just under 10 Å: 1 Å shells stop at 9 Å.
    resolved, records = resolve(study(
        rdf={"g": {"target": "name T", "partner": "name W*", "reference": "bulk", "bins": {"width": 1}}},
        density_1d={"x": {"population": "name P", "axis": "x", "bins": {"width": 2.5}}}),
        {"s/r1": support(FIXTURE_BOX)})
    assert records["distributions.rdf.g"]["edges_A"][0] == [float(r) for r in range(10)]
    _, done = stream(resolved, tmp_path)
    rdf = done[next(request.key for request in resolved if request.key.estimator_id == "rdf")]
    # The target T sees its partners at 1, 3 and 5 Å; the ideal bulk expects ρ·4π/3·(b³ − a³) per shell.
    counts, states = read(tmp_path, rdf, "radial_pair_count")
    np.testing.assert_array_equal(counts[0], [0, 1, 0, 1, 0, 1, 0, 0, 0])
    exposure, _ = read(tmp_path, rdf, "radial_expected_pairs")
    np.testing.assert_allclose(exposure[0], [4 * pi / 3 * ((a + 1) ** 3 - a ** 3) * 3 / 8000 for a in range(9)])
    # Half the 20 Å face spacing holds four 2.5 Å widths. Four P sites at x = 3 and 17 Å about the box center
    # (10 Å): offsets ±7 Å fall in [-7.5, -5) and [5, 7.5).
    density = done[next(request.key for request in resolved if request.key.estimator_id == "density_1d")]
    values, _ = read(tmp_path, density, "bin_weight")
    assert records["distributions.density_1d.x"]["edges_A"][0] == [-10 + 2.5 * i for i in range(9)]
    np.testing.assert_array_equal(values[0], [0, 2, 0, 0, 0, 0, 2, 0])


def test_the_scan_records_every_predicates_own_minimum():
    """The scan's shortcuts (repeated boxes, aligned closed forms) equal evaluating every predicate on every frame."""
    from mdscope.analyses.distributions.rdf import rdf_cell, supported_radius
    from mdscope.analyses.membrane import periodic_face
    from mdscope.core.periodic import orthorhombic_lengths

    rng = np.random.default_rng(11)
    for _ in range(20):
        boxes = []
        for _ in range(300):
            kind = rng.integers(0, 6)
            if kind == 0:
                boxes.append(None)
            elif kind == 1:
                boxes.append(cell(40, 41, 60, 90, 90, rng.uniform(60, 90)))
            elif kind == 2 and boxes and boxes[-1] is not None:
                boxes.append(boxes[-1].copy())
            else:  # near-equal aligned cells, rounded so that lengths tie
                boxes.append(cell(*rng.uniform(38, 42, 3).round(rng.integers(0, 4)), 90, 90, 90))
        lengths, largest, spacing = np.full(3, np.inf), np.full(3, -np.inf), np.full(3, np.inf)
        radius, aqueous, orthorhombic = np.inf, np.inf, 0
        for box in filter(lambda item: item is not None, boxes):
            found = orthorhombic_lengths(box)
            if found is not None:
                orthorhombic, lengths, largest = orthorhombic + 1, np.minimum(lengths, found), np.maximum(largest, found)
            for axis in range(3):
                face = periodic_face(box, axis)
                spacing[axis] = min(spacing[axis], face.spacing) if face is not None else spacing[axis]
            searched = rdf_cell(box)
            if searched is not None and supported_radius(searched) > 0:
                radius = min(radius, supported_radius(searched))
                if found is not None:
                    aqueous = min(aqueous, supported_radius(searched))
        scan = SupportScan()
        for box in boxes:
            scan.add(box)
        assert scan.receipt() == {"frames": 300, "orthorhombic_frames": orthorhombic,
                                  "orthorhombic_A": [float(value) for value in lengths] if orthorhombic else None,
                                  "orthorhombic_max_A": [float(value) for value in largest] if orthorhombic else None,
                                  "spacing_A": [float(value) for value in spacing], "rdf_radius_A": float(radius),
                                  "rdf_orthorhombic_radius_A": float(aqueous) if orthorhombic else None}


def test_aligned_cells_evaluated_together_give_each_predicates_own_values():
    """The batched axis-aligned path against the kernels' predicates frame by frame, bit for bit."""
    from mdscope.analyses.distributions.rdf import rdf_cell, supported_radius
    from mdscope.analyses.membrane import periodic_face

    rng = np.random.default_rng(5)
    batches = [rng.uniform(1, 500, (400, 3)), rng.integers(1, 300, (400, 3)).astype(float),
               np.exp(rng.uniform(-3, 9, (400, 3))), rng.uniform(20, 200, (400, 3)).astype(np.float32).astype(float)]
    constant_z = rng.uniform(55, 65, (400, 3))
    constant_z[:, 2] = 80.  # an NPT membrane at constant height: every frame ties on z
    for lengths in batches + [constant_z, np.array([[60., 60., 60.]])]:
        scan = SupportScan()
        scan.extend(lengths)
        spacing = [min(periodic_face(np.diag(row), axis).spacing for row in lengths) for axis in range(3)]
        radius = min((value for value in (supported_radius(rdf_cell(np.diag(row))) for row in lengths) if value > 0),
                     default=None)
        assert scan.receipt() == {"frames": len(lengths), "orthorhombic_frames": len(lengths),
                                  "orthorhombic_A": [float(value) for value in lengths.min(axis=0)],
                                  "orthorhombic_max_A": [float(value) for value in lengths.max(axis=0)],
                                  "spacing_A": [float(value) for value in spacing],
                                  "rdf_radius_A": radius, "rdf_orthorhombic_radius_A": radius}
        # A face's spacing is the cell length itself: an exact multiple keeps its outermost bin.
        assert spacing == [float(value) for value in lengths.min(axis=0)]
    with pytest.raises(ValueError, match="finite positive"):
        SupportScan().extend([[10., 0., 10.]])

