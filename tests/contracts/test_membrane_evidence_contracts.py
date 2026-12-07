"""#353 membrane evidence domains and bound populations at publication and saved admission.

Each refused stripe below is published or forged on its own: the canonical
role contract and its cross-role bounds (``contracts/measurements.py``,
``core/evidence_io._Bounds``) must refuse it in both paths.
"""

import numpy as np
import pytest
import yaml

from mdscope.config.runs import measurement_requests
from mdscope.contracts.outputs import EvidenceBatch, EvidenceBinding, FrameGrid, ObservationState
from mdscope.core.evidence_io import verify_evidence, write_evidence
from tests.core.test_evidence_bounds import _forge

OBSERVED, INVALID = ObservationState.OBSERVED, ObservationState.INVALID_DENOMINATOR
FRAMES, STRIPE = 8, 4
REQUESTS = {request.key.run_id: request for request in measurement_requests(yaml.safe_load("""
analyses:
  membrane:
    runs:
      tilt: {estimator: bilayer_normal, anchors: 'name P'}
      order: {estimator: lipid_order, carbons: 'name C1 C2', leaflets: dynamic}
      thick: {estimator: thickness, anchors: 'name P'}
"""))}
# Bound populations: 72 comparable anchors; DPPC 36 molecules of two sites, POPC 30 of three plus 6 of two.
ANCHORS = (("DPPC", 36), ("POPC", 36))
TAILS = (("CHOL=", 0), ("DPPC=C1,C2", 36), ("POPC=C1,C2", 6), ("POPC=C1,C2,C3", 30))


def publish(root, run_id, groups, roles, eligible=None, state=None):
    """Write ``roles`` (role -> (unit, [frame, group] values)) as aligned stripes."""
    request = REQUESTS[run_id]
    identity = "b" * 64
    population = eligible or (TAILS if run_id == "order" else ANCHORS)
    binding = EvidenceBinding(request.key, identity, identity, identity, True, request.grouping, ANCHORS,
                              population)
    state = np.full((FRAMES, len(groups)), OBSERVED, np.uint8) if state is None else state
    batches = []
    for start in range(0, FRAMES, STRIPE):
        frames = slice(start, start + STRIPE)
        grid = FrameGrid(("project", "apo", "1"), np.arange(start, start + STRIPE),
                         np.arange(start, start + STRIPE), np.arange(start, start + STRIPE) * 5.,
                         np.ones(STRIPE, bool), identity, "source", "trajectory")
        for role, (unit, values) in roles.items():
            values = np.where(state == OBSERVED, values, 0)[frames]
            batches.append(EvidenceBatch(binding, grid, role, unit, groups, values, state[frames],
                                         state[frames] == OBSERVED))
    return request, write_evidence(root, batches, request, encoding="npy")


def tilt(angle=45., fitted=30, members=36):
    groups = (("lower",), ("upper",))
    return groups, {"normal_deviation": ("°", np.full((FRAMES, 2), angle)),
                    "fitted_anchor_count": ("anchors", np.full((FRAMES, 2), fitted, np.int64)),
                    "leaflet_anchor_count": ("anchors", np.full((FRAMES, 2), members, np.int64))}


def order(total=(-2., 1.), molecules=(2, 2), sites=(4, 6)):
    """DPPC lower and POPC upper; every C–H parallel (−1 per molecule) or perpendicular (+½) at the bounds."""
    groups = (("DPPC", "lower"), ("POPC", "upper"))
    return groups, {"molecule_order_sum": ("dimensionless", np.tile(np.asarray(total, float), (FRAMES, 1))),
                    "ordered_molecule_count": ("molecules", np.tile(np.asarray(molecules, np.int64), (FRAMES, 1))),
                    "ordered_site_count": ("sites", np.tile(np.asarray(sites, np.int64), (FRAMES, 1)))}


def test_physical_extremes_and_bound_populations_are_admitted(tmp_path):
    # Exactly 90° and 0°, an all-parallel and an all-perpendicular group, and every molecule and site.
    _, manifest = publish(tmp_path / "tilt", "tilt", *tilt(90.))
    verify_evidence(manifest, tmp_path / "tilt")
    publish(tmp_path / "flat", "tilt", *tilt(0., fitted=72, members=72))
    _, manifest = publish(tmp_path / "order", "order", *order((-36., 18.), (36, 36), (72, 102)))
    verify_evidence(manifest, tmp_path / "order")
    # Rounding of a sum of molecule means just past −M or +M/2 is not a contradiction.
    publish(tmp_path / "rounded", "order", *order((np.nextafter(-2., -3.), np.nextafter(1., 2.))))
    # An absent species keeps its declared empty population.
    state = np.full((FRAMES, 2), OBSERVED, np.uint8)
    state[:, 1] = ObservationState.ABSENT_POPULATION
    groups, roles = order()
    publish(tmp_path / "absent", "order", (groups[0], ("CHOL", "upper")), roles, state=state)


REFUSED = {
    "angle above 90°": ("tilt", tilt(90.5), "normal_deviation.* at most 90"),
    "fitted above leaflet": ("tilt", tilt(fitted=37), "fitted_anchor_count exceeds leaflet_anchor_count"),
    "leaflet above anchors": ("tilt", tilt(fitted=30, members=73), "leaflet_anchor_count exceeds its bound eligible"),
    "order above M/2": ("order", order((-2., 1.01)), "molecule_order_sum lies outside the bound of ordered_molecule"),
    "order below −M": ("order", order((-2.01, 1.)), "molecule_order_sum lies outside the bound of ordered_molecule"),
    "molecules above sites": ("order", order((-2., 1.), (5, 2), (4, 6)), "ordered_molecule_count exceeds ordered_site"),
    "molecules above type": ("order", order((-2., 1.), (37, 2), (74, 6)), "ordered_molecule_count exceeds its bound"),
    "sites above type": ("order", order((-2., 1.), (2, 2), (4, 103)), "ordered_site_count exceeds its bound"),
}


@pytest.mark.parametrize("case", REFUSED)
def test_publication_refuses_values_outside_their_physical_domain_or_population(tmp_path, case):
    run_id, (groups, roles), match = REFUSED[case]
    with pytest.raises(ValueError, match=match):
        publish(tmp_path / "refused", run_id, groups, roles)
    assert not (tmp_path / "refused").exists()


def test_groups_must_belong_to_the_bound_population_and_axis_vocabulary(tmp_path):
    groups, roles = order()
    with pytest.raises(ValueError, match=r"Evidence groups of \['DOPC'\] are not in the bound population"):
        publish(tmp_path / "type", "order", (("DOPC", "lower"), groups[1]), roles)
    with pytest.raises(ValueError, match="has no leaflet 'middle'"):
        publish(tmp_path / "leaflet", "order", (("DPPC", "middle"), groups[1]), roles)
    thick = {"separation": ("Å", np.full((FRAMES, 1), 40.)),
             "lower_anchor_count": ("anchors", np.full((FRAMES, 1), 36, np.int64)),
             "upper_anchor_count": ("anchors", np.full((FRAMES, 1), 36, np.int64))}
    publish(tmp_path / "thick", "thick", (("bilayer",),), thick)
    with pytest.raises(ValueError, match="has no bilayer 'membrane'"):
        publish(tmp_path / "label", "thick", (("membrane",),), thick)


FORGED = {
    "normal_deviation": ("tilt", tilt, ("lower",), 95., "normal_deviation.* at most 90"),
    "molecule_order_sum": ("order", order, ("POPC", "upper"), 1.5, "molecule_order_sum lies outside the bound"),
    "ordered_site_count": ("order", order, ("DPPC", "lower"), 73, "ordered_site_count exceeds its bound eligible"),
    "leaflet_anchor_count": ("tilt", tilt, ("upper",), 80, "leaflet_anchor_count exceeds its bound eligible"),
}


@pytest.mark.parametrize("role", FORGED)
def test_saved_admission_refuses_forged_domains_and_populations(tmp_path, role):
    run_id, fixture, group, value, match = FORGED[role]
    _, manifest = publish(tmp_path / role, run_id, *fixture())
    verify_evidence(manifest, tmp_path / role)

    def mutate(rows):
        rows["value"][2] = value  # frame 6, on the stripe starting at frame 4

    forged = _forge(tmp_path / role, manifest, role, group, STRIPE, mutate)
    with pytest.raises(ValueError, match=match):
        verify_evidence(forged, tmp_path / role)
