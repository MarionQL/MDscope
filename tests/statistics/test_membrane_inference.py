"""Saved-only #353 membrane inference against independent equal-molecule and framewise references."""

from dataclasses import replace

import numpy as np
import pytest
import yaml

from mdscope.config.runs import measurement_requests
from mdscope.contracts.outputs import EvidenceBatch, EvidenceBinding, FrameGrid, ObservationState
from mdscope.contracts.statistics import InferencePolicy, ReplicaSource
from mdscope.core.evidence_io import write_evidence
from tests.system_definitions import census_definition
from mdscope.statistics.common import ratio_influence, ratio_of_sums
from mdscope.statistics.membrane import infer_membrane

OBSERVED, MISSING = ObservationState.OBSERVED, ObservationState.MISSING_OBSERVATION
SYSTEMS = ("apo", "holo")
POLICY = InferencePolicy(seed=11, draws=200, block_frames=4, min_effective=5, min_blocks=4)
COMPOSITION = (("DPPC", 36), ("POPC", 36))
# The order runs' bound tail mapping: each species' per-molecule carbon sites and molecules.
TAILS = (("DPPC=C1,C2", 36), ("POPC=C1,C2", 36))
REQUESTS = {request.key.run_id: request for request in measurement_requests(yaml.safe_load("""
analyses:
  membrane:
    defaults: {anchors: 'name P'}
    lipid_order:
      order: {carbons: 'name C1 C2', leaflets: dynamic}
    thickness:
      thick: {}
    bilayer_normal:
      normal: {}
    signed_surface_distance:
      depth: {target: 'protein', surface: upper, sign: outward}
"""))}


def saved(tmp_path, request, system, number, groups, roles, missing=()):
    """Write one replica's evidence: ``roles`` maps role -> (unit, [frame, group] values)."""
    replica = (system, str(number))
    identity = f"{abs(hash(replica)):064x}"[-64:]
    eligible = TAILS if request.key.estimator_id == "lipid_order" else COMPOSITION
    binding = EvidenceBinding(request.key, identity, identity, identity, True, request.grouping,
                              COMPOSITION, eligible)
    n = len(next(iter(roles.values()))[1])
    grid = FrameGrid(replica, np.arange(n), np.arange(n), np.arange(n) * 5., np.ones(n, bool), identity, "source",
                     "trajectory")
    state = np.full((n, len(groups)), OBSERVED, np.uint8)
    state[list(missing)] = MISSING
    observed = state == OBSERVED
    root = tmp_path / request.key.run_id / "-".join(replica)
    write_evidence(root, (EvidenceBatch(binding, grid, role, unit, groups, np.where(observed, values, 0), state,
                                        observed) for role, (unit, values) in roles.items()), request, encoding="npy")
    return replica, ReplicaSource(root, binding, census_definition(COMPOSITION))


def order_fixture(tmp_path, n=40):
    """Per-frame molecule sums and counts with unequal molecule support; frame 3 of holo replica 3 is missing."""
    rng = np.random.default_rng(353)
    groups = (("DPPC", "lower"), ("DPPC", "upper"))
    data, sources = {}, {}
    for side, system in enumerate(SYSTEMS):
        for number in (1, 2, 3):
            molecules = rng.integers(1, 20, (n, 2))
            molecules[:, 1] = np.minimum(molecules[:, 1], 36 - molecules[:, 0])
            means = rng.normal(-.2 - .05 * side, .03, (n, 2))
            total = means * molecules
            sites = molecules * 2
            data[system, number] = (total, molecules)
            replica, source = saved(tmp_path, REQUESTS["order"], system, number, groups, {
                "molecule_order_sum": ("dimensionless", total), "ordered_molecule_count": ("molecules", molecules),
                "ordered_site_count": ("sites", sites)}, missing=(3,) if (side, number) == (1, 3) else ())
            sources[replica] = source
    return data, sources


def test_order_pools_molecules_not_frame_means_and_keeps_paired_draws(tmp_path):
    data, sources = order_fixture(tmp_path)
    records = list(infer_membrane(REQUESTS["order"], sources, POLICY, contrasts=(SYSTEMS,)))
    for column, group in enumerate((("DPPC", "lower"), ("DPPC", "upper"))):
        replicas = {}
        for (system, number), (total, molecules) in data.items():
            keep = np.arange(40) != 3 if (system, number) == (SYSTEMS[1], 3) else np.ones(40, bool)
            # Independent reference: every (molecule, frame) observation weighs equally.
            expected = total[keep, column].sum() / molecules[keep, column].sum()
            record, = [r for r in records if r.group == group and r.replica == (system, str(number))]
            assert record.value == pytest.approx(expected, rel=1e-12)
            assert record.eligible_count == keep.sum()
            assert record.units == "dimensionless"
            frame_mean = np.mean(total[keep, column] / molecules[keep, column])
            assert abs(frame_mean - expected) > 1e-6  # the frame-mean average is a different estimand
            replicas.setdefault(system, []).append(expected)
        for system, values in replicas.items():
            record, = [r for r in records if r.group == group and r.record_kind == "system" and r.system == system]
            assert record.value == pytest.approx(np.mean(values), rel=1e-12)
            # A replica with a missing frame has no temporal draws (shared engine rule), so its system has
            # no interval; complete replicas resample paired sums and counts.
            assert record.uncertainty_status == ("supported" if system == SYSTEMS[0] else "unsupported")
            if system == SYSTEMS[0]:
                assert record.confidence_interval[0] < record.value < record.confidence_interval[1]
        contrast, = [r for r in records if r.group == group and r.record_kind == "contrast"]
        assert contrast.value == pytest.approx(np.mean(replicas[SYSTEMS[1]]) - np.mean(replicas[SYSTEMS[0]]))
    # Draws are coordinate-keyed: another source order reproduces every record exactly.
    reverse = list(infer_membrane(REQUESTS["order"], dict(reversed(tuple(sources.items()))), POLICY,
                                  contrasts=(SYSTEMS,)))
    assert sorted(map(repr, reverse)) == sorted(map(repr, records))


def test_order_quotient_is_undefined_without_molecules():
    """Order is the ratio of summed molecule order to summed ordered molecules."""
    rows = np.array([[-2., 4.], [3., 2.]])
    assert ratio_of_sums(rows) == pytest.approx(1 / 6)
    assert np.isnan(ratio_of_sums(np.array([[0., 0.]])))
    influence, = ratio_influence(rows)
    # The linearization sums to zero and reproduces the quotient's first-order response.
    assert influence.sum() == pytest.approx(0, abs=1e-12)
    assert np.isnan(ratio_influence(np.array([[1., np.nan]]))[0]).all()


def test_scalar_membrane_estimates_average_observed_frames(tmp_path):
    rng = np.random.default_rng(4)
    sources, expected = {}, {}
    for side, system in enumerate(SYSTEMS):
        for number in (1, 2):
            separation = rng.normal(38 + side, .5, (30, 1))
            replica, source = saved(tmp_path, REQUESTS["thick"], system, number, (("bilayer",),), {
                "separation": ("Å", separation), "lower_anchor_count": ("anchors", np.full((30, 1), 36)),
                "upper_anchor_count": ("anchors", np.full((30, 1), 36))}, missing=(0, 7))
            sources[replica] = source
            expected[replica] = np.delete(separation[:, 0], [0, 7]).mean()
    records = list(infer_membrane(REQUESTS["thick"], sources, POLICY, contrasts=(SYSTEMS,)))
    for replica, value in expected.items():
        record, = [r for r in records if r.replica == replica]
        assert record.value == pytest.approx(value) and record.units == "Å" and record.group == ("bilayer",)

    # Residue profiles place each canonical residue at its resid; a residue a replica lacks is absent.
    sources = {}
    for number, groups in ((1, (("A:LYS:12", "upper"), ("A:TRP:40", "upper"))), (2, (("A:LYS:12", "upper"),))):
        distance = np.tile([[4., -3.]][0][:len(groups)], (12, 1)) + np.arange(12)[:, None] * .1
        replica, source = saved(tmp_path, REQUESTS["depth"], SYSTEMS[0], number, groups, {
            "signed_surface_distance": ("Å", distance),
            "surface_anchor_count": ("anchors", np.full(distance.shape, 36))})
        sources[replica] = source
    records = list(infer_membrane(REQUESTS["depth"], sources, POLICY))
    trp = [r for r in records if r.group == ("A:TRP:40", "upper")]
    assert {r.metric_coordinate for r in trp} == {(40,)}
    absent, = [r for r in trp if r.replica == (SYSTEMS[0], "2")]
    assert absent.value is None and absent.observation_status == ObservationState.ABSENT_POPULATION
    lys, = [r for r in records if r.group == ("A:LYS:12", "upper") and r.replica == (SYSTEMS[0], "1")]
    assert lys.value == pytest.approx(4 + .55)


def test_leaflet_normal_deviation_averages_observed_frames_per_leaflet(tmp_path):
    rng = np.random.default_rng(17)
    leaflets = (("lower",), ("upper",))
    sources, expected = {}, {}
    for side, system in enumerate(SYSTEMS):
        for number in (1, 2):
            deviation = rng.normal((4 + 2 * side, 6 + 2 * side), .5, (30, 2))
            fitted = np.tile([30, 34], (30, 1))
            replica, source = saved(tmp_path, REQUESTS["normal"], system, number, leaflets, {
                "normal_deviation": ("°", deviation), "fitted_anchor_count": ("anchors", fitted),
                "leaflet_anchor_count": ("anchors", np.full((30, 2), 36))}, missing=(5,))
            sources[replica] = source
            for column, leaflet in enumerate(leaflets):
                expected[replica, leaflet] = np.delete(deviation[:, column], 5).mean()
    records = list(infer_membrane(REQUESTS["normal"], sources, POLICY, contrasts=(SYSTEMS,)))
    for (replica, leaflet), value in expected.items():
        record, = [r for r in records if r.replica == replica and r.group == leaflet]
        assert record.value == pytest.approx(value) and record.units == "°"
    for leaflet in leaflets:
        system = {s: np.mean([v for (r, g), v in expected.items() if r[0] == s and g == leaflet]) for s in SYSTEMS}
        contrast, = [r for r in records if r.record_kind == "contrast" and r.group == leaflet]
        assert contrast.value == pytest.approx(system[SYSTEMS[1]] - system[SYSTEMS[0]])
        assert contrast.reference_system == SYSTEMS[0]


def test_membrane_inference_refuses_other_estimators_and_unnamed_contrasts(tmp_path):
    _, sources = order_fixture(tmp_path, n=8)
    with pytest.raises(ValueError, match="Membrane inference requires"):
        list(infer_membrane(replace(REQUESTS["order"], key=replace(REQUESTS["order"].key,
                                                                    estimator_id="area_per_lipid")), sources))
    with pytest.raises(ValueError, match="two explicitly configured independent systems"):
        list(infer_membrane(REQUESTS["order"], sources, POLICY, contrasts=((SYSTEMS[0], "other"),)))
    # Admission holds every replica to its exact request: another run's evidence is refused.
    with pytest.raises(ValueError, match="Saved inference requires an exact|Incompatible saved"):
        list(infer_membrane(REQUESTS["thick"], sources, POLICY))
