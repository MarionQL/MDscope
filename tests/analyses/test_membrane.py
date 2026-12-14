"""APL geometry and count cases adapted from bc10d53's independent oracles."""

import MDAnalysis as mda
from MDAnalysis.coordinates.memory import MemoryReader
import numpy as np
import pytest
import yaml

from mdscope.analyses.membrane import _periodic_upper, projected_area
from mdscope.core.membrane import leaflet_apl
from mdscope.config.runs import measurement_requests
from mdscope.contracts.outputs import ObservationState
from mdscope.core.evidence_io import iter_evidence
from mdscope.pipeline import streaming
from mdscope.pipeline.observers import build_observers, evidence_root, plan_replica

CONFIG = """
analyses:
  membrane:
    enabled: true
    area_per_lipid:
      default: {anchors: 'name P and resname LIP', axis: z}
"""
REPLICA = ("bilayer", "replica-1")


def test_analytic_projected_area_and_leaflet_denominators():
    for cell, expected in [
        (((100, 0, 0), (0, 80, 0), (0, 0, 40)), 8000),
        (((100, 0, 0), (60, 60, 0), (0, 0, 40)), 6000),
    ]:
        assert projected_area(cell, 2) == expected
    values, status = leaflet_apl(8000, np.array([100, 80]))
    np.testing.assert_equal(values, [80, 100])
    np.testing.assert_equal(status, [0, 0])
    values, status = leaflet_apl(6000, np.array([50, 0]))
    np.testing.assert_equal(values, [120, np.nan])
    np.testing.assert_equal(status, [0, ObservationState.INVALID_DENOMINATOR])


def test_whole_leaflet_apl_execution_and_recovery(tmp_path, monkeypatch):
    n_lipid = 184
    topology = mda.Universe.empty(2 * n_lipid, n_residues=2 * n_lipid,
                                  atom_resindex=np.arange(2 * n_lipid), trajectory=True)
    topology.add_TopologyAttr("names", ["P", "C"] * n_lipid)
    topology.add_TopologyAttr("resnames", ["LIP", "TAIL"] * 180 + ["REF", "TAIL"] * 4)
    topology.add_TopologyAttr("bonds", [(i, i + 1) for i in range(0, 2 * n_lipid, 2)])
    anchors = np.arange(0, 2 * n_lipid, 2)
    xyz = np.zeros((4, 2 * n_lipid, 3), dtype=np.float32)
    # The bilayer crosses the box edge. Each bonded lipid has two residues.
    xyz[:, :, 2] = 35
    xyz[:, :200, 2] = 5
    xyz[:, 360:364, 2] = 5
    xyz[2, :200, 2] = 35
    xyz[3, :, 2] = 5
    dimensions = np.tile([100., 80., 40., 90., 90., 90.], (4, 1))
    dimensions[1] = [100, np.hypot(60, 60), 40, 90, 90, 45]
    request, = measurement_requests(yaml.safe_load(CONFIG))

    def plan(**options):
        return plan_replica((request,), topology, tmp_path, replica=REPLICA, trajectory_id="fixture", **options)

    with pytest.raises(ValueError, match="one-per-lipid"):
        build_observers(plan())
    bound = plan(species_anchors={"LIP": anchors[:180], "REF": anchors[180:]})
    opens = []

    def open_reader():
        opens.append(True)
        return topology.copy().load_new(xyz, format=MemoryReader, dimensions=dimensions, dt=2.)

    save = streaming.atomic_json

    def break_second_commit(path, data):
        if data["next_part"] == 2:
            raise RuntimeError("interrupted producer commit")
        save(path, data)

    with monkeypatch.context() as patch:
        patch.setattr(streaming, "atomic_json", break_second_commit)
        with pytest.raises(RuntimeError, match="interrupted producer"):
            streaming.run_replica(bound, build_observers(bound), open_reader, tmp_path,
                                  chunk_frames=2, encoding="npy")
    result = streaming.run_replica(bound, build_observers(bound), open_reader, tmp_path,
                                   chunk_frames=2, encoding="npy")
    assert len(opens) == 2
    manifest = result[request.key]
    assert manifest.binding.marker_population == (("LIP", 180), ("REF", 4))
    assert manifest.binding.eligible_population == (("LIP", 180),)
    root = evidence_root(tmp_path, request.key)
    read = {}
    for role in ("projected_area", "eligible_lipid_count"):
        for leaflet in ("lower", "upper"):
            batches = list(iter_evidence(manifest, root, replica=REPLICA, key=request.key,
                                         window=manifest.window, groups=((leaflet,),), roles=(role,),
                                         budget_bytes=4 << 20))
            assert np.concatenate([batch.grid.ordinals for batch in batches]).tolist() == [0, 1, 2, 3]
            read[role, leaflet] = (np.concatenate([b.values[:, 0].filled(0) for b in batches]),
                                   np.concatenate([b.state[:, 0] for b in batches]))
    np.testing.assert_allclose(read["projected_area", "upper"][0], [8000, 6000, 0, 0], rtol=1e-6)
    np.testing.assert_equal(read["eligible_lipid_count", "upper"][0], [100, 100, 0, 0])
    np.testing.assert_equal(read["eligible_lipid_count", "lower"][0], [80, 80, 180, 0])
    np.testing.assert_equal(read["eligible_lipid_count", "upper"][1], [
        0, 0, ObservationState.INVALID_DENOMINATOR, ObservationState.MISSING_OBSERVATION,
    ])
    ready = plan(species_anchors={"LIP": anchors[:180], "REF": anchors[180:]})
    assert streaming.run_replica(ready, build_observers(ready), open_reader, tmp_path,
                                 chunk_frames=2, encoding="npy") == {}
    assert len(opens) == 2


def test_asymmetric_bands_keep_identity_under_fluctuation_and_periodic_translation():
    # Analytically disjoint bands. The original seeded circular clustering
    # misassigns 0.927 to the three-member upper band for this marker order.
    lower = np.array([.810, .800, .901, .903, .786, .877, .785, .915,
                      .907, .792, .859, .854, .927, .869, .850])
    upper = np.array([.035, .030, .017])
    membership = np.r_[np.zeros(len(lower), bool), np.ones(len(upper), bool)]
    rng = np.random.default_rng(460)
    for frame in range(24):
        z = np.r_[lower, upper] + rng.uniform(-.004, .004, len(membership)) + frame * .071
        order = rng.permutation(len(z))
        if frame == 0:
            order = np.array([0, 1, 2, 15, 3, 4, 16, 17, *range(5, 15)])
        z += rng.integers(-3, 4, len(z))
        np.testing.assert_equal(_periodic_upper(z[order]), membership[order])

    # With no distinct solvent gap, the leaflet orientation is unresolved.
    assert _periodic_upper(np.array([.1, .1, .6, .6])) is None
