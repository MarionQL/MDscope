"""Independent multiplicity and periodic pair-population checks."""

import MDAnalysis as mda
from MDAnalysis.coordinates.memory import MemoryReader
import numpy as np
import pytest

from mdscope.analyses.contacts import pairs
from mdscope.config.runs import measurement_requests
from mdscope.contracts.outputs import ObservationState
from mdscope.core.evidence_io import iter_evidence
from mdscope.core.periodic import PeriodicCell
from mdscope.pipeline.observers import build_observers, evidence_root, plan_replica
from mdscope.pipeline.streaming import run_replica


def test_periodic_cutoff_boundary_and_unordered_hits():
    cell = PeriodicCell(np.eye(3) * 10)
    coords = np.array([[9, 0, 0], [1, 0, 0], [5, 0, 0.]])
    kwargs = dict(cutoff=2, tile=1, unordered=True)
    assert list(pairs.contact_pairs(cell, coords, np.arange(3), np.arange(3), **kwargs, inclusive=True)) == [(0, 1)]
    assert list(pairs.contact_pairs(cell, coords, np.arange(3), np.arange(3), **kwargs, inclusive=False)) == []


def test_grouped_counts_share_search_and_distinguish_molecules(tmp_path, monkeypatch):
    topo = mda.Universe.empty(6, n_residues=6, atom_resindex=np.arange(6), trajectory=True)
    topo.add_TopologyAttr("bonds", [(0, 1), (2, 3), (4, 5)])
    topo.add_TopologyAttr("names", ["P", "C"] * 3)
    opts = {"left": "all", "right": "all", "axis_kinds": ["molecular_type", "molecular_type"],
            "axis_groups": [["LIP", "ABS"], ["LIP", "ABS"]], "cutoff_A": 1.}
    kinds = ("contact_count", "atom_pair_contact_count", "contact_neighbors_per_entity",
             "contact_pair_enrichment", "contact_occupancy")
    requests = measurement_requests({"analyses": {"contacts": {"runs": {
        name: {**opts, "estimator": name} for name in kinds
    }}}})
    replica = ("p", "s", "r")
    plan = plan_replica(requests, topo, tmp_path, replica=replica, trajectory_id="pair-fixture",
                        species_anchors={"LIP": np.array([0, 2, 4]), "ABS": np.array([], dtype=int)})
    coords = np.array([[[9.8, 0, 0], [9.8, 1.5, 0], [.2, 0, 0], [.2, 1.5, 0], [5, 0, 0], [5, .5, 0]],
                       [[1, 0, 0], [1, 1.5, 0], [4, 0, 0], [4, 1.5, 0], [7, 0, 0], [7, .5, 0]]], dtype=float)
    original = pairs.contact_pairs
    searches = []

    def tracked(*args, **kwargs):
        searches.append(True)
        return original(*args, **kwargs)

    monkeypatch.setattr(pairs, "contact_pairs", tracked)

    def reader():
        return topo.copy().load_new(coords, format=MemoryReader,
                                    dimensions=np.tile([10, 10, 10, 90, 90, 90], (2, 1)))

    observers = build_observers(plan)
    assert len(observers) == 1
    manifests = run_replica(plan, observers, reader, tmp_path, chunk_frames=1, encoding="npy")
    assert searches == [True, True]
    expected = {"physical_pair_count": [1, 0], "atom_pair_count": [2, 0],
                "incidence_count": [2, 0], "incidence_population": [3, 3],
                "observed_possible_pairs": [3, 3], "contact_total": [1, 0], "possible_total": [3, 3],
                "pair_presence": [1, 0], "pair_eligibility": [True, True]}
    for key, manifest in manifests.items():
        seen = set()
        for stream in manifest.streams:
            if stream.group not in {("LIP", "LIP"), ("ABS", "LIP")}:
                continue
            stripes = list(iter_evidence(manifest, evidence_root(tmp_path, key), replica=replica,
                                         key=key, window=manifest.window, groups=(stream.group,),
                                         roles=(stream.role,), budget_bytes=4 << 20))
            if stream.group == ("ABS", "LIP"):
                assert all((batch.state == ObservationState.ABSENT_POPULATION).all() for batch in stripes)
            else:
                seen.add(stream.role)
                values = np.ma.concatenate([batch.values[:, 0] for batch in stripes])
                np.testing.assert_equal(values, expected[stream.role])
        assert "pair_presence" in seen


def test_overlap_and_inorganic_salt_roles_require_preflight(tmp_path):
    topo = mda.Universe.empty(4, n_residues=3, atom_resindex=[0, 0, 1, 2], trajectory=True)
    topo.add_TopologyAttr("names", ["OD1", "OD2", "NZ", "NA"])
    topo.add_TopologyAttr("resnames", ["ASP", "LYS", "SOD"])
    for left, right, chemistry, reason in [
        ("index 0", "index 1", "geometric", "disjoint physical"),
        ("index 0", "index 3", "salt_bridge", "opposing validated"),
    ]:
        request, = measurement_requests({"analyses": {"contacts": {"runs": {"pair": {
            "estimator": "contact_occupancy", "left": left, "right": right,
            "chemistry": chemistry, "cutoff_A": 3,
        }}}}})
        plan = plan_replica((request,), topo, tmp_path, replica=("p", "s", "r"), trajectory_id="preflight")
        with pytest.raises(ValueError, match=reason):
            build_observers(plan)
    assert not list(tmp_path.iterdir())
