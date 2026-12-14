"""Shared coordination integration fixture: two waters meeting three glycine sites through the real pipeline."""


import MDAnalysis as mda
from MDAnalysis.coordinates.memory import MemoryReader
import numpy as np

from mdscope.config.runs import measurement_requests
from mdscope.contracts.statistics import ReplicaSource
from mdscope.pipeline import streaming
from mdscope.pipeline.observers import build_observers, evidence_root, plan_replica
from tests.system_definitions import census_definition
from analysis_runs import nested

# W1 within 3 Å of residues 1 and 2 (or far); W2 within 3 Å of residue 3 (or far).
SITES = {"W1": ([2, 0, 0], [2, 0, 8]), "W2": ([12, 12, 14], [12, 12, 20])}
ANCHORS = {"GLY": np.array([0, 1, 2]), "SOL": np.array([3, 4])}


def solvated_replica(tmp_path, replica, w1, w2, runs, *, derived=None, species=("SOL",)):
    """Publish one replica's contact evidence; ``None`` in ``w1`` makes that frame invalid (missing).

    ``derived`` runs are configured alongside; the frame stream must skip
    them, since they read only saved evidence. ``species`` names the
    anchored molecular types (each atom is one molecule): "SOL", and "GLY"
    for estimators that need two molecular-type axes.
    """
    waters = [[[np.nan] * 3 if a is None else SITES["W1"][1 - a], SITES["W2"][1 - b]] for a, b in zip(w1, w2)]
    return publish_replica(tmp_path, replica, waters, runs, derived=derived, species=species)


def publish_replica(tmp_path, replica, waters, runs, *, derived=None, species=("SOL",)):
    """Publish evidence of three fixed glycines (A:GLY:1 at the origin, A:GLY:2 4 Å away, A:GLY:3 far)
    and two waters (W:SOL:1, W:SOL:2) at the given per-frame positions, one frame per ps."""
    topo = mda.Universe.empty(5, n_residues=5, atom_resindex=np.arange(5), trajectory=True)
    topo.add_TopologyAttr("bonds", [])
    topo.add_TopologyAttr("names", ["CA"] * 3 + ["OW"] * 2)
    topo.add_TopologyAttr("resnames", ["GLY"] * 3 + ["SOL"] * 2)
    topo.add_TopologyAttr("resids", [1, 2, 3, 1, 2])
    topo.add_TopologyAttr("chainIDs", ["A"] * 3 + ["W"] * 2)
    config = {"analyses": {**nested("contacts", runs), **(nested("derived", derived) if derived else {})}}
    requests = measurement_requests(config)
    root = tmp_path / "-".join(replica)
    plan = plan_replica(requests, topo, root, replica=replica, trajectory_id="-".join(replica),
                        species_anchors={name: ANCHORS[name] for name in species})
    frames = np.array([[[0, 0, 0], [4, 0, 0], [12, 12, 12], *pair] for pair in waters], dtype=float)

    def reader():
        return topo.copy().load_new(frames, format=MemoryReader,
                                    dimensions=np.tile([30, 30, 30, 90, 90, 90], (len(frames), 1)))

    manifests = streaming.run_replica(plan, build_observers(plan), reader, root, chunk_frames=5, encoding="npy")
    return {key.run_id: (requests[[r.key for r in requests].index(key)],
                         ReplicaSource(evidence_root(root, key), manifest.binding,
                                       census_definition(manifest.binding.marker_population)))
            for key, manifest in manifests.items()}
