"""Advisory resource measurement of screened pair inference on a synthetic saved fixture.

The fixture is H-bond occupancy evidence for ``--groups`` pair identities over
two systems of ``--replicas`` replicas each, ``--frames`` frames per replica.
A ``--qualified`` share of identities has 30% presence in system X (screen
qualified, so they receive draws); every other identity has 2% presence in
every replica (screened, points only). Presence frames are drawn from a fixed
seed, so the fixture is exact for given arguments. The script writes the
evidence to a temporary directory, runs ``infer_pairwise`` once per tile size
and prints one JSON object of measurements. Peak RSS is the process maximum
from ``resource.getrusage``; it never decreases, so each tile size is measured
in its own process (``--tile``). Timings are advisory.

    python scripts/pair_inference_benchmark.py --tile 256
    python scripts/pair_inference_benchmark.py --tile 16
"""

import argparse
import json
from pathlib import Path
import platform
import resource
import sys
import tempfile
import time

import numpy as np

from mdscope.config.runs import measurement_requests
from mdscope.contracts.measurements import estimator_definition
from mdscope.contracts.outputs import EvidenceBatch, EvidenceBinding, FrameGrid, ObservationState
from mdscope.contracts.statistics import InferencePolicy, ReplicaSource, SystemDefinition
from mdscope.core.evidence_io import write_evidence
from mdscope.statistics.pairwise import infer_pairwise

REQUEST, = measurement_requests({"analyses": {"hydrogen_bonds": {"runs": {"occupancy": {
    "estimator": "hydrogen_bond_occupancy", "left": "chainID A", "right": "chainID A",
    "hydrogens": "name H", "acceptors": "name O"}}}}})
SYSTEMS = ("X", "Y")


def _rss_mib():
    scale = 1 if sys.platform == "darwin" else 1024
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * scale / 2 ** 20


def write_fixture(root, *, groups, replicas, frames, qualified, seed):
    """Write the saved evidence of every replica; returns the replica sources."""
    definition = estimator_definition(REQUEST.key.estimator_id)
    labels = tuple((f"A:RES:{i}", f"A:RES:{i + groups}") for i in range(groups))
    hot = int(round(groups * qualified))
    rng = np.random.default_rng(seed)
    sources = {}
    for system in SYSTEMS:
        for index in range(replicas):
            replica = (system, str(index + 1))
            ident = f"{abs(hash(replica)) % 2 ** 64:064x}"
            binding = EvidenceBinding(REQUEST.key, ident, ident, ident, False, REQUEST.grouping)
            grid = FrameGrid(replica, np.arange(frames), np.arange(frames), np.arange(frames, dtype=float),
                             np.ones(frames, bool), ident, "source", "trajectory")
            rate = np.full(groups, .02)
            if system == SYSTEMS[0]:
                rate[:hot] = .30
            presence = rng.random((frames, groups)) < rate
            state = np.full(presence.shape, ObservationState.OBSERVED, dtype=np.uint8)
            support = np.ones(presence.shape, bool)
            sparse = np.argwhere(presence)
            batches = (EvidenceBatch(binding, grid, "pair_presence", definition.evidence_role("pair_presence").unit,
                                     labels, np.ones(len(sparse), np.uint8), state, support,
                                     sparse_indices=sparse, omitted_zero=True),
                       EvidenceBatch(binding, grid, "pair_eligibility",
                                     definition.evidence_role("pair_eligibility").unit, labels, support, state,
                                     support))
            path = root / "-".join(replica)
            write_evidence(path, batches, REQUEST, encoding="npy")
            # Synthetic evidence has no topology: one protein with a fixed synthetic signature.
            sources[replica] = ReplicaSource(path, binding, SystemDefinition((("protein", 1, "0" * 64),),
                                                                             ("names",)))
    return sources


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--groups", type=int, default=1000)
    parser.add_argument("--replicas", type=int, default=4, help="replicas per system")
    parser.add_argument("--frames", type=int, default=2000)
    parser.add_argument("--qualified", type=float, default=.05)
    parser.add_argument("--draws", type=int, default=200)
    parser.add_argument("--budget-mib", type=int, default=256)
    parser.add_argument("--tile", type=int, default=256)
    parser.add_argument("--seed", type=int, default=20261205)
    args = parser.parse_args()
    policy = InferencePolicy(seed=11, draws=args.draws, block_frames=10, min_effective=2, min_blocks=2)
    with tempfile.TemporaryDirectory() as scratch:
        start = time.perf_counter()
        sources = write_fixture(Path(scratch), groups=args.groups, replicas=args.replicas, frames=args.frames,
                                qualified=args.qualified, seed=args.seed)
        written = time.perf_counter() - start
        before = _rss_mib()
        start = time.perf_counter()
        records = list(infer_pairwise(REQUEST, sources, policy, contrast=SYSTEMS,
                                      budget_bytes=args.budget_mib << 20, tile_groups=args.tile))
        elapsed = time.perf_counter() - start
        after = _rss_mib()
    status = {}
    for record in records:
        if record.record_kind == "system" and record.system == SYSTEMS[0]:
            status[record.screening_status] = status.get(record.screening_status, 0) + 1
    print(json.dumps({
        "configuration": vars(args) | {"policy": {"seed": policy.seed, "block_frames": policy.block_frames,
                                                  "min_effective": policy.min_effective,
                                                  "min_blocks": policy.min_blocks}},
        "environment": {"python": platform.python_version(), "numpy": np.__version__,
                        "machine": platform.machine(), "processor_count": __import__("os").cpu_count()},
        "records": len(records), "records_with_interval": sum(r.confidence_interval is not None for r in records),
        "groups_by_screen": status, "fixture_write_s": round(written, 1), "inference_s": round(elapsed, 1),
        "peak_rss_mib_before_inference": round(before, 1), "peak_rss_mib_after_inference": round(after, 1),
    }, indent=2))


if __name__ == "__main__":
    main()
