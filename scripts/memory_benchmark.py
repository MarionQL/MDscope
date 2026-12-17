"""Peak resident memory of frame measurements under one process allowance (#411).

Each case runs ``streaming.run_replica`` over an in-memory synthetic
trajectory in a fresh interpreter and prints one JSON line: the allowance
and where it came from, the frames retained per flush, the number of
internal flushes, the growth of the process's peak resident set (RSS) over
its resident set just before the observers are built, the Python-traced
peak over the same span, and the wall time::

    python scripts/memory_benchmark.py            # every case
    python scripts/memory_benchmark.py --case wide --allowance 200MiB

``membrane`` is the reported 33,468-site lipid search (two species, two
criteria) under the detected allowance; ``wide`` is a residue × residue
search whose dense rows (3,660 groups over 100-frame chunks, 35 MB unflushed)
are flushed as often as the allowance requires; ``combined`` adds two more
wide runs and a second search under the same allowances. ``families``
streams, on the 33,468-atom lipid system, a 100 × 100 density, an RDF,
membrane thickness and local normals, a nearest-distance geometry run and a
contact search together, every one sized from the same allowance. Peak RSS also
counts MDAnalysis' native grid buffers and allocator arenas, which no
estimate traces. No wall-clock threshold is implied.
"""

import argparse
import json
import subprocess
import sys
import tempfile
import time
from pathlib import Path

CASES = {
    "membrane": (None, "512MiB"),
    "wide": ("160MiB", "200MiB", "1GiB"),
    "combined": ("160MiB", "200MiB", "1GiB"),
    "families": (None, "512MiB", "320MiB", "200MiB"),
}


def _resident():
    import os

    with open("/proc/self/statm") as statm:
        return int(statm.read().split()[1]) * os.sysconf("SC_PAGE_SIZE")


def _peak():
    import resource

    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss << 10


def _membrane():
    import MDAnalysis as mda
    import numpy as np

    n, frames = 33_468, 20
    topo = mda.Universe.empty(n, n_residues=n // 2, atom_resindex=np.arange(n) // 2, trajectory=True)
    topo.add_TopologyAttr("resids", np.arange(1, n // 2 + 1))
    topo.add_TopologyAttr("names", ["C"] * n)
    topo.add_TopologyAttr("resnames", ["POPC", "CHOL"] * (n // 4))
    topo.add_TopologyAttr("bonds", [(i, i + 1) for i in range(0, n, 2)])
    anchors = {"POPC": np.arange(0, n, 4), "CHOL": np.arange(2, n, 4)}
    run = {"estimator": "atom_pair_contact_count", "left": "all", "right": "all",
           "axis_kinds": ["molecular_type", "molecular_type"]}
    runs = {"near": {**run, "cutoff_A": 3.5}, "far": {**run, "cutoff_A": 4.5}}
    edge = (n / 0.1) ** (1 / 3)  # liquid-like density, 0.1 atoms per Å³
    return topo, anchors, runs, frames, 10, edge


def _families():
    import numpy as np

    topo, anchors, runs, _, _, edge = _membrane()
    topo.atoms.names = ["P", "C"] * (topo.atoms.n_atoms // 2)  # the one-per-lipid markers are the P atoms
    near = {name: spec for name, spec in runs.items() if name == "near"}
    analyses = {
        "contacts": _nest(near),
        "distributions": {
            "density_2d": {"lateral": {"population": "all", "axis": "z",
                                       "edges_A": [np.linspace(0, edge, 101).tolist()] * 2}},
            "rdf": {"lipid": {"target": "resname POPC", "partner": "resname CHOL", "reference": "bulk",
                              "edges_A": [[round(.1 * i, 1) for i in range(101)]]}}},
        "membrane": {"thickness": {"t": {"anchors": "name P"}},
                     "bilayer_normal": {"n": {"anchors": "name P"}}},
        "geometry": {"minimum_distance_proximity": {"gap": {"sites": ["resid 1:20", "resid 100:16734"]}}},
    }
    return topo, anchors, analyses, 10, 5, edge


def _wide(extra):
    import MDAnalysis as mda
    import numpy as np

    residues, frames = 60, 100
    n = 3 * residues
    topo = mda.Universe.empty(n, n_residues=residues, atom_resindex=np.repeat(np.arange(residues), 3), trajectory=True)
    topo.add_TopologyAttr("resids", np.arange(1, residues + 1))
    topo.add_TopologyAttr("names", ["C"] * n)
    topo.add_TopologyAttr("chainIDs", ["A"] * n)
    run = {"left": "all", "right": "all", "axis_kinds": ["residue", "residue"]}
    runs = {"near": {**run, "estimator": "contact_count", "cutoff_A": 3.5},
            "far": {**run, "estimator": "contact_occupancy", "cutoff_A": 4.5}}
    if extra:
        runs |= {"wider": {**run, "estimator": "contact_count", "cutoff_A": 5.0},
                 "widest": {**run, "estimator": "contact_occupancy", "cutoff_A": 5.5},
                 "half": {**run, "estimator": "contact_count", "left": "resid 1:30", "right": "resid 1:30",
                          "cutoff_A": 4.5}}
    edge = (n / 0.1) ** (1 / 3)
    return topo, None, runs, frames, 100, edge


def measure(case, memory):
    import tracemalloc

    from MDAnalysis.coordinates.memory import MemoryReader
    import numpy as np

    from mdscope.config.runs import measurement_requests
    from mdscope.core.resources import Allowance, flush_frames
    from mdscope.pipeline import streaming
    from mdscope.pipeline.observers import build_observers, plan_replica

    topo, anchors, runs, n_frames, chunk, edge = (_membrane() if case == "membrane" else _families()
                                                  if case == "families" else _wide(case == "combined"))
    rng = np.random.default_rng(0)
    positions = rng.random((n_frames, topo.atoms.n_atoms, 3), dtype=np.float32) * np.float32(edge)
    dims = np.tile([edge, edge, edge, 90, 90, 90], (n_frames, 1))
    stages = []
    stage = streaming._stage
    streaming._stage = lambda *args: stages.append(args[2]) or stage(*args)
    with tempfile.TemporaryDirectory() as root:
        analyses = runs if case == "families" else {"contacts": _nest(runs)}
        plan = plan_replica(measurement_requests({"analyses": analyses}), topo, Path(root),
                            replica=("s", "r"), trajectory_id=case, species_anchors=anchors)
        base, start = _resident(), time.perf_counter()
        tracemalloc.start()
        allowance = Allowance.detect(memory)
        observers = build_observers(plan, allowance)
        retained = flush_frames(Allowance(allowance.total, reserved=allowance.reserved),
                                sum(o.frame_bytes for o in observers), chunk)
        streaming.run_replica(plan, observers, lambda: topo.copy().load_new(positions, format=MemoryReader,
                                                                            dimensions=dims),
                              Path(root), chunk_frames=chunk, encoding="npy", allowance=allowance)
        traced = tracemalloc.get_traced_memory()[1]
        tracemalloc.stop()
        wall = time.perf_counter() - start
    return {"case": case, "memory": memory, "allowance": allowance.describe(),
            "frame_bytes": sum(o.frame_bytes for o in observers), "reserved_bytes": allowance.reserved,
            "chunk_frames": chunk, "frames_per_flush": retained, "internal_flushes": len(stages),
            "peak_rss_growth_mib": round(max(0, _peak() - base) / (1 << 20), 1),
            "traced_peak_mib": round(traced / (1 << 20), 1), "wall_s": round(wall, 2)}


def _nest(runs):
    out = {}
    for name, spec in runs.items():
        spec = dict(spec)
        out.setdefault(spec.pop("estimator"), {})[name] = spec
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--case", choices=CASES)
    parser.add_argument("--allowance", help="explicit memory setting, e.g. 32MiB; omitted, detected")
    parser.add_argument("--child", action="store_true", help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.child:
        print(json.dumps(measure(args.case, args.allowance)))
        return
    for case, settings in CASES.items():
        if args.case and case != args.case:
            continue
        for memory in (args.allowance,) if args.allowance or args.case else settings:
            command = [sys.executable, __file__, "--child", "--case", case]
            if memory:
                command += ["--allowance", memory]
            result = subprocess.run(command, capture_output=True, text=True)
            print(result.stdout.strip() or json.dumps({"case": case, "memory": memory,
                                                       "refused": result.stderr.strip().splitlines()[-1]}))


if __name__ == "__main__":
    main()
