"""Measure one contact search's frame allocations against its declared budget.

Each case runs in a fresh interpreter: the contact observer for a dense
residue × residue search is built, updates one full retained chunk of
frames and flushes it. The script prints the enforced ledger (shares and
frames retained per flush), the Python-traced peak and the growth of the
process's peak resident set, which also counts MDAnalysis' native grid,
allocator arenas and tracemalloc's own bookkeeping::

    python scripts/contact_budget_evidence.py

``--native`` instead measures, without tracemalloc, the process peak RSS
growth of one FastNS search over a dense cluster per candidate pair, beyond
the pair array it returns: the native result buffers the ledger can only
estimate, never trace or enforce.

The qualification measurements are preserved at revision c62516a1581c1a98072248044d09f986891f1ec4.
"""

import json
import resource
import subprocess
import sys
import tempfile
import tracemalloc

CASES = ((120, (4.5,)), (250, (3.5, 4.5)), (360, (4.5,)))  # residues, criteria cutoffs


def measure(n_residues, cutoffs):
    import MDAnalysis as mda
    import numpy as np

    from mdscope.config.runs import measurement_requests
    from mdscope.contracts.outputs import FrameGrid
    from mdscope.core.coordinate_contracts import FrameView
    from mdscope.pipeline.observers import build_observers, plan_replica

    n = 3 * n_residues
    topo = mda.Universe.empty(n, n_residues=n_residues, atom_resindex=np.repeat(np.arange(n_residues), 3),
                              trajectory=True)
    topo.add_TopologyAttr("resids", np.arange(1, n_residues + 1))
    topo.add_TopologyAttr("names", ["C"] * n)
    topo.add_TopologyAttr("chainIDs", ["A"] * n)
    runs = {f"c{i}": {"estimator": "contact_count", "left": "all", "right": "all", "cutoff_A": cutoff,
                      "axis_kinds": ["residue", "residue"]} for i, cutoff in enumerate(cutoffs)}
    with tempfile.TemporaryDirectory() as root:
        plan = plan_replica(measurement_requests({"analyses": {"contacts": {"runs": runs}}}), topo, root,
                            replica=("p", "s", "r"), trajectory_id="budget")
        rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        tracemalloc.start()
        observer, = build_observers(plan)
        edge = (n / 0.1) ** (1 / 3)  # liquid-like density, 0.1 atoms per Å³
        rng = np.random.default_rng(0)
        frames = observer.max_frames
        for index in range(frames):
            positions = rng.uniform(0, edge, (n, 3))
            positions.flags.writeable = False
            observer.update(FrameView(index, index, float(index), positions, np.eye(3) * edge, "source", True))
        grid = FrameGrid(("p", "s", "r"), np.arange(frames), np.arange(frames), np.arange(frames, dtype=float),
                         np.ones(frames, bool), "x", "source", "trajectory")
        for _ in observer.flush(grid):
            pass
        peak = tracemalloc.get_traced_memory()[1]
        tracemalloc.stop()
    return {"atoms": n, "criteria": len(cutoffs), "groups_per_criterion": len(observer.reductions[0][1].groups),
            "budget_bytes": observer.budget, "shares": observer.shares, "retained_frames": frames,
            "traced_peak_bytes": peak,
            "maxrss_growth_bytes": (resource.getrusage(resource.RUSAGE_SELF).ru_maxrss - rss) * 1024}


NATIVE_ATOMS = (1000, 2000, 4000)


def native(n_atoms):
    import numpy as np
    from MDAnalysis.lib.nsgrid import FastNS

    positions = (30 + np.random.default_rng(0).uniform(-1, 1, (n_atoms, 3))).astype(np.float32)
    box = np.array([60, 60, 60, 90, 90, 90], np.float32)
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    pairs = FastNS(4.6, positions, box, pbc=True).search(positions).get_pairs()
    growth = (resource.getrusage(resource.RUSAGE_SELF).ru_maxrss - rss) * 1024
    return {"atoms": n_atoms, "candidate_pairs": len(pairs), "returned_bytes": pairs.nbytes,
            "maxrss_growth_bytes": growth, "native_bytes_per_pair": round((growth - pairs.nbytes) / len(pairs), 1)}


if __name__ == "__main__":
    if sys.argv[1:2] == ["--native"]:
        if len(sys.argv) > 2:
            print(json.dumps(native(int(sys.argv[2]))))
        else:
            for n_atoms in NATIVE_ATOMS:
                subprocess.run([sys.executable, __file__, "--native", str(n_atoms)], check=True)
    elif len(sys.argv) > 1:
        print(json.dumps(measure(int(sys.argv[1]), tuple(map(float, sys.argv[2:])))))
    else:
        for residues, cutoffs in CASES:
            subprocess.run([sys.executable, __file__, str(residues), *map(str, cutoffs)], check=True)
