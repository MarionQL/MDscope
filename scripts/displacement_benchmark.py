"""Cost of native-frame displacement beside structure measurements in one stream.

Each case runs ``streaming.run_replica`` in a fresh interpreter over a
synthetic XTC trajectory on disk (lipids diffusing laterally in a periodic
cell, stored wrapped atom by atom, and a rigid 200-atom protein) and prints
one JSON line: wall time, the growth of the process's peak resident set
over its resident set just before the observers are built, the frames the
XTC reader decoded, and the bytes of evidence written::

    python scripts/displacement_benchmark.py              # the matrix below
    python scripts/displacement_benchmark.py --case combined --lipids 4000 --frames 2000 --stride 10

``structure`` measures the protein's radius of gyration and fitted RMSD;
``msd`` a multi-origin MSD and a diffusion coefficient of every lipid
anchor; ``combined`` both. Trajectories are written once per size into the
scratch directory given by ``--scratch``. Each chunk decodes one frame more
than it measures (as before native frames), and a displacement chunk after
the first re-reads the previous sampled frame as its seed. No wall-clock
threshold is implied.
"""

import argparse
import json
import subprocess
import sys
import tempfile
import time
from pathlib import Path

MATRIX = (
    # (case, lipids, stored frames, stride, chunk_frames, memory). A stored evidence stripe holds a bounded
    # number of displacement rows, so wide cohorts need short chunks (13 frames for 4,000 anchors).
    *((case, 4000, 2000, 10, 10, None) for case in ("structure", "msd", "combined")),
    *((case, 4000, 2000, stride, 10, None) for case in ("structure", "combined") for stride in (1, 50)),
    *(("combined", 4000, frames, 10, 10, None) for frames in (500, 8000)),
    # 16,000 anchors exceed the evidence metadata budget at any chunk, as on the previous revision.
    *(("combined", lipids, 2000, 10, chunk, None) for lipids, chunk in ((1000, 50), (8000, 6))),
    *(("combined", 4000, 2000, 10, chunk, None) for chunk in (3, 13)),
    *(("combined", 4000, 2000, 10, 10, memory) for memory in ("160MiB", "512MiB")),
)
BOX, PROTEIN = 200., 200


def _resident():
    import os

    with open("/proc/self/statm") as statm:
        return int(statm.read().split()[1]) * os.sysconf("SC_PAGE_SIZE")


def _peak():
    import resource

    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss << 10


def _topology(lipids):
    import MDAnalysis as mda
    import numpy as np

    n = PROTEIN + 2 * lipids
    residues = np.r_[np.arange(PROTEIN) // 4, PROTEIN // 4 + np.repeat(np.arange(lipids), 2)]
    topo = mda.Universe.empty(n, n_residues=PROTEIN // 4 + lipids, atom_resindex=residues, trajectory=True)
    topo.add_TopologyAttr("names", np.r_[np.tile(["N", "CA", "C", "O"], PROTEIN // 4), ["P", "C"] * lipids])
    topo.add_TopologyAttr("resnames", ["ALA"] * (PROTEIN // 4) + ["LIP"] * lipids)
    topo.add_TopologyAttr("resids", np.arange(1, PROTEIN // 4 + lipids + 1))
    topo.add_TopologyAttr("chainIDs", ["A"] * PROTEIN + ["M"] * (2 * lipids))
    topo.add_TopologyAttr("masses", [12.] * n)
    topo.add_TopologyAttr("elements", ["C"] * n)
    bonds = [(i, i + 1) for i in range(PROTEIN - 1)] + [(PROTEIN + 2 * k, PROTEIN + 2 * k + 1) for k in range(lipids)]
    topo.add_TopologyAttr("bonds", bonds)
    return topo


def _protein():
    import numpy as np

    rng = np.random.default_rng(1)
    return np.cumsum(rng.normal(0, 1.5, (PROTEIN, 3)), axis=0) * .6 + [100., 100., 120.]


def _write(path, lipids, frames):
    """Lipid anchors random-walk laterally (0.6 Å rms per axis and frame), protein rigid; wrapped per atom."""
    import MDAnalysis as mda
    import numpy as np

    rng = np.random.default_rng(lipids + frames)
    topo = _topology(lipids)
    anchors = np.c_[rng.uniform(0, BOX, (lipids, 2)), np.where(np.arange(lipids) < lipids // 2, 80., 120.)]
    protein = _protein()
    with mda.Writer(str(path), n_atoms=topo.atoms.n_atoms) as writer:
        for frame in range(frames):
            anchors[:, :2] += rng.normal(0, .6, (lipids, 2))
            tails = anchors - [0., 0., 1.]
            positions = np.r_[protein + [.05 * frame, 0, 0], np.stack([anchors, tails], axis=1).reshape(-1, 3)]
            topo.atoms.positions = positions % BOX
            topo.dimensions = [BOX, BOX, BOX, 90, 90, 90]
            topo.trajectory.ts.time = 10. * frame
            writer.write(topo.atoms)


def _config(case, lipids):
    structure = {"fits": {"protein": {"selection": "chainID A and name CA"}},
                 "structure": {"radius_of_gyration": {"protein": {"selection": "chainID A"}},
                               "rmsd": {"protein": {"selection": "chainID A", "fit": "protein"}}}}
    msd = {"displacement": {"multi_origin_msd": {"lipids": {"anchors": "name P", "grouping": "leaflet"}},
                            "diffusion_coefficient": {"lipids": {"anchors": "name P", "grouping": "leaflet",
                                                                 "fit_window_ps": [100, 1000]}}}}
    analyses, fits = {}, {}
    if case in ("structure", "combined"):
        fits = structure["fits"]
        analyses["structure"] = structure["structure"]
    if case in ("msd", "combined"):
        analyses.update(msd)
    return {"fits": fits, "analyses": analyses}


def measure(case, lipids, frames, stride, chunk, memory, scratch):
    from MDAnalysis.coordinates.XTC import XTCReader
    import numpy as np

    from mdscope.config.runs import measurement_requests
    from mdscope.core.resources import Allowance
    from mdscope.pipeline import streaming
    from mdscope.pipeline.observers import build_observers, plan_replica
    from mdscope.pipeline.runner import fit_reference

    path = Path(scratch) / f"lipids{lipids}-frames{frames}.xtc"
    topo = _topology(lipids)
    topo.atoms.positions = np.r_[_protein(), np.zeros((2 * lipids, 3))]
    configured = _config(case, lipids)
    requests = measurement_requests(configured)
    fits = {request.key: fit_reference(configured["fits"]["protein"]["selection"], topo, None, "fits.protein")
            for request in requests if request.coordinate_role == "fitted"}
    half = lipids // 2
    anchors = PROTEIN + 2 * np.arange(lipids)
    reads = [0]
    original = XTCReader._read_next_timestep

    def counted(self, *args, **kwargs):
        # Every decoded frame passes here, also after a seek (``_read_frame``).
        reads[0] += 1
        return original(self, *args, **kwargs)

    XTCReader._read_next_timestep = counted
    with tempfile.TemporaryDirectory() as root:
        plan = plan_replica(tuple(requests), topo, Path(root), replica=("bench", "r1"), trajectory_id=path.name,
                            frames=slice(0, None, stride), fits=fits, species_anchors={"LIP": anchors},
                            leaflet_cohort={"axis": "z", "lower": anchors[:half].tolist(),
                                            "upper": anchors[half:].tolist()})
        before = _resident()
        allowance = Allowance.detect(memory)
        observers = build_observers(plan, allowance)
        started = time.perf_counter()
        streaming.run_replica(plan, observers, lambda: topo.copy().load_new(str(path)), Path(root),
                              chunk_frames=chunk, encoding="npy", allowance=allowance)
        elapsed = time.perf_counter() - started
        evidence = sum(p.stat().st_size for p in Path(root).rglob("*") if p.is_file())
    return {"case": case, "lipids": lipids, "stored_frames": frames, "stride": stride,
            "sampled_frames": len(range(0, frames, stride)), "chunk_frames": chunk, "memory": memory,
            "allowance": allowance.describe(), "seconds": round(elapsed, 2), "frames_decoded": reads[0],
            "peak_rss_growth_MiB": round(max(_peak() - before, 0) / 2 ** 20, 1),
            "evidence_MiB": round(evidence / 2 ** 20, 3)}


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--case", choices=("structure", "msd", "combined"))
    parser.add_argument("--lipids", type=int, default=4000)
    parser.add_argument("--frames", type=int, default=2000)
    parser.add_argument("--stride", type=int, default=10)
    parser.add_argument("--chunk", type=int, default=10)
    parser.add_argument("--memory", help="explicit memory setting, e.g. 64MiB; omitted, detected")
    parser.add_argument("--scratch", default=str(Path(tempfile.gettempdir()) / "mdscope-displacement-benchmark"))
    parser.add_argument("--one", action="store_true", help=argparse.SUPPRESS)
    args = parser.parse_args()
    Path(args.scratch).mkdir(parents=True, exist_ok=True)
    cases = ([(args.case, args.lipids, args.frames, args.stride, args.chunk, args.memory)] if args.case
             else MATRIX)
    if args.one:
        print(json.dumps(measure(*cases[0], args.scratch)))
        return
    for case, lipids, frames, stride, chunk, memory in cases:
        path = Path(args.scratch) / f"lipids{lipids}-frames{frames}.xtc"
        if not path.exists():
            _write(path, lipids, frames)
        command = [sys.executable, __file__, "--one", "--case", case, "--lipids", str(lipids), "--frames",
                   str(frames), "--stride", str(stride), "--chunk", str(chunk), "--scratch", args.scratch]
        if memory:
            command += ["--memory", memory]
        result = subprocess.run(command, capture_output=True, text=True)
        print(result.stdout.strip() or json.dumps({"case": case, "lipids": lipids, "frames": frames,
                                                   "error": result.stderr.strip().splitlines()[-1:]}),
              flush=True)


if __name__ == "__main__":
    main()
