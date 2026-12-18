"""Peak resident memory of ``mdscope statistics`` and ``mdscope publish`` under one allowance (#411).

The study is the synthetic six-system × three-replica lattice bilayer of
``tests/integration/test_six_systems.py`` with ``--frames`` frames per
replica, plus a lipid × lipid contact count (thousands of pair groups: pair
tiles and publication consolidation) and a 40 × 40 lateral density (bin
tiles). ``prepare`` executes it once. ``measure`` runs one command in a fresh
interpreter per allowance and prints one JSON line: the allowance, the growth
of peak RSS over the resident set before the command, the wall time, and the
SHA-256 of the saved records (statistics) or of the publication receipt's
decisions (publish), so identical results across allowances are visible. A
refusal is recorded, with its message, and the matrix continues. Publication
is measured alone: its statistics are inferred once, in a separate process
under the detected allowance, and every publication allowance reads them::

    python scripts/statistics_memory_benchmark.py prepare /tmp/stats-memory --frames 100
    python scripts/statistics_memory_benchmark.py measure /tmp/stats-memory
    python scripts/statistics_memory_benchmark.py measure /tmp/stats-memory --step publish --allowance 512MiB

Peak RSS counts allocator arenas and imported libraries that no estimate
traces. Timings are advisory.
"""

import argparse
import hashlib
import json
from pathlib import Path
import resource
import subprocess
import sys
import time

import yaml

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

ALLOWANCES = (None, "3GiB", "1GiB", "512MiB")
EDGES = [[round(i * 1.5, 1) for i in range(41)]] * 2  # 40 × 40 bins over the 60 Å box


def prepare(root, frames):
    from mdscope import cli
    from tests.integration import test_six_systems as design

    design.FRAMES = frames
    root.mkdir(parents=True, exist_ok=False)
    config = design.write_design(root)
    cfg = yaml.safe_load(config.read_text())
    cfg["analyses"]["contacts"] = {"contact_count": {"lipids": {
        "left": "all", "right": "all", "axis_kinds": ["residue", "residue"], "cutoff_A": 9.0}}}
    cfg["analyses"]["distributions"] = {"density_2d": {"lateral": {
        "population": "name P", "axis": "z", "edges_A": EDGES}}}
    cfg["execution"] = {"chunk_frames": 16}  # one 1,600-bin density stripe holds at most 32 frames
    config.write_text(yaml.safe_dump(cfg, sort_keys=False))
    if cli.main(["execute", str(config)]) != 0:
        raise SystemExit("execution failed")


def _resident():
    import os

    with open("/proc/self/statm") as statm:
        return int(statm.read().split()[1]) * os.sysconf("SC_PAGE_SIZE")


def _config(root, memory, draws):
    cfg = yaml.safe_load((root / "study.yaml").read_text())
    cfg["statistics"]["draws"] = draws
    if memory is not None:
        cfg["memory"] = memory
    config = root / f"study-{memory or 'detected'}-{draws}.yaml"
    config.write_text(yaml.safe_dump(cfg, sort_keys=False))
    return config


def shared_statistics(root, draws):
    """The statistics every publication is measured on: inferred once, in its own process, then reused."""
    output = root / f"statistics-shared-{draws}"
    if not output.exists():
        subprocess.run([sys.executable, "-c", "import sys; from mdscope.cli import main; sys.exit(main(sys.argv[1:]))",
                        "statistics", str(_config(root, None, draws)), "--output", str(output)], check=True)
    return output


def child(root, step, memory, draws):
    import io
    from contextlib import redirect_stderr

    import mdscope.cli as cli  # imported before the baseline, like the libraries a run loads anyway
    import mdscope.reporting.production  # noqa: F401
    import mdscope.statistics.dispatch  # noqa: F401
    from mdscope.core.resources import Allowance

    config, tag = _config(root, memory, draws), f"{memory or 'detected'}-{draws}"
    # Each measurement writes a new generation, so reruns never reuse an earlier one.
    output = root / f"{'statistics' if step == 'statistics' else 'publication'}-{tag}-{time.time_ns()}"
    argv = (["statistics", str(config), "--output", str(output)] if step == "statistics"
            else ["publish", str(config), "--statistics", str(root / f"statistics-shared-{draws}"),
                  "--output", str(output)])
    allowance = Allowance.detect(memory).describe()  # as the command will detect it, before it runs
    base, start, errors = _resident(), time.perf_counter(), io.StringIO()
    with redirect_stderr(errors):
        status = cli.main(argv)
    wall = time.perf_counter() - start
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss << 10
    result = {"step": step, "memory": memory, "allowance": allowance,
              "peak_rss_growth_mib": round(max(0, peak - base) / (1 << 20), 1),
              "peak_rss_mib": round(peak / (1 << 20), 1), "wall_s": round(wall, 2)}
    if status:  # a refusal is a result of the matrix, recorded with what it needed
        result["refused"] = errors.getvalue().strip().splitlines()[-1]
    elif step == "statistics":
        result["sha256"] = hashlib.sha256((output / "records.jsonl").read_bytes()).hexdigest()[:16]
        result["records"] = sum(1 for _ in (output / "records.jsonl").open())
    else:
        receipt = json.loads((output / "manifest.json").read_text())
        result["sha256"] = hashlib.sha256(json.dumps(receipt["decisions"], sort_keys=True).encode()).hexdigest()[:16]
        result["statuses"] = sorted({d["status"] for d in receipt["decisions"]})
        result["artifacts"] = len(receipt["artifacts"])
    print(json.dumps(result), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    commands = parser.add_subparsers(dest="command", required=True)
    built = commands.add_parser("prepare")
    built.add_argument("root", type=Path)
    built.add_argument("--frames", type=int, default=100)
    measured = commands.add_parser("measure")
    measured.add_argument("root", type=Path)
    measured.add_argument("--step", choices=("statistics", "publish"))
    measured.add_argument("--allowance", help="explicit memory setting, e.g. 512MiB; omitted, every default")
    measured.add_argument("--draws", type=int, default=50, help="bootstrap draws (the study's own: 400)")
    measured.add_argument("--child", action="store_true", help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.command == "prepare":
        prepare(args.root, args.frames)
    elif args.child:
        child(args.root, args.step, args.allowance, args.draws)
    else:
        for step in (args.step,) if args.step else ("statistics", "publish"):
            if step == "publish":
                shared_statistics(args.root, args.draws)
            for memory in (args.allowance,) if args.allowance else ALLOWANCES:
                subprocess.run([sys.executable, __file__, "measure", str(args.root), "--step", step, "--child",
                                "--draws", str(args.draws), *(("--allowance", memory) if memory else ())], check=True)


if __name__ == "__main__":
    main()
