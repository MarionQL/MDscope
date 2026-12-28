"""Advisory resource measurement of saved-only inference with several named contrasts.

The study is the synthetic six-system × three-replica lattice bilayer of
``tests/integration/test_six_systems.py`` (membrane thickness and area per
lipid), with ``--frames`` frames per replica. ``prepare`` executes it once;
``measure`` runs ``mdscope statistics`` in this process with the first
``--contrasts`` of the fifteen unordered system pairs and prints one JSON
object: wall time, peak RSS (``resource.getrusage``; it never decreases, so
measure each count in its own process), bytes read (``/proc/self/io``
``rchar``, Linux only), output size, record counts, trajectory openings and
the number of hierarchical system draws. Timings are advisory.

    python scripts/contrast_benchmark.py prepare /tmp/contrasts --frames 200
    python scripts/contrast_benchmark.py measure /tmp/contrasts --contrasts 15
"""

import argparse
from itertools import combinations
import json
from pathlib import Path
import platform
import resource
import sys
import time

import yaml

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from tests.integration import test_six_systems as design  # noqa: E402

PAIRS = list(combinations(design.SYSTEMS, 2))  # fifteen unordered pairs, reference first


def _rchar():
    try:
        return int(dict(line.split(": ") for line in Path("/proc/self/io").read_text().splitlines())["rchar"])
    except OSError:
        return None


def prepare(root, frames, draws):
    from mdscope import cli

    design.FRAMES = frames
    root.mkdir(parents=True, exist_ok=False)
    config = design.write_design(root)
    cfg = yaml.safe_load(config.read_text())
    cfg["statistics"]["draws"] = draws
    config.write_text(yaml.safe_dump(cfg, sort_keys=False))
    if cli.main(["execute", str(config)]) != 0:
        raise SystemExit("execution failed")


def measure(root, count):
    import MDAnalysis
    from mdscope import cli
    from mdscope.statistics import scalar

    config = root / "study.yaml"
    cfg = yaml.safe_load(config.read_text())
    cfg["statistics"]["contrasts"] = {f"{target}_minus_{reference}": [reference, target]
                                      for reference, target in PAIRS[:count]}
    path = root / f"contrasts-{count}.yaml"
    path.write_text(yaml.safe_dump(cfg, sort_keys=False))
    output = root / f"statistics-{count}"
    draws, opened = [0], [0]
    hierarchical, universe = scalar._system_draws, MDAnalysis.Universe.__init__

    def counted_draws(resampled, choice, temporal, ordinals, *args):
        draws[0] += len(ordinals)
        return hierarchical(resampled, choice, temporal, ordinals, *args)

    def counted_universe(self, *args, **kw):
        opened[0] += 1
        return universe(self, *args, **kw)

    scalar._system_draws = counted_draws
    MDAnalysis.Universe.__init__ = counted_universe
    before, start = _rchar(), time.perf_counter()
    status = cli.main(["statistics", str(path), "--output", str(output)])
    elapsed, after = time.perf_counter() - start, _rchar()
    if status:
        raise SystemExit("statistics failed")
    rows = [json.loads(line) for line in (output / "records.jsonl").read_text().splitlines()]
    kinds = {kind: sum(row["record_kind"] == kind for row in rows) for kind in ("replica", "system", "contrast")}
    print(json.dumps({
        "contrasts": count,
        "draws": cfg["statistics"]["draws"], "seconds": round(elapsed, 3),
        "peak_rss_mib": round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024, 1),
        "bytes_read": None if before is None else after - before,
        "evidence_bytes": sum(p.stat().st_size for p in (root / "results/replicas").rglob("*") if p.is_file()),
        "output_bytes": sum(p.stat().st_size for p in output.iterdir()),
        "records": kinds, "trajectory_openings": opened[0], "hierarchical_system_draws": draws[0],
        "python": platform.python_version(),
    }))


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    commands = parser.add_subparsers(dest="command", required=True)
    built = commands.add_parser("prepare")
    built.add_argument("root", type=Path)
    built.add_argument("--frames", type=int, default=200)
    built.add_argument("--draws", type=int, default=2000)
    measured = commands.add_parser("measure")
    measured.add_argument("root", type=Path)
    measured.add_argument("--contrasts", type=int, choices=range(0, len(PAIRS) + 1), default=1)
    args = parser.parse_args()
    if args.command == "prepare":
        prepare(args.root, args.frames, args.draws)
    else:
        measure(args.root, args.contrasts)


if __name__ == "__main__":
    main()
