"""Every catalog estimator in one production-shaped study, timed command by command.

The study is the full-catalog design of ``tests/integration/test_complete_catalog.py``
(all 49 estimators, two named fits, physical-time sampling over replicas
stored every 10 ps or every 5 ps, so displacement reconstructs native
frames) scaled up: a ``--lattice`` × ``--lattice`` lattice bilayer per
leaflet, ``--waters`` bulk waters scattered through the solvent slabs and
``--span`` ps per replica, in two systems × two replicas. The two residue ×
residue H-bond runs are restricted to the eight waters that H-bond to chain A
unless ``--dense-pairs`` keeps every water (one evidence stream per possible
residue pair, so evidence and inference grow with chain A residues × waters)::

    python scripts/catalog_benchmark.py prepare /tmp/catalog --lattice 24 --waters 6000 --span 600
    python scripts/catalog_benchmark.py measure /tmp/catalog execute
    python scripts/catalog_benchmark.py measure /tmp/catalog statistics
    python scripts/catalog_benchmark.py measure /tmp/catalog publish

``measure`` runs one CLI command in this process on a fresh copy of the
prepared study (``execute`` starts without evidence; ``statistics`` and
``publish`` reuse the evidence that the last ``execute`` left behind) and
prints one JSON line: wall and CPU time, peak RSS (``resource.getrusage``;
run each command in its own process), bytes read (``/proc/self/io`` rchar),
trajectory frames decoded and the bytes written. Pass ``--profile out.html``
for a pyinstrument call tree. Timings are advisory; pin numerical threads
(``OMP_NUM_THREADS=1`` and the like) when comparing revisions.
"""

import argparse
import json
from pathlib import Path
import resource
import shutil
import sys
import time

import numpy as np
import yaml

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from tests.integration import test_complete_catalog as design  # noqa: E402

SYSTEMS, REPLICAS = ("s0", "s1"), ("r1", "r2")


def _rchar():
    try:
        return int(dict(line.split(": ") for line in Path("/proc/self/io").read_text().splitlines())["rchar"])
    except OSError:
        return None


def _frames(k, index, interval, lattice, waters, span, bulk, width):
    """One replica's stored coordinates: the lattice membrane plus bulk waters diffusing in the solvent slab."""
    rng = np.random.default_rng(97 * k + index)
    drift = np.zeros((2 * lattice * lattice, 2))
    state = rng.random(design.WATERS) < .5
    # Bulk waters in the solvent slab beyond either leaflet, diffusing freely.
    half = design.HALF + k * design.STEP
    oxygens = np.c_[rng.uniform(0, width, (waters, 2)), rng.uniform(half + 8., design.LZ - half - 8., waters)]
    oxygens[:, 2] = (design.CENTER + oxygens[:, 2]) % design.LZ
    frames = []
    for step in range(int(span / interval) + 1):
        if step and step % int(10. / interval) == 0:
            drift += rng.normal(0, .4, drift.shape)
            state = np.where(rng.random(design.WATERS) < .3, ~state, state)
            oxygens += rng.normal(0, 1., oxygens.shape)
        positions = design.frame(k, rng, drift, 0, state)
        positions[bulk[0::3]] = oxygens
        positions[bulk[1::3]] = oxygens + (.96, 0., 0.)
        positions[bulk[2::3]] = oxygens + (-.24, .93, 0.)
        frames.append(positions)
    return frames


def _write_trajectory(topology, destination, frames, interval):
    """Store ``frames`` at ``interval`` ps on ``topology``'s atoms."""
    import MDAnalysis as mda

    stored = mda.Universe(str(topology))
    with mda.Writer(str(destination), stored.atoms.n_atoms) as writer:
        for step, positions in enumerate(frames):
            stored.atoms.positions = positions
            stored.dimensions = design.BOX
            stored.trajectory.ts.time = step * interval
            writer.write(stored.atoms)


def prepare(root, lattice, waters, span, dense_pairs=False):
    design.NX, design.BULK, design.SPAN_PS = lattice, waters, span
    design.BOX = [lattice * design.SPACING, lattice * design.SPACING, design.LZ, 90., 90., 90.]
    root.mkdir(parents=True, exist_ok=False)
    universe = design.topology()
    bulk = universe.select_atoms(f"resname SOL and resid {design.WATERS + 1}:{design.WATERS + waters}").indices
    width = lattice * design.SPACING
    for k, system in enumerate(SYSTEMS):
        for index, replica in enumerate(REPLICAS):
            interval = 5. if replica == "r2" else 10.
            frames = _frames(k, index, interval, lattice, waters, span, bulk, width)
            path = root / f"{system}.pdb"
            if index == 0:
                universe.atoms.positions = frames[0]
                universe.select_atoms("chainID A B").positions = design.PROTEIN_REFERENCE
                universe.dimensions = design.BOX
                universe.atoms.write(path, bonds="all")
            _write_trajectory(path, root / f"{system}_{replica}.xtc", frames, interval)
    shutil.copyfile(root / "s0.pdb", root / "reference.pdb")
    config = design.catalog_config()
    config["systems"] = {system: {
        "topology": f"{system}.pdb", "composition": {"DPPC": lattice * lattice, "POPC": lattice * lattice},
        "replicas": {replica: {"trajectory": f"{system}_{replica}.xtc"} for replica in REPLICAS}}
        for system in SYSTEMS}
    # Residue × residue H-bond runs keep one evidence stream per possible pair; unless ``dense_pairs``, restrict
    # them to the waters that H-bond to chain A, so the study measures computation rather than evidence volume.
    water = "resname SOL" if dense_pairs else f"resname SOL and resid 1:{design.WATERS}"
    for estimator, name in (("hydrogen_bond_occupancy", "amide_lipid"), ("hydrogen_bond_count", "amide_water")):
        config["analyses"]["hydrogen_bonds"][estimator][name].update(
            right=water, acceptors=f"{water} and name O", axis_kinds=["residue", "residue"])
    config["statistics"]["contrasts"] = {"s1_minus_s0": ["s0", "s1"]}
    config["execution"]["chunk_frames"] = 20
    config["publication"] = {"formats": ["png"]}
    (root / "authored.yaml").write_text(yaml.safe_dump(config, sort_keys=False))
    from mdscope import cli

    if cli.main(["resolve", str(root / "authored.yaml"), "--output", str(root / "study.yaml")]) != 0:
        raise SystemExit("resolve failed")
    print(json.dumps({"atoms": universe.atoms.n_atoms, "lipids": 2 * lattice * lattice,
                      "stored_frames": {"r1": int(span / 10) + 1, "r2": int(span / 5) + 1}}))


def measure(root, command, profile):
    import MDAnalysis
    from mdscope import cli

    config = root / "study.yaml"
    results = root / "results"
    arguments = [command, str(config)]
    if command == "execute":
        shutil.rmtree(results, ignore_errors=True)
    elif command == "statistics":
        shutil.rmtree(results / "statistics", ignore_errors=True)
    else:
        shutil.rmtree(results / "publication", ignore_errors=True)
        arguments += ["--statistics", str(results / "statistics"), "--output", str(results / "publication")]
    decoded = [0]
    read = MDAnalysis.coordinates.XTC.XTCReader._read_next_timestep

    def counting(self, *args, **kwargs):
        decoded[0] += 1
        return read(self, *args, **kwargs)

    MDAnalysis.coordinates.XTC.XTCReader._read_next_timestep = counting
    before, rchar = shutil.disk_usage(root).used, _rchar()
    profiler = None
    if profile:
        from pyinstrument import Profiler

        profiler = Profiler(interval=0.002)
        profiler.start()
    wall, cpu = time.perf_counter(), time.process_time()
    code = cli.main(arguments)
    wall, cpu = time.perf_counter() - wall, time.process_time() - cpu
    if profiler is not None:
        profiler.stop()
        Path(profile).write_text(profiler.output_html())
        Path(profile).with_suffix(".txt").write_text(profiler.output_text(unicode=False, show_all=False))
    written = sum(path.stat().st_size for path in results.rglob("*") if path.is_file())
    print(json.dumps({"command": command, "exit": code, "wall_s": round(wall, 2), "cpu_s": round(cpu, 2),
                      "peak_rss_MiB": round((resource.getrusage(resource.RUSAGE_SELF).ru_maxrss << 10) / 2**20, 1),
                      "read_MiB": None if rchar is None else round((_rchar() - rchar) / 2**20, 1),
                      "frames_decoded": decoded[0], "results_MiB": round(written / 2**20, 2),
                      "disk_delta_MiB": round((shutil.disk_usage(root).used - before) / 2**20, 1)}))
    return code


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="action", required=True)
    p = sub.add_parser("prepare")
    p.add_argument("root", type=Path)
    p.add_argument("--lattice", type=int, default=24)
    p.add_argument("--waters", type=int, default=6000)
    p.add_argument("--span", type=float, default=600.)
    p.add_argument("--dense-pairs", action="store_true",
                   help="keep the residue × residue H-bond runs over every water (one stream per possible pair)")
    m = sub.add_parser("measure")
    m.add_argument("root", type=Path)
    m.add_argument("command", choices=("execute", "statistics", "publish"))
    m.add_argument("--profile")
    args = parser.parse_args()
    if args.action == "prepare":
        prepare(args.root, args.lattice, args.waters, args.span, args.dense_pairs)
    else:
        raise SystemExit(measure(args.root, args.command, args.profile))


if __name__ == "__main__":
    main()
