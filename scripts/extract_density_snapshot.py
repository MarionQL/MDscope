#!/usr/bin/env python3
"""Explicitly extract a one-frame membrane density illustration as saved data."""

import argparse
from pathlib import Path
import tempfile

import MDAnalysis as mda
import numpy as np
import pandas as pd

from mdscope.config import analysis_runs, iter_replicates, load_config
from mdscope.core.lipid_geometry import bilayer_midplane, planar_box
from mdscope.core.persistence import atomic_json, atomic_parquet, publish_directory
from mdscope.core.provenance import file_digest


def snapshot_points(universe, spec, slab_width, center_x=None):
    """Project selected atom centers from an orthorhombic x slab into y/z."""
    box = np.asarray(universe.dimensions, dtype=float)
    if box.shape != (6,) or not np.isfinite(box).all():
        raise ValueError("A finite orthorhombic periodic box is required")
    planar_box(box, 2)
    if not np.allclose(box[3:], 90) or not 0 < slab_width <= box[0]:
        raise ValueError("Requires an orthorhombic box and a slab within its x width")
    anchors = universe.select_atoms(spec["membrane_center_selection"])
    if len(anchors) < 4 or len(anchors) != len(anchors.residues):
        raise ValueError("Requires at least four membrane anchors and one per residue")
    midplane = bilayer_midplane(anchors.positions[:, 2], box[2])
    center_x = box[0] / 2 if center_x is None else float(center_x)
    if not np.isfinite(center_x):
        raise ValueError("Slab center must be finite")
    center_x %= box[0]
    origin = np.array([center_x, box[1] / 2, midplane])
    rows, selections = [], []
    for key, target in spec["selections"].items():
        target = {"selection": target} if isinstance(target, str) else target
        atoms = universe.select_atoms(target["selection"])
        if not len(atoms):
            raise ValueError(f"Density target {key!r} selected no atoms")
        xyz = (atoms.positions.astype(float) - origin + box[:3] / 2) % box[:3] - box[:3] / 2
        if not np.isfinite(xyz).all():
            raise ValueError(f"Density target {key!r} contains nonfinite coordinates")
        keep = np.abs(xyz[:, 0]) <= slab_width / 2
        rows.append(pd.DataFrame(dict(target=key, atom_index=atoms.indices[keep],
                                      y_A=xyz[keep, 1], z_A=xyz[keep, 2])))
        names, counts = np.unique(atoms.resnames, return_counts=True)
        selections.extend(dict(target=key, selection=target["selection"], resname=name, n_atoms=int(count))
                          for name, count in zip(names, counts))
    return (pd.concat(rows, ignore_index=True), pd.DataFrame(selections),
            dict(midplane_A=float(midplane), slab_center_x_A=center_x, slab_width_A=slab_width,
                 box_lengths_A=box[:3].tolist()))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("config", type=Path)
    parser.add_argument("--run", required=True)
    parser.add_argument("--system", required=True)
    parser.add_argument("--replicate", required=True)
    parser.add_argument("--frame", type=int, required=True)
    parser.add_argument("--slab-width-A", type=float, required=True)
    parser.add_argument("--center-x-A", type=float)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    cfg = load_config(args.config, check_paths=False)
    run = next((r for r in analysis_runs(cfg, "density_1d") if r.run_id == args.run), None)
    if run is None or run.spec.get("axis", "z").lower() != "z" or not run.spec.get("membrane_center_selection"):
        parser.error("Select a configured membrane-relative z density run")
    rep = next((r for r in iter_replicates(cfg, args.config)
                if r.system == args.system and r.label == args.replicate), None)
    if rep is None:
        parser.error("Unknown system/replica")
    if args.output.exists():
        parser.error("Use a new output directory")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    trajectory_before = rep.trajectory.stat()
    topology_digest = file_digest(rep.topology)
    universe = mda.Universe(str(rep.topology), str(rep.trajectory))
    with universe.trajectory as trajectory:
        frame = trajectory[args.frame]
        points, selections, reference = snapshot_points(
            universe, run.spec, args.slab_width_A, args.center_x_A)
        frame_index, time_ps = int(frame.frame), float(frame.time)
    trajectory_after = rep.trajectory.stat()
    if (trajectory_before.st_size, trajectory_before.st_mtime_ns) != (
            trajectory_after.st_size, trajectory_after.st_mtime_ns) or topology_digest != file_digest(rep.topology):
        raise RuntimeError("Snapshot source changed during extraction")
    with tempfile.TemporaryDirectory(prefix=".density-snapshot-", dir=args.output.parent) as temporary:
        folder = Path(temporary) / "snapshot"
        atomic_parquet(folder / "points.parquet", points)
        atomic_parquet(folder / "selections.parquet", selections)
        atomic_json(folder / "manifest.json", {
            "schema_version": 1, "run": args.run, "system": args.system, "replicate": args.replicate,
            "frame": frame_index, "trajectory_time_ps": time_ps, "density_definition": run.spec,
            "topology": str(rep.topology), "topology_sha256": topology_digest,
            "trajectory": str(rep.trajectory), "trajectory_size": trajectory_before.st_size,
            "trajectory_mtime_ns": trajectory_before.st_mtime_ns, "reference": reference,
            "extractor_sha256": file_digest(Path(__file__)),
            "outputs": {p.name: file_digest(p) for p in sorted(folder.glob("*.parquet"))},
        })
        if args.output.exists():
            raise FileExistsError(args.output)
        with publish_directory(folder, args.output, args.output.parent, args.output.name):
            pass


if __name__ == "__main__":
    main()
