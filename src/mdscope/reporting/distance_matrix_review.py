"""Exact saved per-replica residue–membrane distance matrices."""

from pathlib import Path
from urllib.parse import quote

import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize
import numpy as np
import pandas as pd

from ..config import analysis_runs, profile_dir
from . import prototype_data as data
from . import prototype_draw as draw
from . import prototype_review
from .replica_products import (load_saved_array, read_replica,
                               replica_paths, replica_source)


def _time_edges(time_ps):
    t = np.asarray(time_ps, float) / 1000.
    if len(t) == 1:
        return np.array([t[0] - .0005, t[0] + .0005])
    mid = (t[:-1] + t[1:]) / 2
    return np.r_[t[0] - (mid[0] - t[0]), mid, t[-1] + (t[-1] - mid[-1])]


def _load_matrices(cfg, products, manifest, systems):
    """Validate source shapes without loading full trajectory-derived matrices."""
    rows, instances = [], []
    for run in analysis_runs(cfg, "residue_membrane_distance"):
        for system, replica, root in replica_paths(products, manifest, systems):
            folder = profile_dir(root, "residue_membrane_distance", run.run_id)
            files = [folder / name for name in (
                "distance_matrix_A.npy", "time_ps.npy", "residues.parquet")]
            present = [replica_source(products, file) for file in files]
            if not all(present):
                continue
            matrix = load_saved_array(products, files[0])
            times = load_saved_array(products, files[1])
            residues = read_replica(products, files[2]).sort_values("residue_order")
            if matrix.ndim != 2 or times.ndim != 1 or len(times) != matrix.shape[0]:
                raise ValueError("Saved distance matrix and time grid do not agree")
            required = {"residue_order", "topology_residue_index", "residue"}
            if not required <= set(residues) or len(residues) != matrix.shape[1]:
                raise ValueError("Saved distance matrix and residue identities do not agree")
            if (residues.residue_order.duplicated().any()
                    or not np.array_equal(residues.residue_order.to_numpy(int),
                                          np.arange(len(residues)))
                    or residues.topology_residue_index.duplicated().any()):
                raise ValueError("Ambiguous saved distance residue identities")
            if (not len(times) or not np.isfinite(times).all()
                    or np.diff(times).min(initial=1.) <= 0):
                raise ValueError("Invalid saved distance time axis")
            peak = 0.
            for first in range(0, len(times), 256):
                chunk = np.asarray(matrix[first:first + 256], float)
                if np.isinf(chunk).any() or np.isfinite(chunk).any() and np.nanmin(chunk) < 0:
                    raise ValueError("Invalid saved negative or infinite residue distance")
                if np.isfinite(chunk).any():
                    peak = max(peak, float(np.nanmax(chunk)))
            rows.append({
                "system": system, "replicate": replica, "run": run.run_id,
                "n_frames": len(times), "n_residues": len(residues),
                "min_time_ps": float(times[0]), "max_time_ps": float(times[-1]),
                "matrix_source": str(files[0].relative_to(products.folder.parent.parent)),
                "time_source": str(files[1].relative_to(products.folder.parent.parent)),
                "residue_source": str(files[2].relative_to(products.folder.parent.parent)),
                "maximum_observed_A": peak,
            })
            instances.append((run, system, replica, matrix, times, residues, peak))
    if not instances:
        raise ValueError("No saved residue membrane distance matrices for selected systems")
    axes = pd.concat([
        residues.assign(system=system, replicate=replica, run=run.run_id)
        for run, system, replica, _, _, residues, _ in instances
    ], ignore_index=True)
    return instances, pd.DataFrame(rows), axes


def distance_pages(instances, systems, labels, colors):
    """Fixed-size pages, shared per-run scale, physical irregular time edges."""
    by_run = {}
    for item in instances:
        by_run.setdefault(item[0].run_id, []).append(item)
    for run_id, maps in sorted(by_run.items()):
        declared = maps[0][0].spec.get("heatmap_max_A")
        scale = float(declared) if declared is not None else max(1., max(x[-1] for x in maps))
        if not np.isfinite(scale) or scale <= 0:
            raise ValueError(f"Invalid distance heatmap maximum for run {run_id}")
        for run, system, replica, matrix, times, residues, _ in maps:
            color = colors[systems.index(system)]
            cmap = LinearSegmentedColormap.from_list(
                "membrane_distance", ["white", color]).with_extremes(bad=draw.MISSING)
            for first in range(0, len(times), 400):
                last = min(first + 400, len(times))
                time_edges = _time_edges(times[first:last])
                for start in range(0, len(residues), 80):
                    end = min(start + 80, len(residues))
                    values = np.asarray(matrix[first:last, start:end], float)
                    fig, ax = plt.subplots(figsize=(11, 6.8), layout="constrained")
                    fig.get_layout_engine().set(rect=(0, .08, 1, .92))
                    xx = np.arange(start, end + 1)
                    image = ax.pcolormesh(xx, time_edges,
                                          np.ma.masked_invalid(values), cmap=cmap,
                                          norm=Normalize(0, scale), shading="flat")
                    sampled = np.arange(start, end, max(1, (end - start) // 12))
                    ax.set_xticks(sampled + .5, residues.iloc[sampled].residue.astype(str),
                                  rotation=35, ha="right")
                    ax.set(xlabel="Topology-indexed residue identity",
                           ylabel="Simulation time (ns)")
                    fig.colorbar(image, ax=ax, label="Minimum membrane distance (Å)")
                    fig.suptitle(
                        f"Residue–membrane distance · {run.label}\n"
                        f"{labels[systems.index(system)]} / {replica} · descriptive saved values",
                        fontweight="bold")
                    yield (f"residue_membrane_distance.temporal_matrix__"
                           f"{quote(run_id, safe='')}__{quote(system, safe='')}__"
                           f"{quote(replica, safe='')}__time-{first // 400 + 1}__"
                           f"sites-{start // 80 + 1}"), fig


def publish_distance_matrix_review(cfg, statistics, destination, systems, *, synthetic=False):
    systems, labels, colors, products, manifest = prototype_review.review_inputs(
        cfg, statistics, systems, synthetic=synthetic, families=())
    instances, sources, axis = _load_matrices(cfg, products, manifest, systems)
    return prototype_review.publish_pages(
        destination, products, {"matrix_sources": sources, "residue_axis": axis},
        [distance_pages(instances, systems, labels, colors)],
        {"systems": systems, "labels": labels, "colors": colors, "synthetic": synthetic,
         "figure_id": "residue_membrane_distance.temporal_matrix",
         "data": "saved original NPY matrix; CSV contains exact axis and source file references"},
        manifest.state, code=(__file__, data.__file__, draw.__file__,
                              prototype_review.__file__))
