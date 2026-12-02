"""Explicitly extracted density snapshots, read without coordinate access."""

import json
import os

import matplotlib.pyplot as plt
import pandas as pd

from ..statistics.evidence import file_digest
from . import prototype_data as data
from . import prototype_draw as draw
from . import prototype_review
from .replica_products import read_replica


def snapshot_pages(snapshots, systems, colors):
    for index, (record, points) in enumerate(snapshots, 1):
        targets = sorted(points.target.unique())
        for offset in range(0, len(targets), 4):
            selected = targets[offset:offset + 4]
            fig, axes = plt.subplots(len(selected), 1, figsize=(10, 2 * len(selected) + 1.1),
                                     layout="constrained", squeeze=False)
            fig.get_layout_engine().set(rect=(0, .06, 1, .94))
            for ax, target in zip(axes.flat, selected):
                rows = points.loc[points.target.eq(target)]
                ax.scatter(rows.y_A, rows.z_A, s=2,
                           color=colors[systems.index(record['system'])],
                           alpha=.5, rasterized=True)
                ax.set(title=str(target), xlabel="Projected y (Å)", ylabel="Relative z (Å)")
                ax.axhline(0, ls="--", color=draw.GREY, lw=.8)
            fig.suptitle(f"Density snapshot · {record['system']} · {record['replicate']}\n"
                         f"Frame {record['frame']} · {record['trajectory_time_ps']:g} ps", fontweight="bold")
            yield f"density_1d.snapshot__{index}__page-{offset // 4 + 1}", fig


def publish_snapshot_review(cfg, statistics, destination, systems, *, synthetic=False):
    systems, labels, colors, products, manifest = prototype_review.review_inputs(
        cfg, statistics, systems, synthetic=synthetic, families=())
    snapshots, all_points = [], []
    folder = products.folder.parent / "density_snapshots"
    for receipt in sorted(folder.glob("*/manifest.json")):
        record = json.loads(receipt.read_text())
        if record.get("system") not in systems:
            continue
        if record.get("schema_version") != 1:
            raise ValueError("Unsupported saved snapshot schema")
        products.digests[os.path.relpath(receipt, products.folder)] = file_digest(receipt)
        for filename, digest in record["outputs"].items():
            if file_digest(receipt.parent / filename) != digest:
                raise ValueError("Invalid extracted snapshot receipt")
        points = read_replica(products, receipt.parent / "points.parquet")
        read_replica(products, receipt.parent / "selections.parquet")
        snapshots.append((record, points))
        all_points.append(points.assign(snapshot=str(receipt.parent.name), system=record["system"],
                                        replicate=record["replicate"], frame=record["frame"]))
    if not snapshots:
        raise ValueError("No explicitly extracted density snapshots in project_summary/density_snapshots")
    return prototype_review.publish_pages(destination, products, {"snapshot_points": pd.concat(all_points)},
        [snapshot_pages(snapshots, systems, colors)], {
            "systems": systems, "labels": labels, "colors": colors, "synthetic": synthetic,
        }, manifest.state, code=(__file__, data.__file__, draw.__file__, prototype_review.__file__))
