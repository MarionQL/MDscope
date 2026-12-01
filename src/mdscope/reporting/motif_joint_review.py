"""Saved, topology-specific motif torsion pairs as descriptive Ramachandran views."""

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

from . import prototype_draw as draw
from . import prototype_review
from .replica_products import replica_paths, read_replica, replica_source


def _saved_torsions(products, manifest, systems):
    records = []
    for system, replicate, folder in replica_paths(products, manifest, systems):
        source = folder / "extensions/motif_environment/timeseries.parquet"
        if not replica_source(products, source):
            continue
        raw = read_replica(products, source)
        if "time_ps" not in raw or raw.time_ps.duplicated().any():
            raise ValueError("Missing or duplicate saved motif frame identity")
        times = pd.to_numeric(raw.time_ps, errors="coerce").to_numpy(float)
        if not np.isfinite(times).all() or np.any(np.diff(times) <= 0):
            raise ValueError("Invalid saved motif time axis")
        pairs = sorted(name.removesuffix("_phi_deg") for name in raw
                       if name.endswith("_phi_deg") and name.removesuffix("_phi_deg") + "_psi_deg" in raw)
        for identity in pairs:
            phi = pd.to_numeric(raw[identity + "_phi_deg"], errors="coerce").to_numpy(float)
            psi = pd.to_numeric(raw[identity + "_psi_deg"], errors="coerce").to_numpy(float)
            finite = np.isfinite(phi) & np.isfinite(psi)
            if (np.isinf(phi).any() or np.isinf(psi).any()
                    or np.abs(phi[finite]).max(initial=0) > 180 + 1e-6
                    or np.abs(psi[finite]).max(initial=0) > 180 + 1e-6):
                raise ValueError("Invalid saved motif torsion degrees")
            records.append(pd.DataFrame({
                "system": system, "replicate": replicate, "torsion_identity": identity,
                "time_ps": times, "phi_deg": phi, "psi_deg": psi,
            }))
    if not records:
        raise ValueError("No saved paired motif torsion products")
    values = pd.concat(records, ignore_index=True)
    if values.duplicated(["system", "replicate", "torsion_identity", "time_ps"]).any():
        raise ValueError("Duplicate saved motif torsion identity")
    return values


def torsion_pages(values, systems, labels, colors):
    identities = sorted(values.torsion_identity.unique())
    for offset in range(0, len(identities), 4):
        batch = identities[offset:offset + 4]
        fig, axes = plt.subplots(1, len(batch),
                                 figsize=(max(6.5, 3.3 * len(batch)), 5.4),
                                 squeeze=False, layout="constrained")
        fig.get_layout_engine().set(rect=(0, .12, 1, .88))
        for ax, identity in zip(axes.flat, batch):
            for system, color in zip(systems, colors):
                for replicate, rows in values.loc[
                        values.system.eq(system) & values.torsion_identity.eq(identity)
                        ].groupby("replicate", sort=True):
                    ax.scatter(rows.phi_deg, rows.psi_deg, s=7, alpha=.18,
                               color=color, rasterized=True)
            ax.set(xlim=(-180, 180), ylim=(-180, 180),
                   xlabel="φ (degrees)", ylabel="ψ (degrees)")
            ax.set_aspect("equal", adjustable="box")
            ax.set_title(str(identity), loc="left", fontsize=10)
            ax.grid(alpha=.12)
        fig.suptitle("Motif torsion geometry · Saved Ramachandran coordinates\n"
                     "Each point is a correlated sampled frame; replicas remain separate in CSV",
                     fontweight="bold")
        fig.legend(handles=[Line2D([], [], color=color, marker="o", ls="none", label=label)
                            for color, label in zip(colors, labels)], loc="lower center",
                   bbox_to_anchor=(.5, .02), ncol=len(systems), frameon=False)
        yield f"motif_environment.ramachandran__page-{offset // 4 + 1}", fig


def publish_ramachandran_review(cfg, statistics, destination, systems, *, synthetic=False):
    systems, labels, colors, products, manifest = prototype_review.review_inputs(
        cfg, statistics, systems, synthetic=synthetic, families=())
    values = _saved_torsions(products, manifest, systems)
    return prototype_review.publish_pages(destination, products,
        {"paired_torsion_values": values}, [torsion_pages(values, systems, labels, colors)],
        {"systems": systems, "labels": labels, "colors": colors, "synthetic": synthetic,
         "figure_id": "motif_environment.ramachandran",
         "uncertainty": "none; saved descriptive torsion samples"},
        manifest.state, code=(__file__, draw.__file__, prototype_review.__file__))
