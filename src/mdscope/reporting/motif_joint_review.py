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


def _joint_height_occlusion(products, manifest, systems):
    """Only join saved observations with the same replica and exact frame time."""
    import re

    parts = []
    for system, replicate, folder in replica_paths(products, manifest, systems):
        height_path = folder / "extensions/helix_geometry/timeseries.parquet"
        motif_path = folder / "extensions/motif_environment/timeseries.parquet"
        if not all([replica_source(products, height_path),
                    replica_source(products, motif_path)]):
            continue
        heights, motifs = read_replica(products, height_path), read_replica(products, motif_path)
        if "time_ps" not in heights or "time_ps" not in motifs:
            raise ValueError("Saved joint observables require physical frame times")
        if (heights.time_ps.duplicated().any() or motifs.time_ps.duplicated().any()
                or not heights.time_ps.is_monotonic_increasing
                or not motifs.time_ps.is_monotonic_increasing):
            raise ValueError("Nonmonotonic or duplicate saved motif-height times")
        # Parse the named-producer chain convention, never a fixed chain or motif list.
        height_cols = {}
        for column in heights:
            match = re.search(r"_ectodomain_(?P<chain>[^_]+)_height_A$", column)
            if match:
                chain = match.group("chain")
                if chain in height_cols:
                    raise ValueError(f"Ambiguous saved height for chain {chain}")
                height_cols[chain] = column
        joined = heights.merge(motifs, on="time_ps", validate="one_to_one",
                               suffixes=("_height", "_motif"))
        if len(joined) != len(heights) or len(joined) != len(motifs):
            raise ValueError("Unmatched saved motif-height time grid; no silent frame omission")
        for column in motifs:
            match = re.search(r"_PRO(?P<chain>[^_]+)_.*_steric_occlusion_fraction$", column)
            if not match or match.group("chain") not in height_cols:
                continue
            chain = match.group("chain")
            measure = height_cols[chain]
            selected = joined[["time_ps", measure, column]].copy()
            selected.columns = ["time_ps", "height_A", "occlusion_fraction"]
            selected["system"] = system
            selected["replicate"] = replicate
            selected["chain"] = chain
            selected["height_identity"] = measure
            selected["occlusion_identity"] = column
            if (selected.height_A.dropna().lt(0).any()
                    or selected.occlusion_fraction.dropna().lt(0).any()
                    or selected.occlusion_fraction.dropna().gt(1).any()):
                raise ValueError("Invalid saved height/occlusion physical range")
            parts.append(selected)
    if not parts:
        raise ValueError("No matched saved chain-specific height/occlusion inputs")
    rows = pd.concat(parts, ignore_index=True)
    if rows.duplicated(["system", "replicate", "chain", "occlusion_identity", "time_ps"]).any():
        raise ValueError("Ambiguous saved motif-height frame identity")
    return rows


def height_occlusion_pages(rows, systems, labels, colors):
    profiles = list(rows.groupby(["chain", "occlusion_identity"], sort=True))
    for start in range(0, len(profiles), 3):
        batch = profiles[start:start + 3]
        fig, axes = plt.subplots(1, len(batch), figsize=(max(6.5, 4.2 * len(batch)), 5.1),
                                 layout="constrained", squeeze=False)
        fig.get_layout_engine().set(rect=(0, .13, 1, .87))
        for ax, ((chain, identity), cohort) in zip(axes.flat, batch):
            for system, color in zip(systems, colors):
                subset = cohort.loc[cohort.system.eq(system)]
                for replicate, frame in subset.groupby("replicate", sort=True):
                    ax.scatter(frame.height_A, frame.occlusion_fraction, color=color,
                               alpha=.23, s=7, rasterized=True)
            ax.set_title(f"Chain {chain} · {identity}", loc="left", fontsize=9, wrap=True)
            ax.set(xlabel="Saved ectodomain height (Å)", ylabel="Steric occlusion fraction",
                   ylim=(-.03, 1.03))
            ax.grid(alpha=.15)
        fig.suptitle("Motif occlusion × ectodomain height · matched saved frames\n"
                     "Descriptive association within independent replicas; no correlation inference",
                     fontweight="bold")
        fig.legend(handles=[Line2D([], [], marker="o", color=color, ls="none", label=label)
                            for color, label in zip(colors, labels)], frameon=False,
                   ncol=len(systems), loc="lower center", bbox_to_anchor=(.5, .02))
        yield f"motif_environment.height_occlusion_joint__page-{start // 3 + 1}", fig


def publish_height_occlusion_review(cfg, statistics, destination, systems, *, synthetic=False):
    systems, labels, colors, products, manifest = prototype_review.review_inputs(
        cfg, statistics, systems, synthetic=synthetic, families=())
    rows = _joint_height_occlusion(products, manifest, systems)
    return prototype_review.publish_pages(destination, products, {
        "matched_frame_values": rows,
    }, [height_occlusion_pages(rows, systems, labels, colors)], {
        "systems": systems, "labels": labels, "colors": colors, "synthetic": synthetic,
        "figure_id": "motif_environment.height_occlusion_joint",
        "uncertainty": "descriptive frame association; no new covariance or CI",
    }, manifest.state, code=(__file__, prototype_review.__file__))
