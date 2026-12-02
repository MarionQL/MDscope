"""Aligned sequence and lipid-tail profiles from saved statistics."""

from urllib.parse import quote

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

from ..registry import statistical_variable_owner
from . import prototype_data as data
from . import prototype_draw as draw
from . import prototype_review


def prepare_profiles(cfg, products, systems, figure_id):
    """Retain saved labels and coordinates and separate incompatible profile estimands."""
    owner, view = figure_id.split(".", 1)
    means = products.read("profiles/system_profiles.parquet")
    raw = products.read("profiles/system_comparisons.parquet", optional=True)
    names = set(means.profile)
    if "profile" in raw:
        names.update(raw.profile)
    tuples = []
    for profile in sorted(names):
        analysis, units = statistical_variable_owner(cfg, "profiles", {"profile": profile})
        if analysis != owner:
            continue
        if owner == "sasa" and profile.startswith("sasa_buried_nm2") != (view == "burial"):
            continue
        tuples.append((profile, units))
    identities = pd.DataFrame(tuples, columns=["profile", "units"])
    means = means.loc[means.system.isin(systems)].merge(identities, on="profile", validate="many_to_one")
    if means.empty:
        raise ValueError(f"No saved profile positions for {figure_id}")
    keys = ["profile", "position_label"]
    if means.duplicated(["system", *keys]).any():
        raise ValueError(f"Duplicate saved profile positions for {figure_id}")
    differences = raw
    if not raw.empty:
        selected = raw.merge(identities, on="profile", validate="many_to_one")
        differences = data.contrast(selected, systems, keys)
        differences = data.attach_adjusted(differences,
            products.read(f"evidence/families/{owner}.parquet", optional=True), keys, "saved")
    coordinates = pd.concat([table[[*keys, "position"]] for table in (means, differences)
                             if not table.empty]).drop_duplicates()
    if (coordinates.position_label.isna().any() or not np.isfinite(coordinates.position).all()
            or coordinates.duplicated(keys).any() or coordinates.duplicated(["profile", "position"]).any()):
        raise ValueError(f"Incompatible saved positional grids for {figure_id}")
    replicas = products.read("profiles/replicate_profiles.parquet", optional=True)
    if not replicas.empty:
        replicas = replicas.loc[replicas.system.isin(systems)].merge(identities, on="profile", validate="many_to_one")
    return means, differences, coordinates, replicas


def sequence_pages(absolute, differences, coordinates, systems, labels, colors, figure_id,
                   replicas=None):
    """Draw per-target condition and contrast pages without joining sequence gaps."""
    for profile, rows in absolute.groupby("profile", sort=True):
        domain = coordinates.loc[coordinates.profile.eq(profile)].sort_values("position")
        left_rows = data.absolute_profile_intervals(rows)
        delta_rows = differences.loc[differences.profile.eq(profile)] if not differences.empty else differences
        values = left_rows[["mean", "low", "high"]].to_numpy(float)
        finite = values[np.isfinite(values)]
        if len(finite):
            minimum, maximum = np.min(finite), np.max(finite)
            padding = max(.02 * (maximum - minimum), 1e-8)
            limits = minimum - padding, maximum + padding
        else:
            limits = None
        bound = draw._bound(delta_rows, ["effect", "low", "high"], 1e-8) if not delta_rows.empty else None
        profile_replicas = (replicas.loc[replicas.profile.eq(profile)] if replicas is not None
                            and not replicas.empty else pd.DataFrame())
        for page, offset in enumerate(range(0, len(domain), 150), 1):
            chunk = domain.iloc[offset:offset + 150]
            positions = chunk.position.to_numpy(float)
            # Add blank display sites between nonconsecutive saved indices.
            discontinuities = np.flatnonzero(np.diff(positions) > 1)
            x = np.sort(np.r_[positions, positions[discontinuities] + .5])
            if profile_replicas.empty or page != 1:
                fig, (left, right) = plt.subplots(2, 1, figsize=(11, 6.8),
                                                  sharex=True, layout="constrained")
                distribution = None
            else:
                fig = plt.figure(figsize=(11, 8.65), layout="constrained")
                grid_spec = fig.add_gridspec(3, 1, height_ratios=[2, 2, 1.4])
                left = fig.add_subplot(grid_spec[0])
                right = fig.add_subplot(grid_spec[1], sharex=left)
                distribution = fig.add_subplot(grid_spec[2])
            fig.get_layout_engine().set(rect=(0, .10, 1, .90))
            abs_codes = draw._ci_codes(left_rows)
            for system, color in zip(systems, colors):
                curve = left_rows.loc[left_rows.system.eq(system)].set_index("position").reindex(x)
                # Saved positions denote order; break the line at unobserved positions.
                left.plot(x, curve["mean"], color=color, lw=1.4)
                draw.draw_profile_intervals(left, x, curve, codes=abs_codes, color=color, alpha=.20)
            if not delta_rows.empty:
                curve = delta_rows.set_index("position").reindex(x)
                delta_codes = draw._ci_codes(delta_rows)
                right.plot(x, curve.effect, color="black", lw=1.1)
                draw.draw_profile_intervals(right, x, curve, codes=delta_codes)
                draw.draw_profile_evidence(right, x, curve, colors)
                right.set_title(draw._ci_key(delta_codes) if len(delta_codes) > 1 else draw._ci_label(delta_rows),
                                loc="right", fontsize=10)
            if abs_codes:
                left.set_title(draw._ci_key(abs_codes) if len(abs_codes) > 1 else draw._ci_label(left_rows),
                               loc="right", fontsize=10)
            left.set_title("Condition means", loc="left", fontweight="bold")
            right.set_title(f"Condition contrast · {draw._direction(labels)}", loc="left", fontweight="bold")
            if limits is not None:
                left.set_ylim(*limits)
            if bound is not None:
                right.set_ylim(-bound, bound)
            right.axhline(0, ls="--", color=draw.GREY, lw=.8)
            for ax, unit in ((left, rows.units.iloc[0]), (right, f"Δ {rows.units.iloc[0]}")):
                ax.set_ylabel(unit)
                ax.grid(axis="y", alpha=.18)
            shown = chunk.iloc[::max(1, int(np.ceil(len(chunk) / 8)))]
            right.set_xticks(shown.position, shown.position_label, rotation=25, ha="right")
            right.set_xlabel("Saved site")
            title = {
                "rmsf.residue_profile": "RMSF",
                "sasa.residue_accessibility": "Solvent-accessible surface area",
                "sasa.burial": "Buried solvent-accessible surface area",
                "membrane_order.tail_profiles": "Lipid tail order",
                "residue_membrane_distance.sequence_profile": "Residue–membrane distance",
            }.get(figure_id, figure_id.replace("_", " "))
            if distribution is not None:
                samples, names, palette = [], [], []
                for system, label, color in zip(systems, labels, colors):
                    replica_rows = profile_replicas.loc[profile_replicas.system.eq(system)]
                    for rep, trace in replica_rows.groupby("replicate", sort=True):
                        values = trace.value.replace([np.inf, -np.inf], np.nan).dropna().to_numpy(float)
                        if len(values):
                            samples.append(values)
                            names.append(f"{label} / {rep}")
                            palette.append(color)
                for index, (values, color) in enumerate(zip(samples, palette), 1):
                    if len(values) < 2:
                        distribution.scatter(values, [index] * len(values), s=18, color=color)
                    else:
                        artist = distribution.violinplot([values], positions=[index], vert=False,
                                                         showmedians=True, showextrema=False)
                        for body in artist["bodies"]:
                            body.set_facecolor(color)
                            body.set_alpha(.28)
                        artist["cmedians"].set_color(color)
                distribution.set_yticks(range(1, len(names) + 1), names)
                distribution.set_ylim(.5, max(1.5, len(names) + .5))
                distribution.set_xlabel(str(rows.units.iloc[0]))
                distribution.set_title("Within-replica profile value distributions · descriptive positions",
                                       loc="left", fontweight="bold")
                distribution.grid(axis="x", alpha=.16)
            fig.suptitle(f"{title} · {profile}", fontweight="bold")
            handles = [Line2D([], [], color=c, label=l) for c, l in zip(colors, labels)]
            if not delta_rows.empty and delta_rows.evidence_status.eq("no_ci").any():
                handles.append(draw._marker("CI unavailable", open_marker=True))
            handles.extend(draw._adjusted_legend(delta_rows) if not delta_rows.empty else [])
            fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(.5, .025),
                       frameon=False, ncol=min(4, len(handles)))
            yield f"{figure_id}__{quote(profile, safe='')}__page-{page}", fig


def publish_sequence_review(cfg, statistics, destination, systems, *, figure_id, synthetic=False):
    """Render exact producer-owned profiles and export all selected replica support."""
    systems, labels, colors, products, manifest = prototype_review.review_inputs(
        cfg, statistics, systems, synthetic=synthetic, families=("profiles",))
    means, differences, coordinates, replicas = prepare_profiles(cfg, products, systems, figure_id)
    pages = sequence_pages(means, differences, coordinates, systems, labels, colors,
                           figure_id, replicas=replicas)
    return prototype_review.publish_pages(destination, products, {
        "condition_values": means, "contrast_values": differences,
        "position_axis": coordinates, "replica_values": replicas,
    }, [pages], {"systems": systems, "labels": labels, "colors": colors,
                "synthetic": synthetic, "figure_id": figure_id}, manifest.state,
        code=(__file__, data.__file__, draw.__file__, prototype_review.__file__))
