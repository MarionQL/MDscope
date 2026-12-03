"""Saved interaction occupancy matrices and censored lifetime distributions."""

import json

import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.patches import Rectangle
import numpy as np
import pandas as pd

from ..interactions.interaction_tables import interaction_key_columns
from . import prototype_draw as draw
from . import prototype_review
from .replica_products import read_replica, replica_paths, replica_source


KINDS = ("salt_bridges", "hydrogen_bonds", "lipid_hydrogen_bonds")


def _identity_rows(table, kind):
    keys = interaction_key_columns(kind)
    if not set(keys) <= set(table):
        raise ValueError(f"Missing saved {kind} molecular interaction identity")
    if table.empty:
        return table.assign(identity=pd.Series(dtype=object))
    frame = table.copy()
    frame["identity"] = [
        json.dumps(dict(zip(keys, values)), sort_keys=True, default=str)
        for values in frame[keys].itertuples(index=False, name=None)
    ]
    return frame


def _saved_episode_data(products, manifest, systems, kind, source):
    frames, cohorts = [], []
    for system, replicate, folder in replica_paths(products, manifest, systems):
        file = folder / "interactions" / kind / f"{source}.parquet"
        if not replica_source(products, file):
            continue
        rows = _identity_rows(read_replica(products, file), kind)
        rows["system"], rows["replicate"] = system, replicate
        frames.append(rows)
        cohorts.append((system, replicate))
    if not frames:
        raise ValueError(f"No saved {kind} {source} replica products")
    return pd.concat(frames, ignore_index=True), cohorts


def _validate_occupancy(table):
    if "occupancy" not in table or table.duplicated(["system", "replicate", "identity"]).any():
        raise ValueError("Duplicate or missing saved interaction occupancy identity")
    if (table.occupancy.dropna().lt(0).any()
            or table.occupancy.dropna().gt(1).any()):
        raise ValueError("Saved occupancy fraction outside [0,1]")


def _screen_interactions(table, occupancy, minimum):
    """Select whole identities by any replica, never individual rows or events.

    Missing occupancy cannot establish eligibility. Keep its missing status in
    the selection export rather than treating it as measured zero. Retained
    identities keep all lower/zero replica values and all censored episodes.
    """
    maximum = occupancy.groupby("identity").occupancy.max()
    identities = sorted(set(table.identity) | set(maximum.index))
    selection = maximum.reindex(identities).rename("max_occupancy").reset_index()
    selection["retained"] = selection.max_occupancy.ge(minimum).fillna(False)
    selection["selection_status"] = np.where(
        selection.max_occupancy.isna(), "unavailable_occupancy",
        np.where(selection.retained, "retained", "below_cutoff"))
    retained = selection.loc[selection.retained, "identity"]
    return table.loc[table.identity.isin(retained)].copy(), selection


def _screened_pages(table, systems, labels, colors, kind, view, minimum, replicates):
    if table.empty:
        fig, ax = plt.subplots(figsize=(11, 5.5), layout="constrained")
        ax.set_axis_off()
        ax.text(.5, .5, (f"No saved rows remain after the {minimum * 100:g}% occupancy screen\n"
                        "(at least one selected replica must reach the cutoff)" if minimum else
                        "No saved interaction rows for the selected replicas"),
                ha="center", va="center", fontsize=16)
        fig.suptitle(f"{kind.replace('_', ' ').title()} · {view.replace('_', ' ')}",
                     fontweight="bold")
        yield f"{kind}.{view}__page-1", fig
        return
    painter = occupancy_pages if view == "occupancy_heatmap" else lifetime_pages
    for name, fig in painter(table, systems, labels, colors, kind, replicates=replicates):
        if minimum:
            fig.text(.01, .045, f"Interaction screen: ≥{minimum * 100:g}% occupancy in any selected replica",
                     fontsize=8, ha="left")
        yield name, fig


def occupancy_pages(table, systems, labels, colors, kind, *, replicates=None):
    if table.empty:
        raise ValueError("No saved interaction occupancy identities")
    ids = (table.groupby("identity").occupancy.max().sort_values(ascending=False)
           .index.tolist())
    replicates = replicates if replicates is not None else {
        system: sorted(table.loc[table.system.eq(system), "replicate"].unique())
        for system in systems
    }
    max_reps = max(map(len, replicates.values()))
    for start in range(0, len(ids), 24):
        batch = ids[start:start + 24]
        for rstart in range(0, max_reps, 12):
            fig, axes = plt.subplots(1, len(systems),
                                     figsize=(13, max(5.5, 2.5 + .32 * len(batch))),
                                     squeeze=False, sharey=True, layout="constrained")
            fig.get_layout_engine().set(rect=(0, .10, 1, .88))
            for ax, system, label, color in zip(axes.flat, systems, labels, colors):
                subset_reps = replicates[system][rstart:rstart + 12]
                matrix = np.full((len(batch), max(len(subset_reps), 1)), np.nan)
                sample = table.loc[table.system.eq(system)]
                for j, replicate in enumerate(subset_reps):
                    part = sample.loc[sample.replicate.eq(replicate)].set_index("identity")
                    matrix[:, j] = part.occupancy.reindex(batch).to_numpy(float)
                cmap = LinearSegmentedColormap.from_list(
                    "occupancy", ["white", color]).with_extremes(bad=draw.MISSING)
                im = ax.imshow(np.ma.masked_invalid(matrix), aspect="auto",
                               cmap=cmap, norm=Normalize(0, 1))
                for i, j in np.ndindex(matrix.shape):
                    if not np.isfinite(matrix[i, j]):
                        ax.add_patch(Rectangle((j - .5, i - .5), 1, 1,
                                               edgecolor=draw.GREY, facecolor=draw.MISSING,
                                               hatch="///", lw=.15))
                ax.set_xticks(range(len(subset_reps)), subset_reps, rotation=45, ha="right")
                ax.set_yticks(range(len(batch)), [
                    " · ".join(map(str, json.loads(sid).values())) for sid in batch])
                ax.tick_params(axis="y", labelsize=8)
                ax.set_title(label, loc="left", fontweight="bold")
                fig.colorbar(im, ax=ax, orientation="horizontal",
                             label="Saved occupancy (fraction of sampled frames)")
            fig.suptitle(f"{kind.replace('_', ' ').title()} · Independent replica occupancy\n"
                         "Hatched: absent identity (not a measured zero)",
                         fontweight="bold")
            yield (f"{kind}.occupancy_heatmap__page-{start // 24 + 1}"
                   f"_replicas-{rstart // 12 + 1}"), fig


def lifetime_pages(table, systems, labels, colors, kind, *, replicates=None):
    if "lifetime_ps" not in table or "completed" not in table:
        raise ValueError("Saved lifetimes lack completed/censored event identity")
    cohorts = (list(table.groupby(["system", "replicate"], sort=True)) if replicates is None else [
        ((system, replica), table.loc[table.system.eq(system) & table.replicate.eq(replica)])
        for system in systems for replica in replicates[system]
    ])
    if not cohorts:
        raise ValueError("No saved lifetimes")
    for start in range(0, len(cohorts), 12):
        batch = cohorts[start:start + 12]
        fig, ax = plt.subplots(figsize=(11, max(4.5, .45 * len(batch) + 2.5)),
                               layout="constrained")
        fig.get_layout_engine().set(rect=(0, .13, 1, .88))
        names = []
        for j, ((system, replica), values) in enumerate(batch, 1):
            valid = values.loc[values.completed.eq(True), "lifetime_ps"].dropna().to_numpy(float)
            censored = int(values.completed.eq(False).sum())
            names.append(f"{labels[systems.index(system)]} / {replica} · "
                         f"{len(valid)} complete, {censored} censored")
            if not len(valid):
                continue
            if len(valid) == 1:
                ax.scatter(valid / 1000, [j], color=colors[systems.index(system)], s=26)
            else:
                artists = ax.violinplot([valid / 1000], positions=[j], vert=False,
                                        showmedians=True, showextrema=False)
                color = colors[systems.index(system)]
                for body in artists["bodies"]:
                    body.set_facecolor(color)
                    body.set_alpha(.34)
                artists["cmedians"].set_color(color)
        ax.set_yticks(range(1, len(batch) + 1), names)
        ax.set_ylim(.5, len(batch) + .5)
        ax.set_xlabel("Completed episode lifetime (ns)")
        ax.set_title("Censored events are excluded from descriptive violins", loc="left")
        ax.grid(axis="x", alpha=.2)
        fig.suptitle(f"{kind.replace('_', ' ').title()} · Saved interaction lifetimes",
                     fontweight="bold")
        yield f"{kind}.lifetime_distribution__page-{start // 12 + 1}", fig


def publish_episode_review(cfg, statistics, destination, systems, *, figure_id, synthetic=False):
    kind, view = figure_id.split(".", 1)
    if kind not in KINDS or view not in {"occupancy_heatmap", "lifetime_distribution"}:
        raise ValueError(f"Unsupported saved interaction view: {figure_id}")
    systems, labels, colors, products, manifest = prototype_review.review_inputs(
        cfg, statistics, systems, synthetic=synthetic, families=())
    source = "occupancy" if view == "occupancy_heatmap" else "lifetimes"
    table, cohorts = _saved_episode_data(products, manifest, systems, kind, source)
    replicates = {system: sorted({rep for condition, rep in cohorts if condition == system})
                  for system in systems}
    if source == "occupancy":
        _validate_occupancy(table)
    else:
        if "completed" not in table or "lifetime_ps" not in table:
            raise ValueError("Missing saved event completion state or duration")
        if table.lifetime_ps.dropna().lt(0).any():
            raise ValueError("Negative saved interaction episode duration")
        if ({"left_censored", "right_censored"} <= set(table)
                and (table.completed != ~(table.left_censored | table.right_censored)).any()):
            raise ValueError("Inconsistent saved interaction event censoring")
    minimum = float(cfg.get("statistics", {}).get("interaction_min_occupancy", 0.0))
    if not 0 <= minimum <= 1:
        raise ValueError("statistics.interaction_min_occupancy must be between 0 and 1")
    tables = {}
    if minimum:
        occupancy = (table if source == "occupancy" else
                     _saved_episode_data(products, manifest, systems, kind, "occupancy")[0])
        _validate_occupancy(occupancy)
        table, selection = _screen_interactions(table, occupancy, minimum)
        tables["interaction_occupancy_selection"] = selection
    tables[f"saved_{source}_events"] = table
    pages = _screened_pages(table, systems, labels, colors, kind, view, minimum, replicates)
    return prototype_review.publish_pages(
        destination, products, tables, [pages],
        {"systems": systems, "labels": labels, "colors": colors,
         "synthetic": synthetic, "figure_id": figure_id,
         "interaction_min_occupancy": minimum, "replica_cohorts": replicates,
         "interaction_selection": ("occupancy >= cutoff in any selected replica; retain complete identity"
                                   if minimum else "disabled; all saved identities"),
         "uncertainty": "descriptive saved replicas; no pooled frame inference"},
        manifest.state, code=(__file__, draw.__file__, prototype_review.__file__))
