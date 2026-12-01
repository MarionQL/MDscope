"""Density catalog composition from canonical profile statistics."""

from urllib.parse import quote

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

from ..config import analysis_runs
from ..registry import configured_profile_variables
from . import prototype_data as data
from . import prototype_draw as draw
from . import prototype_review


def prepare_density(cfg, products, systems):
    """Separate named density definitions, keeping the exact saved physical bin centers."""
    runs = {run.run_id: run for run in analysis_runs(cfg, "density_1d")}
    definitions = pd.DataFrame([
        {key: item[key] for key in ("profile", "run_id", "units")}
        for item in configured_profile_variables(cfg) if item["analysis"] == "density_1d"
    ], columns=["profile", "run_id", "units"])
    if definitions.empty:
        raise ValueError("No configured density targets")
    definitions["axis"] = definitions.run_id.map(lambda name: runs[name].spec.get("axis", "z"))
    definitions["relative"] = definitions.run_id.map(
        lambda name: bool(runs[name].spec.get("membrane_center_selection")))

    def density_rows(path, optional=False):
        rows = products.read(f"profiles/{path}.parquet", optional=optional)
        if rows.empty and "profile" not in rows:
            return rows
        unknown = set(rows.loc[rows.profile.str.startswith("density_1d__"), "profile"]) - set(definitions.profile)
        if unknown:
            raise ValueError(f"Saved density target has no configured identity: {sorted(unknown)}")
        return rows.merge(definitions, on="profile", validate="many_to_one", sort=False)

    means = density_rows("system_profiles")
    means = means.loc[means.system.isin(systems)].copy()
    if means.empty:
        raise ValueError("No saved density profile for the selected conditions")
    keys = ["profile", "position_label"]
    comparisons = density_rows("system_comparisons", optional=True)
    if not comparisons.empty:
        comparisons = data.contrast(comparisons, systems, keys)
        comparisons = data.attach_adjusted(comparisons,
            products.read("evidence/families/density_1d.parquet", optional=True), keys, "saved")
    if means.duplicated(["system", *keys]).any():
        raise ValueError("Duplicate saved density bin")
    coordinate_tables = [rows[[*keys, "position"]] for rows in (means, comparisons) if not rows.empty]
    grid = pd.concat(coordinate_tables).drop_duplicates()
    if (not np.isfinite(grid.position).all() or grid.duplicated(keys).any()
            or grid.duplicated(["profile", "position"]).any()):
        raise ValueError("Inconsistent saved density coordinates")
    return means, comparisons, grid


def density_pages(means, comparisons, grid, systems, labels, colors, cfg, replicas=None):
    """Compose targets in physical-coordinate panels with independent unit scales."""
    for run, run_rows in means.groupby("run_id", sort=True):
        spec = next(item.spec for item in analysis_runs(cfg, "density_1d") if item.run_id == run)
        profiles = sorted(run_rows.profile.unique())
        for page, start in enumerate(range(0, len(profiles), 3), 1):
            selected = profiles[start:start + 3]
            has_replicas = (replicas is not None and not replicas.empty
                            and replicas.profile.isin(selected).any())
            columns = 3 if has_replicas else 2
            fig, axes = plt.subplots(len(selected), columns,
                                     figsize=(14.5 if has_replicas else 11,
                                             (2.7 if has_replicas else 2.15) * len(selected) + 1.25),
                                     squeeze=False, layout="constrained")
            fig.get_layout_engine().set(rect=(0, .09, 1, .91))
            for profile, panels in zip(selected, axes):
                absolute, difference = panels[:2]
                window = run_rows.loc[run_rows.profile.eq(profile)]
                row = window.iloc[0]
                suffix = profile.removeprefix(f"density_1d__{run}__")
                target = spec.get("selections", {}).get(suffix, {})
                label = target.get("label", suffix) if isinstance(target, dict) else suffix
                positions = np.sort(grid.loc[grid.profile.eq(profile), "position"].to_numpy(float))
                # Materialize implicit gaps on the saved regular physical grid.
                step = float(spec.get("bin_width_A", 1.0))
                if len(positions) > 1:
                    slots = np.rint((positions - positions[0]) / step).astype(int)
                    if not np.allclose(positions - positions[0], slots * step, rtol=1e-6, atol=1e-7):
                        plt.close(fig)
                        raise ValueError(f"Inconsistent saved density grid spacing: {profile}")
                    x = positions[0] + np.arange(slots[-1] + 1) * step
                    x[slots] = positions
                else:
                    x = positions
                absolute_rows = data.absolute_profile_intervals(window)
                absolute_codes = draw._ci_codes(absolute_rows)
                for system, color in zip(systems, colors):
                    curve = absolute_rows.loc[absolute_rows.system.eq(system)].set_index("position").reindex(x)
                    draw.draw_profile_intervals(absolute, x, curve, codes=absolute_codes, color=color, alpha=.18)
                    absolute.plot(x, curve["mean"], color=color, lw=1.6)
                    incomplete = curve.incomplete_replica_support.eq(True)
                    absolute.scatter(x[incomplete], curve.loc[incomplete, "mean"], color=color,
                                     marker="x", s=18, lw=.7, zorder=3)
                interval_rows = comparisons.loc[comparisons.profile.eq(profile)] if not comparisons.empty else comparisons
                if interval_rows.empty:
                    difference.text(.5, .5, "No saved contrast", transform=difference.transAxes,
                                    ha="center", va="center")
                else:
                    values = interval_rows.set_index("position").reindex(x)
                    difference.plot(x, values.effect, color="black", lw=1)
                    codes = draw._ci_codes(interval_rows)
                    draw.draw_profile_intervals(difference, x, values, codes=codes)
                    draw.draw_profile_evidence(difference, x, values, colors, directional=False)
                    if codes:
                        difference.set_title(draw._ci_key(codes) if len(codes) > 1
                                             else draw._ci_label(interval_rows), loc="right", fontsize=10)
                difference.axhline(0, ls="--", color=draw.GREY, lw=.8)
                if has_replicas:
                    dist = panels[2]
                    population = replicas.loc[replicas.profile.eq(profile)]
                    values, names, palettes = [], [], []
                    for system, system_label, color in zip(systems, labels, colors):
                        for replicate, trace in population.loc[
                                population.system.eq(system)].groupby("replicate", sort=True):
                            finite = pd.to_numeric(trace.value, errors="coerce")
                            if np.isinf(finite.to_numpy(float)).any():
                                raise ValueError("Infinite saved density replica profile")
                            finite = finite.dropna().to_numpy(float)
                            if len(finite):
                                values.append(finite)
                                names.append(f"{system_label} / {replicate}")
                                palettes.append(color)
                    for index, (values_at_sites, color) in enumerate(zip(values, palettes), 1):
                        if len(values_at_sites) < 2:
                            dist.scatter(values_at_sites, [index] * len(values_at_sites), color=color)
                        else:
                            violins = dist.violinplot([values_at_sites], positions=[index],
                                                     vert=False, showmedians=True, showextrema=False)
                            for body in violins["bodies"]:
                                body.set_facecolor(color)
                                body.set_alpha(.27)
                            violins["cmedians"].set_color(color)
                    dist.set_yticks(range(1, len(names) + 1), names)
                    dist.set_ylim(.5, max(1.5, len(names) + .5))
                    dist.set_xlabel(str(row.units))
                    dist.set_title("Replica distribution across physical bins · descriptive",
                                   loc="left", fontsize=10)
                    dist.grid(axis="x", alpha=.17)
                    if not values:
                        dist.text(.5, .5, "No finite replica values", transform=dist.transAxes,
                                  ha="center", va="center", fontsize=10)
                absolute.set_title(str(label), loc="left", fontweight="bold")
                if absolute_codes:
                    absolute.set_title(draw._ci_key(absolute_codes) if len(absolute_codes) > 1
                                       else draw._ci_label(absolute_rows), loc="right", fontsize=10)
                for ax, unit in ((absolute, row.units), (difference, f"Δ {row.units}")):
                    ax.set_ylabel(unit)
                    ax.set_xlabel(f"{row.axis} relative to membrane center (Å)" if row.relative else f"{row.axis} (Å)")
                    ax.grid(axis="y", alpha=.18)
                    if row.relative:
                        ax.axvline(0, color=draw.GREY, ls=":", lw=.8)
            fig.suptitle(f"Density profiles · {run}\nCondition means | Condition contrast · {draw._direction(labels)}",
                         fontweight="bold")
            handles = [Line2D([], [], color=c, label=l) for c, l in zip(colors, labels)]
            if run_rows.loc[run_rows.profile.isin(selected), "incomplete_replica_support"].any():
                handles.append(draw._marker("Incomplete replica support", marker="x"))
            if not comparisons.empty:
                relevant = comparisons.loc[comparisons.profile.isin(selected)]
                if relevant.evidence_status.eq("no_ci").any():
                    handles.append(draw._marker("CI unavailable", open_marker=True))
                handles.extend(draw._adjusted_legend(relevant))
            fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(.5, .028), frameon=False, ncol=len(handles))
            yield f"density_1d.profiles__{quote(run, safe='')}__page-{page}", fig


def publish_density_review(cfg, statistics, destination, systems, *, synthetic=False):
    """Render the density composition without invoking production reporting."""
    systems, labels, colors, products, manifest = prototype_review.review_inputs(
        cfg, statistics, systems, synthetic=synthetic, families=("profiles",))
    if not synthetic:
        recorded = manifest.payload.get("input_analyses", {}).get("density_1d")
        if recorded is None or recorded != cfg["analyses"]["density_1d"]:
            raise ValueError("Density configuration differs from the saved measurement definition")
    means, comparisons, grid = prepare_density(cfg, products, systems)
    replicas = products.read("profiles/replicate_profiles.parquet", optional=True)
    if not replicas.empty:
        required = {"system", "replicate", "profile", "position", "value"}
        if not required <= set(replicas):
            raise ValueError("Saved density replica profiles lack required identities")
        replicas = replicas.loc[replicas.system.isin(systems)
                                & replicas.profile.isin(means.profile)].copy()
        if replicas.duplicated(["system", "replicate", "profile", "position"]).any():
            raise ValueError("Duplicate saved density replica profile positions")
    population = (manifest.payload or {}).get("replica_population", {})
    expected = means.system.map({system: len(replicas) for system, replicas in population.items()})
    means["n_replicates_expected"] = expected
    means["incomplete_replica_support"] = means.n_replicates_observed.lt(expected.fillna(means.n_replicates))
    tables = {"density_absolute_values": means, "density_contrast_values": comparisons}
    if not replicas.empty:
        tables["density_replica_values"] = replicas
    return prototype_review.publish_pages(destination, products, tables,
        [density_pages(means, comparisons, grid, systems, labels, colors, cfg, replicas)],
        {"systems": systems, "labels": labels, "colors": colors, "synthetic": synthetic},
        manifest.state, code=(__file__, data.__file__, draw.__file__, prototype_review.__file__))
