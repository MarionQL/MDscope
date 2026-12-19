"""Qualify lateral diffusion from a saved statistics generation before any D is reported.

Reads the saved multi-origin MSD records (each verified against its receipt) and the
study configuration, then reports, per run, group and system:

- local alpha = dlog MSD / dlog t of the replica-mean curve and of each replica;
- D = slope / 4 (nm²/ns) over a ladder of candidate fit windows [t, 4t], fitted per replica
  with MDscope's own ``fit_diffusion`` (the fit ``diffusion_coefficient`` would make);
- the pre-registered window criteria below, and the earliest window that meets them in
  every group and system of the run (none: D stays unqualified);
- time origins per lag, replicate spread, laboratory/membrane ratios, and the factorial
  effects of D, including the interaction (a − b) − (c − d), from independent replicas.

Uncertainty is between independent replicas only: each replica's D is one observation, so
temporal dependence within a replica cannot inflate the count; with three replicas the
intervals are wide and descriptive. Nothing is written into the study or its evidence.
"""

import argparse
from collections import defaultdict
import json
from pathlib import Path
from types import SimpleNamespace

from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure
import numpy as np
from scipy import stats

from mdscope.analyses.displacement import fit_diffusion
from mdscope.config import load_config
from mdscope.reporting.saved_products import iter_statistical_records, read_statistics_inventory

ESTIMATOR = "multi_origin_msd"
MEAN = "mean"
# Pre-registered window criteria, approved by the study owner (2026-12-19). A window [t1, t2] qualifies for a group and system when
WINDOW_RATIO = 4.       # t2 = 4 t1: candidate windows are t1 = first lag x 2^k
MIN_ALPHA = .8          # the replica-mean local alpha averages at least this over the window,
HALVES = .10            # D of its two log-halves differs by at most 10 % of the window's D,
ORIGINS = .5            # and every replica keeps at least half its time origins at t2.
BUDGET = 2 ** 31


def load_curves(statistics):
    """{(run, group, system): {replica | MEAN: (lag_ps, msd_A2, origins)}} from the verified saved records."""
    _, _, inventory = read_statistics_inventory(statistics, budget_bytes=BUDGET)
    rows = defaultdict(lambda: defaultdict(list))
    keys = sorted((key for key in inventory if key[0].estimator_id == ESTIMATOR),
                  key=lambda key: (key[0].run_id, key[1], key[2]))
    for key in keys:
        for record in iter_statistical_records(statistics, inventory, SimpleNamespace(record_keys=(key,)),
                                               budget_bytes=BUDGET):
            if record.record_kind == "contrast":
                continue
            name = record.replica[1] if record.record_kind == "replica" else MEAN
            value = np.nan if record.value is None else record.value
            rows[record.measurement.run_id, record.group, record.system][name].append(
                (record.metric_coordinate[0], value, record.eligible_count))
    return {key: {name: tuple(np.array(column) for column in zip(*sorted(points), strict=True))
                  for name, points in curves.items()} for key, curves in rows.items()}


def local_alpha(lag, msd, at):
    """dlog MSD / dlog t by least squares over lags within a factor sqrt(2) of each ``at``."""
    ok = (lag > 0) & (msd > 0) & np.isfinite(msd)
    x, y = np.log(lag[ok]), np.log(msd[ok])
    alpha = np.full(len(at), np.nan)
    for i, t in enumerate(np.log(at)):
        near = np.abs(x - t) <= np.log(2) / 2
        if near.sum() >= 3:
            alpha[i] = np.polyfit(x[near], y[near], 1)[0]
    return alpha


def coefficient(curve, window):
    lag, msd, origins = curve
    observed = np.isfinite(msd)
    fit = fit_diffusion(lag[observed], msd[observed], origins[observed].astype(int), fit_window_ps=window)
    return np.nan if fit.coefficient is None else fit.coefficient


def windows(curves):
    """Candidate fit windows [t, 4t] (ps) up to the longest lag every replica of the run reaches."""
    replicas = [curve for system in curves.values() for name, curve in system.items()
                if name != MEAN and np.isfinite(curve[1]).any()]
    first = min(curve[0][1] for curve in replicas)
    longest = min(curve[0][np.isfinite(curve[1])][-1] for curve in replicas)
    starts = first * 2. ** np.arange(64)
    return [(float(t), float(WINDOW_RATIO * t)) for t in starts if WINDOW_RATIO * t <= longest]


def assess(curves, window):
    """One group and system at one window: replica D values and every criterion."""
    t1, t2 = window
    replicas = {name: curve for name, curve in curves.items() if name != MEAN}
    if not np.isfinite(curves[MEAN][1]).any():
        return {"absent": True}
    values = np.array([coefficient(curve, window) for curve in replicas.values()])
    middle = float(np.sqrt(t1 * t2))
    whole, early, late = (coefficient(curves[MEAN], w) for w in (window, (t1, middle), (middle, t2)))
    lag, msd, _ = curves[MEAN]
    inside = lag[(lag >= t1) & (lag <= t2)]
    alpha = float(np.nanmean(local_alpha(lag, msd, inside))) if inside.size else np.nan
    kept = min(_origin_fraction(curve, t2) for curve in replicas.values())
    n = np.isfinite(values).sum()
    sd = float(np.nanstd(values, ddof=1)) if n > 1 else np.nan
    result = {"replicas": dict(zip(replicas, map(float, values), strict=True)), "mean": float(np.nanmean(values)),
              "sd": sd, "se": sd / np.sqrt(n) if n > 1 else np.nan, "n": int(n), "mean_curve_D": float(whole),
              "alpha": alpha, "halves": float(abs(late - early) / whole) if whole > 0 else np.nan,
              "origin_fraction": float(kept)}
    result["passes"] = bool(alpha >= MIN_ALPHA and result["halves"] <= HALVES and kept >= ORIGINS and n == len(values))
    return result


def _origin_fraction(curve, lag):
    lags, _, origins = curve
    return origins[np.searchsorted(lags, lag)] / origins[1] if lag <= lags[-1] else 0.


def qualify(run_curves):
    """Every candidate window's assessment and the earliest window passing in every group and system."""
    by_group = defaultdict(dict)
    for (group, system), curves in run_curves.items():
        by_group[group][system] = curves
    ladder = windows({key: curves for key, curves in run_curves.items()})
    table = {window: {key: assess(curves, window) for key, curves in run_curves.items()} for window in ladder}
    chosen = next((window for window, cells in table.items()
                   if all(cell.get("absent") or cell["passes"] for cell in cells.values())), None)
    return ladder, table, chosen


def effects(cells, systems):
    """Factorial differences of mean replica D with Welch intervals, for systems (a, b, c, d)."""
    a, b, c, d = systems
    plans = {f"{a} − {b}": {a: 1, b: -1}, f"{c} − {d}": {c: 1, d: -1}, f"{a} − {c}": {a: 1, c: -1},
             f"{b} − {d}": {b: 1, d: -1}, f"({a} − {b}) − ({c} − {d})": {a: 1, b: -1, c: -1, d: 1}}
    if any(cells[s].get("absent") or cells[s]["n"] < 2 for s in systems):
        return {}
    out = {}
    for name, weights in plans.items():
        variances = {s: cells[s]["sd"] ** 2 / cells[s]["n"] for s in weights}
        se = np.sqrt(sum(variances.values()))
        df = se ** 4 / sum(v ** 2 / (cells[s]["n"] - 1) for s, v in variances.items()) if se > 0 else np.inf
        value = sum(w * cells[s]["mean"] for s, w in weights.items())
        half = stats.t.ppf(.975, df) * se
        out[name] = {"value": value, "se": se, "df": df, "ci95": (value - half, value + half), "weights": weights}
    return out


def origin_limit(run_curves):
    """The first lag at which some replica keeps fewer than ``ORIGINS`` of its time origins (ps)."""
    limits = [lag[np.argmax(origins < ORIGINS * origins[1])] for curves in run_curves.values()
              for name, (lag, msd, origins) in curves.items()
              if name != MEAN and np.isfinite(msd).any() and (origins < ORIGINS * origins[1]).any()]
    return min(limits, default=None)


def group_name(group):
    return " · ".join(group)


def _figure(rows, columns, width=3.6, height=2.6):
    fig = Figure(figsize=(width * columns + 1.8, height * rows + .9), layout="constrained")
    FigureCanvasAgg(fig)
    return fig, fig.subplots(rows, columns, squeeze=False, sharex=True, sharey=True)


def _layout(groups, order):
    """Rows of species (configured population order) and columns of leaflets, or one row of leaflets."""
    if len(groups[0]) == 1:
        return [list(groups)]
    species = sorted({g[0] for g in groups}, key=lambda s: order.index(s) if s in order else len(order))
    leaflets = sorted({g[1] for g in groups})
    return [[(s, leaf) for leaf in leaflets] for s in species]


def _shade(ax, window, longest):
    if window is not None:
        ax.axvspan(window[0] / 1e3, window[1] / 1e3, color=".85", zorder=0)
    if longest is not None:
        limits = ax.get_xlim()
        ax.axvspan(longest / 1e3, limits[1], facecolor="none", edgecolor=".7", hatch="///", lw=0, zorder=0)
        ax.set_xlim(limits)


def draw_msd(path, run, run_curves, systems, order, chosen, *, log=False):
    """Replicate curves (thin) and replica mean (thick) per group: the four systems on shared axes."""
    groups = sorted({group for group, _ in run_curves})
    layout = _layout(groups, order)
    fig, axes = _figure(len(layout), len(layout[0]))
    for ax, group in zip(axes.flat, (g for row in layout for g in row), strict=True):
        for system, (label, color) in systems.items():
            for name, (lag, msd, _) in run_curves.get((group, system), {}).items():
                keep = lag > 0
                ax.plot(lag[keep] / 1e3, msd[keep], color=color, lw=2 if name == MEAN else .6,
                        alpha=1 if name == MEAN else .55, label=label if name == MEAN else None)
        ax.set_title(group_name(group), fontsize=9)
        if log:
            ax.set(xscale="log", yscale="log")
        _shade(ax, chosen, origin_limit(run_curves))
    _finish(fig, axes, "Lag (ns)", "Lateral MSD (Å²)",
            f"{run}: replica curves (thin), replica mean (thick)" + ("; grey: qualified fit window" if chosen else "")
            + f"; hatched: under {ORIGINS:.0%} of time origins", path)


def draw_alpha(path, run, run_curves, systems, order, chosen):
    groups = sorted({group for group, _ in run_curves})
    layout = _layout(groups, order)
    fig, axes = _figure(len(layout), len(layout[0]))
    for ax, group in zip(axes.flat, (g for row in layout for g in row), strict=True):
        for system, (label, color) in systems.items():
            _alpha_lines(ax, run_curves.get((group, system), {}), label, color)
        ax.axhline(1, color=".3", lw=.8)
        ax.axhline(MIN_ALPHA, color=".3", lw=.8, ls=":")
        ax.set(xscale="log", ylim=(0, 1.6), title=group_name(group))
        _shade(ax, chosen, origin_limit(run_curves))
    _finish(fig, axes, "Lag (ns)", "Local α = dlog MSD / dlog t",
            f"{run}: α of the replica mean (thick) and each replica (thin); dotted: α = {MIN_ALPHA} criterion"
            f"; hatched: under {ORIGINS:.0%} of time origins", path)


def _alpha_lines(ax, curves, label, color):
    for name, (lag, msd, _) in curves.items():
        at = np.geomspace(lag[1], lag[-1], 48)
        ax.plot(at / 1e3, local_alpha(lag, msd, at), color=color, lw=2 if name == MEAN else .6,
                alpha=1 if name == MEAN else .5, label=label if name == MEAN else None)


def draw_windows(path, run, ladder, table, systems, order, chosen):
    """D (replica mean ± SE, replica points) against fit-window start: the window sensitivity."""
    groups = sorted({group for group, _ in next(iter(table.values()))})
    layout = _layout(groups, order)
    fig, axes = _figure(len(layout), len(layout[0]))
    starts = np.array([w[0] for w in ladder]) / 1e3
    for ax, group in zip(axes.flat, (g for row in layout for g in row), strict=True):
        for k, (system, (label, color)) in enumerate(systems.items()):
            cells = [table[w][group, system] for w in ladder]
            if cells[0].get("absent"):
                continue
            x = starts * (1 + .06 * (k - 1.5))
            _window_points(ax, x, cells, label, color)
        ax.set(xscale="log", title=group_name(group))
        if chosen is not None:
            ax.axvline(chosen[0] / 1e3, color=".3", lw=.8, ls="--")
    _finish(fig, axes, f"Fit window start t (ns); window [t, {WINDOW_RATIO:g}t]", "D (nm²/ns)",
            f"{run}: mean ± SE of replica D (filled: window meets every criterion); dots: replicas", path)


def _window_points(ax, x, cells, label, color):
    mean = np.array([c["mean"] for c in cells])
    se = np.array([c["se"] for c in cells])
    passes = np.array([c["passes"] for c in cells])
    ax.errorbar(x, mean, se, color=color, lw=1, fmt="none")
    ax.plot(x, mean, color=color, lw=1, label=label)
    ax.scatter(x[passes], mean[passes], color=color, s=18, zorder=3)
    ax.scatter(x[~passes], mean[~passes], facecolor="white", edgecolor=color, s=18, zorder=3)
    for xi, cell in zip(x, cells, strict=True):
        ax.scatter([xi] * len(cell["replicas"]), list(cell["replicas"].values()), color=color, s=4, alpha=.5)


def draw_estimates(path, run, cells, systems, order, window, qualified):
    """Replica D and mean ± SE per group: one row per group, systems offset."""
    groups = [g for row in _layout(sorted({group for group, _ in cells}), order) for g in row]
    fig = Figure(figsize=(6.4, .32 * len(groups) * len(systems) / 2 + 1.6), layout="constrained")
    FigureCanvasAgg(fig)
    ax = fig.subplots()
    for k, (system, (label, color)) in enumerate(systems.items()):
        for row, group in enumerate(groups):
            cell = cells[group, system]
            if cell.get("absent"):
                continue
            y = row + (k - 1.5) * .18
            ax.errorbar(cell["mean"], y, xerr=cell["se"], color=color, fmt="o", ms=4, label=label)
            ax.scatter(list(cell["replicas"].values()), [y] * cell["n"], color=color, s=8, alpha=.5)
    ax.set(yticks=range(len(groups)), yticklabels=[group_name(g) for g in groups], xlabel="D (nm²/ns)")
    ax.invert_yaxis()
    handles, labels = ax.get_legend_handles_labels()
    unique = dict(zip(labels, handles, strict=True))
    fig.legend(unique.values(), unique.keys(), fontsize=7, loc="outside lower center", ncols=2, frameon=False)
    state = "qualified" if qualified else "NOT QUALIFIED — provisional, do not report"
    fig.suptitle(f"{run}: D = slope/4 over [{window[0] / 1e3:g}, {window[1] / 1e3:g}] ns ({state})\n"
                 "points: replicas; bars: mean ± SE over independent replicas", fontsize=9)
    fig.savefig(path, dpi=160)


def draw_effects(path, run, table, systems, window, qualified):
    """Factorial effects of D per group (mean difference, Welch 95 % interval over replicas)."""
    groups = [g for g, e in table.items() if e]
    if not groups:
        return
    names = list(table[groups[0]])
    fig = Figure(figsize=(3.4 * len(names) + 1.6, .3 * len(groups) + 2.2), layout="constrained")
    FigureCanvasAgg(fig)
    axes = fig.subplots(1, len(names), sharex=True, sharey=True, squeeze=False)[0]
    for ax, name in zip(axes, names, strict=True):
        for row, group in enumerate(groups):
            effect = table[group][name]
            low, high = effect["ci95"]
            ax.plot([low, high], [row, row], color="#3b3b3b", lw=1)
            ax.scatter(effect["value"], row, color="#3b3b3b", zorder=3)
        ax.axvline(0, color=".5", lw=.8, ls="--")
        ax.set_title(_effect_title(table[groups[0]][name]["weights"], systems), fontsize=7)
        ax.set_xlabel("ΔD (nm²/ns)")
    axes[0].set(yticks=range(len(groups)), yticklabels=[group_name(g) for g in groups])
    axes[0].invert_yaxis()
    state = "qualified" if qualified else "NOT QUALIFIED — provisional"
    fig.suptitle(f"{run}: differences of replica-mean D over [{window[0] / 1e3:g}, {window[1] / 1e3:g}] ns ({state})\n"
                 "Welch 95 % intervals over independent replicas (n = 3 per system), not adjusted for the "
                 "number of comparisons: descriptive, not tests", fontsize=9)
    fig.savefig(path, dpi=160)


def _effect_title(weights, systems):
    """Effect panels name their systems by label: "A minus B", or the interaction of four."""
    signs = {1: [], -1: []}
    for system, weight in weights.items():
        signs[weight].append(systems[system][0])
    if len(weights) == 2:
        return f"{signs[1][0]}\nminus {signs[-1][0]}"
    (a, d), (b, c) = signs[1], signs[-1]
    return f"Interaction:\n({a} − {b})\nminus ({c} − {d})"


def _finish(fig, axes, xlabel, ylabel, title, path):
    for ax in axes[-1]:
        ax.set_xlabel(xlabel)
    for ax in axes[:, 0]:
        ax.set_ylabel(ylabel)
    handles, labels = axes.flat[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="outside right center", fontsize=8, frameon=False)
    fig.suptitle(title, fontsize=9)
    fig.savefig(path, dpi=160)


def run_options(config):
    """{run: (grouping, reference_frame)} of the configured multi-origin MSD runs."""
    family = config["analyses"]["displacement"]
    defaults = family.get("defaults") or {}
    return {run: ((defaults | options).get("grouping", "leaflet"),
                  (defaults | options).get("reference_frame", "laboratory"))
            for run, options in family.get(ESTIMATOR, {}).items()}


def frame_pairs(options):
    """{grouping: (laboratory run, membrane run)} for groupings configured in both frames."""
    pairs = {}
    for run, (grouping, frame) in options.items():
        pairs.setdefault(grouping, {})[frame] = run
    return {grouping: (frames["laboratory"], frames["membrane"]) for grouping, frames in pairs.items()
            if {"laboratory", "membrane"} <= frames.keys()}


def draw_frames(path, grouping, lab, membrane, systems, order):
    """Replica-mean MSD in the laboratory (dashed) and membrane (solid) frames: collective drift is their gap."""
    groups = sorted({group for group, _ in membrane})
    layout = _layout(groups, order)
    fig, axes = _figure(len(layout), len(layout[0]))
    for ax, group in zip(axes.flat, (g for row in layout for g in row), strict=True):
        for system, (label, color) in systems.items():
            pairs = [(curves[group, system][MEAN], style) for curves, style in ((lab, "--"), (membrane, "-"))
                     if (group, system) in curves]
            _frame_lines(ax, pairs, label, color)
        ax.set(xscale="log", yscale="log", title=group_name(group))
        _shade(ax, None, origin_limit(membrane))
    _finish(fig, axes, "Lag (ns)", "Lateral MSD (Å²)",
            f"{grouping}: laboratory frame (dashed) and membrane frame (solid), replica means; "
            f"hatched: under {ORIGINS:.0%} of time origins", path)


def _frame_lines(ax, curves, label, color):
    """Laboratory (dashed) and membrane (solid) mean curves of one system and group."""
    for (lag, msd, _), style in curves:
        keep = lag > 0
        ax.plot(lag[keep] / 1e3, msd[keep], color=color, ls=style, lw=1.6, label=label if style == "-" else None)


def frame_ratios(per_run, options):
    """Laboratory / membrane D at each run's window, for runs of one grouping in both frames."""
    out = {}
    for grouping, (lab_run, membrane_run) in frame_pairs(options).items():
        if lab_run not in per_run or membrane_run not in per_run:
            continue
        lab, membrane = per_run[lab_run]["cells"], per_run[membrane_run]["cells"]
        out[grouping] = {f"{group_name(g)} · {s}": lab[g, s]["mean"] / membrane[g, s]["mean"]
                         for g, s in membrane if not membrane[g, s].get("absent") and membrane[g, s]["mean"] > 0}
    return out


def analyse(statistics, config_path, output, factorial, window=None):
    config = load_config(config_path, check_paths=False)
    if unknown := sorted(set(factorial or ()) - set(config["systems"])):
        raise ValueError(f"--factorial names systems absent from {config_path}: {', '.join(unknown)}")
    systems = {name: (spec.get("label", name), spec.get("color", f"C{i}"))
               for i, (name, spec) in enumerate(config["systems"].items())}
    order = list(config.get("populations") or {})
    options = run_options(config)
    curves = load_curves(statistics)
    output.mkdir(parents=True, exist_ok=True)
    per_run = {}
    for run in options:
        run_curves = {(group, system): value for (r, group, system), value in curves.items() if r == run}
        if not run_curves:
            continue
        ladder, table, chosen = qualify(run_curves)
        used = tuple(window) if window else chosen or max(table, key=lambda w: sum(
            c.get("absent") or c["passes"] for c in table[w].values()))
        cells = table[used] if used in table else {key: assess(c, used) for key, c in run_curves.items()}
        groups = sorted({group for group, _ in run_curves})
        effect = {group: effects({s: cells[group, s] for s in factorial}, factorial) for group in groups} \
            if factorial else {}
        per_run[run] = {"options": options[run], "curves": run_curves, "chosen": chosen, "used": used, "cells": cells,
                        "ladder": ladder, "table": table, "effects": effect}
        draw_msd(output / f"msd_{run}.png", run, run_curves, systems, order, chosen)
        draw_msd(output / f"msd_loglog_{run}.png", run, run_curves, systems, order, chosen, log=True)
        draw_alpha(output / f"alpha_{run}.png", run, run_curves, systems, order, chosen)
        draw_windows(output / f"fit_window_{run}.png", run, ladder, table, systems, order, chosen)
        draw_estimates(output / f"diffusion_{run}.png", run, cells, systems, order, used,
                       chosen is not None and not window)
        if factorial:
            draw_effects(output / f"effects_{run}.png", run, effect, systems, used, chosen is not None and not window)
    for grouping, (lab, membrane) in frame_pairs(options).items():
        if lab in per_run and membrane in per_run:
            draw_frames(output / f"frames_{grouping}.png", grouping, per_run[lab]["curves"],
                        per_run[membrane]["curves"], systems, order)
    report = summarize(per_run, frame_ratios(per_run, options))
    (output / "qualification.json").write_text(json.dumps(report, indent=1, default=_plain) + "\n")
    (output / "qualification.md").write_text(markdown(report))
    return report


def _plain(value):
    return float(value) if isinstance(value, np.floating) else str(value)


def summarize(per_run, ratios):
    report = {"criteria": {"window_ratio": WINDOW_RATIO, "min_alpha": MIN_ALPHA, "halves": HALVES,
                           "origins": ORIGINS}, "frame_ratios_lab_over_membrane": ratios, "runs": {}}
    for run, item in per_run.items():
        report["runs"][run] = {
            "grouping": item["options"][0], "reference_frame": item["options"][1],
            "qualified_window_ps": item["chosen"], "reported_window_ps": item["used"],
            "cells": {f"{group_name(g)} · {s}": cell for (g, s), cell in item["cells"].items()},
            "windows": [{"window_ps": w, "passing": sum(bool(c.get("absent") or c["passes"])
                                                         for c in item["table"][w].values()),
                         "cells": len(item["table"][w])} for w in item["ladder"]],
            "effects": {group_name(g): e for g, e in item["effects"].items()}}
    return report


def markdown(report):
    lines = ["# Diffusion qualification", "",
             "Criteria per group and system: mean local α ≥ {min_alpha}; D of the window's two log-halves within "
             "{halves:.0%}; every replica keeps ≥ {origins:.0%} of its origins at the window's end; "
             "windows [t, {window_ratio:g}t].".format(**report["criteria"]), ""]
    for run, item in report["runs"].items():
        window = item["qualified_window_ps"]
        lines += [f"## {run} ({item['grouping']}, {item['reference_frame']} frame)", "",
                  "Qualified window: " + (f"{window[0] / 1e3:g}–{window[1] / 1e3:g} ns" if window else
                                          "none — D must stay disabled"), "",
                  "| Group · system | D (nm²/ns) | SE | CV | α | halves | origins at end | replicas |",
                  "|---|---|---|---|---|---|---|---|"]
        for name, cell in item["cells"].items():
            if cell.get("absent"):
                lines.append(f"| {name} | absent | | | | | | |")
                continue
            lines.append(f"| {name} | {cell['mean']:.4g} | {cell['se']:.2g} | {cell['sd'] / cell['mean']:.2f} | "
                         f"{cell['alpha']:.2f} | {cell['halves']:.2f} | {cell['origin_fraction']:.2f} | "
                         + ", ".join(f"{v:.4g}" for v in cell["replicas"].values()) + " |")
        lines += [""] + _effect_lines(item["effects"])
    for grouping, ratios in report["frame_ratios_lab_over_membrane"].items():
        lines += [f"## Laboratory / membrane D ({grouping})", ""]
        lines += [f"- {name}: {ratio:.3f}" for name, ratio in ratios.items()] + [""]
    return "\n".join(lines) + "\n"


def _effect_lines(effects):
    rows = [(group, name, e) for group, table in effects.items() for name, e in table.items()]
    if not rows:
        return []
    lines = ["| Group | Difference | ΔD (nm²/ns) | SE | Welch df | 95 % interval |", "|---|---|---|---|---|---|"]
    lines += [f"| {g} | {n} | {e['value']:.3g} | {e['se']:.2g} | {e['df']:.1f} | "
              f"[{e['ci95'][0]:.3g}, {e['ci95'][1]:.3g}] |" for g, n, e in rows]
    return lines + [""]


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("config", type=Path)
    parser.add_argument("--statistics", type=Path, required=True, help="saved statistics generation directory")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--factorial", nargs=4, metavar=("A", "B", "C", "D"),
                        help="systems of the effects A − B, C − D, A − C, B − D and (A − B) − (C − D)")
    parser.add_argument("--window-ns", nargs=2, type=float, metavar=("START", "STOP"),
                        help="draw D at this window instead of the qualified one (labelled not qualified)")
    args = parser.parse_args()
    window = tuple(1e3 * t for t in args.window_ns) if args.window_ns else None
    report = analyse(args.statistics, args.config, args.output, args.factorial, window)
    for run, item in report["runs"].items():
        chosen = item["qualified_window_ps"]
        print(f"{run}: " + (f"qualified window {chosen[0] / 1e3:g}–{chosen[1] / 1e3:g} ns" if chosen
                            else "no qualified window"))


if __name__ == "__main__":
    main()
