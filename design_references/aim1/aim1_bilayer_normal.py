#!/usr/bin/env python3
"""Plot saved MDscope bilayer-normal contrast CIs; no statistical recomputation.

Usage: python aim1_bilayer_normal.py project_summary.zip --out figures
Requires pandas, numpy, matplotlib, pyarrow. A summary directory also works.
"""
import argparse
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator

WITH = 'synd4_glycolipids'
WITHOUT = 'synd4_no_glycolipids'
COLORS = ('#006971', '#aa4b26')
NEUTRAL = '#9eafb6'
TABLE = 'statistics/time_series/system_comparisons.parquet'
DELTA = 'mean_difference_system2_minus_system1'
LOW = 'mean_difference_ci_low'
HIGH = 'mean_difference_ci_high'
PREFIX = 'bilayer_normal_'


def read_table(source):
    if source.is_dir():
        path = source / TABLE
        if not path.is_file():
            path = source / 'time_series/system_comparisons.parquet'
        return pd.read_parquet(path)
    with ZipFile(source) as archive:
        matches = [n for n in archive.namelist() if n == TABLE or n.endswith('/' + TABLE)]
        if len(matches) != 1:
            raise ValueError(f'Expected one {TABLE}, found {len(matches)}')
        with archive.open(matches[0]) as stream:
            return pd.read_parquet(stream)


def select_rows(frame):
    required = {'metric', 'group', 'system_1', 'system_2', DELTA, LOW, HIGH}
    if missing := required - set(frame.columns):
        raise ValueError(f'Missing saved columns: {sorted(missing)}')
    forward = frame.system_1.eq(WITH) & frame.system_2.eq(WITHOUT)
    reverse = frame.system_1.eq(WITHOUT) & frame.system_2.eq(WITH)
    q = frame.loc[(forward | reverse) & frame.group.isna() &
                  frame.metric.str.startswith(PREFIX, na=False) &
                  frame.metric.str.endswith('_deg', na=False)].copy()
    if q.empty:
        raise ValueError('No bilayer-normal angular contrasts for the requested systems')
    rev = q.system_1.eq(WITHOUT)
    q.loc[rev, [DELTA, LOW, HIGH]] = -q.loc[rev, [DELTA, HIGH, LOW]].to_numpy(float)
    q[['system_1', 'system_2']] = [WITH, WITHOUT]
    if q.metric.duplicated().any():
        raise ValueError('Duplicate contrast identities; inspect saved table before plotting')
    valid = np.isfinite(q[[DELTA, LOW, HIGH]].to_numpy(float)).all(axis=1)
    for metric in q.loc[~valid, 'metric']:
        print(f'Skipping unavailable CI: {metric}')
    q = q.loc[valid].copy()
    if q.empty or (q[LOW] > q[HIGH]).any():
        raise ValueError('No valid intervals or invalid CI bounds')
    for col in ('ci_level', 'ci_method'):
        if col in q and q[col].nunique(dropna=False) > 1:
            raise ValueError(f'Mixed {col}; cannot combine in one figure')
    level = q.ci_level.iloc[0] if 'ci_level' in q else np.nan
    if pd.notna(level) and not 0 < float(level) < 1:
        raise ValueError(f'Invalid confidence level: {level}')
    return q, f'{100*float(level):g}% CI' if pd.notna(level) else 'CI (level unspecified)'


def plot_panel(ax, rows, heading):
    ax.set_title(heading, loc='left', fontweight='bold', fontsize=9.5)
    ax.axvline(0, color='#7d939e', lw=.8, ls='--', zorder=1)
    for y, (label, row) in enumerate(rows):
        lo, hi, value = row[LOW], row[HIGH], row[DELTA]
        color = COLORS[0] if hi < 0 else COLORS[1] if lo > 0 else NEUTRAL
        ax.hlines(y, lo, hi, color=color, lw=1.6, zorder=2)
        ax.vlines([lo, hi], y-.09, y+.09, color=color, lw=1)
        ax.scatter(value, y, color=color, s=27, zorder=3)
    ax.set_yticks(range(len(rows)), [label for label, _ in rows])
    ax.set_ylim(len(rows)-.5, -.5)
    ax.set_xlabel('Δ local normal angle (°)')
    ax.xaxis.set_major_locator(MaxNLocator(5))
    ax.grid(axis='x', alpha=.22)
    ax.spines['left'].set_visible(False)
    ax.tick_params(axis='y', length=0)


def figures(source, out):
    q, ci = select_rows(read_table(source))
    plt.rcParams.update({'font.size': 9, 'axes.spines.top': False,
        'axes.spines.right': False, 'axes.labelcolor': '#273d49',
        'text.color': '#142c39', 'xtick.color': '#273d49',
        'ytick.color': '#273d49', 'font.family': 'DejaVu Sans', 'savefig.dpi': 260})
    indexed = q.set_index('metric', drop=False)
    overall = []
    for stat, name in [('mean', 'Mean'), ('sd', 'Angle SD')]:
        for leaf in ('upper', 'lower'):
            key = f'{PREFIX}{leaf}_{stat}_deg'
            if key in indexed.index:
                overall.append((f'{leaf.title()} · {name}', indexed.loc[key]))
            else:
                print(f'Unavailable: {key}')
    species = []
    for _, row in q.sort_values('metric').iterrows():
        metric = row.metric
        if metric in {r.metric for _, r in overall}:
            continue
        for leaf in ('upper', 'lower'):
            suffix = f'_{leaf}_mean_deg'
            if metric.endswith(suffix):
                lipid = metric[len(PREFIX):-len(suffix)]
                if lipid:
                    species.append((f'{lipid} · {leaf}', row))
                break
    if not overall:
        raise ValueError('No overall leaflet intervals available')
    n = 2 if species else 1
    fig, axs = plt.subplots(1, n, figsize=(7.5 if species else 4.5,
        max(3.1, .31 * max(len(overall), len(species)) + 1.25)),
        layout='constrained', squeeze=False)
    plot_panel(axs[0, 0], overall, 'A  Overall leaflet geometry')
    if species:
        plot_panel(axs[0, 1], species, 'B  Lipid-specific local geometry')
    else:
        print('No comparable lipid-specific contrasts; omitting panel B')
    fig.suptitle(f'Without − With glycolipids · {ci}', fontsize=9)
    out.mkdir(parents=True, exist_ok=True)
    for suffix in ('png', 'pdf'):
        fig.savefig(out / f'bilayer_normal_ci.{suffix}', bbox_inches='tight',
                    facecolor='white', pad_inches=.08)
    plt.close(fig)
    plotted = pd.DataFrame([r for _, r in overall + species])
    plotted.to_csv(out / 'bilayer_normal_ci_values.csv', index=False)
    print(f'Wrote {len(plotted)} saved contrasts to {out}')


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('source', type=Path)
    p.add_argument('--out', type=Path, default=Path('aim1_figures'))
    args = p.parse_args()
    figures(args.source, args.out)
