"""Paginated analysis overviews from saved series and saved contrast intervals.

Drawing never estimates uncertainty. Frame distributions stay replica-specific;
contrast intervals are copied verbatim from the statistics producer.
"""
from __future__ import annotations

from pathlib import Path
from typing import NamedTuple

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from ..config import figure_enabled, merge, replicate_label, system_label
from ..config.defaults import DEFAULTS
from ..registry import scalar_contracts, statistical_variable_owner
from .figure_inventory import current_statistics
from .plot_ids import figure_dpi, figure_path, save_figure


class EffectFacet(NamedTuple):
    """Scientific compatibility of rows sharing a signed raw-unit axis."""
    analysis: str
    unit: str
    first: str
    second: str
    level: float | None
    method: str
    estimand: str
    normalization: str | None
    cutoff: float | None
    isolation: str


def _save_page(cfg, root, identifier, fig, page):
    path = figure_path(cfg, Path(root) / 'project_summary/figures/overview.png', identifier=identifier)
    path = path.with_stem(path.stem + f'@page_{page:03d}')
    fig.tight_layout(rect=(0, .04, 1, .94))
    save_figure(fig, cfg, path, dpi=figure_dpi(cfg, identifier, cfg.get('plots', {}).get('dpi', 180)),
                bbox_inches='tight')
    plt.close(fig)


def draw_replica_distributions(ax, series, *, unit):
    """One violin per independently preserved replica; diamonds are means."""
    labels = []
    for position, (label, values) in enumerate(series, 1):
        values = np.asarray(values, dtype=float)
        values = values[np.isfinite(values)]
        labels.append(label + f' (n={len(values)})')
        if not len(values):
            ax.text(position, .5, 'Missing', rotation=90, ha='center',
                    transform=ax.get_xaxis_transform(), color='.4')
        else:
            if len(values) > 1 and np.ptp(values) > 0:
                ax.violinplot([values], positions=[position], showextrema=False)
            ax.scatter([position], [values.mean()], marker='D', color='black', s=18)
    ax.set_xticks(range(1, len(labels) + 1), labels, rotation=35, ha='right', fontsize=8)
    ax.set_ylabel(unit)


def draw_effect_intervals(ax, rows, *, unit):
    """Draw full-precision saved intervals; CI exclusion is independent of FDR."""
    labels, extent = [], 0.
    for position, row in enumerate(rows):
        labels.append(row['label'])
        value, low, high = (row[key] for key in ('effect', 'low', 'high'))
        valid = np.isfinite([low, high]).all() and low <= high
        excludes = valid and (low > 0 or high < 0)
        color = '#9c3d10' if excludes else '#245a81'
        if valid:
            ax.plot([low, high], [position, position], color=color, linewidth=1.8,
                    marker='|', markersize=8, markeredgewidth=1.3)
            extent = max(extent, abs(low), abs(high))
        if np.isfinite(value):
            ax.scatter(value, position, color=color, marker='D' if excludes else 'o', s=30, zorder=3)
            extent = max(extent, abs(value))
        if not valid:
            ax.text(1.02, position, 'CI unavailable', transform=ax.get_yaxis_transform(),
                    ha='left', va='center', fontsize=8, color='.4')
    ax.axvline(0, color='.5', linewidth=.9, linestyle='--')
    ax.set_yticks(range(len(labels)), labels, fontsize=9)
    ax.invert_yaxis()
    extent = extent * 1.12 if extent else 1.
    ax.set_xlim(-extent, extent)
    ax.set_xlabel('System 2 − system 1 (' + unit + ')')
    ax.spines[['top', 'right', 'left']].set_visible(False)
    ax.grid(axis='x', alpha=.15)


def _distributions(cfg, root, system_repouts):
    values = {}
    requested = [item for item in scalar_contracts(cfg, include_figures=False)
                 if figure_enabled(cfg, f"overview:{item['analysis']}:distributions")]
    for system, reps in system_repouts.items():
        for rep in reps:
            tables = {}
            for item in requested:
                path = Path(rep) / item['path_within_replica']
                if not path.is_file():
                    continue
                if path not in tables:
                    tables[path] = pd.read_parquet(path)
                data = tables[path]
                group, metric = item.get('group'), item['metric']
                if group is not None:
                    if 'group' not in data:
                        continue
                    data = data.loc[data.group == group]
                if metric not in data:
                    continue
                values.setdefault((item['analysis'], item['units'][metric], metric, str(group or 'global')), {})[
                    (system, Path(rep).name)] = pd.to_numeric(data[metric], errors='coerce').to_numpy(float)
    # Saved dynamic variables use the same ownership resolver as table reports.
    # Only requested extension sources are opened; raw identities remain exact.
    from ..statistics.time_series import collect_time_series
    from ..contracts.outputs import FUSED_OUTPUTS
    from ..registry import STRUCTURAL_SCALAR_METRICS
    registered_identities = {(item.get("group"), item["metric"]) for item in requested}
    for system, reps in system_repouts.items():
        for rep in reps:
            sources = {'summary'}
            for source in ('solvation', 'hydration', 'lipid_contacts'):
                if figure_enabled(cfg, f'overview:{source}:distributions'):
                    sources.add(source)
            if 'solvation' in sources:
                sources.add('solvation_bridges')
            series = collect_time_series(rep, sources=sources)
            from ..contracts.outputs import MECHANISM_ANALYSES
            for owner in ('sdc4_mechanisms', 'local_environment', *MECHANISM_ANALYSES):
                if not figure_enabled(cfg, f'overview:{owner}:distributions'):
                    continue
                path = Path(rep) / FUSED_OUTPUTS[owner]
                if path.is_file():
                    data = pd.read_parquet(path)
                    for metric in data.columns:
                        if metric != 'time_ps' and pd.api.types.is_numeric_dtype(data[metric]):
                            series[(None, metric)] = pd.DataFrame({'value': data[metric]})
            for (group, metric), data in series.items():
                if metric in STRUCTURAL_SCALAR_METRICS.values() and (group, metric) not in registered_identities:
                    continue
                owner, unit = statistical_variable_owner(cfg, 'time_series', {'metric': metric, 'group': group})
                if owner == 'unmapped' or not figure_enabled(cfg, f'overview:{owner}:distributions'):
                    continue
                if 'see metric' in unit or 'producer-defined' in unit:
                    from .labels import _metric_meta
                    _, label_unit = _metric_meta(metric)
                    unit = label_unit if label_unit and label_unit != metric else 'source units unspecified'
                values.setdefault((owner, unit, metric, str(group or 'global')), {})[(system, Path(rep).name)] = data.value.to_numpy(float)
    by_owner = {}
    for (owner, unit, metric, group), replicas in sorted(values.items()):
        series = [(f'{system_label(cfg, system)}/{replicate_label(cfg, system, Path(rep).name)}', replicas.get((system, Path(rep).name), []))
                  for system, reps in system_repouts.items() for rep in reps]
        by_owner.setdefault(owner, []).append((unit, metric, group, series))
    for owner, panels in by_owner.items():
        bounds = {}
        for unit, metric, group, series in panels:
            finite = np.concatenate([np.asarray(values, float)[np.isfinite(values)] for _, values in series])
            if len(finite):
                low, high = float(finite.min()), float(finite.max())
                previous = bounds.get((unit, metric), (low, high))
                bounds[(unit, metric)] = (min(low, previous[0]), max(high, previous[1]))
        # Four metric/group facets per page; no mixing of raw scales or units.
        for offset in range(0, len(panels), 4):
            chunk = panels[offset:offset+4]
            fig, axes = plt.subplots(len(chunk), 1, figsize=(max(9, .8 * max(len(p[3]) for p in chunk)), 4.4 * len(chunk)), squeeze=False)
            for ax, (unit, metric, group, series) in zip(axes.flat, chunk):
                draw_replica_distributions(ax, series, unit=unit)
                ax.set_title(f'{metric} · {group}', fontsize=11)
                if (unit, metric) in bounds:
                    low, high = bounds[(unit, metric)]
                    padding = .05 * (high-low) if high > low else max(.05, abs(low)*.05)
                    ax.set_ylim(low-padding, high+padding)
            fig.suptitle(owner.replace('_', ' ') + ' · replica distributions')
            fig.text(.5, .01, 'Each violin weights saved finite frames equally within one replica; diamonds = replica means. No inferential CI.', ha='center', fontsize=8)
            _save_page(cfg, root, f'overview:{owner}:distributions', fig, offset//4+1)


def collect_scalar_contrasts(cfg, root):
    """Normalize only saved products; return full identities and explicit coverage."""
    from ..config import statistics_family_config
    from ..contracts.statistics import SCALAR_CONTRAST_EXCLUSIONS
    from ..registry import scalar_contrast_sources
    from ..statistics.coverage import SOURCES, scalar_contrast_exclusion
    from .figure_inventory import statistics_status
    keys_by_family = {item[0]: item[4] for item in SOURCES}
    rows, audit = [], [dict(family=family, status='excluded_native_product', reason=reason)
                       for family, reason in SCALAR_CONTRAST_EXCLUSIONS.items()]
    selected = cfg.get('plots', {}).get('include')
    for source in scalar_contrast_sources(cfg):
        family, path = source['family'], Path(root) / source['path']
        if selected is not None and not any(
                identifier.startswith('overview:') and identifier.endswith(':effects') and
                source in scalar_contrast_sources(cfg, identifier.split(':')[1]) for identifier in selected):
            continue
        base = dict(family=family, source_table=source['path'])
        config = statistics_family_config(cfg, family)
        source_exclusion = scalar_contrast_exclusion(cfg, family)
        if source_exclusion:
            audit.append(dict(base, status=source_exclusion))
            continue
        if config is None or not current_statistics(cfg, root, family):
            audit.append(dict(base, status='unavailable_statistics', reason=statistics_status(cfg, root, family)))
            continue
        if not path.is_file():
            audit.append(dict(base, status='missing_product'))
            continue
        data = pd.read_parquet(path)
        if data.empty:
            audit.append(dict(base, status='empty_product'))
            continue
        keys = keys_by_family[family]
        # Legacy global time-series tables may omit the nullable group column.
        if family == 'time_series' and 'group' not in data:
            data = data.assign(group=None)
        prefix = 'mean_' if family == 'time_series' else ''
        columns = [prefix + 'difference_system2_minus_system1', prefix + 'difference_ci_low', prefix + 'difference_ci_high']
        required = {*keys, 'system_1', 'system_2', *columns}
        if not required <= set(data):
            raise ValueError(f'Malformed scalar contrasts {path}: missing {sorted(required - set(data))}')
        if data.duplicated([*keys, 'system_1', 'system_2']).any():
            raise ValueError(f'Duplicate exact scalar contrast identity in {path}')
        for raw in data.to_dict('records'):
            raw = {key: None if pd.isna(value) else value for key, value in raw.items()}
            identity = {key: raw[key] for key in keys}
            if any(raw[key] is None for key in (*[k for k in keys if k != 'group'], 'system_1', 'system_2')):
                raise ValueError(f'Missing exact scalar contrast identity in {path}: {identity}')
            owner, unit = statistical_variable_owner(cfg, family, raw)
            record = dict(base, identity=identity, analysis=owner, units=unit,
                          system_1=raw['system_1'], system_2=raw['system_2'],
                          estimand=source['estimand'], saved=raw)
            reason = scalar_contrast_exclusion(config, family, raw, owner)
            if reason is None and not figure_enabled(cfg, f'overview:{owner}:effects'):
                reason = 'unselected_analysis'
            effect, low, high = [float(raw[c]) if raw[c] is not None else np.nan for c in columns]
            status = raw.get('ci_status')
            if status not in {None, 'valid', 'includes_zero', 'above_zero', 'below_zero'} or raw.get('bootstrap_draws') == 0:
                low = high = np.nan
            if reason:
                audit.append(dict(record, status=reason))
                continue
            metric_facet = ''
            if unit == 'unspecified' or 'see metric' in unit or 'producer-defined' in unit:
                metric_facet = str(raw.get('metric', identity))
                from .labels import _metric_meta
                _, display = _metric_meta(metric_facet)
                unit = display if display and display != metric_facet else 'source units unspecified'
            method = raw.get('ci_method') or 'method not saved'
            level = raw.get('ci_level')
            if level is not None and not 0 < float(level) < 1:
                raise ValueError(f'Invalid saved confidence level in {path}: {level}')
            available = np.isfinite([low, high]).all() and low <= high
            estimand = source['estimand'] + (f": {raw['metric']}" if family == 'interactions' else '')
            record.update(estimand=estimand, units=unit, effect=effect, low=low, high=high,
                          ci_level=level, ci_method=method,
                          status='eligible' if available else status or 'unavailable_ci',
                          facet=EffectFacet(owner, unit, raw['system_1'], raw['system_2'],
                                 level, method, estimand, raw.get('normalization'),
                                 raw.get('shell_cutoff_A'), metric_facet),
                          label=' · '.join(str(value) if value is not None else 'global' for value in identity.values()))
            rows.append(record)
            audit.append(record)
    return rows, audit


def _has_effect(rows):
    return any(np.isfinite(row['effect']) or (np.isfinite([row['low'], row['high']]).all() and
               row['low'] <= row['high']) for row in rows)


def _effects(cfg, root):
    from ..core.persistence import atomic_json
    rows, audit = collect_scalar_contrasts(cfg, root)
    # Keep the audit independent of table selection and within atomic figure publication.
    def clean(value):
        if isinstance(value, dict):
            return {k: clean(v) for k, v in value.items()}
        if isinstance(value, (list, tuple)):
            return [clean(v) for v in value]
        if isinstance(value, float) and not np.isfinite(value):
            return None
        return value
    import json
    coverage_path = Path(root) / 'project_summary/figures/figure_coverage.json'
    coverage = json.loads(coverage_path.read_text()) if coverage_path.is_file() else {}
    coverage['scalar_contrasts'] = clean(audit)
    atomic_json(coverage_path, coverage)
    facets = {}
    for row in rows:
        facets.setdefault(row['facet'], []).append(row)
    pages = {}
    import textwrap
    from .labels import _metric_meta
    for facet, rows in sorted(facets.items(), key=lambda item: repr(item[0])):
        owner, unit, first, second, level, method, estimand, normalization, cutoff, _ = facet
        if not _has_effect(rows):
            continue
        rows.sort(key=lambda row: row['label'])
        for offset in range(0, len(rows), 24):
            chunk = [dict(row) for row in rows[offset:offset+24]]
            if not _has_effect(chunk):
                continue
            for row in chunk:
                if row['family'] == 'time_series':
                    metric = row['identity']['metric']
                    label, _ = _metric_meta(metric)
                    group = row['identity'].get('group')
                    group_label = cfg.get('selections', {}).get('groups', {}).get(group, {}).get('label', group or 'global')
                    row['label'] = label + ' · ' + group_label
                else:
                    row['label'] = row['label'].replace('_', ' ')
                row['label'] = textwrap.fill(row['label'], 54, break_long_words=True)
            lines = sum(row['label'].count('\n') + 1 for row in chunk)
            fig, ax = plt.subplots(figsize=(12, max(3.2, 2.4 + .32 * lines)))
            draw_effect_intervals(ax, chunk, unit=unit)
            direction = f'{system_label(cfg, second)} − {system_label(cfg, first)}'
            ax.set_xlabel(f'{direction} ({unit})')
            level_label = f'{100*float(level):g}%' if level is not None else 'unspecified confidence level'
            qualifier = f' · {normalization}, cutoff {cutoff:g} Å' if normalization is not None else ''
            ax.set_title(textwrap.fill(f'{owner.replace("_", " ")} · {estimand}{qualifier}', 100) +
                         f'\n{direction} | saved {level_label} CI | {method}', fontsize=10, pad=16)
            ax.text(0, 1.01, f'← higher in {system_label(cfg, first)}', transform=ax.transAxes, fontsize=8)
            ax.text(1, 1.01, f'higher in {system_label(cfg, second)} →', transform=ax.transAxes, ha='right', fontsize=8)
            fig.text(.5, .015, 'Circle: CI includes/touches zero or unavailable. Diamond: CI strictly excludes zero.\nCI exclusion is not an FDR decision; unavailable p/q are not nonsignificant.', ha='center', fontsize=8)
            pages[owner] = pages.get(owner, 0) + 1
            _save_page(cfg, root, f'overview:{owner}:effects', fig, pages[owner])


def plot_overviews(cfg, root, system_repouts):
    """Opt-in overview IDs; legacy omitted selectors do not gain new figures."""
    options = cfg.get('plots', {})
    if options.get('include') is None and options.get('presets') is None:
        return
    config = merge(DEFAULTS, cfg)
    selected = options.get('include')
    if selected is None or any(identifier.startswith('overview:') and identifier.endswith(':distributions') for identifier in selected):
        _distributions(config, root, system_repouts)
    if selected is None or any(identifier.startswith('overview:') and identifier.endswith(':effects') for identifier in selected):
        _effects(config, root)
