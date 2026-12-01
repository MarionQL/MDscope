"""Deterministic normalization and qualification of saved statistical estimates.

No trajectories, inference, rendering, or language-model calls belong here.
Every row retains its exact saved estimator and scientific identity.
"""
from __future__ import annotations

from fnmatch import fnmatchcase
from hashlib import sha256
import json
from pathlib import Path
import shutil
import tempfile

import numpy as np
import pandas as pd

from ..contracts.evidence import CATEGORIES, synthesis_settings, interval_result
from ..contracts.statistics import CONTRAST_SOURCES, verified_unit
from ..core.persistence import atomic_json, atomic_parquet, publish_directory
from ..core.provenance import file_digest as file_digest
from ..registry import statistical_variable_owner
from .permutation_resolution import permutation_floor

CONDITION_FILES = {
    'time_series': 'system_statistics', 'matched_time_series': 'system_statistics',
    'profiles': 'system_profiles', 'interactions': 'system_interaction_metrics',
    'lipid_contacts': 'system_statistics', 'diffusion': 'system_statistics',
    'coupling': 'system_statistics', 'solvation_rdfs': 'system_statistics',
}


def canonical(value):
    return json.dumps(value, sort_keys=True, separators=(',', ':'), allow_nan=False)


def scientific_family(analysis, metric, rules):
    matches = [(len(pattern.replace('*', '').replace('?', '')), family)
               for pattern, family in rules.items() if fnmatchcase(metric, pattern)]
    if matches:
        best = max(score for score, _ in matches)
        names = {name for score, name in matches if score == best}
        if len(names) != 1:
            raise ValueError(f'Ambiguous scientific family for {metric}')
        return names.pop()
    # Alternative estimators and correlated definitions contribute one family.
    for prefix, family in (('dssp_', 'secondary_structure'), ('sasa_', 'accessibility'),
                           ('residue_occlusion', 'environmental_occlusion'),
                           ('residue_water', 'hydration'), ('hydration_', 'hydration'),
                           ('interprotomer_', 'protein_interface'),
                           ('lipid_order', 'lipid_order'), ('rmsf', 'flexibility')):
        if metric.startswith(prefix):
            return family
    return analysis


def classify(row, settings):
    """Pointwise interval evidence and adjusted tests are independent facts."""
    if row['record_type'] != 'contrast':
        return 'descriptive', 'not_tested', False
    low, high, estimate = (row.get(k, np.nan) for k in ('ci_low', 'ci_high', 'estimate'))
    valid = (all(pd.notna(v) and np.isfinite(v) for v in (low, high, estimate))
             and low <= high and pd.notna(row.get('ci_level')) and 0 < row['ci_level'] < 1
             and row['support_status'] == 'complete'
             and not isinstance(row.get('ci_status'), str))
    pointwise = interval_result(low, high) if valid else 'missing_uncertainty'
    p, q = row.get('p_value'), row.get('q_value')
    adjusted = (row['support_status'] == 'complete' and pd.notna(p) and pd.notna(q)
                and 0 <= p <= 1 and 0 <= q <= settings['alpha']
                and row.get('multiple_testing') == 'fdr_bh')
    category = ('adjusted_finding' if adjusted else 'pointwise_excludes_reference'
                if pointwise == 'excludes_reference' else pointwise)
    return category, pointwise, bool(adjusted)


def _number(row, *names):
    for name in names:
        if name in row and pd.notna(row[name]):
            return float(row[name])
    return np.nan


def _identity(row, keys):
    return {key: ('' if key == 'group' and pd.isna(row.get(key)) else None if pd.isna(row.get(key)) else row[key].item()
                  if isinstance(row[key], np.generic) else row[key]) for key in keys}


def normalize_products(statistics_dir, cfg=None):
    """Return all replica, absolute-condition and contrast estimates, unfiltered."""
    dest = Path(statistics_dir)
    from .manifest import read_statistics_manifest
    facts = read_statistics_manifest(dest / 'manifest.json')
    if not facts.complete:
        raise ValueError('Evidence synthesis requires completed published statistics')
    manifest = facts.payload
    supplied = cfg or {}
    cfg = {'statistics': manifest.get('methods', {}), 'analyses': manifest.get('input_analyses', {}),
           'selections':manifest.get('input_selections',{})}
    settings = synthesis_settings({'statistics': {**cfg['statistics'],
        **({'synthesis': supplied['statistics']['synthesis']} if 'synthesis' in supplied.get('statistics', {}) else {})}})
    expected = manifest.get('replica_population', {})
    if not expected:
        for relative in manifest.get('replicate_paths', []):
            parts = Path(relative).parts
            if len(parts) == 2 and '..' not in parts:
                expected.setdefault(parts[0], []).append(parts[1])
    rows, inventory, ownership = [], [], {}
    coverage_path = dest / 'coverage/contrast_coverage.parquet'
    coverage = (pd.read_parquet(coverage_path) if coverage_path.is_file()
                and any(v == 'enabled' for v in manifest.get('families', {}).values()) else pd.DataFrame())
    for family, folder, replica_file, contrast_file, keys, estimators in CONTRAST_SOURCES:
        if manifest.get('families', {}).get(family) != 'enabled':
            continue
        from ..config import statistics_family_config
        source_cfg = statistics_family_config(cfg, 'time_series' if family == 'matched_time_series' else family) or cfg
        methods = source_cfg.get('statistics', {})
        paths = [('replica', replica_file), ('condition', CONDITION_FILES[family]), ('contrast', contrast_file)]
        tables = {}
        for kind, stem in paths:
            path = dest / folder / f'{stem}.parquet'
            if path.is_file():
                before = file_digest(path)
                tables[kind] = pd.read_parquet(path)
                if file_digest(path) != before:
                    raise RuntimeError(f'Statistics source changed during synthesis: {path}')
                inventory.append({'family': family, 'record_type': kind, 'path': path.relative_to(dest).as_posix(),
                                  'sha256': before, 'rows': len(tables[kind])})
        # Coverage owns absent-species/no-comparison rows. Preserve these as
        # explicit missing estimates rather than dropping them from synthesis.
        if not coverage.empty:
            missing = coverage.loc[coverage.family.eq(family) & coverage.observable.notna()]
            extra = []
            present = tables.get('contrast', pd.DataFrame())
            for (observable, left, right), group in missing.groupby(['observable', 'system_1', 'system_2']):
                identity = json.loads(observable)
                exists = (not present.empty and present.system_1.eq(left).mul(present.system_2.eq(right)).any()
                          and any(canonical(_identity(item, keys)) == canonical(identity)
                                  for item in present.loc[present.system_1.eq(left) & present.system_2.eq(right)].to_dict('records')))
                if exists:
                    continue
                extra.append({**identity, 'system_1': left, 'system_2': right,
                              'ci_status': str(group.iloc[0].status), '_coverage_only': True})
            if extra:
                tables['contrast'] = pd.concat([present, pd.DataFrame(extra)], ignore_index=True)
        support = {}
        replicas = tables.get('replica', pd.DataFrame())
        for item in replicas.to_dict('records'):
            identity = canonical(_identity(item, keys))
            for estimator in estimators:
                value = (_number(item, estimator) if estimator != 'saved'
                         else _number(item, 'value', 'mean', 'pearson_block_r'))
                if np.isfinite(value):
                    support.setdefault((str(item['system']), identity, estimator), set()).add(str(item['replicate']))
        for kind, table in tables.items():
            for item in table.to_dict('records'):
                identity = _identity(item, keys)
                observable = canonical(identity)
                owner_family = 'time_series' if family == 'matched_time_series' else family
                owner_identity = {k:identity.get(k) for k in ('metric','profile','group','interaction_type')}
                owner_key = (owner_family, canonical(owner_identity))
                if owner_key not in ownership:
                    ownership[owner_key] = statistical_variable_owner(cfg, owner_family, identity)
                analysis, units = ownership[owner_key]
                if family == 'lipid_contacts':
                    analysis = 'lipid_contacts'
                    units = {'enrichment':'ratio','neighbors_per_molecule':'neighbors/molecule',
                             'pair_count_undirected':'molecular pairs'}.get(identity['metric'],'unspecified')
                metric = str(identity.get('profile', identity.get('metric', identity.get('mechanism', 'shell_rdf'))))
                for estimator in estimators:
                    prefix = '' if estimator == 'saved' else estimator + '_'
                    value = (_number(item, prefix + 'difference_system2_minus_system1') if kind == 'contrast'
                             else _number(item, estimator) if estimator != 'saved'
                             else _number(item, 'value', 'mean', 'pearson_block_r'))
                    low_names = ([prefix + 'difference_ci_low'] if kind == 'contrast' else
                                 [prefix + 'ci_low'] if estimator != 'saved' else ['mean_ci_low', 'ci_low'])
                    high_names = [name.replace('_low', '_high') for name in low_names]
                    systems = [item.get('system_1'), item.get('system_2')] if kind == 'contrast' else [item.get('system')]
                    labels = [support.get((str(system), observable, estimator), set()) for system in systems]
                    counts = list(map(len, labels))
                    complete = all(set(expected.get(str(system), [])) == found and bool(found)
                                   for system, found in zip(systems, labels))
                    status = ('unknown_replica_population' if not expected else 'incomplete_replica_coverage'
                              if not complete else 'insufficient_replicates' if min(counts, default=0) < settings['min_replicas'] else 'complete')
                    record = dict(family=family, analysis=analysis, scientific_family=scientific_family(analysis, metric, settings['family_rules']),
                                  measurement_definition=canonical(manifest.get('measurement_definitions',{}).get(analysis,
                                    {'analysis':cfg.get('analyses',{}).get(analysis,{}),'selections':cfg.get('selections',{})})),
                                  metric=metric, observable=observable, estimator=estimator, record_type=kind,
                                  system=item.get('system'), replicate=item.get('replicate'),
                                  system_1=item.get('system_1'), system_2=item.get('system_2'), units=units, units_verified=verified_unit(units),
                                  estimate=value, ci_low=_number(item, *low_names), ci_high=_number(item, *high_names),
                                  ci_level=_number(item, 'ci_level'), ci_method=item.get('ci_method'),
                                  ci_status=item.get('ci_status'), reference_value=0. if kind == 'contrast' else np.nan,
                                  p_value=_number(item, prefix + 'p_value'), q_value=_number(item, prefix + 'q_value'),
                                  multiple_testing=methods.get('hypothesis_tests', {}).get('multiple_testing', 'fdr_bh') if methods.get('hypothesis_tests', {}).get('enabled', True) else 'none',
                                  support_status=status, n_replicates_min=min(counts, default=0),
                                  n_replicates_1=counts[0] if counts else 0,
                                  n_replicates_2=counts[1] if len(counts)>1 else None,
                                  expected_replicates_1=len(expected.get(str(systems[0]), [])),
                                  expected_replicates_2=len(expected.get(str(systems[-1]), [])) if len(systems)>1 else None,
                                  replica_labels=canonical([sorted(v) for v in labels]),
                                  source_table=('coverage/contrast_coverage.parquet' if item.get('_coverage_only') is True
                                                else f'{folder}/{dict(paths)[kind]}.parquet'))
                    design = manifest.get('methods', {}).get('hypothesis_tests', {}).get('design', 'independent')
                    if kind == 'contrast' and design == 'paired' and labels[0] != labels[1]:
                        record['support_status'] = 'unmatched_replica_population'
                    floor, resolution = permutation_floor(
                        counts[0] if counts else 0, counts[1] if len(counts)>1 else 0,
                        n_matched=len(labels[0] & labels[1]) if len(labels)>1 else 0,
                        tests=manifest.get('methods', {}).get('hypothesis_tests', {}))
                    record['min_attainable_p'] = floor if kind == 'contrast' else np.nan
                    record['p_resolution_kind'] = resolution if kind == 'contrast' else 'not_tested'
                    test_keys = ('profile',) if family == 'profiles' else (
                        ('interaction_type','metric') if family == 'interactions' else ('hypothesis_family',))
                    record['hypothesis_family'] = canonical({
                        'family':family,'estimator':estimator,'system_1':item.get('system_1'),
                        'system_2':item.get('system_2'), **{k:item.get(k) for k in test_keys}}) if kind == 'contrast' else None
                    record['saved_diagnostics'] = json.dumps(item, sort_keys=True, default=str)
                    identity_key = {k: record[k] for k in ('family', 'observable', 'estimator', 'record_type', 'system', 'replicate', 'system_1', 'system_2')}
                    record['evidence_id'] = sha256(canonical(identity_key).encode()).hexdigest()
                    record['evidence_category'], record['pointwise_result'], record['adjusted_supported'] = classify(record, settings)
                    record['category_priority'] = len(CATEGORIES) - CATEGORIES.index(record['evidence_category'])
                    rows.append(record)
    if coverage_path.is_file() and not coverage.empty:
        inventory.append({'family':'coverage','record_type':'coverage','path':'coverage/contrast_coverage.parquet',
                          'sha256':file_digest(coverage_path),'rows':len(coverage)})
    from .descriptive_evidence import descriptive_rows
    extra_rows, extra_inventory = descriptive_rows(dest, manifest, cfg)
    rows.extend(extra_rows)
    inventory.extend(extra_inventory)
    frame = pd.DataFrame(rows) if rows else pd.DataFrame(columns=[
        'evidence_id', 'family', 'analysis', 'scientific_family', 'record_type', 'observable',
        'system_1', 'system_2', 'estimator', 'estimate', 'ci_low', 'ci_high', 'ci_level',
        'p_value', 'q_value', 'pointwise_result', 'evidence_category', 'support_status'])
    if not frame.empty:
        if frame.evidence_id.duplicated().any():
            raise ValueError('Ambiguous repeated statistical identity in saved products')
        frame = frame.sort_values('evidence_id', ignore_index=True)
        absolute = {(r['family'], r['observable'], r['estimator'], r['system']): r
                    for r in frame.loc[frame.record_type.eq('condition')].to_dict('records')}
        for side in (1, 2):
            for column in ('estimate', 'ci_low', 'ci_high'):
                frame[f'condition_{side}_{column}'] = [
                    absolute.get((r.family, r.observable, r.estimator, getattr(r, f'system_{side}')), {}).get(column, np.nan)
                    if r.record_type == 'contrast' else np.nan for r in frame.itertuples(index=False)]
    return frame, inventory, settings


def ranked_findings(frame, settings):
    """Filter and order a review view without modifying unfiltered evidence.

    Stable identity breaks ranking ties; order is not an evidence probability.
    """
    if frame.empty:
        return frame.copy()
    selected = frame.loc[frame.evidence_category.isin(settings['include_categories'])].copy()
    columns = list(dict.fromkeys([*settings['sort_by'], 'evidence_id']))
    selected = selected.sort_values(columns, ascending=[c not in {'category_priority', 'n_replicates_min'} for c in columns], kind='stable')
    return selected.head(settings['max_ranked']) if settings['max_ranked'] is not None else selected


def write_evidence(statistics_dir, cfg=None):
    """Publish complete normalized facts plus deterministic review views."""
    statistics_manifest_digest = file_digest(Path(statistics_dir) / 'manifest.json')
    frame, inventory, settings = normalize_products(statistics_dir, cfg)
    if not settings['enabled']:
        from ..core.persistence import archive_output
        stale = Path(statistics_dir) / 'evidence'
        if stale.exists():
            archive_output(stale, Path(statistics_dir) / '.archives/evidence', 'disabled')
        atomic_json(stale / 'manifest.json', {'schema_version': 1, 'status': 'disabled', 'settings': settings})
        return None
    from .patterns import detect_patterns
    axis = None
    axis_path = Path(statistics_dir) / 'figure_inputs/dssp/condition_diversity.parquet'
    if axis_path.is_file():
        before = file_digest(axis_path)
        axis = pd.read_parquet(axis_path, columns=['system', 'topology_residue_index', 'residue', 'chain'])
        inventory.append({'family': 'dssp', 'record_type': 'topology_axis',
                          'path': 'figure_inputs/dssp/condition_diversity.parquet',
                          'sha256': before, 'rows': len(axis)})
    destination = Path(statistics_dir) / 'evidence'
    with tempfile.TemporaryDirectory(prefix='.evidence-', dir=Path(statistics_dir)) as temporary:
        dest = Path(temporary) / 'evidence'
        atomic_parquet(dest / 'findings.parquet', frame)
        atomic_parquet(dest / 'ranked_findings.parquet', ranked_findings(frame, settings))
        atomic_parquet(dest / 'patterns.parquet', detect_patterns(frame, settings, residue_axis=axis))
        if not frame.empty:
            for analysis, table in frame.groupby('analysis', sort=True):
                if not analysis.replace('_', '').isalnum():
                    raise ValueError(f'Invalid analysis owner {analysis!r}')
                target = dest / 'families' / f'{analysis}.parquet'
                previous = destination / 'families' / f'{analysis}.parquet'
                if previous.is_file() and pd.read_parquet(previous).equals(table.reset_index(drop=True)):
                    target.parent.mkdir(parents=True, exist_ok=True)
                    shutil.copy2(previous, target)
                else:
                    atomic_parquet(target, table)
        for source in inventory:
            path = Path(statistics_dir) / source['path']
            if not path.is_file() or file_digest(path) != source['sha256']:
                raise RuntimeError(f'Statistics source changed during synthesis: {path}')
        if file_digest(Path(statistics_dir) / 'manifest.json') != statistics_manifest_digest:
            raise RuntimeError('Statistics manifest changed during synthesis')
        products = {p.relative_to(dest).as_posix():file_digest(p) for p in sorted(dest.rglob('*.parquet'))}
        atomic_json(dest / 'manifest.json', {'schema_version': 1, 'status': 'complete',
                    'statistics_manifest_sha256':statistics_manifest_digest,'products':products,
                    'settings': settings, 'sources': inventory,
                    'contrast_direction': 'system_2 minus system_1',
                    'multiple_testing_scope':'saved source-local hypothesis family; no synthesis-level correction',
                    'pattern_inference': 'exploratory; no aggregate confidence intervals',
                    'ranking': 'categorical evidence, replica support, canonical identity; not an evidence probability'})
        with publish_directory(dest, destination, Path(statistics_dir) / '.archives/evidence', 'previous'):
            pass
    from ..core.persistence import archive_output
    legacy = Path(statistics_dir) / 'findings.parquet'
    if legacy.is_file():
        archive_output(legacy, Path(statistics_dir) / '.archives/retired_findings', 'findings.parquet')
    return destination


def validate_evidence(statistics_dir):
    """Validate the complete saved evidence generation without loading tables."""
    dest = Path(statistics_dir)
    path = dest / 'evidence/manifest.json'
    if not path.is_file():
        raise FileNotFoundError(f'Missing deterministic evidence: {path}. Run mdscope evidence --project {dest}')
    manifest = json.loads(path.read_text())
    if manifest.get('status') == 'disabled':
        return manifest
    if manifest.get('schema_version') != 1 or manifest.get('status') != 'complete':
        raise ValueError('Evidence publication is incomplete or unsupported')
    if file_digest(dest / 'manifest.json') != manifest.get('statistics_manifest_sha256'):
        raise ValueError('Statistics manifest changed; regenerate deterministic evidence')
    for name, digest in manifest.get('products', {}).items():
        product = dest / 'evidence' / name
        if not product.is_file() or file_digest(product) != digest:
            raise ValueError(f'Invalid evidence product: {product}; regenerate deterministic evidence')
    for source in manifest['sources']:
        product = dest / source['path']
        if not product.is_file() or file_digest(product) != source['sha256']:
            raise ValueError(f'Stale evidence source: {product}; regenerate deterministic evidence')
    return manifest


def read_evidence(statistics_dir):
    """Admit a completed, source-current product without changing its evidence."""
    dest = Path(statistics_dir)
    manifest = validate_evidence(dest)
    if manifest.get('status') == 'disabled':
        return manifest, pd.DataFrame(), pd.DataFrame()
    return manifest, pd.read_parquet(dest / 'evidence/findings.parquet'), pd.read_parquet(dest / 'evidence/ranked_findings.parquet')
