"""One-off issue #348 review checks over the existing Chunk A outputs."""
import argparse
import ast
from collections import Counter, defaultdict
import csv
import json
from pathlib import Path
import runpy
import subprocess

SOURCE = '3ae46b28322f420200ebf3546be07ba1a8fb24b1'
SPEC_BLOB = '7f152b0ebe26df376cec395ad93645317bbcf852'

def write_rows(path, rows):
    with path.open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter='\t')
        writer.writeheader()
        writer.writerows(rows)

def read_rows(path):
    with path.open(newline='') as handle:
        return list(csv.DictReader(handle, delimiter='\t'))

def git(repo, *args):
    return subprocess.check_output(['git', '-C', str(repo), *args], text=True).strip()

def names_in_source(path):
    def definitions(nodes, prefix=''):
        for node in nodes:
            if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
                name = prefix + node.name
                yield name, node.lineno
                if isinstance(node, ast.ClassDef):
                    yield from definitions(node.body, name + '.')
    return dict(definitions(ast.parse(path.read_text()).body))

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('repo', type=Path)
parser.add_argument('baseline', type=Path)
parser.add_argument('inputs', type=Path)
parser.add_argument('output', type=Path)
args = parser.parse_args()
repo, baseline, inputs, out = args.repo, args.baseline, args.inputs, args.output
out.mkdir(parents=True, exist_ok=True)
assert git(repo, 'rev-parse', 'HEAD') == SOURCE
assert git(repo, 'rev-parse', 'HEAD:docs/MEASUREMENTS.md') == SPEC_BLOB
assert not git(repo, 'status', '--porcelain=v1')
source = repo / 'src/mdscope'
config = runpy.run_path(str(source / 'config/defaults.py'))
outputs = runpy.run_path(str(source / 'contracts/outputs.py'))
stats = runpy.run_path(str(source / 'contracts/statistics.py'))
reporting = runpy.run_path(str(source / 'contracts/reporting.py'))
index = json.loads((baseline / 'architecture/architecture.json').read_text())['source_index']
index = {module['path']: module['symbols'] for module in index.values()}
plans = {path.name.removesuffix('.plan.json'): json.loads(path.read_text())
         for path in sorted((baseline / 'config').glob('*.plan.json'))}
assert len(plans) == 5
analysis_schema = json.loads((baseline / 'config/mdscope.schema.json').read_text())[
    'properties']['analyses']['properties']
assert set(config['DEFAULTS']['analyses']) <= set(analysis_schema)
spec_rows = []
for line_number, line in enumerate((repo / 'docs/MEASUREMENTS.md').read_text().splitlines(), 1):
    if line.startswith('## 4.'):
        break
    if 270 < line_number and line.startswith('|') and not line.startswith(('| Measurement engine', '|---')):
        cells = [cell.strip() for cell in line.strip('|').split('|')]
        assert len(cells) == 10, (line_number, line)
        spec_rows.append((line_number, cells))
data = read_rows(inputs / 'forward-evidence.tsv')
assert len(data) == len(spec_rows) == 49
assert [row['row'] for row in data] == [f'{number:02}' for number in range(1, 50)]
assert len({cells[1] for _, cells in spec_rows}) == 49
assert all(row['disposition'] in {'Retain', 'Consolidate', 'Extend', 'Implement', 'Unresolved'}
           for row in data)
decisions = read_rows(inputs / 'decisions.tsv')
assert len({row['decision'] for row in decisions}) == len(decisions)
assert all(row['milestone'] and row['recommendation'] for row in decisions)
decisions_by_id = defaultdict(list)
for decision in decisions:
    for row_id in decision['rows'].split(','):
        if row_id:
            assert row_id in {row['row'] for row in data}, row_id
            decisions_by_id[row_id].append(decision['decision'])
test_candidates = {
    'membrane': ('observables/test_lipid_order_reference.py', 'mechanisms/test_sdc4_geometry_references.py'),
    'geometry': ('mechanisms/test_sdc4_geometry_references.py', 'integration/test_scientific_reference_oracles.py'),
    'displacement': ('observables/test_msd_correctness.py', 'observables/test_multi_origin_msd.py', 'observables/test_dual_msd_trajectory.py'),
    'distributions': ('observables/test_density_profile_grid.py', 'observables/test_aqueous_reference.py', 'statistics/test_solvation_statistics.py'),
    'contacts': ('statistics/test_lipid_contact_class_bootstrap.py', 'observables/test_glycan_hydration.py', 'integration/test_scientific_reference_oracles.py'),
    'hydrogen_bonds': ('statistics/test_interaction_statistics_reference.py', 'integration/test_scientific_reference_oracles.py'),
    'structure': ('observables/test_lipid_and_sasa_analyses.py', 'integration/test_fused_sasa.py', 'integration/test_scientific_reference_oracles.py'),
    'derived': ('mechanisms/test_motif_residence.py', 'observables/test_solvation_postprocess.py', 'statistics/test_residue_correlations.py', 'statistics/test_coupling_coverage.py'),
}
family_stats = {
    'membrane': 'time_series,profiles', 'geometry': 'time_series,profiles',
    'displacement': 'diffusion', 'distributions': 'profiles,solvation_rdfs',
    'contacts': 'interactions,lipid_contacts,time_series,profiles',
    'hydrogen_bonds': 'interactions,profiles', 'structure': 'time_series,profiles',
    'derived': 'interactions,coupling,profiles',
}
assert all((repo / 'tests' / path).is_file() for paths in test_candidates.values() for path in paths)
reverse = {}
analysis_rows = defaultdict(set)
for row in data:
    for name in row['config-owners'].split(','):
        assert name in analysis_schema, name
        analysis_rows[name].add(row['row'])

def put(kind, identity, owners, targets, disposition, compatibility, evidence, note=''):
    key = (kind, identity)
    assert disposition in {'Retain', 'Consolidate', 'Extend', 'Defer', 'Retire', 'Unresolved'}
    assert set(targets) <= {row['row'] for row in data}
    if key not in reverse:
        reverse[key] = dict(kind=kind, identity=identity, owners=set(), targets=set(),
                            disposition=disposition, saved_compatibility=compatibility,
                            evidence=set(), note=note)
    item = reverse[key]
    item['owners'].update(owners)
    item['targets'].update(targets)
    item['evidence'].add(evidence)

controls = {'alignment': 'Alignment is a control used by fitted estimators.',
            'lifetimes': 'Sampled lifetime controls do not establish common-horizon RMST.'}
deferred = {'shared_states': 'Shared-state fitting is explicitly deferred.',
            'coupling_screen': 'Exploratory block-mean association differs from raw paired correlation.'}
for name in analysis_schema:
    target = analysis_rows[name]
    disposition = ('Retain' if name in controls else 'Defer' if name in deferred
                   else 'Unresolved' if name in {'local_environment', 'local_membrane', 'potassium_bridge_audit'}
                   else 'Extend' if target else 'Unresolved')
    note = controls.get(name, deferred.get(name, 'Inspect dynamic identities within listed owners before cutover.'))
    if name == 'lifetimes':
        target = {'46', '47'}
    put('analysis', name, [name], target, disposition, 'Unknown', ('config/defaults.py::DEFAULTS' if name in config['DEFAULTS']['analyses']
         else 'config_schema.py and generated mdscope.schema.json'), note)
for name in sorted(config['MULTI_RUN_ANALYSES']):
    put('named-run capability', name, [name], analysis_rows[name], 'Retain', 'Unknown',
        'config/defaults.py::MULTI_RUN_ANALYSES', 'Keep exact run identities in compatibility decisions.')
for name in config['GROUP_ANALYSES']:
    put('selection-group capability', name, [name], analysis_rows[name], 'Retain', 'Unknown',
        'config/defaults.py::GROUP_ANALYSES', 'Preserve separate configured selection groups.')

for name, descriptor in outputs['OUTPUT_DESCRIPTORS'].items():
    declared = ([descriptor.primary_path] if descriptor.primary_path else []) + list(descriptor.companions)
    if descriptor.named_run:
        directory, filename = descriptor.named_run
        declared.append(f'{directory}/<run>/{filename}')
    for filename in declared:
        put('declared output descriptor', f'{name}:{filename}', [name], analysis_rows[name],
            'Unresolved', 'Unknown', 'contracts/outputs.py::OUTPUT_DESCRIPTORS',
            'Descriptor-relative paths and dynamic required companions are resolved by registry.required_artifacts.')
for filename, owner in outputs['MECHANISM_FILE_OWNER'].items():
    put('declared mechanism companion', f'{owner}:{filename}', [owner], analysis_rows[owner],
        'Unresolved', 'Unknown', 'contracts/outputs.py::MECHANISM_FILE_OWNER')

for label, plan in plans.items():
    for item in plan['analyses']:
        name = item['analysis']
        put('resolved analysis run', item['id'], [name], analysis_rows[name], 'Unresolved', 'Unknown',
            label + '.plan.json#analyses', 'Configured identity, not verified saved availability.')
    for field in ('registered_replica_outputs', 'conditional_replica_outputs', 'structural_profile_outputs'):
        for item in plan[field]:
            name = item.get('analysis')
            target = analysis_rows[name] if name else set()
            put('replica artifact', item['path_within_replica'], [name] if name else [],
                target, 'Unresolved', 'Unknown', label + '.plan.json#' + field,
                'File-level identity. A complete per-file scientific disposition requires actual schema and support.')
    for item in plan['structural_profile_outputs']:
        name = item['analysis']
        put('replica artifact', item['path_within_replica'], [name], analysis_rows[name],
            'Unresolved', 'Unknown', label + '.plan.json#structural_profile_outputs',
            item.get('statistics_requirement', 'Validate coordinate and identity coverage before reuse.'))
    for item in plan['observable_contracts']:
        identity = next((item[key] for key in ('id', 'analysis', 'name', 'metric', 'path_within_replica')
                         if isinstance(item.get(key), str)), None)
        if identity:
            name = item.get('analysis')
            metric = item.get('metric') or identity
            identity = ':'.join(str(part or 'default') for part in (name, item.get('group'), metric))
            put('observable contract', identity, [name] if name else [], analysis_rows[name] if name else (),
                'Unresolved', 'Unknown', label + '.plan.json#observable_contracts',
                f'Coordinate source: {item.get("coordinate_source", "unspecified")}; {item.get("path_within_replica", "path not specified")}.')
    for item in plan['reporting']['reports']:
        identity = item if isinstance(item, str) else item.get('id')
        if identity:
            put('report collection', identity, [], [], 'Retain', 'Unknown', label + '.plan.json#reporting.reports',
                'Publication packaging; resolve membership from the publication request.')
    for name in plan['reporting']['table_analyses']:
        if isinstance(name, str):
            put('table analysis', name, [name], analysis_rows[name], 'Unresolved', 'Unknown',
                label + '.plan.json#reporting.table_analyses')

stat_targets = {
    'time_series': [row['row'] for row in data if 'scalar' in spec_rows[int(row['row']) - 1][1][3].lower()],
    'profiles': [row['row'] for row in data if 'spatial' in spec_rows[int(row['row']) - 1][1][3].lower()],
    'interactions': [f'{number:02}' for number in range(17, 28)] + ['46', '47'],
    'solvation_rdfs': ['13'], 'diffusion': ['07'], 'coupling': ['49'], 'lipid_contacts': ['17','19','20','21'],
}
for family, dirname in stats['STATISTICS_FAMILIES'].items():
    note = ('Block-mean association is a distinct exploratory estimand.' if family == 'coupling'
            else 'Existing contract and writer candidates. Exact identity and support are saved-data-dependent.')
    disposition = 'Defer' if family == 'coupling' else 'Extend'
    put('statistics family', family, [family], stat_targets[family], disposition, 'Unknown',
        'contracts/statistics.py::STATISTICS_FAMILIES', note)
    for filename in stats['STATISTICS_CANDIDATES'][family]:
        put('statistics artifact', f'project_summary/statistics/{dirname}/{filename}', [family],
            stat_targets[family], 'Defer' if family == 'coupling' else 'Unresolved',
            'Descriptive only' if family == 'coupling' else 'Unknown', 'contracts/statistics.py::STATISTICS_CANDIDATES', note)

# Supplement the generated plan with conditional writers inspected in source.
writer_products = (
    ('observables/solvation.py', 'SolvationObserver.finalize', 'extensions/solvation',
     'solvation', ('13', '29', '32', '47'), 'Unresolved', 'Unknown',
     ('events.parquet', 'bridges.parquet', 'water_hbond_bridges.parquet',
      'aqueous_reference.parquet', 'target_atoms.parquet')),
    ('observables/solvation.py', 'SolvationObserver.finalize', 'extensions/solvation',
     'solvation', ('12',), 'Extend', 'Descriptive only', ('water_density_3d.parquet',)),
    ('observables/solvation_postprocess.py', 'write_solvation_derivatives', 'extensions/solvation',
     'solvation', ('13', '29', '32', '37', '47'), 'Unresolved', 'Unknown',
     ('shell_stability.parquet', 'survival.parquet', 'bridge_residence.parquet',
      'bridge_residence_intermittent.parquet', 'hydration_sasa.parquet')),
    ('statistics/residue_correlations.py', 'write_raw_residue_correlations',
     'project_summary/statistics/residue_correlations', 'residue_correlations',
     ('49',), 'Extend', 'Descriptive only', ('replicate_correlations.parquet',)),
    ('statistics/ceramide_scaffold.py', 'write_scaffold_condition_summary',
     'project_summary/statistics/ceramide_scaffold', 'molecular_contacts',
     ('16', '27'), 'Unresolved', 'Descriptive only',
     ('replicate_means.parquet', 'condition_comparisons.parquet')),
    ('statistics/coverage.py', 'write_contrast_coverage', 'project_summary/statistics/coverage',
     'coverage', (), 'Retain', 'Unknown', ('contrast_coverage.parquet',)),
    ('statistics/evidence.py', 'write_evidence', 'project_summary/statistics/evidence',
     'patterns', (), 'Defer', 'Descriptive only', ('patterns.parquet', 'ranked_findings.parquet')),
)
for path, symbol, directory, owner, targets, disposition, compatibility, files in writer_products:
    assert symbol in names_in_source(source / path)
    kind = 'statistics artifact' if path.startswith('statistics/') else 'replica artifact'
    for filename in files:
        put(kind, f'{directory}/{filename}', [owner], targets, disposition, compatibility,
            f'{path}:{symbol}', 'Conditional product. Inspect producer coverage and exact prerequisite evidence.')
for name in ('residue_response', 'residue_correlations'):
    assert name in config['DEFAULTS']['statistics']
    put('statistical control', name, [name], ['49'] if name == 'residue_correlations' else [],
        'Extend' if name == 'residue_correlations' else 'Defer', 'Unknown',
        'config/defaults.py::DEFAULTS', 'Keep exploratory semantics explicit.')

for name, binding in reporting['COMPOSITION_BINDINGS'].items():
    module, symbol, _, kind, views, collection = binding
    path = module.removeprefix('mdscope.').replace('.', '/') + '.py'
    assert symbol in names_in_source(source / path), (path, symbol)
    subject = name.split('.', 1)[0]
    target = analysis_rows[subject]
    if 'lifetime_distribution' in name:
        target = {'46','47'}
    if name == 'solvation.residence_survival':
        target = {'47'}
    if name == 'membrane.single_origin_diffusion':
        target = {'08'}
    if name == 'membrane.diffusion':
        target = {'07','09'}
    diagnostic = collection == 'quality_control' or kind in {'temporal','diagnostic'}
    disposition = ('Defer' if subject in deferred or subject == 'integrative'
                   else 'Retain' if diagnostic else 'Extend' if target else 'Unresolved')
    put('figure composition', name, [subject], target, disposition, 'Unknown',
        f'{path}:{symbol}', f'{kind}; {collection}; {", ".join(views)}. Existing binding requires validated receipt.')

def row_without_id(row):
    return {key: value for key, value in row.items() if key != "row"}

symbols_checked = set()
forward = []
for row, (line, cells) in zip(data, spec_rows, strict=True):
    engine, name, observations, shape, grouping, definition, units, uncertainty, approval, validation = cells
    locations = []
    for ref in row['source-symbols'].split(';'):
        path, symbol = ref.split(':', 1)
        assert symbol in names_in_source(source / path), ref
        md = index[path]['.'.join(symbol.split('.'))]
        assert names_in_source(source / path)[symbol] == md['line'], ref
        symbols_checked.add(ref)
        locations.append(f'src/mdscope/{path}:{md["line"]} {md.get("signature", symbol)}')
    owners = set(row['config-owners'].split(','))
    configured = sorted({
        f'{label}:{entry["id"]}:{entry.get("coordinate_source", "unspecified")}'
        for label, plan in plans.items()
        for entry in plan['analyses'] if entry['analysis'] in owners
    })
    relevant = lambda item: bool(owners & item['owners'])
    # Keep edge relations separate from readiness. Several files/figures contain multiple estimands.
    related = lambda kind: sorted(item['identity'] for item in reverse.values()
                                  if item['kind'] == kind and relevant(item))
    forward.append(dict(row=row['row'], estimator=name, spec_line=line, engine=engine, definition=definition,
                        observations=observations, shape=shape, grouping=grouping, units=units,
                        uncertainty=uncertainty, validation=validation, **row_without_id(row),
                        exact_symbol_locations='; '.join(locations),
                        configured_runs_and_coordinate_roles='; '.join(configured),
                        named_run_owners='; '.join(sorted(owners & config['MULTI_RUN_ANALYSES'])),
                        candidate_saved_paths='; '.join(related('replica artifact')),
                        candidate_statistics_families=family_stats[row['family']],
                        candidate_figure_ids='; '.join(related('figure composition')),
                        test_entry_points='; '.join('tests/' + path for path in test_candidates[row['family']]),
                        owner_decisions='; '.join(decisions_by_id[row['row']])))

def normalized(item):
    sep = '; '
    return {key: sep.join(sorted(value)) if isinstance(value, set) else value
            for key, value in item.items()}

reverse_rows = [normalized(reverse[key]) for key in sorted(reverse)]
assert len(reverse_rows) == len(reverse)
for item in reverse_rows:
    if item['disposition'] == 'Unresolved':
        item['next_review'] = 'D10'
    else:
        item['next_review'] = ''
assert all(item['targets'] or item['disposition'] in {'Unresolved', 'Retain', 'Defer'}
           for item in reverse_rows)
assert {row['identity'] for row in reverse_rows if row['kind'] == 'analysis'} == set(analysis_schema)
assert {row['identity'] for row in reverse_rows if row['kind'] == 'figure composition'} == set(reporting['COMPOSITION_BINDINGS'])
assert all(row['milestone'].isdigit() and row['existing-behavior-and-gap'] for row in forward)
assert not any(row['disposition'] == 'Retain' for row in forward)
write_rows(out / 'forward.tsv', forward)
write_rows(out / 'reverse.tsv', reverse_rows)
write_rows(out / 'saved-compatibility.tsv', [
    {key: row[key] for key in ('row','estimator','saved-compatibility','minimum-evidence',
                               'candidate_saved_paths','exact_symbol_locations','milestone')}
    for row in forward] + [
    dict(row='legacy', estimator=f"{item['kind']}: {item['identity']}",
         **{'saved-compatibility': item['saved_compatibility'],
            'minimum-evidence': item['note'], 'candidate_saved_paths': item['identity'],
            'exact_symbol_locations': item['evidence'], 'milestone': 'D10'})
    for item in reverse_rows])
coverage = {key: dict(Counter(row[key] for row in forward))
            for key in ('family', 'disposition', 'saved-compatibility', 'inference', 'reporting')}
assert all(sum(counts.values()) == 49 for counts in coverage.values())
summary = {
    'source': SOURCE, 'spec_blob': SPEC_BLOB, 'primary_estimators': len(forward),
    'verified_source_symbols': len(symbols_checked), 'maintained_plans': len(plans),
    'forward': coverage, 'reverse': dict(Counter(row['kind'] for row in reverse_rows)),
    'reverse_dispositions': dict(Counter(row['disposition'] for row in reverse_rows)),
    'limits': ['Static and schema-only inputs', 'Unresolved rows require per-product validation',
               'Dynamic product IDs and production saved coverage are unverified',
               'Test paths are discovery leads, no pytest was executed'],
}
(out / 'coverage.json').write_text(json.dumps(summary, indent=2) + '\n')
print(json.dumps(summary, indent=2))
