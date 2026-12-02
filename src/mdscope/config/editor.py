"""Editor view of the accepted option tree; no execution or editor dependencies.

Defaults and supported keys stay with their existing owners. Only authoring
constraints absent from those owners belong here. Unspecified scientific values
are explicitly marked for backend validation, never guessed from their names.
"""
from copy import deepcopy
import math

from .defaults import DEFAULTS, MULTI_RUN_ANALYSES, TAIL_PRESETS

BACKEND = 'Dynamic/scientific value: validated by the backend; see docs/USAGE.md and docs/MEASUREMENTS.md.'

# Rules apply to the raw YAML, before defaults and named-run inheritance. Null
# means inheritance only where explicitly supported; defaults are annotations.
RULES = {
    'trajectory.start': {'type': ['integer', 'null']},
    'trajectory.stop': {'type': ['integer', 'null']},
    'trajectory.stride': {'type': 'integer', 'minimum': 1},
    'trajectory.chunk_frames': {'type': 'integer', 'minimum': 1},
    'time.dt_ps': {'type': ['number', 'null'], 'exclusiveMinimum': 0},
    'statistics.ci': {'type': 'number', 'exclusiveMinimum': 0, 'exclusiveMaximum': 1},
    'statistics.bootstrap_draws': {'type': 'integer', 'minimum': 100},
    'statistics.block.length': {'anyOf': [{'enum': ['auto']}, {'type': 'integer', 'minimum': 1}]},
    'statistics.block.method': {'enum': ['moving']},
    'statistics.hypothesis_tests.design': {'enum': ['independent', 'paired']},
    'statistics.hypothesis_tests.method': {'enum': ['permutation']},
    'statistics.hypothesis_tests.multiple_testing': {'enum': ['fdr_bh', 'none']},
    'statistics.hypothesis_tests.alpha': {'type': 'number', 'exclusiveMinimum': 0, 'exclusiveMaximum': 1},
    'analyses.solvation.preset': {'enum': ['standard', 'detailed', 'kinetics']},
    'analyses.shared_states.preset': {'enum': ['sdc4', None]},
    'analyses.shared_states.alignment': {'enum': ['exact']},
    'analyses.shared_states.scaling': {'enum': ['standardize']},
    'analyses.sasa.algorithm': {'enum': ['shrake_rupley', 'shrake-rupley', 'sr', 'lee_richards', 'lee-richards', 'lr']},
    'analyses.membrane_order.tail_preset': {'enum': [None, *TAIL_PRESETS]},
}


def _nullable(schema):
    return {'anyOf': [schema, {'type': 'null'}]}


def _strings(values=None):
    return {'type': 'array', 'items': {'enum': list(values)} if values is not None else {'type': 'string'}}


def _node(value, path, default):
    from ..config_schema import option_help
    key = path.rsplit('.', 1)[-1]
    description = option_help(path.split('.')[1] if path.startswith('analyses.') else 'config', key)
    result = {'description': description}
    if default is not _MISSING:
        result['default'] = deepcopy(default)
    if isinstance(value, dict):
        properties = {}
        for name, child in value.items():
            child_default = default.get(name, _MISSING) if isinstance(default, dict) else _MISSING
            properties[name] = _node(child, f'{path}.{name}' if path else name, child_default)
        result.update(type='object', properties={k: v for k, v in properties.items() if k != '*'},
                      additionalProperties=properties.get('*', False))
    elif isinstance(value, list):
        item = _node(value[0], path + '[]', _MISSING) if value else {}
        result.update(type='array', items=item)
        if not value:
            result.update({'x-mdscope-backend': True, 'description': description + ' ' + BACKEND})
    elif value is not None:
        result['type'] = {bool: 'boolean', int: 'integer', float: 'number', str: 'string'}[type(value)]
    else:
        result.update({'x-mdscope-backend': True, 'description': description + ' ' + BACKEND})
    # A null/optional selection is a string or null; chemistry is always backend.
    if value is None and (key.endswith('_selection') or key in {'selection', 'label', 'plot_label', 'ligand', 'reference_run'}):
        result.update(type=['string', 'null'])
    if key == 'axis':
        # Runtime normalizes case; all six supported spellings stay valid.
        result.update(enum=['x', 'y', 'z', 'X', 'Y', 'Z'])
    canonical_path = path
    if path.startswith('statistics.families.*.'):
        canonical_path = 'statistics.' + path.removeprefix('statistics.families.*.')
    if canonical_path in RULES:
        for field in ('type', 'properties', 'items', 'additionalProperties'):
            result.pop(field, None)
        result.update(deepcopy(RULES[canonical_path]))
    if key in {'enabled', 'bootstrap', 'include_protein', 'include_membrane'}:
        result['type'] = 'boolean'
    if path == 'statistics.families.*.hypothesis_tests':
        result['type'] = 'boolean'
    # Alternatives accepted by production (not deducible from a default value).
    if path == 'systems.*.replicates[]' or path == 'selections.groups.*' or path.startswith('analyses.density_1d.selections.') and path.count('.') == 3 or path == 'analyses.solvation.targets.*.*':
        result = {'anyOf': [result, {'type': 'string'}], 'description': description}
    if path.startswith('analyses.') and path.count('.') == 1:
        if path.split('.')[1] in MULTI_RUN_ANALYSES:
            run = deepcopy(result)
            run['properties'].pop('runs', None)
            result['properties']['runs'] = {'type': 'object', 'minProperties': 1,
                'additionalProperties': {'anyOf': [run, {'type': 'boolean'}]}}
        result = {'anyOf': [result, {'type': 'boolean'}], 'description': description,
                  **({'default': deepcopy(default)} if default is not _MISSING else {})}
    return result


_MISSING = object()


def editor_schema():
    """Generate deterministic Draft 7 JSON Schema accepted by YAML language server.

    Wildcard mappings retain user-defined identities. Scientific/cross-field
    prerequisites remain backend checks and are labeled in the generated view.
    """
    from ..config_schema import option_schema
    from ..contracts.reporting import COMPOSITION_BINDINGS
    from ..contracts.statistics import STATISTICS_FAMILIES
    schema = _node(option_schema(DEFAULTS), '', DEFAULTS)
    schema.update({'$schema': 'http://json-schema.org/draft-07/schema#',
                   'title': 'MDscope configuration', 'required': ['systems']})
    p = schema['properties']
    system = p['systems']['additionalProperties']
    p['systems']['minProperties'] = 1
    system['required'] = ['topology', 'replicates']
    system['properties']['topology'] = {'type': 'string', 'minLength': 1, 'description': 'Topology path relative to this YAML; checked only on request.'}
    reps = system['properties']['replicates']
    reps['minItems'] = 1
    rep = reps['items']['anyOf'][0]
    rep['required'] = ['trajectory']
    rep['properties']['trajectory'] = {'type': 'string', 'minLength': 1}
    stats = p['statistics']['properties']
    family = stats['families']['additionalProperties']
    stats['families'] = {'type': 'object', 'properties': {
        name: {'anyOf': [deepcopy(family), {'type': 'boolean'}]} for name in STATISTICS_FAMILIES}, 'additionalProperties': False}
    plots = p['plots']['properties']
    plots['include'] = {**_nullable(_strings(COMPOSITION_BINDINGS)), 'description': 'Exact catalog IDs. Omitted/null selects defaults; [] selects no figures.'}
    plots['subjects'] = _nullable(_strings(sorted({i.split('.')[0] for i in COMPOSITION_BINDINGS})))
    plots['tables'] = _strings([*p['analyses']['properties'], 'evidence', 'integrative'])
    plots['reports'] = _strings(['scientific', 'quality_control'])
    for name in ('include', 'subjects'):
        plots[name]['anyOf'][0]['uniqueItems'] = True
    for name in ('tables', 'reports'):
        plots[name]['uniqueItems'] = True
    return schema


def validate_editor_values(raw):
    """Apply the emitted structural/primitive rules without importing jsonschema.

    This walks only the small keyword subset emitted above; semantic validators
    still own enabled-analysis prerequisites, topology and saved-data admission.
    JSON Schema itself is checked with an independent validator in tests.
    """
    _validate(raw, editor_schema(), '')


def _validate(value, rule, path):
    def fail(message):
        raise ValueError(f'{path or "Configuration YAML"} {message}')
    if 'anyOf' in rule:
        failures = []
        for alternative in rule['anyOf']:
            try:
                _validate(value, alternative, path)
                break
            except ValueError as exc:
                failures.append(str(exc))
        else:
            # Preserve a useful child diagnostic for a mapping alternative.
            fail('; '.join(failures))
    types = rule.get('type')
    if types:
        types = [types] if isinstance(types, str) else types
        actual = {dict: 'object', list: 'array', str: 'string', bool: 'boolean', int: 'integer', float: 'number', type(None): 'null'}.get(type(value))
        if actual not in types and not (actual == 'integer' and 'number' in types):
            fail(f'must be {" or ".join("mapping" if t == "object" else t for t in types)}')
    if 'enum' in rule and value not in rule['enum']:
        fail(f'must be one of {rule["enum"]}')
    if type(value) in (int, float):
        if rule.get('type') in ('number', 'integer') and not math.isfinite(value):
            fail('must be finite')
        for keyword, bad, word in [('minimum', lambda a, b: a < b, '>= '), ('maximum', lambda a, b: a > b, '<= '), ('exclusiveMinimum', lambda a, b: a <= b, '> '), ('exclusiveMaximum', lambda a, b: a >= b, '< ')]:
            if keyword in rule and bad(value, rule[keyword]):
                fail(f'must be {word}{rule[keyword]}')
    if isinstance(value, str) and len(value) < rule.get('minLength', 0):
        fail('must not be empty')
    if isinstance(value, dict):
        if len(value) < rule.get('minProperties', 0):
            fail('must not be empty')
        for key, child in value.items():
            child_rule = rule.get('properties', {}).get(key, rule.get('additionalProperties', {}))
            if child_rule is False:
                fail(f'has unknown option {key}')
            if isinstance(child_rule, dict):
                _validate(child, child_rule, f'{path}.{key}' if path else str(key))
        for key in rule.get('required', []):
            if key not in value:
                fail(f'requires {key}')
    if isinstance(value, list):
        if len(value) < rule.get('minItems', 0):
            fail('must not be empty')
        if rule.get('uniqueItems') and any(child in value[:i] for i, child in enumerate(value)):
            fail('must contain unique values')
        for i, child in enumerate(value):
            _validate(child, rule.get('items', {}), f'{path}[{i}]')
