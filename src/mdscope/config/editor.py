"""Editor view of the accepted option tree; no execution or editor dependencies.

Defaults and supported keys stay with their existing owners. Only authoring
constraints absent from those owners belong here. Unspecified scientific values
are explicitly marked for backend validation, never guessed from their names.
"""
from copy import deepcopy

from .defaults import DEFAULTS, MULTI_RUN_ANALYSES
from .options import OPTION_RULES, DENSITY_MODES, case_insensitive_choices
from ..contracts.sasa import SASA_DEFAULTS

BACKEND = 'Dynamic/scientific value: validated by the backend; see docs/USAGE.md and docs/MEASUREMENTS.md.'



def _nullable(schema):
    return {'anyOf': [schema, {'type': 'null'}]}


def _strings(values=None):
    return {'type': 'array', 'items': {'enum': list(values)} if values is not None else {'type': 'string'}}


def _node(value, path, default):
    from ..config_schema import option_help
    key = path.rsplit('.', 1)[-1]
    description = option_help(path.split('.')[1] if path.startswith('analyses.') else 'config', key)
    result = {'description': description}
    if default is _MISSING and path.startswith('analyses.sasa.') and key in SASA_DEFAULTS:
        default = SASA_DEFAULTS[key]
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
        item = ({'type': 'number'} if value and all(type(v) in (int, float) for v in value)
                else _node(value[0], path + '[]', _MISSING) if value else {})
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
    if path in {'selections.protein', 'selections.alignment', 'selections.features'}:
        result['type'] = ['string', 'null']
    if key == 'axis':
        # Runtime normalizes case; all six supported spellings stay valid.
        result.update(enum=['x', 'y', 'z', 'X', 'Y', 'Z'])
    canonical_path = path
    if path.startswith('statistics.families.*.'):
        canonical_path = 'statistics.' + path.removeprefix('statistics.families.*.')
    if canonical_path in OPTION_RULES:
        for field in ('type', 'properties', 'items', 'additionalProperties'):
            result.pop(field, None)
        result.update(deepcopy(OPTION_RULES[canonical_path]))
    if key in {'enabled', 'bootstrap', 'include_protein', 'include_membrane'}:
        result['type'] = 'boolean'
    if path == 'statistics.families.*.hypothesis_tests':
        result['type'] = 'boolean'
    if path.startswith('statistics.metric_selection.') and key in {'inference', 'ci', 'hypothesis_tests'}:
        result['type'] = 'boolean'
    if path.endswith('.selections.*.mode') and path.startswith('analyses.density_1d'):
        result.update(case_insensitive_choices(DENSITY_MODES))
    if path in {'statistics.block', 'statistics.hypothesis_tests', 'statistics.metric_selection', 'selections.groups'}:
        result = _nullable(result)
    # Alternatives accepted by production (not deducible from a default value).
    if path == 'systems.*.replicates[]' or path == 'selections.groups.*' or path.startswith('analyses.density_1d.selections.') and path.count('.') == 3 or path == 'analyses.solvation.targets.*.*':
        result = {'anyOf': [result, {'type': 'string'}], 'description': description}
    if path.startswith('analyses.') and path.count('.') == 1:
        if path.split('.')[1] in MULTI_RUN_ANALYSES:
            run = deepcopy(result)
            run['properties'].pop('runs', None)
            result['properties']['runs'] = _nullable({'type': 'object', 'minProperties': 1,
                'additionalProperties': {'anyOf': [run, {'type': 'boolean'}]}})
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
    from ..contracts.state_feature_spec import STATE_OPTION_RULES
    for key, rules in STATE_OPTION_RULES.items():
        p['analyses']['properties']['shared_states']['anyOf'][0]['properties'][key].update(deepcopy(rules))
    stats = p['statistics']['properties']
    family = stats['families']['additionalProperties']
    stats['families'] = {'type': 'object', 'properties': {
        name: {'anyOf': [deepcopy(family), {'type': 'boolean'}]} for name in STATISTICS_FAMILIES}, 'additionalProperties': False}
    from ..core.motifs import motif_schema
    from ..core.glycans import glycan_schema
    from ..contracts.sequence_annotations import annotation_schema
    p['selections']['properties']['motifs']['additionalProperties'] = motif_schema()
    p['selections']['properties']['glycans']['additionalProperties'] = glycan_schema()
    plots = p['plots']['properties']
    plots['annotations']['properties']['sequence'] = {'type': 'array', 'items': annotation_schema(), 'default': []}
    plots['include'] = {**_nullable(_strings(COMPOSITION_BINDINGS)), 'description': 'Exact catalog IDs. Omitted/null selects defaults; [] selects no figures.'}
    plots['subjects'] = _nullable(_strings(sorted({i.split('.')[0] for i in COMPOSITION_BINDINGS})))
    plots['tables'] = _strings([*p['analyses']['properties'], 'evidence', 'integrative'])
    plots['reports'] = _strings(['scientific', 'quality_control'])
    for name in ('include', 'subjects'):
        plots[name]['anyOf'][0]['uniqueItems'] = True
    for name in ('tables', 'reports'):
        plots[name]['uniqueItems'] = True
    return schema


