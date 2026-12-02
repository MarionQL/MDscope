"""Read-only configuration discovery shared by CLI and scripted workflows."""
from copy import deepcopy
from pathlib import Path

from .config import DEFAULTS, analysis_runs, iter_replicates, load_config, project_root
from .config_schema import option_schema
from .errors import ConfigError


def initial_document(*, name=None, topology=None, trajectories=None, selection=None):
    """Create a deterministic opt-in draft; unresolved inputs are explicit.

    Disabled analyses need no chemistry. A supplied selection is preserved
    verbatim, and never used to enable measurements automatically.
    """
    return {
        'project': {'name': name or DEFAULTS['project']['name'], 'output': DEFAULTS['project']['output']},
        'systems': {'condition1': {'topology': topology or 'TODO/topology.tpr',
            'replicates': [{'trajectory': value, 'label': f'rep{i}'}
                           for i, value in enumerate(trajectories or ['TODO/rep1.xtc'], 1)]}},
        'selections': {'protein': selection, 'alignment': None, 'features': None},
        'analyses': {key: False for key, value in DEFAULTS['analyses'].items() if value.get('enabled')},
        'cache': {'aligned_coordinates': False},
        'statistics': {'enabled': False},
        'plots': {'enabled': False, 'include': []},
    }


def describe_analysis(name=None):
    """Expose the existing analysis catalog and the full generated option reference."""
    from .config.editor import editor_schema
    from .planning import ANALYSIS_METADATA, REQUIRED_TOPOLOGY
    schema = editor_schema()
    if name is None:
        return {'analyses': {key: {'description': ANALYSIS_METADATA.get(key, (key, ()))[0]}
                             for key in option_schema(DEFAULTS)['analyses']},
                'configuration': schema}
    if name not in schema['properties']['analyses']['properties']:
        raise ConfigError(f'Unknown analysis {name!r}; use mdscope describe to list supported analyses')
    return {'analysis': name,
            'description': ANALYSIS_METADATA.get(name, (name, ()))[0],
            'topology_requirements': list(REQUIRED_TOPOLOGY.get(name, ())),
            'options': schema['properties']['analyses']['properties'][name]}


def inspect_configuration(config_path, *, check_topology=False, results_directory=None):
    """Resolve effective settings and provenance without opening trajectories.

    Saved products and topology are inspected only when explicitly requested;
    they use production admission checks and never modify the input document.
    """
    from .config.mechanisms import mechanism_settings
    from .contracts.outputs import MECHANISM_ANALYSES
    from .core.provenance import config_hash
    from .planning import authoring_catalog, build_plan
    path = Path(config_path).resolve()
    cfg = load_config(path, check_paths=False)
    effective = {}
    for name in cfg['analyses']:
        runs = analysis_runs(cfg, name)
        if runs:
            effective[name] = {run.run_id: deepcopy(run.spec) for run in runs}
            if name == 'sasa':
                from .contracts.sasa import SASA_DEFAULTS
                effective[name] = {key: {**SASA_DEFAULTS, **spec} for key, spec in effective[name].items()}
            if name in MECHANISM_ANALYSES:
                effective[name] = {'default': mechanism_settings(cfg, name)}
    result = {
        'config_path': str(path), 'config_hash': config_hash(cfg), 'resolved_config': cfg,
        'effective_analyses': effective, 'resolved_output_directory': str(project_root(cfg, path)),
        'resolved_replicates': [{'system': rep.system, 'replica': rep.label,
            'topology': str(rep.topology), 'trajectory': str(rep.trajectory),
            'msd_trajectory': str(rep.msd_trajectory) if rep.msd_trajectory else None}
            for rep in iter_replicates(cfg, path)],
        'catalog': authoring_catalog(cfg),
    }
    counts = None
    if check_topology:
        from .pipeline.preflight import validate_selections
        from .core.topology_inspection import inspect_topologies
        counts = validate_selections(cfg, path.parent)
        result['topology'] = inspect_topologies(cfg['systems'], path.parent)
    result['plan'] = build_plan(cfg, path, validation_mode='topology_aware' if check_topology else 'schema_only', topology_counts=counts)
    if results_directory is not None:
        from .pipeline.persisted_inputs import (configuration_with_saved_sources,
            inspect_results_directory, unavailable_saved_statistics)
        try:
            inventory = inspect_results_directory(cfg, path.parent, results_directory)
        except ValueError as exc:
            raise ConfigError(str(exc)) from exc
        result['saved_results'] = inventory
        result['unavailable_saved_statistics'] = unavailable_saved_statistics(cfg, inventory)
        result['saved_catalog'] = authoring_catalog(configuration_with_saved_sources(cfg, inventory, statistics=True))
    return result
