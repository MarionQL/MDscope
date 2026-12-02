"""User-facing authoring flows use production resolution, planning and identity."""
from copy import deepcopy
import json
from pathlib import Path

from jsonschema import Draft7Validator
import pytest
import yaml
from mdscope_test_support import invoke_cli

from mdscope.authoring import initial_document, inspect_configuration
from mdscope.config import analysis_runs, load_config, resolve_config
from mdscope.config.editor import editor_schema
from mdscope.core.provenance import config_hash
from mdscope.planning import build_plan


def test_init_is_opt_in_deterministic_and_never_overwrites(tmp_path):
    outputs = []
    for name in ('one.yaml', 'two.yaml'):
        result = invoke_cli(tmp_path, 'init', '--no-input', '--output', name)
        assert result.returncode == 0
        outputs.append((tmp_path / name).read_text())
    assert outputs[0] == outputs[1]
    raw = yaml.safe_load(outputs[0])
    Draft7Validator(editor_schema()).validate(raw)
    assert 'TODO/' in raw['systems']['condition1']['topology']
    cfg = resolve_config(raw)
    assert not any(analysis_runs(cfg, name) for name in cfg['analyses'])
    assert cfg['selections']['protein'] is None
    assert not cfg['cache']['aligned_coordinates']
    result = invoke_cli(tmp_path, 'init', '--no-input', '--output', 'one.yaml', ok=False)
    assert result.returncode == 2 and 'Cannot create' in result.stderr
    assert (tmp_path / 'one.yaml').read_text() == outputs[0]


def test_init_explicit_inputs_and_optional_backend_independence(tmp_path, monkeypatch):
    import sys
    monkeypatch.setitem(sys.modules, 'freesasa', None)
    explicit = initial_document(topology='relative/top.pdb', trajectories=['rep1.xtc', 'rep2.xtc'], selection='segid TARGET')
    result = invoke_cli(tmp_path, 'init', '--topology', 'relative/top.pdb', '--trajectory', 'rep1.xtc',
        '--trajectory', 'rep2.xtc', '--selection', 'segid TARGET', '--output', 'new.yaml')
    assert result.returncode == 0
    assert yaml.safe_load((tmp_path / 'new.yaml').read_text()) == explicit
    assert 'sasa' not in explicit['analyses']  # omitted default is disabled


def test_discovery_and_schema_console_exports(tmp_path):
    result = invoke_cli(tmp_path, 'schema')
    assert json.loads(result.stdout) == editor_schema()
    result = invoke_cli(tmp_path, 'describe', 'sasa', '--format', 'json')
    options = json.loads(result.stdout)['options']['anyOf'][0]['properties']
    assert 'runs' in options and 'occluder_selection' in options
    assert 'angstroms' in options['probe_radius_A']['description']
    result = invoke_cli(tmp_path, 'describe', 'not_an_analysis', ok=False)
    assert result.returncode == 2 and 'Unknown analysis' in result.stderr


def test_inspection_preserves_paths_identity_and_named_run_inheritance(tmp_path, project, monkeypatch):
    import MDAnalysis as mda
    path, root = project('authoring')
    raw = yaml.safe_load(path.read_text())
    raw['analyses']['sasa'] = {'enabled': True, 'n_threads': 2, 'runs': {
        'isolated': {'target_selection': 'protein'},
        'environment': {'occluder_selection': 'all', 'reference_run': 'isolated'}, 'off': False}}
    raw['selections']['groups'] = {'custom': {'selection': 'protein'}}
    raw['statistics'] = {'enabled': True, 'metric_selection': {'profiles': []}}
    raw['plots'] = {'enabled': True, 'include': [], 'reports': []}
    path.write_text(yaml.safe_dump(raw))
    original = path.read_bytes()
    cfg = load_config(path, check_paths=False)
    monkeypatch.setattr(mda, 'Universe', lambda *a, **k: pytest.fail('Authoring opened a Universe'))
    result = inspect_configuration(path)
    assert result['config_hash'] == config_hash(cfg)
    assert result['plan'] == build_plan(cfg, path)
    runs = result['effective_analyses']['sasa']
    assert list(runs) == ['environment', 'isolated']  # source YAML was dumped in sorted order
    assert all(spec['n_threads'] == 2 for spec in runs.values())
    assert runs['environment']['reference_run'] == 'isolated'
    assert Path(result['resolved_replicates'][0]['trajectory']).parent == path.parent
    assert path.read_bytes() == original and not root.exists()
    # Normalized result remains loadable with exactly the same hash.
    assert config_hash(resolve_config(result['resolved_config'], base=path.parent)) == result['config_hash']


def test_inspect_topology_is_opt_in_and_never_opens_missing_trajectory(tmp_path, project):
    path, root = project('inspect_topology')
    raw = yaml.safe_load(path.read_text())
    raw['systems']['tiny']['replicates'][0]['trajectory'] = 'never-open.xtc'
    path.write_text(yaml.safe_dump(raw))
    result = inspect_configuration(path, check_topology=True)
    assert result['topology']['tiny']['atoms'] > 0
    assert result['plan']['validation']['mode'] == 'topology_aware'
    assert not root.exists()
    result = invoke_cli(tmp_path, 'inspect', path, '--check-topology', '--format', 'json')
    assert json.loads(result.stdout)['topology']['tiny']['atoms'] > 0


def test_saved_inventory_uses_shared_read_only_validator(tmp_path, project):
    from mdscope.pipeline.persisted_inputs import inspect_results_directory
    path, root = project('saved_authoring')
    root.mkdir()
    cfg = load_config(path, check_paths=False)
    before = deepcopy(cfg)
    inspected = inspect_configuration(path, results_directory=root)
    assert inspected['saved_results'] == inspect_results_directory(cfg, path.parent, root)
    assert cfg == before and not list(root.iterdir())


def test_inspection_verifies_saved_only_source_without_mutating_products(tmp_path):
    from tests.pipeline.saved_input_support import saved_project
    doc, saved, root, _, _ = saved_project(tmp_path)
    doc['analyses']['sasa']['enabled'] = False
    doc['statistics'].update(enabled=True, metric_selection={'profiles': [{'profile': 'sasa_mean'}]})
    path = tmp_path / 'analysis.yaml'
    path.write_text(yaml.safe_dump(doc))
    before = {p: p.read_bytes() for p in root.rglob('*') if p.is_file()}
    result = inspect_configuration(path, results_directory=root)
    row = next(r for r in result['saved_results'] if r['analysis'] == 'sasa')
    assert row['status'] == 'verified_existing' and row['scheduled'] is False
    assert 'sasa_mean' in {p['profile'] for p in result['saved_catalog']['profiles']}
    assert result['unavailable_saved_statistics'] == []
    assert result['resolved_config']['analyses']['sasa']['enabled'] is False
    assert {p: p.read_bytes() for p in root.rglob('*') if p.is_file()} == before
    doc['trajectory'] = {'stride': 2}
    path.write_text(yaml.safe_dump(doc))
    changed = inspect_configuration(path, results_directory=root)
    assert next(r for r in changed['saved_results'] if r['analysis'] == 'sasa')['status'] == 'incompatible'
    assert {p: p.read_bytes() for p in root.rglob('*') if p.is_file()} == before
