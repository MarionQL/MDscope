"""Independent JSON Schema and runtime checks for raw user authoring forms."""
from copy import deepcopy
import json
from pathlib import Path

from jsonschema import Draft7Validator
import pytest
import yaml

from mdscope.config import DEFAULTS, resolve_config
from mdscope.config.editor import editor_schema, validate_editor_values
from mdscope.config_schema import option_schema
from mdscope.contracts.reporting import COMPOSITION_BINDINGS
from mdscope.contracts.statistics import STATISTICS_FAMILIES


def document():
    return {'systems': {'custom': {'topology': 'top.pdb', 'replicates': ['rep.xtc']}}}


def test_schema_valid_deterministic_and_uses_catalog_owners():
    schema = editor_schema()
    Draft7Validator.check_schema(schema)
    assert json.dumps(schema) == json.dumps(editor_schema())
    p = schema['properties']
    assert p['trajectory']['properties']['stride']['default'] == DEFAULTS['trajectory']['stride']
    assert p['plots']['properties']['include']['anyOf'][0]['items']['enum'] == list(COMPOSITION_BINDINGS)
    assert set(p['statistics']['properties']['families']['properties']) == set(STATISTICS_FAMILIES)


@pytest.mark.parametrize('filename', sorted(p.name for p in Path(__file__).resolve().parents[2].glob('synd4_*.yaml')))
def test_maintained_yaml_and_resolution_parity(filename):
    raw = yaml.safe_load((Path(__file__).resolve().parents[2] / filename).read_text())
    Draft7Validator(editor_schema()).validate(raw)
    validate_editor_values(raw)
    cfg = resolve_config(raw)
    assert resolve_config(cfg) == cfg


@pytest.mark.parametrize('section,value', [
    ('trajectory', {'stride': 0}), ('trajectory', {'stride': True}),
    ('trajectory', {'chunk_frames': 'many'}), ('trajectory', {'strdie': 2}),
    ('analyses', {'rmsd': 'yes'}), ('analyses', {'density_1d': {'axis': 'q'}}),
    ('analyses', {'sasa': {'runs': {'custom': {'n_threadz': 4}}}}),
    ('statistics', {'ci': 1}), ('statistics', {'block': {'length': 0}}),
    ('statistics', {'families': {'unknown': False}}),
    ('plots', {'include': ['obsolete.figure']}), ('plots', {'include': [next(iter(COMPOSITION_BINDINGS))] * 2}),
])
def test_invalid_values_agree_with_runtime(section, value):
    raw = {**document(), section: value}
    assert list(Draft7Validator(editor_schema()).iter_errors(raw))
    with pytest.raises(ValueError):
        resolve_config(raw)


def test_named_runs_dynamic_ids_shorthand_and_empty_semantics():
    raw = document()
    raw.update(selections={'groups': {'my_chain': 'protein'}}, analyses={
        'density_1d': {'runs': {'heads': {'axis': 'Z', 'selections': {'my_lipid': 'name P'}}, 'off': False}},
        'sasa': {'runs': {'water': False}}, 'rmsd': False},
        statistics={'families': {'profiles': False}, 'metric_selection': {'profiles': []}},
        plots={'include': [], 'reports': []})
    Draft7Validator(editor_schema()).validate(raw)
    cfg = resolve_config(raw)
    assert cfg['plots']['include'] == []
    assert cfg['statistics']['metric_selection']['profiles'] == []
    assert cfg['analyses']['density_1d']['runs']['heads']['axis'] == 'Z'
    assert raw['analyses']['rmsd'] is False


def test_default_extension_is_discovered_without_registry_or_gui_edit(monkeypatch):
    monkeypatch.setitem(DEFAULTS['analyses']['rmsd'], 'new_precision', 0.125)
    spec = editor_schema()['properties']['analyses']['properties']['rmsd']['anyOf'][0]
    assert spec['properties']['new_precision']['default'] == 0.125
    assert spec['properties']['new_precision']['type'] == 'number'


def test_every_option_is_discoverable_and_untyped_values_explicitly_backend():
    # The accepted key tree is generated, including wildcard identities. Audit
    # leaves as well as top-level options so nested omissions cannot hide.
    schema = editor_schema()
    assert set(schema['properties']) == set(option_schema(DEFAULTS))
    def audit(node):
        if not node:
            return  # unstructured list items are labeled by their parent
        if not any(k in node for k in ('type', 'anyOf', 'enum')):
            assert node.get('x-mdscope-backend'), node
        for child in node.get('properties', {}).values():
            audit(child)
        if isinstance(node.get('additionalProperties'), dict):
            audit(node['additionalProperties'])
        for child in node.get('anyOf', []):
            audit(child)
        if node.get('items'):
            audit(node['items'])
    audit(deepcopy(schema))
