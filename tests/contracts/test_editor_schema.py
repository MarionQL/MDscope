"""Independent JSON Schema and runtime checks for raw user authoring forms."""
from copy import deepcopy
import json
from pathlib import Path

from jsonschema import Draft7Validator
import pytest
import yaml

from mdscope.config import DEFAULTS, resolve_config
from mdscope.config.editor import editor_schema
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
    cfg = resolve_config(raw)
    assert resolve_config(cfg) == cfg


@pytest.mark.parametrize('section,value', [
    ('trajectory', {'stride': 0}), ('trajectory', {'stride': True}),
    ('trajectory', {'chunk_frames': 'many'}), ('trajectory', {'strdie': 2}),
    ('analyses', {'rmsd': 'yes'}), ('analyses', {'density_1d': {'enabled': True, 'axis': 'q', 'selections': {'x': 'all'}}}),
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


@pytest.mark.parametrize('section, value', [
    ('statistics', {'metric_selection': None}), ('statistics', {'block': None}),
    ('statistics', {'hypothesis_tests': None}), ('statistics', {'bootstrap_draws': 100.0}),
    ('analyses', {'sasa': {'runs': None}}), ('selections', {'groups': None}),
    ('analyses', {'lipid_enrichment': {'shell_edges_A': [0, 2.5, 5]}}),
    ('analyses', {'sasa': {'enabled': True, 'algorithm': 'sR'}}),
])
def test_supported_backend_forms_remain_editor_valid(section, value):
    raw = {**document(), section: value}
    Draft7Validator(editor_schema()).validate(raw)
    resolve_config(raw)


@pytest.mark.parametrize('section,value', [
    ('analyses', {'sasa': {'enabled': True, 'n_points': 0}}),
    ('analyses', {'density_1d': {'enabled': True, 'selections': {'x': {'selection': 'all', 'mode': 'bogus'}}}}),
    ('statistics', {'metric_selection': {'profiles': [{'profile': 'rmsf', 'inference': 'yes', 'ci': 'yes'}]}}),
])
def test_expressible_optional_errors_have_editor_diagnostics(section, value):
    raw = {**document(), section: value}
    assert list(Draft7Validator(editor_schema()).iter_errors(raw))
    with pytest.raises(ValueError):
        resolve_config(raw)


@pytest.mark.parametrize('section,value', [
    ('analyses', {'shared_states': {'n_states': 0}}),
    ('analyses', {'shared_states': {'training_frames_per_replicate': 1}}),
    ('statistics', {'block': {'tau_multiplier': 0}}),
    ('statistics', {'hypothesis_tests': {'permutation_draws': 0}}),
    ('statistics', {'residue_response': {'min_length': 1}}),
    ('statistics', {'residue_response': {'minimum_cosine': 2}}),
    ('statistics', {'residue_correlations': {'min_frames': 2}}),
])
def test_adjacent_scalar_boundaries_agree(section, value):
    raw = {**document(), section: value}
    assert list(Draft7Validator(editor_schema()).iter_errors(raw))
    with pytest.raises(ValueError):
        resolve_config(raw)


def test_describe_uses_canonical_estimator_definitions():
    from mdscope.authoring import describe_analysis
    from mdscope.contracts.measurements import estimator_definition

    listed = describe_analysis()["estimators"]
    assert len(listed) == 49
    definition = estimator_definition("area_per_lipid")
    assert listed[definition.id]["group_axes"] == ("leaflet",)
    assert listed[definition.id]["units"] == definition.units


def test_yaml_loader_rejects_literal_duplicate_runs_and_preserves_merges(tmp_path):
    from mdscope.config import load_config
    from mdscope.config.runs import measurement_requests

    path = tmp_path / "named.yaml"
    path.write_text("""
systems:
  sample: {topology: topology.pdb, replicates: [replica.dcd]}
analyses:
  sasa:
    runs:
      surface: {target_selection: protein}
      surface: {enabled: false}
""")
    with pytest.raises(ValueError, match="duplicate key 'surface'"):
        load_config(path, check_paths=False)
    path.write_text("""
systems:
  sample: {topology: topology.pdb, replicates: [replica.dcd]}
analyses:
  sasa:
    runs:
      surface: &surface {target_selection: protein, probe_radius_A: 1.5}
      alternate: {<<: *surface, probe_radius_A: 1.7}
      disabled: false
""")
    requests = measurement_requests(load_config(path, check_paths=False))
    assert [item.key.run_id for item in requests] == ["surface", "alternate"]
    assert requests[0].key.scientific_id != requests[1].key.scientific_id
    assert not (tmp_path / "mdscope_results").exists()
