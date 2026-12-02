"""Small configuration fixtures; production validation/planning remain the oracle."""
from pathlib import Path
import yaml
from mdscope.config import DEFAULTS, resolve_config
from mdscope.config_schema import option_schema
from mdscope.contracts.statistics import STATISTICS_FAMILIES
from mdscope.planning import build_plan


def disabled_document():
    return {'project': {'name': DEFAULTS['project']['name'], 'output': DEFAULTS['project']['output']},
        'systems': {'condition1': {'topology': 'topology.tpr', 'replicates': [
            {'label': 'rep1', 'plot_label': 'Rep 1', 'trajectory': 'rep1.xtc'}]}},
        'selections': {'groups': {}},
        'analyses': {name: {'enabled': False} for name in option_schema(DEFAULTS)['analyses']},
        'statistics': {'enabled': False, 'metric_selection': {family: [] for family in STATISTICS_FAMILIES}},
        'plots': {'enabled': False, 'include': []}}


def rmsd_document():
    doc = disabled_document()
    doc['analyses']['rmsd']['enabled'] = True
    return doc


def load_document(text):
    raw = yaml.safe_load(text)
    resolve_config(raw)
    return raw


def document_plan(document, base):
    cfg = resolve_config(document, base=Path(base))
    return yaml.safe_dump(document, sort_keys=False, allow_unicode=True), build_plan(cfg, Path(base)/'analysis.yaml')


def topology_preflight(document, base):
    from mdscope.pipeline.preflight import validate_selections
    return validate_selections(resolve_config(document, base=Path(base)), Path(base))
