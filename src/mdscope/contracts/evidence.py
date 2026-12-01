"""Saved-data evidence semantics, independent of inference and presentation."""
from copy import deepcopy
import math

CATEGORIES = (
    'adjusted_finding', 'pointwise_excludes_reference', 'includes_reference',
    'missing_uncertainty', 'descriptive',
)
DEFAULT_SYNTHESIS = {
    'enabled': True, 'alpha': .05, 'min_replicas': 2,
    'min_region_length': 3, 'min_families': 2,
    'persistence_occupancy': .2, 'persistence_lifetime_ps': None,
    'include_categories': ['adjusted_finding', 'pointwise_excludes_reference'],
    'max_ranked': None, 'family_rules': {},
    'sort_by': ['category_priority', 'n_replicates_min', 'evidence_id'],
}


def synthesis_settings(cfg):
    supplied = cfg.get('statistics', {}).get('synthesis', {})
    if not isinstance(supplied, dict) or set(supplied) - set(DEFAULT_SYNTHESIS):
        raise ValueError('statistics.synthesis contains unsupported options')
    result = {**deepcopy(DEFAULT_SYNTHESIS), **deepcopy(supplied)}
    if type(result['enabled']) is not bool:
        raise ValueError('synthesis.enabled must be boolean')
    for name in ('alpha', 'persistence_occupancy'):
        v = result[name]
        if type(v) not in (int, float) or not math.isfinite(v) or not 0 < v < 1:
            raise ValueError(f'synthesis.{name} must be between zero and one')
    for name in ('min_replicas', 'min_region_length', 'min_families'):
        if type(result[name]) is not int or result[name] < 2:
            raise ValueError(f'synthesis.{name} must be an integer >= 2')
    for name in ('max_ranked', 'persistence_lifetime_ps'):
        v = result[name]
        if v is not None and (type(v) not in (int, float) or not math.isfinite(v) or v <= 0):
            raise ValueError(f'synthesis.{name} must be null or positive')
    if result['max_ranked'] is not None and type(result['max_ranked']) is not int:
        raise ValueError('synthesis.max_ranked must be an integer')
    for name, allowed in (('include_categories', set(CATEGORIES)),
                          ('sort_by', {'category_priority', 'n_replicates_min', 'evidence_id', 'analysis', 'scientific_family'})):
        v = result[name]
        if not isinstance(v, list) or not v or len(set(v)) != len(v) or not set(v) <= allowed:
            raise ValueError(f'synthesis.{name} contains unsupported or duplicate values')
    rules = result['family_rules']
    if not isinstance(rules, dict) or any(not isinstance(k, str) or not k or not isinstance(v, str) or not v for k, v in rules.items()):
        raise ValueError('synthesis.family_rules must map metric glob patterns to family names')
    return result


def interval_result(low, high, reference=0.):
    """Pointwise bounds only; population support is a separate contract."""
    try:
        valid = all(math.isfinite(v) for v in (low, high, reference)) and low <= high
    except TypeError:
        valid = False
    if not valid:
        return 'missing_uncertainty'
    return 'excludes_reference' if low > reference or high < reference else 'includes_reference'
