"""Canonical primitive authoring constraints shared by validators and editor views."""
from .defaults import TAIL_PRESETS

DENSITY_MODES = ('number', 'mass')

def case_insensitive_choices(values):
    return {'anyOf': [{'enum': list(values)}, {'type': 'string', 'pattern': '^(' + '|'.join(''.join(f'[{c.lower()}{c.upper()}]' if c.isalpha() else c for c in name) for name in values) + ')$'}]}


SASA_ALGORITHMS = ('shrake_rupley', 'shrake-rupley', 'sr', 'lee_richards', 'lee-richards', 'lr')

# Rules apply to the raw YAML, before defaults and named-run inheritance. Null
# means inheritance only where explicitly supported; defaults are annotations.
OPTION_RULES = {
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
    'analyses.sasa.algorithm': case_insensitive_choices(SASA_ALGORITHMS),
    **{f'analyses.sasa.{key}': {'type': ['integer', 'null'], 'minimum': 1} for key in ('n_points', 'n_slices', 'n_threads')},
    'analyses.sasa.periodic': {'type': 'boolean'},
    'analyses.sasa.probe_radius_A': {'type': ['number', 'null'], 'exclusiveMinimum': 0},
    'analyses.membrane_order.tail_preset': {'enum': [None, *TAIL_PRESETS]},
}



def option_choices(path):
    return OPTION_RULES[path]['enum']
