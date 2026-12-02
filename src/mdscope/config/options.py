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
    'statistics.block.tau_multiplier': {'type': 'number', 'exclusiveMinimum': 0},
    'statistics.block.max_acf_lag': {'type': ['integer', 'null'], 'minimum': 1},
    'statistics.hypothesis_tests.permutation_draws': {'type': 'integer', 'minimum': 100},
    'statistics.hypothesis_tests.exact_max_assignments': {'type': 'integer', 'minimum': 1},
    'statistics.interaction_progress_every': {'type': 'integer', 'minimum': 1},
    'statistics.residue_response.min_length': {'type': 'integer', 'minimum': 2},
    'statistics.residue_response.minimum_cosine': {'type': 'number', 'minimum': 0, 'maximum': 1},
    'statistics.residue_correlations.min_frames': {'type': 'integer', 'minimum': 3},
    'statistics.scalar_window_ps': {'type': ['array', 'null'], 'minItems': 2, 'maxItems': 2, 'items': {'type': 'number'}},
    'statistics.matched_window_ps': {'anyOf': [{'enum': ['auto', None]}, {'type': 'array', 'minItems': 2, 'maxItems': 2, 'items': {'type': 'number'}}]},
    **{f'statistics.adaptive_hierarchy.{key}': {'type': 'integer', 'minimum': 1} for key in ('min_draws', 'max_draws', 'batch_size', 'stable_checks')},
    **{f'statistics.adaptive_hierarchy.{key}': {'type': 'number', 'minimum': 0} for key in ('absolute_tolerance', 'relative_tolerance')},
    'analyses.solvation.preset': {'enum': ['standard', 'detailed', 'kinetics']},
    'analyses.sasa.algorithm': case_insensitive_choices(SASA_ALGORITHMS),
    **{f'analyses.sasa.{key}': {'type': ['integer', 'null'], 'minimum': 1} for key in ('n_points', 'n_slices', 'n_threads')},
    'analyses.sasa.periodic': {'type': 'boolean'},
    'analyses.sasa.probe_radius_A': {'type': ['number', 'null'], 'exclusiveMinimum': 0},
    'analyses.membrane_order.tail_preset': {'enum': [None, *TAIL_PRESETS]},
}



def option_choices(path):
    return OPTION_RULES[path]['enum']
