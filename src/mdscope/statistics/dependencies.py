"""Content-verified family reuse for offline statistics generations.

A dependency receipt is local to an estimator family. Rendering and synthesis
settings are excluded; a source correction cannot invalidate unrelated families.
"""
import json
from copy import deepcopy
from pathlib import Path
import shutil

from ..contracts.outputs import SAVED_SCALAR_SOURCE_FILES
from .evidence import file_digest

_INPUTS = {
    'time_series': tuple(p for name, paths in SAVED_SCALAR_SOURCE_FILES.items() if name != 'lipid_contacts' for p in paths),
    'profiles': ('profiles/**/*', 'cache/**/*', 'raw/*rmsf*', 'raw/group_residues.parquet',
                 'extensions/**/*occlusion*', 'extensions/**/*interprotomer_residue*', 'extensions/hydration/**/*'),
    'interactions': ('interactions/**/*', 'summary/timeseries.parquet'),
    'solvation_rdfs': ('extensions/solvation/rdf.parquet',),
    'diffusion': ('summary/multi_origin_msd.parquet',),
    'coupling': ('summary/timeseries.parquet',),
    'lipid_contacts': ('extensions/lipid_contacts/matrix.parquet',),
}
_READERS = {
    'profiles': ('observables/rmsf.py', 'observables/density_1d.py', 'observables/structure_profiles.py',
                 'observables/hydration.py', 'observables/residue_membrane_distance.py',
                 'observables/membrane_order.py', 'mechanisms/protomer_contacts.py',
                 'mechanisms/residue_occlusion.py', 'statistics/residue_regions.py',
                 ),
    'diffusion': ('observables/multi_origin_msd.py', 'statistics/replicate_contrasts.py'),
    'coupling': ('statistics/replicate_contrasts.py',),
    'solvation_rdfs': ('statistics/replicate_contrasts.py',),
}


def family_dependencies(cfg, family, system_repouts):
    """Describe the saved inputs, method settings and code used by one family.

    Hashes identify file contents, not mere file existence. Synthesis and
    presentation options do not enter inference receipts.
    """
    from ..config import statistics_family_config
    from .dispatch import _ANALYZERS
    resolved = statistics_family_config(cfg, family)
    stats = dict(resolved.get('statistics', {})) if resolved else {}
    for key in ('synthesis', 'residue_response', 'residue_correlations', 'families', 'enabled'):
        stats.pop(key, None)
    selection = stats.pop('metric_selection', None)
    if selection is not None:
        stats['metric_selection'] = {family: selection[family]} if family in selection else {}
    if family in {'solvation_rdfs', 'diffusion', 'coupling'}:
        keep = {'bootstrap', 'bootstrap_draws', 'ci', 'seed', 'hierarchy', 'hypothesis_tests', 'metric_selection'}
        stats = {k:v for k,v in stats.items() if k in keep}
        if 'hypothesis_tests' in stats:
            stats['hypothesis_tests'] = {'design': stats['hypothesis_tests'].get('design','independent')}
    records = []
    for system, replicas in sorted(system_repouts.items()):
        for rep in sorted(map(Path, replicas)):
            paths = {p for pattern in _INPUTS[family] for p in rep.glob(pattern)
                     if p.is_file() and p.suffix in {'.parquet', '.npz', '.npy', '.json'}}
            records.extend((system, rep.name, p.relative_to(rep).as_posix(), file_digest(p)) for p in sorted(paths))
    package = Path(__file__).parent.parent
    module = _ANALYZERS[family][0]
    code_paths = [f'statistics/{module}.py', 'statistics/common.py', 'statistics/selection.py',
                  'contracts/statistics.py', 'config/__init__.py', *_READERS.get(family, ())]
    code = {p: file_digest(package / p) for p in code_paths if (package / p).is_file()}
    # Analysis selectors affect reader eligibility; unrelated producer settings
    # are already represented by their saved product content.
    readers = {
        'profiles': {'rmsf','sasa','dssp','density','membrane','membrane_order','hydration',
                     'residue_membrane_distance','residue_environment','protein_interface'},
        'time_series': {'lifetimes'}, 'coupling': {'coupling_screen'}, 'lipid_contacts': {'lipid_contacts'},
        'diffusion': {'membrane'}, 'solvation_rdfs': {'solvation'},
    }
    analyses = {k: v for k,v in cfg.get('analyses', {}).items() if k in readers.get(family,set())} 
    if family == 'profiles':
        from ..config.mechanisms import measurement_identity
        for owner in ('residue_environment','protein_interface'):
            if cfg.get('analyses',{}).get(owner,{}).get('enabled'):
                analyses[owner] = measurement_identity(cfg,owner)
    return deepcopy({'schema_version': 1, 'inputs': records, 'methods': stats,
            'reader_settings': analyses, 'estimator_code': code,
            'replicas': {s: sorted(p.name for p in paths) for s, paths in system_repouts.items()}})


def output_receipt(folder):
    return {p.relative_to(folder).as_posix(): file_digest(p) for p in sorted(Path(folder).rglob('*'))
            if p.is_file() and p.name != 'dependencies.json' and '.archives' not in p.relative_to(folder).parts
            and not p.name.startswith('residue_response')}


def reuse_family(source, destination, dependencies):
    """Copy verified family products only when dependencies and outputs agree.

    Missing, malformed or mismatched receipts return False; copying does
    not constitute a new statistical estimate.
    """
    path = source / 'dependencies.json'
    if not path.is_file():
        return False
    try:
        receipt = json.loads(path.read_text())
        # JSON normalizes tuple input records to lists.
        if receipt['dependencies'] != json.loads(json.dumps(dependencies)) or receipt['outputs'] != output_receipt(source):
            return False
    except (OSError, ValueError, KeyError):
        return False
    if source.resolve() != destination.resolve():
        shutil.copytree(source, destination, dirs_exist_ok=True, copy_function=shutil.copy2)
    return True
