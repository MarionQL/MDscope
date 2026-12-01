"""Strict composition of independently finalized saved statistical projects."""
from pathlib import Path
import tempfile
import re
import math

import pandas as pd

from ..contracts.evidence import synthesis_settings
from ..core.persistence import atomic_json, atomic_parquet, publish_directory
from .evidence import canonical, file_digest, normalize_products, ranked_findings
from .patterns import detect_patterns


def _context(manifest):
    if not manifest.get('measurement_definitions'):
        raise ValueError('Saved-project integration requires verified measurement definitions and provenance')
    provenance = manifest.get('numerical_provenance')
    population = manifest.get('replica_population')
    if not population or not provenance or set(provenance) != set(population):
        raise ValueError('Saved-project integration requires verified numerical provenance and replica populations')
    replicas = {}
    for system, labels in population.items():
        if len(set(labels)) != len(labels) or set(provenance[system]) != set(labels):
            raise ValueError('Inconsistent saved replica population')
        replicas[system] = {}
        for label in sorted(labels):
            info = provenance[system][label]
            required = {'schema_version','condition','replica','topology_sha256','trajectory_source','time_grids','base_units'}
            if not isinstance(info, dict) or not required <= set(info) or not info['time_grids']:
                raise ValueError(f'Unverified numerical provenance: {system}/{label}')
            source = info['trajectory_source']
            if (info['schema_version'] != 1 or not isinstance(info['topology_sha256'], str)
                    or re.fullmatch(r'[0-9a-f]{64}', info['topology_sha256']) is None
                    or not isinstance(source, dict) or set(source) != {'path','size','mtime_ns'}
                    or not isinstance(source['path'],str) or not Path(source['path']).is_absolute()
                    or type(source['size']) is not int or source['size'] <= 0
                    or type(source['mtime_ns']) is not int or source['mtime_ns'] <= 0
                    or info['base_units'] != {'time':'ps','length':'angstrom'}):
                raise ValueError(f'Unknown or unsupported numerical provenance: {system}/{label}')
            for grid in info['time_grids'].values():
                if (not isinstance(grid,dict) or type(grid.get('n_times')) is not int or grid['n_times'] < 1
                        or not isinstance(grid.get('time_grid_sha256'),str)
                        or re.fullmatch(r'[0-9a-f]{64}',grid['time_grid_sha256']) is None
                        or any(type(grid.get(k)) not in (int,float) or not math.isfinite(grid[k]) for k in ('start_ps','end_ps'))
                        or grid['start_ps'] > grid['end_ps']):
                    raise ValueError('Unknown or invalid sampling provenance')
            if info['condition'] != system or info['replica'] != label:
                raise ValueError('Contradictory condition/replica provenance')
            # Analysis-specific grid files need not overlap across projects;
            # every grid must describe the same sampled trajectory population.
            grids = sorted({(v['n_times'],v['time_grid_sha256'],v['start_ps'],v['end_ps'])
                            for v in info['time_grids'].values()})
            replicas[system][label] = {k: info[k] for k in ('topology_sha256','trajectory_source','base_units')}
            replicas[system][label]['grids'] = grids
    methods = {k: v for k,v in manifest.get('methods',{}).items()
               if k not in {'synthesis','metric_selection','families','residue_response','residue_correlations'}}
    return {'replicas': replicas, 'methods': methods}


def integrate_projects(projects, output, cfg=None):
    """Combine compatible saved estimates; never pool replicas or rerun inference.

    Exact duplicate identities must carry identical scientific values. Sources
    with different topology, replica populations, sampling or methods are rejected.
    Unknown provenance is a hard error, rather than permission to relabel data.
    """
    output = Path(output).resolve()
    projects = sorted({Path(p).resolve() for p in projects})
    if not projects:
        raise ValueError('At least one saved statistics project is required')
    frames, sources, context = [], [], None
    for source in projects:
        if not (source / 'manifest.json').is_file():
            source = source / 'project_summary/statistics'
        if output == source or source.is_relative_to(output) or output.is_relative_to(source):
            raise ValueError('Integrated evidence must be outside source statistics directories')
        from .manifest import read_statistics_manifest
        facts = read_statistics_manifest(source / 'manifest.json')
        if not facts.complete:
            raise ValueError('Saved-project integration requires completed published statistics')
        manifest = facts.payload
        current = _context(manifest)
        if context is not None and current != context:
            raise ValueError('Incompatible topology identities, conditions, replicas, sampling, units or inference conventions')
        context = current
        frame, inventory, _ = normalize_products(source, cfg)
        if not frame.empty:
            if not frame.units_verified.all():
                raise ValueError('Saved-project integration requires verified observable units')
            if (frame.analysis.eq('shared_states').any() and
                    ('shared_model_identity' not in frame or frame.loc[frame.analysis.eq('shared_states'),'shared_model_identity'].isna().any())):
                raise ValueError('Shared-state integration requires a verified fitted-model identity')
            owners = set(frame.analysis) - {'unmapped'}
            if not owners <= set(manifest['measurement_definitions']):
                raise ValueError('Unknown measurement definition in saved-project integration')
        frame['source_project'] = str(source)
        frames.append(frame)
        sources.append({'project': str(source), 'manifest_sha256': file_digest(source/'manifest.json'), 'products': inventory})
    frame = pd.concat(frames,ignore_index=True)
    if not frame.empty:
        # Provenance paths and optional diagnostic verbosity are not estimates.
        compare = [c for c in frame.columns if c not in {'source_table','saved_diagnostics','source_project'}]
        for _, duplicate in frame.loc[frame.evidence_id.duplicated(False)].groupby('evidence_id'):
            if len(duplicate[compare].drop_duplicates()) != 1:
                raise ValueError('Conflicting saved estimates for the same evidence identity')
        lineage = frame.groupby('evidence_id').source_project.agg(lambda paths:canonical(sorted(set(paths)))).to_dict()
        frame = frame.drop_duplicates('evidence_id').drop(columns='source_project').sort_values('evidence_id',ignore_index=True)
        frame['source_projects'] = frame.evidence_id.map(lineage)
    settings = synthesis_settings(cfg or {'statistics': {'synthesis': sources and manifest.get('methods',{}).get('synthesis',{})}})
    output.parent.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(prefix='.evidence-',dir=output.parent) as temporary:
        generation = Path(temporary)/'evidence'
        atomic_parquet(generation/'findings.parquet',frame)
        atomic_parquet(generation/'ranked_findings.parquet',ranked_findings(frame,settings))
        atomic_parquet(generation/'patterns.parquet',detect_patterns(frame,settings))
        if not frame.empty:
            for analysis, table in frame.groupby('analysis',sort=True):
                if not analysis.replace('_','').isalnum():
                    raise ValueError('Invalid saved analysis owner')
                atomic_parquet(generation/'families'/f'{analysis}.parquet',table)
        atomic_json(generation/'manifest.json',{'schema_version':1,'status':'complete','sources':sources,
                    'context':context,'settings':settings,'combination':'saved estimates; no new inference or global multiple-testing correction'})
        with publish_directory(generation,output,output.parent/'.archives/evidence','previous'):
            pass
    return output
