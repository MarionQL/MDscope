"""Exploratory patterns in saved pointwise evidence, without derived inference."""
import json
import re
from hashlib import sha256

import numpy as np
import pandas as pd

from ..contracts.statistics import RESIDUE_RESPONSE_PROFILE
from .evidence import canonical

_RESIDUE = re.compile(r'^(?P<chain>[^:]+):[A-Za-z]+(?P<resid>-?\d+)$')
_COLUMNS = ['pattern_id', 'pattern', 'system_1', 'system_2', 'identity',
            'n_scientific_families', 'n_measurements', 'member_evidence_ids',
            'exploratory', 'inference_status']


def detect_patterns(frame, settings, residue_axis=None):
    """Return findings-linked patterns; no region/derived confidence intervals.

    Metric families, rather than counts of correlated metrics or estimators,
    determine hotspot eligibility. All members remain available for inspection.
    """
    rows = []
    if frame.empty:
        return pd.DataFrame(columns=_COLUMNS)

    def emit(kind, group, identity):
        members = sorted(set(group.evidence_id))
        first = group.iloc[0]
        # Condition/descriptive rows have no contrast pair. pandas may
        # materialize those null fields as None, NaN or pd.NA; their scientific
        # identity is JSON null in every supported pandas version.
        system_1 = None if pd.isna(first.system_1) else first.system_1
        system_2 = None if pd.isna(first.system_2) else first.system_2
        key = canonical([kind, system_1, system_2, identity, members])
        rows.append(dict(pattern_id=sha256(key.encode()).hexdigest(), pattern=kind,
                         system_1=system_1, system_2=system_2,
                         identity=canonical(identity),
                         n_scientific_families=group.scientific_family.nunique(),
                         n_measurements=len(members), member_evidence_ids=canonical(members),
                         exploratory=True, inference_status='descriptive_pattern_no_aggregate_inference'))

    contrasts = frame.loc[frame.record_type.eq('contrast')].copy()
    supported = contrasts.loc[contrasts.pointwise_result.eq('excludes_reference')].copy()
    axes = {}
    mapped_systems = set()
    if residue_axis is not None:
        mapped_systems = set(residue_axis.system)
        axes = {(r.system, r.residue): int(r.topology_residue_index)
                for r in residue_axis.itertuples(index=False) if r.chain != "?"}
    residues = []
    for item in supported.to_dict('records'):
        identity = json.loads(item['observable'])
        found = _RESIDUE.fullmatch(str(identity.get('position_label', '')))
        if found and found['chain'] != '?' and RESIDUE_RESPONSE_PROFILE.match(item['metric']):
            residues.append({**item, 'chain': found['chain'], 'resid': int(found['resid']),
                             'direction': int(np.sign(item['estimate'])),
                             'topology_1': axes.get((item['system_1'], identity['position_label'])),
                             'topology_2': axes.get((item['system_2'], identity['position_label']))})
    residue = pd.DataFrame(residues)
    if not residue.empty:
        for key, group in residue.groupby(['system_1', 'system_2', 'chain', 'metric', 'estimator', 'direction'], sort=True):
            mapped = group.dropna(subset=['topology_1', 'topology_2']).sort_values('topology_1')
            if not mapped.empty:
                # Both systems must preserve adjacency. Display numbering can
                # skip or restart without defining a sequence boundary.
                blocks = (mapped.topology_1.diff().ne(1) | mapped.topology_2.diff().ne(1)).cumsum()
                for _, run in mapped.groupby(blocks):
                    if run.topology_1.nunique() >= settings['min_region_length']:
                        emit('contiguous_residue_response', run, dict(
                            chain=key[2], metric=key[3], direction=int(key[-1]),
                            topology_indices_1=run.topology_1.astype(int).tolist(),
                            topology_indices_2=run.topology_2.astype(int).tolist()))
            elif not {key[0], key[1]} <= mapped_systems:
                # Historical evidence generation may have no saved topology axis.
                group = group.sort_values('resid')
                blocks = group.resid.diff().ne(1).cumsum()
                for _, run in group.groupby(blocks):
                    if run.resid.nunique() >= settings['min_region_length']:
                        emit('contiguous_residue_response', run, dict(chain=key[2], metric=key[3],
                             direction=int(key[-1]), start=int(run.resid.min()), end=int(run.resid.max())))
        residue['label'] = residue.observable.map(lambda v: json.loads(v)['position_label'])
        for key, group in residue.groupby(['system_1', 'system_2', 'chain', 'resid', 'label'], sort=True):
            if group.scientific_family.nunique() >= settings['min_families']:
                emit('multimetric_residue_hotspot', group,
                     {'chain': key[2], 'resid': int(key[3]), 'position_label': key[4]})

    # Redistribution requires all three complementary states in the SAME contrast.
    dssp = contrasts.loc[contrasts.metric.isin(['dssp_helix_occupancy', 'dssp_sheet_occupancy', 'dssp_coil_occupancy'])].copy()
    if not dssp.empty:
        dssp['position_label'] = dssp.observable.map(lambda v: json.loads(v).get('position_label'))
        for key, group in dssp.groupby(['system_1', 'system_2', 'position_label'], sort=True):
            if len(group) != 3 or group.metric.nunique() != 3 or not np.isfinite(group.estimate).all():
                continue
            if (abs(group.estimate.sum()) <= 1e-6 and group.estimate.min() < 0 < group.estimate.max()
                    and group.pointwise_result.eq('excludes_reference').sum() >= 2):
                emit('complementary_secondary_structure', group, {'position_label': key[2]})

    interactions = supported.loc[supported.family.eq('interactions')].copy()
    if not interactions.empty:
        interactions['interaction_type'] = interactions.observable.map(lambda v: json.loads(v)['interaction_type'])
        for key, group in interactions.groupby(['system_1', 'system_2', 'interaction_type'], sort=True):
            emit('interaction_fingerprint', group, {'interaction_type': key[2]})
    for item in supported.to_dict('records'):
        identity = json.loads(item['observable'])
        if (item['analysis'] == 'lipid_enrichment' or identity.get('metric') == 'enrichment'):
            emit('spatial_shell_leaflet_enrichment', pd.DataFrame([item]), identity)
        if item['analysis'] == 'molecular_contacts' and ('cohort' in item['metric'] or 'region' in item['metric']):
            emit('region_cohort_contrast', pd.DataFrame([item]), identity)

    for item in frame.loc[frame.record_type.eq('descriptive') & frame.analysis.eq('molecular_contacts')].to_dict('records'):
        if np.isfinite(item['estimate']):
            emit('region_cohort_contrast', pd.DataFrame([item]), json.loads(item['observable']))

    # Occupancy measures persistence in sampled frames, not kinetic lifetime.
    conditions = frame.loc[frame.record_type.eq('condition') & frame.family.eq('interactions')].copy()
    for item in conditions.to_dict('records'):
        identity = json.loads(item['observable'])
        if identity['metric'] != 'occupancy' or not np.isfinite(item['estimate']):
            continue
        members = [item]
        label = ('persistent_frame_occupancy' if item['estimate'] >= settings['persistence_occupancy']
                 else 'transient_frame_occupancy')
        lifetime = settings['persistence_lifetime_ps']
        if lifetime is not None:
            candidates = conditions.loc[conditions.system.eq(item['system'])]
            for candidate in candidates.to_dict('records'):
                other = json.loads(candidate['observable'])
                if (other['interaction_type'] == identity['interaction_type'] and other['interaction'] == identity['interaction']
                        and other['metric'] == 'mean_lifetime_ps' and np.isfinite(candidate['estimate'])):
                    members.append(candidate)
                    label += '_long_lived' if candidate['estimate'] >= lifetime else '_short_lived'
        emit(label, pd.DataFrame(members), {**identity, 'system': item['system']})
    return pd.DataFrame(rows, columns=_COLUMNS).sort_values('pattern_id', ignore_index=True)
