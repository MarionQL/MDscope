"""Explicit adapters for saved derived products without supported joint inference.

Intervals on state-conditioned endpoints are not reinterpreted as selective
inference. Keep the saved diagnostics and expose these observations separately.
"""
import json
from hashlib import sha256

import numpy as np
import pandas as pd

from .evidence import canonical, file_digest
from ..contracts.statistics import saved_metric_unit, verified_unit

_SOURCES = (
    ('ceramide_scaffold/condition_comparisons.parquet', 'molecular_contacts',
     ('region','leaflet','moiety','metric','cohort_1','cohort_2'), 'difference_system2_minus_system1', 'fraction'),
    ('../shared_states/full_population_comparisons.parquet', 'shared_states',
     ('state',), 'difference_system2_minus_system1', 'fraction'),
    ('../shared_states/matched_population_comparisons.parquet', 'shared_states',
     ('state',), 'difference_system2_minus_system1', 'fraction'),
    ('../shared_states/state_conditioned_nxip_comparisons.parquet', 'shared_states',
     ('chain','state','endpoint'), 'difference_system1_minus_system0', 'endpoint-defined'),
)


def descriptive_rows(dest, manifest, cfg):
    rows, inventory = [], []
    model_path = dest / '../shared_states/model.json'
    model_identity = None
    if model_path.is_file():
        model = json.loads(model_path.read_text())
        required = {'features','n_states','scaler_median','scaler_sd','centroids_standardized'}
        if required <= model.keys():
            identity = {k:model[k] for k in (*sorted(required),'feature_sources','alignment','scaling') if k in model}
            model_identity = sha256(canonical(identity).encode()).hexdigest()
        inventory.append({'family':'shared_states','record_type':'model','path':'../shared_states/model.json',
                          'sha256':file_digest(model_path),'rows':None})
    for relative, owner, keys, value, unit in _SOURCES:
        if owner == 'molecular_contacts' and manifest.get('derived',{}).get('ceramide_scaffold') != 'complete':
            continue
        if owner == 'shared_states' and not cfg.get('analyses',{}).get('shared_states',{}).get('enabled',False):
            continue
        path = dest / relative
        if not path.is_file():
            continue
        frame = pd.read_parquet(path)
        inventory.append({'family': owner, 'record_type': 'descriptive', 'path': relative,
                          'sha256':file_digest(path), 'rows':len(frame)})
        for item in frame.to_dict('records'):
            identity = {k: item.get(k) for k in keys}
            # Convert nullable chemical identities to explicit JSON nulls.
            identity = {k: None if pd.isna(v) else v for k,v in identity.items()}
            left, right = (item.get('system_0'),item.get('system_1')) if 'system_0' in item else (item.get('system_1'),item.get('system_2'))
            counts = ((item.get('n_replicates_0'),item.get('n_replicates_1')) if 'system_0' in item
                      else (item.get('n_replicates_1'),item.get('n_replicates_2')))
            observable = canonical(identity)
            key = canonical([relative,observable,left,right])
            units = saved_metric_unit(str(identity.get('endpoint',identity.get('metric',''))),unit)
            rows.append(dict(evidence_id=sha256(key.encode()).hexdigest(), family=owner,
                analysis=owner, scientific_family='molecular_cohort' if owner=='molecular_contacts' else 'shared_state',
                measurement_definition=canonical(manifest.get('measurement_definitions',{}).get(owner,
                    {'analysis':cfg.get('analyses',{}).get(owner,{}),'selections':cfg.get('selections',{})})),
                shared_model_identity=model_identity if owner=='shared_states' else None,
                metric=identity.get('metric',identity.get('endpoint','state_population')),
                observable=observable,estimator='saved_descriptive',record_type='descriptive',
                system=None,replicate=None,system_1=left,system_2=right,
                units=units,units_verified=verified_unit(units),estimate=item.get(value,np.nan),ci_low=np.nan,ci_high=np.nan,
                ci_level=np.nan,ci_method=None,ci_status='no_joint_inference',reference_value=np.nan,
                p_value=np.nan,q_value=np.nan,multiple_testing='none',support_status=item.get('status','descriptive'),
                n_replicates_min=min((v if v is not None else 0) for v in counts),
                n_replicates_1=counts[0],n_replicates_2=counts[1],
                source_table=relative,saved_diagnostics=json.dumps(item,sort_keys=True,default=str),
                min_attainable_p=np.nan,p_resolution_kind='not_tested',
                evidence_category='descriptive',pointwise_result='not_tested',adjusted_supported=False,
                category_priority=1))
    return rows, inventory
