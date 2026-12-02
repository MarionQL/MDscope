"""Deterministic persisted schemas used by accepted table tests."""
import json
import numpy as np
import pandas as pd

def fixture(root):
    folder = root / 'project_summary/statistics/profiles'
    folder.mkdir(parents=True)
    (folder.parent / 'manifest.json').write_text(json.dumps({
        'status': 'complete', 'methods': {}, 'families': {'profiles': 'enabled'}}))
    rows, conditions = [], []
    for species, tails in [('POPC', ['sn1', 'sn2']), ('PSM', ['n_acyl', 'sphingosine'])]:
        for tail in tails:
            for leaf in ['', '__lower', '__upper']:
                profile = f'lipid_order__{species}__{tail}{leaf}'
                for position in range(45):
                    for a, b in [('A', 'B'), ('A', 'C')]:
                        rows.append(dict(profile=profile, position=position, position_label=str(position),
                                         system_1=a, system_2=b, difference_system2_minus_system1=.03,
                                         difference_ci_low=1e-12 if position else 0.,
                                         difference_ci_high=.1, probability_difference_gt_0=.98,
                                         p_value=.01, q_value=np.nan if position == 2 else .04))
                    for system, n in [('A', 3), ('B', 2), ('C', 1)]:
                        conditions.append(dict(profile=profile, position=position, position_label=str(position),
                                               system=system, mean=.2, mean_ci_low=.1,
                                               mean_ci_high=.3, n_replicates=n))
    pd.DataFrame(rows).to_parquet(folder / 'system_comparisons.parquet')
    pd.DataFrame(conditions).to_parquet(folder / 'system_profiles.parquet')
    cfg = {'plots': {'enabled': True, 'table_reports_pdf': True, 'bootstrap_tables': False},
           'statistics': {'enabled': True}, 'analyses': {}}
    return cfg, folder


def small_fixture(root):
    folder = root / 'project_summary/statistics/time_series'
    folder.mkdir(parents=True)
    (folder.parent / 'manifest.json').write_text(json.dumps({'status': 'complete', 'methods': {}}))
    rows = []
    for group in ['chain_A', 'chain_B']:
        rows.append(dict(metric='rmsd_A', group=group, system_1='A', system_2='B',
                         mean_difference_system2_minus_system1=.1, mean_difference_ci_low=0.,
                         mean_difference_ci_high=.2, median_difference_ci_low=-1e-12,
                         median_difference_ci_high=-1e-14, mean_q_value=np.nan, median_q_value=.01))
    pd.DataFrame(rows).to_parquet(folder / 'system_comparisons.parquet')
    pd.DataFrame([dict(metric='rmsd_A', group=g, system=s, mean=v, mean_ci_low=v-.1,
                       mean_ci_high=v+.1, n_replicates=n)
                  for g, v in [('chain_A', 1.), ('chain_B', 2.)]
                  for s, n in [('A', 3), ('B', 2)]]).to_parquet(folder / 'system_statistics.parquet')
    cfg = {'plots': {'enabled': True, 'bootstrap_tables': False, 'table_reports_pdf': True}}
    return cfg, folder

