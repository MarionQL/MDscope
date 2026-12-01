"""Offline evidence smoke on saved decomposed SDC4 products.

Usage: python tests/real_data/real_evidence_synthesis.py --input SAVED --output NEW
SAVED contains carb/ and nocarb/ extension/cache products from the decomposition
reference audit. No trajectory file is opened. Short data cannot establish
production convergence or condition-level inference with one replica per system.
"""
from pathlib import Path
from copy import deepcopy
import argparse
import json
import shutil
import MDAnalysis as mda
import pandas as pd
from mdscope.config import DEFAULTS
from mdscope.contracts.outputs import MECHANISM_ANALYSES
from mdscope.contracts.statistics import STATISTICS_FAMILIES
from mdscope.pipeline.runner import summarize_replicate
from mdscope.statistics.dispatch import analyze_project
from mdscope.reporting.report import generate_report

parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--input',type=Path,required=True)
parser.add_argument('--output',type=Path,required=True)
args=parser.parse_args()
source=args.input.resolve()
output=args.output.resolve()
if output.exists():
    raise ValueError('Use a new output directory to preserve previous evidence')
def forbidden(*args,**kwargs):
    raise AssertionError('Saved-data synthesis attempted to open a trajectory')
mda.Universe=forbidden
cfg=deepcopy(DEFAULTS)
cfg['progress']['enabled']=False
cfg['statistics'].update(bootstrap_draws=100,families={k:k in {'time_series','profiles'} for k in STATISTICS_FAMILIES})
for name in cfg['analyses']:
    cfg['analyses'][name]['enabled']=name in MECHANISM_ANALYSES
systems={}
for system in ('carb','nocarb'):
    replica=output/system/'rep1'
    replica.mkdir(parents=True)
    for folder in ('extensions','cache'):
        shutil.copytree(source/system/folder,replica/folder)
    summarize_replicate(replica,cfg)
    systems[system]=[replica]
analyze_project(cfg,output,systems)
generate_report(output/'project_summary/statistics')
frame=pd.read_parquet(output/'project_summary/statistics/evidence/findings.parquet')
assert not frame.empty
replicas=pd.read_parquet(output/'project_summary/statistics/time_series/replicate_statistics.parquet')
import numpy as np
for row in replicas.itertuples(index=False):
    if pd.isna(row.group):
        trace=pd.read_parquet(output/row.system/row.replicate/'summary/timeseries.parquet')
        if row.metric in trace:
            np.testing.assert_allclose(row.mean,trace[row.metric].mean(),rtol=1e-12,atol=1e-12)

assert not frame.evidence_category.isin(['pointwise_excludes_reference','adjusted_finding']).any()
print(json.dumps({'saved_source':str(source),'n_replicas':2,'frames_each':3,
                  'facts':len(frame),'analyses':sorted(frame.analysis.unique()),
                  'categories':frame.evidence_category.value_counts().to_dict(),
                  'trajectory_reads':0,'limitation':'one replica/condition; no inferential findings'},indent=2))
