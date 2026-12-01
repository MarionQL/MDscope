"""Selective reuse, source corrections and corrupt-output recovery."""
import json

import pandas as pd

from mdscope.contracts.statistics import STATISTICS_FAMILIES
from mdscope.core.persistence import atomic_json
from mdscope.statistics.dependencies import family_dependencies, output_receipt, reuse_family


def test_dependencies_exclude_rendering_and_other_families(tmp_path):
    cfg={'statistics':{'families':{},'synthesis':{'alpha':.05}},'analyses':{}}
    rep=tmp_path/'A/r1';(rep/'summary').mkdir(parents=True)
    pd.DataFrame({'time_ps':[0.,1.],'rmsd_A':[1.,2.]}).to_parquet(rep/'summary/timeseries.parquet')
    systems={'A':[rep]}
    before=family_dependencies(cfg,'time_series',systems)
    cfg['statistics']['synthesis']['alpha']=.01
    cfg['statistics']['families']['profiles']=False
    cfg['plots']={'enabled':True}
    assert before==family_dependencies(cfg,'time_series',systems)
    (rep/'extensions/solvation').mkdir(parents=True)
    pd.DataFrame({'g_bulk':[2.]}).to_parquet(rep/'extensions/solvation/rdf.parquet')
    assert before==family_dependencies(cfg,'time_series',systems)
    solvation=family_dependencies(cfg,'solvation_rdfs',systems)
    pd.DataFrame({'g_bulk':[3.]}).to_parquet(rep/'extensions/solvation/rdf.parquet')
    assert solvation!=family_dependencies(cfg,'solvation_rdfs',systems)
    assert before==family_dependencies(cfg,'time_series',systems)


def test_reuse_verifies_outputs_and_preserves_timestamps(tmp_path):
    source=tmp_path/'source';source.mkdir()
    product=source/'system_comparisons.parquet'
    pd.DataFrame({'estimate':[1.]}).to_parquet(product)
    dependencies={'schema_version':1,'inputs':[]}
    atomic_json(source/'dependencies.json',{'dependencies':dependencies,'outputs':output_receipt(source)})
    target=tmp_path/'target'
    assert reuse_family(source,target,dependencies)
    assert (target/product.name).stat().st_mtime_ns==product.stat().st_mtime_ns
    product.write_bytes(b'corrupt')
    assert not reuse_family(source,tmp_path/'other',dependencies)
    assert not (tmp_path/'other').exists()


def test_dispatch_reuses_only_unchanged_family(tmp_path,monkeypatch):
    from mdscope.statistics.dispatch import analyze_project
    from mdscope.statistics import time_series, profiles
    cfg={'progress':{'enabled':False},'statistics':{'families':{k:False for k in STATISTICS_FAMILIES}},'analyses':{}}
    cfg['statistics']['families'].update(time_series=True,profiles=True)
    rep=tmp_path/'A/r1';(rep/'summary').mkdir(parents=True)
    pd.DataFrame({'time_ps':[0.,1.],'rmsd_A':[1.,2.]}).to_parquet(rep/'summary/timeseries.parquet')
    calls=[]
    def scalar(*args): calls.append('time_series')
    def profile(*args): calls.append('profiles')
    monkeypatch.setattr(time_series,'analyze_time_series',scalar)
    monkeypatch.setattr(profiles,'analyze_profiles',profile)
    analyze_project(cfg,tmp_path,{'A':[rep]})
    assert calls==['time_series','profiles']
    calls.clear()
    staged=tmp_path/'generation'
    analyze_project(cfg,tmp_path,{'A':[rep]},output_root=staged)
    assert calls==[]
    manifest=json.loads((staged/'project_summary/statistics/manifest.json').read_text())
    assert manifest['reuse']=={'time_series':'reused','profiles':'reused'}
    pd.DataFrame({'time_ps':[0.,1.],'rmsd_A':[5.,6.]}).to_parquet(rep/'summary/timeseries.parquet')
    analyze_project(cfg,tmp_path,{'A':[rep]},output_root=tmp_path/'changed')
    assert calls==['time_series']


def test_derived_screen_refresh_does_not_invalidate_primary_inference(tmp_path):
    from mdscope.statistics.residue_response import refresh_residue_response
    from mdscope.statistics.dependencies import family_dependencies
    cfg={'statistics':{'residue_response':{'enabled':False}},'analyses':{}}
    before=family_dependencies(cfg,'profiles',{})
    refresh_residue_response(tmp_path,cfg,{})
    cfg['statistics']['residue_response']={'enabled':True,'min_length':99}
    assert before==family_dependencies(cfg,'profiles',{})
    refresh_residue_response(tmp_path,cfg,{})
    manifest=json.loads((tmp_path/'residue_response_manifest.json').read_text())
    assert manifest['settings']['min_length']==99
    assert manifest['status']=='no_eligible_data'
    cfg['statistics']['residue_response']['enabled']=False
    refresh_residue_response(tmp_path,cfg,{})
    assert json.loads((tmp_path/'residue_response_manifest.json').read_text())['status']=='disabled'


def test_lifetime_episode_gap_is_consumed_dependency():
    cfg={'statistics':{},'analyses':{'lifetimes':{'gap_factor':1.5}}}
    before=family_dependencies(cfg,'time_series',{})
    cfg['analyses']['lifetimes']['gap_factor']=2.5
    assert before!=family_dependencies(cfg,'time_series',{})


def test_corrupt_or_corrected_screen_refreshes_without_primary_inference(tmp_path):
    from mdscope.statistics.residue_response import refresh_residue_response
    cfg={'statistics':{'residue_response':{'enabled':True}},'analyses':{}}
    refresh_residue_response(tmp_path,cfg,{})
    manifest=tmp_path/'residue_response_manifest.json'
    record=json.loads(manifest.read_text())
    stale=tmp_path/'residue_response_matrix.parquet'
    stale.write_bytes(b'corrupt')
    refresh_residue_response(tmp_path,cfg,{})
    assert not stale.exists()
    record=json.loads(manifest.read_text());record['receipt']['code_sha256']='old implementation'
    manifest.write_text(json.dumps(record))
    refresh_residue_response(tmp_path,cfg,{})
    assert json.loads(manifest.read_text())['receipt']['code_sha256']!='old implementation'
