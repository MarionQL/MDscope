"""Preserve the completed-statistics boundary when inputs change."""
import pandas as pd
import pytest


from mdscope.statistics.manifest import statistics_status
from mdscope.statistics.dispatch import analyze_project


def test_inputs_changed_during_statistics_leave_an_incomplete_manifest(tmp_path, monkeypatch):
    import mdscope.statistics.profiles as statistics
    rep = tmp_path / 'condition/rep1'
    (rep / 'summary').mkdir(parents=True)
    pd.DataFrame({'time_ps': [0., 10., 20.], 'rmsd_A': [1., 2., 3.]}).to_parquet(rep / 'summary/timeseries.parquet')
    cfg = {'project': {'name': 'qa'}, 'systems': {'condition': {'replicates': [{'label': 'rep1'}]}},
           'statistics': {'enabled': True}}
    paths = {'condition': [rep]}
    cfg['statistics']['bootstrap_draws']=20
    source=paths['condition'][0]/'summary/timeseries.parquet'
    def change_input(*args):
        data=pd.read_parquet(source);data['rmsd_A']+=20.;data.to_parquet(source)
    monkeypatch.setattr(statistics,'analyze_profiles',change_input)
    with pytest.raises(RuntimeError,match='inputs changed'):
        analyze_project(cfg,tmp_path,paths)
    assert statistics_status(cfg,tmp_path,'time_series')=='incomplete'
