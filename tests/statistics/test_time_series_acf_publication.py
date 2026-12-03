"""ACF publication keeps exact axes/values and bounded staging under failure."""
from copy import deepcopy

import numpy as np
import pandas as pd
import pytest

from mdscope.config import DEFAULTS
from mdscope.statistics import time_series as ts


def inputs(root):
    paths = {'a': [], 'b': []}
    for system, lengths in [('a', [9, 13]), ('b', [11])]:
        for replica, n in enumerate(lengths):
            rep = root/system/f'rep{replica}'
            (rep/'summary').mkdir(parents=True)
            t = np.arange(n)*.125
            pd.DataFrame({'time_ps': t, 'zero': np.zeros(n),
                          'x': np.sin(np.arange(n)) + replica,
                          'missing': [np.nan]*n}).to_parquet(rep/'summary/timeseries.parquet')
            pd.DataFrame({'time_ps': t, 'group': 'P', 'x': np.cos(np.arange(n))}).to_parquet(
                rep/'summary/group_timeseries.parquet')
            paths[system].append(rep)
    cfg = deepcopy(DEFAULTS)
    cfg['progress']['enabled'] = False
    cfg['statistics']['bootstrap_draws'] = 17
    cfg['statistics']['hypothesis_tests']['enabled'] = False
    return cfg, paths


def test_columnar_acf_matches_direct_reference_and_bounded_batches(tmp_path, monkeypatch):
    cfg, paths = inputs(tmp_path)
    monkeypatch.setattr(ts, '_ACF_BATCH_ROWS', 4)
    sizes = []
    real = ts.atomic_parquet

    def record(path, table):
        if '.acf-' in str(path):
            sizes.append(len(table))
        return real(path, table)
    monkeypatch.setattr(ts, 'atomic_parquet', record)
    # Finalization has no right to open a molecular coordinate reader.
    import MDAnalysis as mda
    monkeypatch.setattr(mda, 'Universe', lambda *a, **k: pytest.fail('trajectory read'))
    ts.analyze_time_series(cfg, tmp_path, paths)
    expected = []
    for system, reps in paths.items():
        for rep in reps:
            for (group, metric), table in ts.collect_time_series(rep).items():
                x = table.value.to_numpy(float)
                if np.ptp(x) == 0:
                    acf = [1.]
                else:
                    x = x - x.mean()
                    cov = [np.dot(x[:len(x)-lag], x[lag:])/(len(x)-lag)
                           for lag in range(len(x)//2+1)]
                    acf = np.asarray(cov)/cov[0]
                expected.extend(dict(system=system, replicate=rep.name, group=group, metric=metric,
                                     lag_frames=lag, lag_ps=lag*.125, autocorrelation=value)
                                for lag, value in enumerate(acf))
    actual = pd.read_parquet(tmp_path/'project_summary/statistics/time_series/autocorrelation.parquet')
    pd.testing.assert_frame_equal(actual, pd.DataFrame(expected), atol=1e-14, rtol=1e-14)
    assert sizes and max(sizes) < 2*ts._ACF_BATCH_ROWS
    for system, reps in paths.items():
        for rep in reps:
            pd.testing.assert_frame_equal(pd.read_parquet(rep/'summary/autocorrelation.parquet'),
                actual.loc[(actual.system == system) & (actual.replicate == rep.name)].reset_index(drop=True))
    assert not list(tmp_path.rglob('.acf-*'))


def test_failed_project_acf_join_preserves_prior_file_and_cleans_staging(tmp_path, monkeypatch):
    cfg, paths = inputs(tmp_path)
    dest = tmp_path/'project_summary/statistics/time_series/autocorrelation.parquet'
    dest.parent.mkdir(parents=True)
    pd.DataFrame({'prior': [42]}).to_parquet(dest)
    original_bytes = dest.read_bytes()
    real = ts.atomic_parquet_parts

    def fail(path, parts, **kwargs):
        if path == dest:
            raise OSError('injected project publication failure')
        return real(path, parts, **kwargs)
    monkeypatch.setattr(ts, 'atomic_parquet_parts', fail)
    with pytest.raises(OSError, match='injected'):
        ts.analyze_time_series(cfg, tmp_path, paths)
    assert dest.read_bytes() == original_bytes
    assert not list(tmp_path.rglob('.acf-*'))
    monkeypatch.setattr(ts, 'atomic_parquet_parts', real)
    ts.analyze_time_series(cfg, tmp_path, paths)
    assert 'autocorrelation' in pd.read_parquet(dest)


def test_all_irregular_acfs_remain_empty_and_matched_output_preserves_replica(tmp_path):
    cfg, paths = inputs(tmp_path)
    for reps in paths.values():
        for rep in reps:
            for file in (rep/'summary').glob('*timeseries.parquet'):
                data = pd.read_parquet(file)
                data.loc[2, 'time_ps'] += .01
                data.to_parquet(file)
            pd.DataFrame({'sentinel': [1]}).to_parquet(rep/'summary/autocorrelation.parquet')
    ts.analyze_time_series(cfg, tmp_path, paths, output_name='matched_time_series')
    assert pd.read_parquet(tmp_path/'project_summary/statistics/matched_time_series/autocorrelation.parquet').empty
    for reps in paths.values():
        for rep in reps:
            assert pd.read_parquet(rep/'summary/autocorrelation.parquet').sentinel.tolist() == [1]
