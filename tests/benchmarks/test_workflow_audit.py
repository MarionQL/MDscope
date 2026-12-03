"""Audit observations are deterministic; scientific fixture results remain owned elsewhere."""
import json
import os
from pathlib import Path
from runpy import run_path
import subprocess
import sys

import pytest

from tests.benchmarks.workflow_workloads import saved_fixture

API = run_path(str(Path(__file__).resolve().parents[2] / 'scripts/benchmark_workflow.py'))


def complete(**kw):
    return dict(status='complete', wall_seconds=10., workload='saved', input_identity='same',
                workers=1, instrumented=False, **kw)


def test_classification_boundaries_and_order():
    rows = [complete(cpu_seconds=1, allocated_cpus=2,
                     phases=[dict(stage='equal', seconds=5.), dict(stage='below', seconds=4.99)],
                     replica_memory=[dict(rss_bytes=1), dict(rss_bytes=101)])]
    result = API['classify'](rows, retained_bytes=100)
    assert [r['rule'] for r in result] == ['hotspot_share', 'low_allocated_cpu_efficiency', 'resident_growth']
    assert result[0]['stage'] == 'equal'
    assert API['classify']([complete()]) == []
    assert API['classify']([{'status': 'failed'}])[0]['rule'] == 'incomplete'


@pytest.mark.parametrize('wall', [0, -1, float('nan'), float('inf'), None])
def test_malformed_wall_rejected(wall):
    row = complete()
    row['wall_seconds'] = wall
    with pytest.raises(ValueError):
        API['classify']([row])


def test_worker_scaling_uses_medians_and_excludes_instrumentation():
    rows = [complete()]
    for wall in (20., 20., 100.):
        row = complete()
        row.update(workers=4, wall_seconds=wall)
        rows.append(row)
    instrumented = complete()
    instrumented.update(workers=4, wall_seconds=1., instrumented=True)
    rows.append(instrumented)
    result = API['classify'](rows)
    assert result == [dict(rule='worker_scaling', workload='saved', workers=4,
                           value=.5, recommendation='retain default')]


def test_fixture_reproducibility_and_independent_dimensions(tmp_path):
    for folder in ('a', 'b'):
        paths = saved_fixture(tmp_path/folder, frames=8, replicas=2, observables=3, interactions=2, seed=7)
        assert len(paths) == 2 and all(len(reps) == 2 for reps in paths.values())
    assert API['digest_files'](tmp_path/'a') == API['digest_files'](tmp_path/'b')
    saved_fixture(tmp_path/'c', frames=8, replicas=2, observables=4, interactions=2, seed=7)
    assert API['digest_files'](tmp_path/'a') != API['digest_files'](tmp_path/'c')


def test_cli_executes_saved_only_and_preserves_results(tmp_path):
    script = Path(__file__).resolve().parents[2] / 'scripts/benchmark_workflow.py'
    output = tmp_path/'audit'
    args = [sys.executable, str(script), '--audit', str(output), '--workloads', 'saved',
            '--frames', '8', '--replicas', '1', '--observables', '3', '--draws', '4',
            '--interactions', '0', '--repeat', '1', '--workers', '1', '2', '--instrument']
    result = subprocess.run(args, text=True, capture_output=True,
                            env={**os.environ, 'OPENBLAS_NUM_THREADS': '1', 'OMP_NUM_THREADS': '1'})
    assert result.returncode == 0, result.stderr + result.stdout
    report = json.loads((output/'audit.json').read_text())
    assert report['schema_version'] == 1
    assert len(report['runs']) == 4
    assert len({r['numerical_digest'] for r in report['runs']}) == 1
    assert all(r['status'] == 'complete' for r in report['runs'])
    assert 'production performance claims' in (output/'audit.md').read_text()
    assert not list(output.rglob('*.xtc'))
    # Never silently reuse outputs from an earlier timing experiment.
    again = subprocess.run(args, capture_output=True, text=True)
    assert again.returncode != 0 and 'fresh audit directory' in again.stderr


def test_matched_comparison_requires_environment_and_identity(tmp_path):
    report = dict(schema_version=1, revision='before', environment={'cpu_count': 2},
                  dimensions={'frames': 10}, runs=[complete(cpu_seconds=2, peak_tree_rss_bytes=100,
                                                          output_bytes=50, numerical_digest='exact')])
    a, b, out = tmp_path/'a.json', tmp_path/'b.json', tmp_path/'comparison.json'
    a.write_text(json.dumps(report))
    report['revision'] = 'after'
    report['runs'][0]['wall_seconds'] = 5
    b.write_text(json.dumps(report))
    result = API['compare_reports']([a,b], out)[0]
    assert result['parity'] and result['matched_inputs']
    report['dimensions']['frames'] = 20
    report['runs'][0]['input_identity'] = 'different'
    b.write_text(json.dumps(report))
    result = API['compare_reports']([a,b], out)[0]
    assert not result['parity'] and result['scaling']['dimension'] == 'frames'
    report['schema_version'] = -1
    b.write_text(json.dumps(report))
    with pytest.raises(ValueError, match='schema'):
        API['compare_reports']([a,b], out)
