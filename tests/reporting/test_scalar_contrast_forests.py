"""Saved-data contracts and independent artist oracles for issue #302."""
import json
from pathlib import Path
from runpy import run_path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pytest

from mdscope.config import DEFAULTS, merge
from mdscope.planning import authoring_catalog, inspect_saved_plot_ids, resolve_figure_presets
from mdscope.registry import figure_descriptor
from mdscope.reporting.figure_inventory import figure_generation, figure_inventory, figure_status
from mdscope.reporting.overview import collect_scalar_contrasts, draw_effect_intervals, plot_overviews
from mdscope.reporting.plot_ids import id_from_figure_path


def fixture(root):
    cfg, reps = run_path(str(Path(__file__).parents[2] / 'scripts/plot_preview.py'))['create_fixture'](root)
    cfg = merge(DEFAULTS, cfg)
    for system in cfg['systems'].values():
        system['topology'] = 'UNAVAILABLE.pdb'
        for rep in system['replicates']:
            rep['trajectory'] = 'UNAVAILABLE.xtc'
    cfg['plots'].update(include=[f'overview:{owner}:effects' for owner in (
        'bilayer_normal', 'rmsd', 'membrane', 'solvation', 'coupling_screen', 'salt_bridges')], dpi=60)
    return cfg, reps


def test_all_saved_families_exact_identity_and_no_inference(tmp_path, monkeypatch):
    cfg, reps = fixture(tmp_path)
    import MDAnalysis
    from mdscope.statistics import replicate_contrasts
    monkeypatch.setattr(MDAnalysis, 'Universe', lambda *a, **kw: pytest.fail('trajectory read'))
    monkeypatch.setattr(replicate_contrasts, 'replicate_mean_contrasts', lambda *a, **kw: pytest.fail('inference'))
    before = {p: p.read_bytes() for p in tmp_path.rglob('*.parquet')}
    rows, audit = collect_scalar_contrasts(cfg, tmp_path)
    assert {r['family'] for r in rows} == {'time_series', 'interactions', 'diffusion', 'solvation_rdfs', 'coupling'}
    bilayer = [r for r in rows if r['analysis'] == 'bilayer_normal']
    assert len(bilayer) == 4 and len({r['facet'] for r in bilayer}) == 1
    assert all(r['saved']['mean_q_value'] == 1 for r in bilayer)
    shell = [r for r in rows if r['family'] == 'solvation_rdfs']
    assert len({r['facet'] for r in shell}) == 2
    assert all(set(r['identity']) == {'solvent', 'target_class', 'site_class', 'normalization', 'shell_cutoff_A'} for r in shell)
    assert all(r['saved'].get('q_value') is None for r in shell)
    assert any(r['status'] == 'diagnostic_QC' for r in audit)
    assert {'profiles', 'lipid_contacts', 'shared_states'} <= {r['family'] for r in audit if r['status'] == 'excluded_native_product'}
    with figure_generation(cfg, tmp_path, reps) as staging:
        plot_overviews(cfg, staging, {})
    figures = list((tmp_path / 'project_summary/figures').rglob('*.png'))
    assert {id_from_figure_path(p) for p in figures} == set(cfg['plots']['include'])
    inventory = figure_inventory(tmp_path, reps, cfg)
    assert set(inventory.status) == {'valid'}
    assert set(inventory.tier) == {'primary'}
    assert not any(p.is_dir() and not any(p.iterdir()) for p in (tmp_path / 'project_summary/figures').rglob('*'))
    assert all(p.read_bytes() == value for p, value in before.items())
    provenance = json.loads((tmp_path / 'project_summary/figures/figure_provenance.json').read_text())
    coupling = next(p for p in figures if id_from_figure_path(p) == 'overview:coupling_screen:effects')
    assert any('coupling/system_comparisons' in name for name in provenance[coupling.relative_to(tmp_path).as_posix()]['source_files'])
    source = tmp_path / 'project_summary/statistics/coupling/system_comparisons.parquet'
    source.touch()
    assert figure_status(coupling, cfg, tmp_path, reps) == 'stale_source'


def test_bilayer_artist_oracle_and_asymmetric_intervals():
    triples = [(-.0978, -.279, .0992), (-.0536, -.295, .19), (-.0511, -.142, .0475),
               (-.0456, -.211, .113), (.2, .01, .9), (-.3, -.8, -.1), (0., 0., .1)]
    rows = [dict(label=str(i), effect=v, low=lo, high=hi) for i, (v, lo, hi) in enumerate(triples)]
    fig, ax = plt.subplots()
    draw_effect_intervals(ax, rows, unit='degrees')
    for i, (effect, low, high) in enumerate(triples):
        np.testing.assert_array_equal(ax.lines[i].get_xdata(), [low, high])
        np.testing.assert_array_equal(ax.lines[i].get_ydata(), [i, i])
        assert ax.lines[i].get_marker() == '|'
        np.testing.assert_array_equal(ax.collections[i].get_offsets(), [[effect, i]])
        verts = ax.collections[i].get_paths()[0].vertices
        assert len(verts) == (5 if i in (4, 5) else 26)
    assert ax.lines[-1].get_linestyle() == '--'
    assert ax.get_xlim()[0] == -ax.get_xlim()[1]
    assert ax.get_xlim()[1] > .9
    plt.close(fig)


@pytest.mark.parametrize('status', [None, 'incomplete_replica_coverage', 'bootstrap_disabled', 'insufficient_replicates'])
def test_producer_unavailable_status_and_unknowns(tmp_path, status):
    cfg, _ = fixture(tmp_path)
    path = tmp_path / 'project_summary/statistics/coupling/system_comparisons.parquet'
    data = pd.read_parquet(path)
    data['ci_status'] = status
    data.to_parquet(path)
    rows, _ = collect_scalar_contrasts(cfg, tmp_path)
    row = next(r for r in rows if r['family'] == 'coupling')
    assert np.isfinite(row['low']) == (status is None)
    assert row['effect'] == .12
    assert row['ci_method'] == 'replicate_percentile'
    assert row['ci_level'] == .95


@pytest.mark.parametrize('change, expected', [('disabled', 'unavailable_statistics'), ('missing', 'missing_product'),
    ('incomplete', 'unavailable_statistics'), ('selector', 'inference_disabled_or_unselected')])
def test_readiness_and_disabled_inference(tmp_path, change, expected):
    cfg, _ = fixture(tmp_path)
    if change == 'disabled':
        cfg['statistics'].setdefault('families', {})['coupling'] = False
    elif change == 'missing':
        (tmp_path / 'project_summary/statistics/coupling/system_comparisons.parquet').unlink()
    elif change == 'incomplete':
        (tmp_path / 'project_summary/statistics/manifest.json').write_text('{"status":"running"}')
    else:
        cfg['statistics']['metric_selection'] = {'coupling': [{'mechanism': 'membrane_coupling', 'inference': False}]}
    rows, audit = collect_scalar_contrasts(cfg, tmp_path)
    assert not any(r['family'] == 'coupling' for r in rows)
    assert any(r['family'] == 'coupling' and r['status'] == expected for r in audit)


def test_duplicate_rejected_and_unknown_owner_reported(tmp_path):
    cfg, _ = fixture(tmp_path)
    path = tmp_path / 'project_summary/statistics/time_series/system_comparisons.parquet'
    data = pd.read_parquet(path)
    pd.concat([data, data.iloc[:1]]).to_parquet(path)
    with pytest.raises(ValueError, match='Duplicate exact'):
        collect_scalar_contrasts(cfg, tmp_path)
    data.loc[0, 'metric'] = 'unregistered_metric'
    data.to_parquet(path)
    _, audit = collect_scalar_contrasts(cfg, tmp_path)
    assert any(r['status'] == 'unknown_ownership' for r in audit)


def test_non_timeseries_planner_studio_primary_and_exact_empty(tmp_path):
    cfg, _ = fixture(tmp_path)
    cfg['plots']['include'] = None
    cfg['plots']['presets'] = ['primary']
    cfg['statistics'].setdefault('families', {})['time_series'] = False
    identifier = 'overview:coupling_screen:effects'
    catalog = authoring_catalog(cfg)
    assert identifier in {f['id'] for f in catalog['figures']['coupling_screen']}
    assert 'project_summary/statistics/coupling/system_comparisons.parquet' in figure_descriptor(cfg, identifier)['source_candidates']
    assert identifier in {f['id'] for f in inspect_saved_plot_ids(cfg, tmp_path, tmp_path / 'unused.yaml')['figures']}
    resolved, _ = resolve_figure_presets(cfg, tmp_path, tmp_path / 'unused.yaml')
    assert identifier in resolved['plots']['include']
    cfg['plots']['include'] = []
    assert resolve_figure_presets(cfg, tmp_path, tmp_path / 'unused.yaml')[0]['plots']['include'] == []


def test_shrinking_unavailable_pages_cleanup_and_unrelated_artifacts(tmp_path):
    cfg, reps = fixture(tmp_path)
    cfg['plots']['include'] = ['overview:coupling_screen:effects']
    path = tmp_path / 'project_summary/statistics/coupling/system_comparisons.parquet'
    original = pd.read_parquet(path).iloc[0].to_dict()
    pd.DataFrame([dict(original, mechanism=f'mechanism {i:02d} with a very long exact identity ' * 3) for i in range(51)]).to_parquet(path)
    with figure_generation(cfg, tmp_path, reps) as staging:
        plot_overviews(cfg, staging, {})
    folder = tmp_path / 'project_summary/figures'
    assert len(list(folder.rglob('*.png'))) == 3
    note = folder / 'user-note.txt'
    note.write_text('keep')
    pd.DataFrame([dict(original, difference_system2_minus_system1=np.nan, difference_ci_low=np.nan, difference_ci_high=np.nan)]).to_parquet(path)
    with figure_generation(cfg, tmp_path, reps) as staging:
        plot_overviews(cfg, staging, {})
    assert not list(folder.rglob('*.png'))
    assert note.read_text() == 'keep'
    assert not (folder / 'coupling_screen').exists()
    assert any(row['status'] == 'unavailable_ci' for row in json.loads((folder / 'figure_coverage.json').read_text())['scalar_contrasts'])


def test_method_level_pair_facets_invalid_bounds_and_nullable_tests(tmp_path):
    cfg, _ = fixture(tmp_path)
    path = tmp_path / 'project_summary/statistics/coupling/system_comparisons.parquet'
    row = pd.read_parquet(path).iloc[0].to_dict()
    data = pd.DataFrame([
        dict(row, mechanism='a', difference_ci_low=0., difference_ci_high=.5, q_value=.001),
        dict(row, mechanism='b', ci_method='other_saved_method', q_value=None),
        dict(row, mechanism='c', ci_level=.9),
        dict(row, mechanism='d', system_1='condition_B', system_2='condition_A', difference_system2_minus_system1=-.12),
        dict(row, mechanism='e', difference_ci_low=.3, difference_ci_high=-.1),
        dict(row, mechanism='f', difference_ci_low=np.nan, difference_ci_high=np.nan),
    ])
    data.to_parquet(path)
    rows, _ = collect_scalar_contrasts(cfg, tmp_path)
    rows = [r for r in rows if r['family'] == 'coupling']
    assert len(rows) == 6 and len({r['facet'] for r in rows}) == 4
    assert next(r for r in rows if r['identity']['mechanism'] == 'a')['low'] == 0.
    assert next(r for r in rows if r['identity']['mechanism'] == 'b')['saved']['q_value'] is None
    assert next(r for r in rows if r['identity']['mechanism'] == 'd')['effect'] == -.12
    assert {r['identity']['mechanism'] for r in rows if r['status'] == 'unavailable_ci'} == {'e', 'f'}


def test_exact_empty_reads_nothing_and_family_switch(tmp_path, monkeypatch):
    cfg, _ = fixture(tmp_path)
    cfg['plots']['families']['diffusion'] = False
    rows, audit = collect_scalar_contrasts(cfg, tmp_path)
    assert not any(r['family'] == 'diffusion' for r in rows)
    assert any(r['family'] == 'diffusion' and r['status'] == 'disabled_figure_family' for r in audit)
    cfg['plots']['include'] = []
    monkeypatch.setattr(pd, 'read_parquet', lambda *a, **kw: pytest.fail('read with explicit empty selection'))
    plot_overviews(cfg, tmp_path, {})


def test_plot_only_entrypoint_without_trajectory_or_statistics(tmp_path, monkeypatch):
    import yaml
    from mdscope.pipeline import runner
    cfg, _ = fixture(tmp_path)
    cfg['project']['output'] = str(tmp_path)
    cfg['plots']['include'] = ['overview:coupling_screen:effects']
    # Keep this plotting-only configuration scientifically minimal; the saved
    # product already declares its x/y identity, estimates and uncertainty.
    cfg['analyses'] = {name: {'enabled': False} for name in cfg['analyses']}
    cfg['analyses']['coupling_screen'] = {'enabled': True}
    config = tmp_path / 'plot.yaml'
    config.write_text(yaml.safe_dump(cfg))
    monkeypatch.setattr(runner, 'analyze_project', lambda *a, **kw: pytest.fail('statistics rerun'))
    import MDAnalysis
    monkeypatch.setattr(MDAnalysis, 'Universe', lambda *a, **kw: pytest.fail('trajectory read'))
    runner.finalize_project(config, phase='plotting')
    assert len(list((tmp_path / 'project_summary/figures/coupling_screen/primary').glob('*.png'))) == 1


def test_studio_exact_effect_selection_and_classification(tmp_path):
    from mdscope.studio.app import figure_stat_type
    from mdscope.studio.model import set_figure_selection
    cfg, _ = fixture(tmp_path)
    catalog = authoring_catalog(cfg, include_inactive=True)['figures']
    identifier = 'overview:coupling_screen:effects'
    set_figure_selection(cfg, catalog, [identifier])
    assert cfg['plots']['include'] == [identifier]
    assert figure_stat_type(identifier) == 'Saved condition contrast confidence intervals'


@pytest.mark.parametrize('bounds', [(np.nan, np.nan), (.3, -.1)])
def test_entirely_unavailable_bounds_do_not_publish_empty_forest(tmp_path, bounds):
    cfg, _ = fixture(tmp_path)
    cfg['plots']['include'] = ['overview:coupling_screen:effects']
    path = tmp_path / 'project_summary/statistics/coupling/system_comparisons.parquet'
    data = pd.read_parquet(path)
    data['difference_system2_minus_system1'] = np.nan
    data['difference_ci_low'], data['difference_ci_high'] = bounds
    data.to_parquet(path)
    plot_overviews(cfg, tmp_path, {})
    assert not list((tmp_path / 'project_summary/figures').rglob('*.png'))
    audit = json.loads((tmp_path / 'project_summary/figures/figure_coverage.json').read_text())['scalar_contrasts']
    assert any(row['family'] == 'coupling' and row['status'] == 'unavailable_ci' for row in audit)


def test_one_sided_saved_coverage_is_preserved_without_inventing_contrast(tmp_path):
    cfg, _ = fixture(tmp_path)
    cfg['plots']['include'] = ['overview:coupling_screen:effects']
    path = tmp_path / 'project_summary/statistics/coupling/system_comparisons.parquet'
    path.unlink()
    coverage = tmp_path / 'project_summary/statistics/coverage/contrast_coverage.parquet'
    coverage.parent.mkdir()
    pd.DataFrame([dict(family='coupling', system_1='condition_A', system_2='condition_B',
        observable=json.dumps({'mechanism': 'one-sided', 'x': 'x', 'y': 'y'}), estimator='saved',
        status='one_system_only')]).to_parquet(coverage)
    original = coverage.read_bytes()
    plot_overviews(cfg, tmp_path, {})
    assert coverage.read_bytes() == original
    assert not list((tmp_path / 'project_summary/figures').rglob('*.png'))


def test_saved_catalog_is_bounded_and_does_not_import_matplotlib(tmp_path):
    import subprocess
    import sys
    cfg, _ = fixture(tmp_path)
    code = """
import json, sys
from mdscope.planning import inspect_saved_plot_ids
cfg = json.loads(sys.argv[1])
result = inspect_saved_plot_ids(cfg, sys.argv[2], sys.argv[2] + '/unused.yaml', max_identities=1)
assert result['truncated']
assert len(result['figures']) <= 1
assert 'matplotlib.pyplot' not in sys.modules
"""
    subprocess.run([sys.executable, '-c', code, json.dumps(cfg), str(tmp_path)], check=True)


def test_unavailable_later_page_is_omitted_without_truncating_audit(tmp_path):
    cfg, _ = fixture(tmp_path)
    cfg['plots']['include'] = ['overview:coupling_screen:effects']
    path = tmp_path / 'project_summary/statistics/coupling/system_comparisons.parquet'
    original = pd.read_parquet(path).iloc[0].to_dict()
    records = [dict(original, mechanism='a_available')]
    records += [dict(original, mechanism=f'z_unavailable_{i:02d}', difference_system2_minus_system1=np.nan,
                     difference_ci_low=np.nan, difference_ci_high=np.nan) for i in range(24)]
    pd.DataFrame(records).to_parquet(path)
    plot_overviews(cfg, tmp_path, {})
    assert len(list((tmp_path / 'project_summary/figures').rglob('*.png'))) == 1
    audit = json.loads((tmp_path / 'project_summary/figures/figure_coverage.json').read_text())['scalar_contrasts']
    assert len([row for row in audit if row['family'] == 'coupling' and row.get('identity')]) == 25


def test_qc_only_source_does_not_claim_primary_forest_eligibility(tmp_path):
    cfg, _ = fixture(tmp_path)
    cfg['plots'].update(include=None, presets=['primary'])
    path = tmp_path / 'project_summary/statistics/time_series/system_comparisons.parquet'
    data = pd.read_parquet(path)
    data.loc[data.metric == 'bilayer_normal_valid_fraction'].to_parquet(path)
    discovered = inspect_saved_plot_ids(cfg, tmp_path, tmp_path / 'unused.yaml')
    assert 'overview:bilayer_normal:effects' not in {f['id'] for f in discovered['figures']}
    resolved, omissions = resolve_figure_presets(cfg, tmp_path, tmp_path / 'unused.yaml')
    assert 'overview:bilayer_normal:effects' not in resolved['plots']['include']
    assert any(item['id'] == 'overview:bilayer_normal:effects' and item['reason'] == 'no_eligible_saved_scalar_contrasts' for item in omissions)


def test_dynamic_time_series_owners_preserve_group_run_units_and_sign(tmp_path):
    cfg, _ = fixture(tmp_path)
    cfg['plots']['include'] = [f'overview:{owner}:effects' for owner in (
        'sasa', 'hydration', 'solvation', 'local_environment', 'helix_geometry', 'membrane_order', 'lipid_enrichment')]
    cfg['analyses']['lipid_enrichment']['enabled'] = True
    cases = [('sasa', None, 'total_sasa_nm2', 'nm^2'),
             ('hydration', 'hydration/custom_run/chain_A', 'unique_water_per_site', 'molecules/site'),
             ('solvation', 'solvation/water/custom_site', 'mean_n_solvent', 'molecules'),
             ('local_environment', None, 'local_hs_ion_contacts_count', 'residue pairs'),
             ('helix_geometry', None, 'sdc4_tm_crossing_angle_deg', 'degrees'),
             ('membrane_order', None, 'lipid_order_POPC_sn1_mean', '-S_CH'),
             ('lipid_enrichment', None, 'lipid_footprint_POPC_upper_0-6A_area_density_ratio', 'ratio')]
    rows = [dict(group=group, metric=metric, system_1='condition_B', system_2='condition_A',
                 mean_difference_system2_minus_system1=-.123456789, mean_difference_ci_low=-.4,
                 mean_difference_ci_high=-.01, mean_q_value=1., ci_level=.95) for _, group, metric, _ in cases]
    pd.DataFrame(rows).to_parquet(tmp_path / 'project_summary/statistics/time_series/system_comparisons.parquet')
    normalized, _ = collect_scalar_contrasts(cfg, tmp_path)
    normalized = [r for r in normalized if r['family'] == 'time_series']
    assert {(r['analysis'], r['identity']['group'], r['identity']['metric'], r['units']) for r in normalized} == set(cases)
    assert all(r['effect'] == -.123456789 and r['saved']['mean_q_value'] == 1. for r in normalized)



def test_preview_fixture_normalizes_nullable_group_identity(tmp_path, monkeypatch):
    original = pd.read_parquet
    def pandas_missing_group(path, *args, **kwargs):
        frame = original(path, *args, **kwargs)
        if 'group' in frame:
            frame['group'] = frame['group'].astype(object).where(frame['group'].notna(), np.nan)
        return frame
    monkeypatch.setattr(pd, 'read_parquet', pandas_missing_group)
    fixture(tmp_path)
    data = original(tmp_path / 'project_summary/statistics/time_series/system_comparisons.parquet')
    assert not data.duplicated(['group', 'metric', 'system_1', 'system_2']).any()



def test_unavailable_ci_status_does_not_overlap_saved_estimate():
    fig, ax = plt.subplots()
    draw_effect_intervals(ax, [dict(label='saved estimate', effect=.12, low=np.nan, high=np.nan)], unit='ratio')
    fig.canvas.draw()
    text = next(item for item in ax.texts if item.get_text() == 'CI unavailable')
    assert text.get_window_extent().x0 > ax.get_window_extent().x1
    np.testing.assert_array_equal(ax.collections[0].get_offsets(), [[.12, 0]])
    plt.close(fig)
