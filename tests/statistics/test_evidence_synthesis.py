"""Independent saved-data references for deterministic scientific qualification."""
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from mdscope.contracts.evidence import synthesis_settings
from mdscope.statistics.evidence import normalize_products, write_evidence, ranked_findings
from mdscope.statistics.patterns import detect_patterns
from mdscope.statistics.replicate_contrasts import replicate_condition_statistics


def saved(tmp_path, *, incomplete=False, reverse=False):
    dest = tmp_path / 'statistics'
    folder = dest / 'profiles'
    folder.mkdir(parents=True)
    (dest / 'manifest.json').write_text(json.dumps(dict(status='complete', families={'profiles': 'enabled'},
        replica_population={'A':['r1','r2'], 'B':['r1','r2']}, methods={})))
    replicas, conditions, contrasts = [], [], []
    for profile in ('dssp_helix_occupancy', 'dssp_sheet_occupancy', 'dssp_coil_occupancy', 'sasa_mean'):
        change = {'dssp_helix_occupancy':.2, 'dssp_sheet_occupancy':-.1, 'dssp_coil_occupancy':-.1, 'sasa_mean':.3}[profile]
        for resid in range(4,7):
            label = f'PROA:ALA{resid}'
            for system in ('A','B'):
                for rep in ('r1','r2'):
                    if not (incomplete and system=='B' and rep=='r2'):
                        replicas.append(dict(system=system,replicate=rep,profile=profile,position_label=label,value=.4))
                conditions.append(dict(system=system,profile=profile,position_label=label,mean=.4,mean_ci_low=.3,mean_ci_high=.5))
            sign = -1 if reverse else 1
            a,b = ('B','A') if reverse else ('A','B')
            contrasts.append(dict(system_1=a,system_2=b,profile=profile,position_label=label,
                difference_system2_minus_system1=sign*change,difference_ci_low=sign*change-.01,
                difference_ci_high=sign*change+.01,ci_level=.95,p_value=.02,q_value=.04))
    pd.DataFrame(replicas).to_parquet(folder/'replicate_profiles.parquet')
    pd.DataFrame(conditions).to_parquet(folder/'system_profiles.parquet')
    pd.DataFrame(contrasts).to_parquet(folder/'system_comparisons.parquet')
    return dest


def test_unfiltered_family_aware_and_reversed(tmp_path):
    dest = saved(tmp_path)
    frame, _, settings = normalize_products(dest)
    assert len(frame)==84
    assert frame.loc[frame.record_type.eq('condition'), 'evidence_category'].eq('descriptive').all()
    patterns=detect_patterns(frame,settings)
    assert patterns.pattern.eq('multimetric_residue_hotspot').sum()==3
    assert patterns.pattern.eq('complementary_secondary_structure').sum()==3
    assert patterns.pattern.eq('contiguous_residue_response').sum()==4
    assert not any('ci_' in name for name in patterns.columns)
    dssp=frame.loc[frame.metric.str.startswith('dssp')]
    assert dssp.scientific_family.nunique()==1
    assert ranked_findings(frame,settings).evidence_id.tolist()==ranked_findings(frame.sample(frac=1),settings).evidence_id.tolist()
    write_evidence(dest)
    reversed_frame,_,_=normalize_products(saved(tmp_path/'reverse',reverse=True))
    assert np.allclose(sorted(frame.loc[frame.record_type.eq('contrast'),'estimate']),
                       sorted(-reversed_frame.loc[reversed_frame.record_type.eq('contrast'),'estimate']))


def test_incomplete_population_cannot_qualify(tmp_path):
    frame,_,settings=normalize_products(saved(tmp_path,incomplete=True))
    contrasts=frame.loc[frame.record_type.eq('contrast')]
    assert contrasts.evidence_category.eq('missing_uncertainty').all()
    assert ranked_findings(frame,settings).empty


def test_invalid_and_touching_intervals(tmp_path):
    dest=saved(tmp_path)
    path=dest/'profiles/system_comparisons.parquet'
    frame=pd.read_parquet(path)
    frame.loc[0,['difference_ci_low','difference_ci_high']]=[0,.3]
    frame.loc[1,['difference_ci_low','difference_ci_high']]=[.4,.2]
    frame.loc[2,['p_value','q_value']]=np.nan
    frame.to_parquet(path)
    result,_,_=normalize_products(dest)
    result=result.loc[result.record_type.eq('contrast')].set_index(['metric','observable'])
    rows=result.loc['dssp_helix_occupancy'].sort_index()
    assert rows.iloc[0].pointwise_result=='includes_reference'
    assert rows.iloc[1].pointwise_result=='missing_uncertainty'
    assert rows.iloc[2].evidence_category=='pointwise_excludes_reference'


def test_absolute_reference_is_replica_mean_not_frame_pooling():
    values=pd.DataFrame({'system':['A']*2,'replicate':['r1','r2'],'metric':['x']*2,'value':[1.,3.]})
    result=replicate_condition_statistics(values,['metric'],{'A':[Path('r1'),Path('r2')]},{'bootstrap_draws':1000})
    assert result.iloc[0]['mean']==2
    assert result.iloc[0].mean_ci_low==1 and result.iloc[0].mean_ci_high==3
    missing=replicate_condition_statistics(values.iloc[:1],['metric'],{'A':[Path('r1'),Path('r2')]},{})
    assert missing.iloc[0].ci_status=='incomplete_replica_coverage'
    assert np.isnan(missing.iloc[0].mean_ci_low)


def test_settings_reject_unknown_and_ambiguous():
    with pytest.raises(ValueError): synthesis_settings({'statistics':{'synthesis':{'random_rank':True}}})


def attest(dest):
    manifest=json.loads((dest/'manifest.json').read_text())
    provenance={}
    for system in ('A','B'):
        provenance[system]={}
        for label in ('r1','r2'):
            provenance[system][label]=dict(schema_version=1,condition=system,replica=label,
                topology_sha256='a'*64,trajectory_source={'path':f'/input/{system}/{label}.xtc','size':100,'mtime_ns':1},
                time_grids={'summary/timeseries.parquet':{'n_times':10,'time_grid_sha256':'b'*64,'start_ps':0.,'end_ps':9.}},
                base_units={'time':'ps','length':'angstrom'})
    manifest['numerical_provenance']=provenance
    manifest['measurement_definitions']={'dssp':{'selection':'protein'},'sasa':{'selection':'protein'}}
    (dest/'manifest.json').write_text(json.dumps(manifest))
    return manifest


def test_project_integration_validates_before_publication(tmp_path):
    from mdscope.statistics.projects import integrate_projects
    a=saved(tmp_path/'one'); b=saved(tmp_path/'two')
    attest(a); info=attest(b)
    output=tmp_path/'integrated'
    integrate_projects([a,b],output)
    original=(output/'findings.parquet').read_bytes()
    assert len(pd.read_parquet(output/'findings.parquet'))==84
    info['numerical_provenance']['A']['r1']['topology_sha256']='c'*64
    (b/'manifest.json').write_text(json.dumps(info))
    with pytest.raises(ValueError,match='Incompatible'):
        integrate_projects([a,b],output)
    assert (output/'findings.parquet').read_bytes()==original
    info=attest(b)
    path=b/'profiles/system_comparisons.parquet'
    table=pd.read_parquet(path); table.loc[0,'difference_system2_minus_system1']+=.1;table.to_parquet(path)
    with pytest.raises(ValueError,match='Conflicting'):
        integrate_projects([a,b],output)
    assert (output/'findings.parquet').read_bytes()==original
    info.pop('numerical_provenance');(b/'manifest.json').write_text(json.dumps(info))
    with pytest.raises(ValueError,match='provenance'):
        integrate_projects([a,b],output)


@pytest.mark.parametrize('field',['replicas','grid','units','methods','condition'])
def test_project_incompatibilities(tmp_path,field):
    from mdscope.statistics.projects import integrate_projects
    a=saved(tmp_path/'one'); b=saved(tmp_path/'two')
    attest(a); info=attest(b)
    if field=='replicas': info['replica_population']['A'].append('r3')
    if field=='grid': info['numerical_provenance']['A']['r1']['time_grids']['summary/timeseries.parquet']['end_ps']=11.
    if field=='units': info['numerical_provenance']['A']['r1']['base_units']['time']='ns'
    if field=='methods': info['methods']['ci']=.9
    if field=='condition': info['numerical_provenance']['A']['r1']['condition']='B'
    (b/'manifest.json').write_text(json.dumps(info))
    with pytest.raises(ValueError):
        integrate_projects([a,b],tmp_path/'combined')


def test_missing_species_is_retained(tmp_path):
    from mdscope.statistics.coverage import COLUMNS
    dest=saved(tmp_path)
    coverage=dest/'coverage';coverage.mkdir()
    pd.DataFrame([dict(family='profiles',observable=json.dumps({'profile':'sasa_mean','position_label':'PROA:GLY90'}),
        system_1='A',system_2='B',estimator='saved',status='one_system_only')],columns=COLUMNS).to_parquet(coverage/'contrast_coverage.parquet')
    frame,_,_=normalize_products(dest)
    absent=frame.loc[frame.observable.str.contains('GLY90')].iloc[0]
    assert np.isnan(absent.estimate)
    assert absent.evidence_category=='missing_uncertainty'
    assert absent.ci_status=='one_system_only'


def test_analysis_family_tables_include_absolute_sides(tmp_path):
    dest=saved(tmp_path);write_evidence(dest)
    frame=pd.read_parquet(dest/'evidence/families/dssp.parquet')
    contrast=frame.loc[frame.record_type.eq('contrast')].iloc[0]
    assert contrast.condition_1_estimate==.4
    assert contrast.condition_2_ci_high==.5
    metadata=json.loads((dest/'evidence/manifest.json').read_text())
    assert metadata['status']=='complete'
    assert len(pd.read_parquet(dest/'evidence/patterns.parquet'))==10


def test_correlated_metrics_cannot_manufacture_hotspots(tmp_path):
    frame,_,settings=normalize_products(saved(tmp_path))
    only_dssp=frame.loc[frame.metric.str.startswith('dssp')]
    patterns=detect_patterns(only_dssp,settings)
    assert not patterns.pattern.eq('multimetric_residue_hotspot').any()


def test_report_does_not_requalify_or_count_rank_cap_as_coverage(tmp_path,monkeypatch):
    from mdscope.statistics.coverage import COLUMNS
    from mdscope.statistics import evidence
    from mdscope.reporting.report import generate_report
    dest=saved(tmp_path)
    coverage=dest/'coverage';coverage.mkdir()
    pd.DataFrame(columns=COLUMNS).to_parquet(coverage/'contrast_coverage.parquet')
    manifest=json.loads((dest/'manifest.json').read_text())
    manifest['methods']={'synthesis':{'max_ranked':1}}
    (dest/'manifest.json').write_text(json.dumps(manifest))
    write_evidence(dest)
    monkeypatch.setattr(evidence,'write_evidence',lambda *a:pytest.fail('renderer ran synthesis'))
    report=generate_report(dest).read_text()
    assert '| profiles | 12 | 0 | 0 | 12 |' in report
    assert 'adjusted_finding' in report
    assert 'interval exclusions' not in report


@pytest.mark.parametrize('field',['topology','trajectory','units','digest','schema'])
def test_unknown_provenance_is_not_compatible(tmp_path,field):
    from mdscope.statistics.projects import integrate_projects
    sources=[]
    for name in ('a','b'):
        dest=saved(tmp_path/name);manifest=attest(dest)
        info=manifest['numerical_provenance']['A']['r1']
        if field=='topology': info['topology_sha256']=None
        if field=='trajectory': info['trajectory_source']={}
        if field=='units': info['base_units']={}
        if field=='digest': info['time_grids']['summary/timeseries.parquet']['time_grid_sha256']='unknown'
        if field=='schema': info['schema_version']=999
        (dest/'manifest.json').write_text(json.dumps(manifest));sources.append(dest)
    with pytest.raises(ValueError):integrate_projects(sources,tmp_path/'out')


def test_state_endpoint_replica_counts_follow_remapped_condition_labels(tmp_path):
    dest=saved(tmp_path)
    manifest=json.loads((dest/'manifest.json').read_text())
    manifest['input_analyses']={'shared_states':{'enabled':True}}
    (dest/'manifest.json').write_text(json.dumps(manifest))
    root=dest.parent/'shared_states';root.mkdir()
    pd.DataFrame([dict(chain='A',state=1,endpoint='contacts',system_0='A',system_1='B',
        n_replicates_0=3,n_replicates_1=4,difference_system1_minus_system0=1.)]).to_parquet(root/'state_conditioned_nxip_comparisons.parquet')
    frame,_,_=normalize_products(dest)
    row=frame.loc[frame.analysis.eq('shared_states')].iloc[0]
    assert (row.system_1,row.system_2,row.n_replicates_1,row.n_replicates_2)==('A','B',3,4)
    assert row.n_replicates_min==3
    assert row.evidence_category=='descriptive'


def test_evidence_reader_rejects_stale_sources_and_damaged_outputs(tmp_path):
    from mdscope.statistics.evidence import read_evidence
    dest=saved(tmp_path);write_evidence(dest)
    read_evidence(dest)
    product=dest/'evidence/findings.parquet'
    table=pd.read_parquet(product);table['evidence_category']='descriptive';table.to_parquet(product)
    with pytest.raises(ValueError,match='Invalid evidence product'):read_evidence(dest)
    write_evidence(dest)
    source=dest/'profiles/system_comparisons.parquet'
    table=pd.read_parquet(source);table['difference_system2_minus_system1']+=1.;table.to_parquet(source)
    with pytest.raises(ValueError,match='Stale evidence source'):read_evidence(dest)


def test_provenance_rejection_precedes_producer_mutation(tmp_path,monkeypatch):
    from types import SimpleNamespace
    from mdscope.core.provenance import write_numerical_provenance
    from mdscope.pipeline.runner import run_replicate
    topology=tmp_path/'top.pdb';topology.write_bytes(b'topology')
    trajectory=tmp_path/'frames.xtc';trajectory.write_bytes(b'trajectory bytes must never be read')
    rep=SimpleNamespace(system='A',label='r1',topology=topology,trajectory=trajectory)
    repout=tmp_path/'results/A/r1';(repout/'summary').mkdir(parents=True)
    pd.DataFrame({'time_ps':[0.,1.]}).to_parquet(repout/'summary/timeseries.parquet')
    original_open=Path.open
    def no_trajectory_open(self,*args,**kwargs):
        if self==trajectory:pytest.fail('attestation read trajectory bytes')
        return original_open(self,*args,**kwargs)
    monkeypatch.setattr(Path,'open',no_trajectory_open)
    write_numerical_provenance(rep,{},repout)
    topology.write_bytes(b'changed topology')
    before={p:p.read_bytes() for p in repout.rglob('*') if p.is_file()}
    with pytest.raises(ValueError,match='topology identity changed'):
        run_replicate(rep,{},tmp_path/'results',None)
    assert {p:p.read_bytes() for p in before}==before


def test_shared_state_model_identity_prevents_cross_model_integration(tmp_path):
    from mdscope.statistics.projects import integrate_projects
    sources=[]
    for index in range(2):
        dest=saved(tmp_path/str(index));info=attest(dest)
        info['measurement_definitions']['shared_states']={'features':['x']}
        info['input_analyses']={'shared_states':{'enabled':True}}
        (dest/'manifest.json').write_text(json.dumps(info))
        shared=dest.parent/'shared_states';shared.mkdir()
        pd.DataFrame([dict(state=0,system_1='A',system_2='B',difference_system2_minus_system1=.1,
                          n_replicates_1=2,n_replicates_2=2)]).to_parquet(shared/'full_population_comparisons.parquet')
        (shared/'model.json').write_text(json.dumps(dict(features=['x'],n_states=2,
            scaler_median=[0.],scaler_sd=[1.],centroids_standardized=[[index],[1.]])))
        sources.append(dest)
    with pytest.raises(ValueError,match='Conflicting'):integrate_projects(sources,tmp_path/'combined')


@pytest.mark.parametrize('metric,unit',[
    ('sdc4_hs_chain_lipid_contact_atom_pairs','atom pairs'),
    ('sdc4_hs_chain_lipid_contact_residue_count','residues'),
    ('sdc4_hs_chain_lipid_contact_molecules','lipid molecules'),
    ('sdc4_hs_chain_lipid_contact_lipids','lipid residues'),
    ('sdc4_hs_chain_membrane_contact_state','fraction'),
    ('sdc4_order_POPC_upper_near_minus_SCH_available_fraction','fraction'),
    ('sdc4_order_POPC_upper_near_minus_SCH','-S_CH'),
    ('sdc4_tm_crossing_angle_deg','degrees'),
    ('sdc4_local_A_curvature_Ainv','1/angstrom'),
    ('sdc4_local_thickness_A','angstrom'),
    ('local_hs_ion_contacts_count','residue pairs'),
    ('local_hs_lipid_contact_pairs_count','residue pairs'),
    ('local_protein_lipid_atom_contact_pairs_count','atom pairs'),
    ('local_protein_lipid_contact_molecules_count','molecules'),
    ('local_protein_lipid_contact_residues_count','residues'),
    ('sdc4_motif_patch_glycan_contacts','atom pairs'),
])
def test_producer_units_distinguish_physical_populations(metric,unit):
    from mdscope.registry import statistical_variable_owner
    from mdscope.contracts.statistics import verified_unit
    actual=statistical_variable_owner({},'time_series',{'metric':metric})[1]
    assert actual==unit and verified_unit(actual)


def test_integration_rejects_unknown_observable_units(tmp_path):
    from mdscope.statistics.projects import integrate_projects
    sources=[]
    for name in ('a','b'):
        source=saved(tmp_path/name);attest(source)
        for path in (source/'profiles').glob('*.parquet'):
            frame=pd.read_parquet(path);frame['profile']='unknown_observable';frame.to_parquet(path)
        # Distinct old profiles would now have duplicate identities; keep a
        # single original metric while testing the unit boundary independently.
        for path in (source/'profiles').glob('*.parquet'):
            frame=pd.read_parquet(path);frame=frame.drop_duplicates([c for c in ('system','replicate','system_1','system_2','profile','position_label') if c in frame]);frame.to_parquet(path)
        sources.append(source)
    with pytest.raises(ValueError,match='units'):integrate_projects(sources,tmp_path/'out')


@pytest.mark.parametrize('null', [None, np.nan, pd.NA])
def test_condition_pattern_null_contrast_identity_is_canonical(null):
    from hashlib import sha256

    identity = dict(interaction_type='salt_bridges', interaction='ASP1 | LYS2', metric='occupancy')
    frame = pd.DataFrame([dict(
        record_type='condition', family='interactions', analysis='salt_bridges',
        pointwise_result='descriptive', metric='occupancy', estimate=.9,
        scientific_family='salt_bridges', system='A', system_1=null, system_2=null,
        observable=json.dumps(identity), evidence_id='saved-occupancy',
    )])
    result = detect_patterns(frame, synthesis_settings({}))
    row = result.iloc[0]
    expected = json.dumps(['persistent_frame_occupancy', None, None,
                           {**identity, 'system': 'A'}, ['saved-occupancy']],
                          sort_keys=True, separators=(',', ':'), allow_nan=False)
    assert row.pattern_id == sha256(expected.encode()).hexdigest()
    assert pd.isna(row.system_1) and pd.isna(row.system_2)
    assert json.loads(row.identity) == {**identity, 'system': 'A'}
