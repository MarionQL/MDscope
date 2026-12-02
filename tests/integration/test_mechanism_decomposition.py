"""Independent scientific owners, numerical invariance and isolated recovery."""
from copy import deepcopy
from pathlib import Path

import MDAnalysis as mda
import numpy as np
import pandas as pd
import pytest

from mdscope.config.mechanisms import measurement_identity
from mdscope.contracts.outputs import MECHANISM_ANALYSES, MECHANISM_COMPANIONS
from mdscope.mechanisms.fused import build_mechanism_observers
from mdscope.mechanisms.local_environment import prepare_local_environment, local_environment_frame
from mdscope.pipeline import runner, fused_all
from mdscope.registry import fused_output, fused_output_plan
from tests.mechanisms.sdc4_support import _cfg, _synthetic


def independent(config):
    cfg = deepcopy(config)
    cfg["analyses"].update({name: {"enabled": True} for name in MECHANISM_ANALYSES})
    return cfg


def execute(cfg, out, names=None):
    universe = _synthetic()
    observers = build_mechanism_observers(universe, cfg, out, names=names)
    for i, ts in enumerate(universe.trajectory):
        for observer in observers:
            observer.update(ts, i)
            if i % 2 == 1:
                observer.flush(i // 2)
    for observer in observers:
        observer.finalize()
    return observers


@pytest.mark.parametrize("name", MECHANISM_ANALYSES)
def test_independent_matches_fused_values_missing_masks_and_companions(tmp_path, name):
    cfg = independent(_cfg())
    execute(cfg, tmp_path / "all")
    cfg["analyses"] = {key: {"enabled": key == name} for key in MECHANISM_ANALYSES}
    execute(cfg, tmp_path / "one")
    all_dir, one_dir = (tmp_path / key / "extensions" / name for key in ("all", "one"))
    for filename in ("timeseries.parquet", *MECHANISM_COMPANIONS[name]):
        if filename.endswith('.npz'):
            with np.load(all_dir / filename) as a, np.load(one_dir / filename) as b:
                assert set(a.files) == set(b.files)
                for key in a.files:
                    np.testing.assert_array_equal(a[key], b[key])
        else:
            pd.testing.assert_frame_equal(pd.read_parquet(all_dir / filename), pd.read_parquet(one_dir / filename),
                                          check_exact=False, atol=1e-12, rtol=1e-12)
    assert {p.name for p in (tmp_path / "one/extensions").iterdir()} == {name}


def test_unrelated_science_does_not_invalidate_completed_identity(tmp_path):
    cfg = independent(_cfg())
    identity = measurement_identity(cfg, "helix_geometry")
    execute(cfg, tmp_path)
    cfg['analyses']['residue_environment']['residue_water_cutoff_A'] = 4.1
    cfg['analyses']['residue_environment']['enabled'] = False
    assert measurement_identity(cfg, "helix_geometry") == identity
    assert not runner._output_pending(fused_output(tmp_path, "helix_geometry"), cfg)
    cfg['analyses']['helix_geometry']['tm_local_tilt'] = True
    assert runner._output_pending(fused_output(tmp_path, "helix_geometry"), cfg)


def test_compatible_observers_share_state_and_option_overrides_split_groups(tmp_path):
    cfg = independent(_cfg())
    assert len(build_mechanism_observers(_synthetic(), cfg, tmp_path)) == 1
    cfg['analyses']['residue_environment']['contact_cutoff_A'] = 4.1
    observers = build_mechanism_observers(_synthetic(), cfg, tmp_path)
    assert len(observers) == 2
    assert sum(len(o.names) for o in observers) == len(MECHANISM_ANALYSES)
    assert next(o for o in observers if 'residue_environment' in o.names).contact_A == 4.1


def test_general_helix_requires_no_membrane_glycan_or_motif(tmp_path):
    cfg = {'selections': {'protein': 'protein', 'mechanisms': {}},
           'analyses': {'helix_geometry': {'enabled': True, 'tm_chains': {'other': 'chainID PROA and resid 6:12'}}}}
    observer = build_mechanism_observers(_synthetic(), cfg, tmp_path)[0]
    observer.update(observer.u.trajectory.ts, 0)
    observer.flush(0); observer.finalize()
    row = pd.read_parquet(tmp_path / 'extensions/helix_geometry/timeseries.parquet')
    assert row.sdc4_tm_other_tilt_global_deg.iat[0] == pytest.approx(0.)
    assert observer.tracker is None and observer.hs == {} and observer.motifs == {}


def test_molecular_environment_independent_counts_and_absence():
    u = mda.Universe.empty(6, n_residues=6, atom_resindex=np.arange(6), trajectory=True)
    for key, values in {'names': ['CA', 'CA', 'NF', 'C1', 'C2', 'P'],
                        'resnames': ['ALA', 'GLY', 'CER160', 'BGAL', 'BGAL', 'POPC'],
                        'resids': [1, 2, 1, 1, 1, 1], 'chainIDs': ['P', 'P', 'L', 'L', 'L', 'L']}.items():
        u.add_TopologyAttr(key, values)
    u.add_TopologyAttr('bonds', [(2, 3), (3, 4)])
    u.atoms.positions = [[0, 0, 0], [20, 0, 0], [1, 0, 0], [1.2, 0, 0], [1.4, 0, 0], [30, 0, 0]]
    u.dimensions = [100, 100, 100, 90, 90, 90]
    cfg = {'selections': {'protein': 'protein'}, 'analyses': {'local_environment': {
        'protein_selection': 'protein', 'lipid_selection': 'index 2:5', 'glycan_selection': 'index 99',
        'ion_selection': 'index 99', 'motifs': {}, 'species_selections': {'glycolipid': 'index 2', 'POPC': 'index 5', 'absent': 'index 99'}}}}
    state = prepare_local_environment(u, cfg)
    row, residues = local_environment_frame(state, u, 0.)
    assert row['local_glycolipid_contact_molecules_count'] == 1
    assert row['local_glycolipid_atom_contact_pairs_count'] == 3
    assert row['local_glycolipid_contact_residues_count'] == 1
    assert residues == [(0., 0, 3, 1, 3, 1), (0., 1, 0, 0, 0, 0)]
    assert row['local_POPC_contact_molecules_count'] == 0
    assert not any('absent' in key or 'BGAL' in key or 'CER160' in key for key in row)


def test_registry_independent_completion_and_selective_single_pass(tmp_path, monkeypatch):
    cfg = independent(_cfg())
    execute(cfg, tmp_path)
    entries = fused_output_plan(cfg, tmp_path)
    assert {e.name for e in entries} == set(MECHANISM_ANALYSES)
    targets = [fused_output(tmp_path, name) for name in ('helix_geometry', 'glycan_conformation')]
    for entry in targets:
        entry.path.unlink()
    sibling = fused_output(tmp_path, 'motif_environment').path
    before = sibling.stat().st_mtime_ns, sibling.read_bytes()
    opens, frames = [], []
    def universe(*args):
        opens.append(args)
        return _synthetic()
    def track(items, **kwargs):
        for ts in items:
            frames.append(ts.frame)
            yield ts
    from types import SimpleNamespace
    monkeypatch.setattr(fused_all, 'mda', SimpleNamespace(Universe=universe))
    monkeypatch.setattr(fused_all, 'track', track)
    from types import SimpleNamespace
    rep = SimpleNamespace(system='x', label='r', topology='t', trajectory='x')
    fused_all.run_fused_only(rep, cfg, tmp_path, only=targets)
    assert len(opens) == 1 and frames == [0, 1, 2, 3]
    assert (sibling.stat().st_mtime_ns, sibling.read_bytes()) == before
    assert all(not runner._output_pending(entry, cfg) for entry in entries)


def test_failed_publication_preserves_previous_generation(tmp_path, monkeypatch):
    cfg = independent(_cfg())
    execute(cfg, tmp_path, names=('helix_geometry',))
    path = tmp_path / 'extensions/helix_geometry/timeseries.parquet'
    before = path.read_bytes()
    original = Path.rename
    def fail(source, destination):
        if source.name.startswith('.publish-helix_geometry-'):
            raise OSError('injected publication failure')
        return original(source, destination)
    monkeypatch.setattr(Path, 'rename', fail)
    with pytest.raises(OSError, match='injected'):
        execute(cfg, tmp_path, names=('helix_geometry',))
    assert path.read_bytes() == before


def test_general_interface_needs_no_helix_motif_glycan_or_membrane(tmp_path):
    cfg = {'selections': {'protein': 'protein', 'mechanisms': {}},
           'analyses': {'protein_interface': {'enabled': True, 'protein_chains': {
               'left': 'protein and chainID PROA', 'right': 'protein and chainID PROB'}}}}
    observer = build_mechanism_observers(_synthetic(), cfg, tmp_path)[0]
    observer.update(observer.u.trajectory.ts, 0)
    observer.flush(0); observer.finalize()
    assert observer.tm == {} and len(observer.lipid_contact) == 0 and len(observer.water) == 0
    data = pd.read_parquet(tmp_path/'extensions/protein_interface/interprotomer_residue_frames.parquet')
    assert set(data.chain) == {'left', 'right'}
    assert len(data) == 24


def test_same_number_on_other_chain_is_not_an_excluded_neighbor():
    from mdscope.core.sequence import residue_neighbor_mask
    universe = _synthetic()
    target = universe.select_atoms('chainID PROA and resid 1')
    mask = residue_neighbor_mask(universe.select_atoms('protein'), target.resindices)
    protein = universe.select_atoms('protein')
    assert mask[protein.chainIDs == 'PROA'].sum() == 3
    assert not mask[protein.chainIDs == 'PROB'].any()


def test_sugar_only_contact_sites_retain_ceramide_anchor_ownership(tmp_path):
    cfg = independent(_cfg())
    cfg['selections']['mechanisms']['lipid_contact_selection'] = '(resindex 24:43 and not index 25) or index 44'
    universe = _synthetic()
    universe.add_TopologyAttr('bonds', [(25, 44)])
    universe.atoms[44].chainID = 'GM1a'
    universe.atoms[44].position = [0., 0., 12.]
    observer = build_mechanism_observers(universe, cfg, tmp_path, names=('molecular_contacts',))[0]
    observer.update(universe.trajectory.ts, 0)
    observer.flush(0); observer.finalize()
    data = pd.read_parquet(tmp_path/'extensions/molecular_contacts/lipid_region_specificity.parquet')
    row = data.loc[data.region.eq('TM_A') & data.species.eq('GM1a') & data.leaflet.eq('upper') & data.moiety.eq('any')]
    assert row.contacted_molecules.tolist() == [1]
    assert observer.lipid_molecule_by_atom[44] == 25
    assert observer.lipid_anchor_index_by_molecule[25] >= 0


def test_interface_reduction_is_invariant_to_explicit_domain_order(tmp_path):
    cfg = independent(_cfg())
    cfg['analyses']['protein_interface']['contact_cutoff_A'] = 10.
    cfg['analyses']['protein_interface']['protein_chains'] = {
        'left': 'protein and chainID PROA', 'right': 'protein and chainID PROB'}
    execute(cfg, tmp_path/'aligned', names=('protein_interface',))
    cfg['analyses']['protein_interface']['protein_chains'] = {
        'left': 'protein and chainID PROB', 'right': 'protein and chainID PROA'}
    execute(cfg, tmp_path/'swapped', names=('protein_interface',))
    a, b = [pd.read_parquet(tmp_path/name/'extensions/protein_interface/timeseries.parquet') for name in ('aligned','swapped')]
    pd.testing.assert_frame_equal(a, b)
    assert (a.sdc4_tm_interface_residue_pairs > 0).all()
    assert (a.sdc4_gxxxg_interface_residue_pairs > 0).all()


def test_surface_identity_companion_is_required_and_corruption_preserves_siblings(tmp_path):
    from mdscope.pipeline.persisted_inputs import validate_analysis_output
    from mdscope.registry import required_artifacts
    cfg = independent(_cfg())
    cfg['selections']['mechanisms']['residue_surface_sites'] = {'probe': 'chainID PROA and resid 4 and name CA'}
    execute(cfg, tmp_path, names=('helix_geometry', 'local_membrane'))
    entry = fused_output(tmp_path, 'local_membrane')
    companion = entry.path.parent/'residue_surface_sites.parquet'
    assert companion in required_artifacts(entry, cfg)
    sibling = fused_output(tmp_path, 'helix_geometry').path
    before = sibling.read_bytes()
    companion.write_bytes(b'injected corrupt companion')
    with pytest.raises(RuntimeError, match='invalid required local_membrane artifact'):
        validate_analysis_output(entry, cfg)
    assert sibling.read_bytes() == before


def test_disabling_owner_rebuilds_summary_without_reading_trajectory(tmp_path, monkeypatch):
    from validation_fixture import make_project
    from types import SimpleNamespace
    rep, cfg = make_project(tmp_path, 2)
    cfg = independent(cfg)
    cfg['progress']['enabled'] = False
    root = tmp_path/'results'
    state = runner.RunState(root)
    runner.run_replicate(rep, cfg, root, state)
    repout = root/rep.system/rep.label
    product = fused_output(repout, 'helix_geometry').path
    before = product.stat().st_mtime_ns, product.read_bytes()
    previous = deepcopy(cfg)
    cfg['analyses']['helix_geometry']['enabled'] = False
    assert runner._same_core_configuration(previous, cfg)
    def forbidden(*args, **kwargs):
        raise AssertionError('disable-only resume read a trajectory')
    monkeypatch.setattr(fused_all, 'mda', SimpleNamespace(Universe=forbidden))
    runner.run_replicate(rep, cfg, root, state)
    columns = pd.read_parquet(repout/'summary/timeseries.parquet').columns
    assert not any(col.startswith('sdc4_ectodomain_') or col.startswith('sdc4_tm_A_tilt') for col in columns)
    assert 'sdc4_local_thickness_A' in columns
    assert (product.stat().st_mtime_ns, product.read_bytes()) == before


def test_generic_cohorts_pool_non_sdc4_species_and_moieties():
    from mdscope.mechanisms.molecular_cohorts import pool_molecular_cohorts
    data = pd.DataFrame([dict(time_ps=0., region='domain', leaflet='upper', moiety='head',
        species=species, available_molecules=total, locally_available_molecules=total,
        contacted_molecules=count, locally_contacted_molecules=count)
        for species, total, count in [('LIPA', 2, 1), ('LIPB', 8, 2), ('LIPC', 5, 0)]])
    pooled = pool_molecular_cohorts(data, cohorts={'mixture':['LIPA','LIPB'], 'reference':['LIPC']}, moieties=['head'])
    assert pooled.set_index('cohort').loc['mixture','contact_fraction'] == pytest.approx(.3)
    assert pooled.set_index('cohort').loc['reference','contact_fraction'] == 0.


@pytest.mark.parametrize("legacy", [False, True])
def test_motif_sasa_can_finish_offline_after_specialized_sasa(tmp_path, legacy):
    from mdscope.mechanisms.motif_environment import refresh_saved_sasa
    cfg = _cfg() if legacy else independent(_cfg())
    execute(cfg, tmp_path, names=('motif_environment',))
    source = tmp_path/'profiles/sasa'
    source.mkdir(parents=True)
    pd.DataFrame([dict(time_ps=t, topology_residue_index=r, sasa_nm2=1.)
                  for t in (0.,10.,20.,30.) for r in (0,1,2,3,12,13,14,15)]).to_parquet(source/'residue_sasa.parquet',index=False)
    assert refresh_saved_sasa(tmp_path, cfg)
    frame = pd.read_parquet(tmp_path/'extensions/motif_environment/timeseries.parquet')
    assert frame.sdc4_motif_NxIP_PROA_1_sasa_nm2.tolist() == [4.,4.,4.,4.]
    assert frame.sdc4_motif_NxIP_PROB_1_sasa_nm2.tolist() == [4.,4.,4.,4.]
    path = tmp_path/'extensions/motif_environment/timeseries.parquet'
    before = path.stat().st_mtime_ns
    assert not refresh_saved_sasa(tmp_path, cfg)
    assert path.stat().st_mtime_ns == before


def test_unselected_invalid_map_options_do_not_block_helix_geometry(tmp_path):
    cfg = {'selections': {'protein': 'protein', 'mechanisms': {'map_extent_A': -1.,
            'accessible_area_enabled': True, 'accessible_area_grid_A': 'unused'}},
           'analyses': {'helix_geometry': {'enabled': True, 'tm_chains': {'other': 'chainID PROA and resid 6:12'}}}}
    observer = build_mechanism_observers(_synthetic(), cfg, tmp_path)[0]
    observer.update(observer.u.trajectory.ts, 0)
    observer.flush(0); observer.finalize()
    assert not observer.accessible_area_enabled


def test_mixed_legacy_and_independent_activation_is_rejected():
    from mdscope.config import resolve_config
    with pytest.raises(ValueError, match='sdc4_mechanisms'):
        resolve_config({'analyses': {'sdc4_mechanisms': {'enabled': True},
                                    'helix_geometry': {'enabled': True}},
                        'selections': {'mechanisms': {}},
                        'systems': {'test': {'topology': 'unused.tpr', 'replicates': [{'trajectory':'unused.xtc'}]}}}, check_paths=False)


@pytest.mark.parametrize("positions", [None, [], [-1], [True], [0, 0]])
def test_proline_geometry_requires_explicit_valid_motif_positions(positions):
    from mdscope.config import resolve_config
    raw = {
        "systems": {"test": {"topology": "unused.tpr", "replicates": ["unused.xtc"]}},
        "selections": {"mechanisms": {"motifs": {"custom": "P.P"},
            "motif_roles": {"proline_geometry": "custom"}, "proline_positions": positions}},
        "analyses": {"motif_environment": {"enabled": True}},
    }
    with pytest.raises(ValueError, match="proline_positions"):
        resolve_config(raw, check_paths=False)
    raw["selections"]["mechanisms"]["proline_positions"] = [0, 2]
    assert resolve_config(raw, check_paths=False)["selections"]["mechanisms"]["proline_positions"] == [0, 2]


def test_corrected_owner_audit_remains_authoritative_for_studio_inventory(tmp_path):
    from validation_fixture import make_project
    from mdscope.pipeline.persisted_inputs import inspect_results_directory
    rep, cfg = make_project(tmp_path, 2)
    cfg = independent(cfg)
    cfg['project']['output'] = str(tmp_path/'results')
    cfg['progress']['enabled'] = False
    path = tmp_path/'analysis.yaml'
    root, state = runner.initialize(path, cfg)
    runner.run_replicate(rep, cfg, root, state)
    cfg['analyses']['helix_geometry']['tm_local_tilt'] = True
    runner.initialize(path, cfg)
    runner.run_replicate(rep, cfg, root, state)
    rows = inspect_results_directory(cfg, tmp_path, root)
    row = next(row for row in rows if row['analysis'] == 'helix_geometry')
    assert row['status'] == 'verified_existing', row['reason']
    assert row['source_spec']['tm_local_tilt'] is True


def test_lipid_hbond_ownership_accepts_explicit_non_sdc4_multi_residue_species():
    from mdscope.interactions.lipid_hydrogen_bonds import lipid_molecule_map
    universe = mda.Universe.empty(2, n_residues=2, atom_resindex=[0,1], trajectory=True)
    universe.add_TopologyAttr('names', ['HEAD','TAIL'])
    universe.add_TopologyAttr('resnames', ['PARTA','PARTB'])
    universe.add_TopologyAttr('bonds', [(0,1)])
    owner, species = lipid_molecule_map(universe, universe.atoms, {'synthetic_lipid':'index 0'})
    np.testing.assert_array_equal(owner, [0,0])
    np.testing.assert_array_equal(species, ['synthetic_lipid','synthetic_lipid'])


def test_disabling_last_owner_publishes_only_saved_frame_grid(tmp_path, monkeypatch):
    from validation_fixture import make_project
    from types import SimpleNamespace
    rep, cfg = make_project(tmp_path, 2)
    cfg = independent(cfg)
    for name, spec in cfg['analyses'].items():
        spec['enabled'] = name == 'helix_geometry'
    cfg['progress']['enabled'] = False
    root = tmp_path/'results'
    state = runner.RunState(root)
    runner.run_replicate(rep, cfg, root, state)
    repout = root/rep.system/rep.label
    product = fused_output(repout, 'helix_geometry').path
    before = product.read_bytes()
    cfg['analyses']['helix_geometry']['enabled'] = False
    def forbidden(*args, **kwargs):
        raise AssertionError('last-owner disable reopened a trajectory')
    monkeypatch.setattr(fused_all, 'mda', SimpleNamespace(Universe=forbidden))
    runner.run_replicate(rep, cfg, root, state)
    frame = pd.read_parquet(repout/'summary/timeseries.parquet')
    assert list(frame) == ['time_ps'] and len(frame) == 4
    assert product.read_bytes() == before
    assert not runner._summary_selection_changed(repout, cfg)


@pytest.mark.parametrize('damage', ['columns','time_grid','identities'])
def test_surface_identity_companion_rejects_readable_incomplete_tables(tmp_path, damage):
    from mdscope.pipeline.persisted_inputs import validate_analysis_output
    cfg = independent(_cfg())
    cfg['selections']['mechanisms']['residue_surface_sites'] = {'probe':'chainID PROA and resid 4 and name CA'}
    execute(cfg, tmp_path, names=('local_membrane',))
    entry = fused_output(tmp_path,'local_membrane')
    path = entry.path.parent/'residue_surface_sites.parquet'
    frame = pd.read_parquet(path)
    if damage == 'columns':
        frame = frame[['time_ps']]
    elif damage == 'time_grid':
        frame = frame.iloc[:1]
    else:
        frame['sdc4_surface_site_probe_nearest_lipid_molecule_id'] = np.nan
    frame.to_parquet(path,index=False)
    with pytest.raises(RuntimeError, match='invalid required local_membrane artifact'):
        validate_analysis_output(entry,cfg)


def test_mechanism_topology_preflight_without_coordinates_or_box(tmp_path):
    from mdscope.pipeline.preflight import _validate_mechanism_topology

    cfg = independent(_cfg())
    runtime = _synthetic()
    # Construct a topology-only Universe with exactly the same topology.
    topology = mda.Universe(runtime._topology.copy())
    assert not hasattr(topology, "trajectory")
    counts = {}
    _validate_mechanism_topology(topology, cfg, "synthetic", lambda _: None, counts)
    assert set(counts) == set(MECHANISM_ANALYSES)
    assert counts["helix_geometry"]["coordinate_validation"] == "deferred_to_trajectory"
    assert counts["helix_geometry"]["lipid_counts"] == {
        "BGAL": 5, "CHL1": 5, "GM1a": 5, "POPC": 5}
    assert counts["glycan_conformation"]["hs_atom_counts"] == {"A1": 2, "B1": 2}
    assert counts["glycan_conformation"]["hs_distal_resindices"] == {}
    runtime.dimensions = None
    with pytest.raises(ValueError, match="finite periodic box"):
        build_mechanism_observers(runtime, cfg, tmp_path)
    assert not list(tmp_path.iterdir())
    runtime.dimensions = [100., 100., 100., 90., 90., 90.]
    measured = build_mechanism_observers(runtime, cfg, tmp_path)[0]
    assert measured.audit["hs_distal_resindices"]
    assert "coordinate_validation" not in measured.audit


def test_topology_preflight_still_rejects_overlapping_mechanism_anchors(tmp_path):
    from mdscope.pipeline.preflight import _validate_mechanism_topology

    cfg = independent(_cfg())
    cfg["selections"]["mechanisms"]["lipid_anchors"]["duplicate"] = "resname POPC"
    topology = mda.Universe(_synthetic()._topology.copy())
    with pytest.raises(ValueError, match="overlap"):
        _validate_mechanism_topology(topology, cfg, "synthetic", lambda _: None, {})
    assert not list(tmp_path.iterdir())
