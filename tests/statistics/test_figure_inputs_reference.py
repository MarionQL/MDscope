"""Independent oracles for canonical saved data, without rendering."""

from math import log
from pathlib import Path
from runpy import run_path

import numpy as np
import pandas as pd
import pytest

from mdscope.statistics.figure_inputs import AXIS, COUNTS, DSSP, EVENTS, FRAME_GRID, ROLES, write_figure_inputs
from mdscope.statistics.hbond_profiles import eligible_zeros, hbond_profiles
from mdscope.statistics.secondary_structure import replica_diversity, residue_axis, state_regions


def assignments(states="HH", prefix="P", offset=0):
    labels = ["ALA10", "GLY200", "ILE201", "SER350", "PHE400"]
    return pd.DataFrame(
        [(time, offset+i, f"{prefix}:{r}", state) for time, state in enumerate(states)
         for i, r in enumerate(labels)],
        columns=["time_ps", "topology_residue_index", "residue", "dssp"],
    )


def save(root, relative, table):
    path = root / relative
    path.parent.mkdir(parents=True, exist_ok=True)
    table.to_parquet(path, index=False)


@pytest.mark.reference
def test_dssp_equally_weights_replicas_and_verifies_dependencies(tmp_path):
    before, after = tmp_path / "summary1", tmp_path / "summary2"
    before.mkdir()
    after.mkdir()
    a, b, c = [tmp_path / name for name in ("r1", "r2", "r3")]
    save(a, DSSP, assignments("HHHH"))
    save(b, DSSP, assignments("EE"))
    save(c, DSSP, assignments("HC", offset=9))
    cfg = {"analyses": {"dssp": {"enabled": True}}}
    population = {"mixed": [a, b], "alternates": [c]}
    write_figure_inputs(cfg, tmp_path, before, before, population, False)
    folder = before / "figure_inputs/dssp"
    d = pd.read_parquet(folder / "condition_diversity.parquet")
    half_entropy = log(2) / log(3)
    mixed, alternating = d.loc[d.system.eq("mixed")], d.loc[d.system.eq("alternates")]
    np.testing.assert_allclose(mixed.within_entropy, 0)
    np.testing.assert_allclose(mixed.replica_disagreement, half_entropy)
    np.testing.assert_allclose(alternating.within_entropy, half_entropy)
    np.testing.assert_allclose(alternating.replica_disagreement, 0)
    contrasts = pd.read_parquet(folder / "diversity_contrasts.parquet")
    np.testing.assert_allclose(contrasts.within_entropy, half_entropy)

    write_figure_inputs(cfg, tmp_path, before, after, population, True)
    output = after / "figure_inputs/dssp/condition_diversity.parquet"
    assert output.stat().st_mtime_ns == (folder / output.name).stat().st_mtime_ns
    write_figure_inputs(cfg, tmp_path, before, after, dict(reversed(list(population.items()))), True)
    reverse = pd.read_parquet(output.with_name("diversity_contrasts.parquet"))
    assert reverse.system_1.unique().tolist() == ["alternates"]
    np.testing.assert_allclose(reverse.within_entropy, -half_entropy)
    (b / DSSP).unlink()
    write_figure_inputs(cfg, tmp_path, before, after, population, True)
    partial = pd.read_parquet(output).query("system == 'mixed'")
    assert partial.within_entropy.isna().all()
    assert partial.n_replicates_observed.eq(1).all()
    assert partial.n_replicates_expected.eq(2).all()


@pytest.mark.reference
def test_dssp_missing_frames_and_regions_use_topology_order():
    data = assignments()
    full = replica_diversity(data).assign(system="A", dominant_occupancy=1., dominant_state="H")
    regions = state_regions(full, 4)
    assert regions.residues.tolist() == [full.residue.tolist()]
    assert state_regions(full.drop(index=2), 4).empty
    incomplete = replica_diversity(data.drop(index=5))
    assert np.isnan(incomplete.iloc[0].within_entropy)
    assert incomplete.iloc[0].n_frames_observed == 1
    with pytest.raises(ValueError, match="ambiguous|Ambiguous"):
        replica_diversity(pd.concat([data, assignments(prefix="OTHER")]))


@pytest.mark.reference
def test_hbonds_counts_any_event_multiplicity_chemistry_and_alpha(tmp_path):
    a, missing = tmp_path / "r1", tmp_path / "r2"
    sequence = pd.concat([assignments(), assignments(prefix="Q", offset=5)])
    axis = residue_axis(sequence)
    backbone = (0., "P:PHE400:N", "P:PHE400:H", "P:ALA10:O", "intra_P")
    side = (0., "P:PHE400:N", "P:PHE400:H", "P:ALA10:OE1", "intra_P")
    reverse = (2., "P:ALA10:N", "P:ALA10:H", "P:PHE400:O", "intra_P")
    inter = (2., "Q:ALA10:N", "Q:ALA10:H", "P:PHE400:O", "interchain")
    events = pd.DataFrame([backbone, backbone, side, reverse, inter],
                          columns=["time_ps", "donor", "hydrogen", "acceptor", "interaction_class"])
    counts = pd.DataFrame(dict(time_ps=[0., 1., 2., 3.], hydrogen_bond_total_count=[2, 0, 2, 0]))
    out = hbond_profiles(events, counts, axis)
    intra = out["pairs"].query("scope == 'intrachain'").iloc[0]
    assert (intra.occupancy, intra.mean_bonds) == (.5, .75)
    assert out["atomic"].occupancy.eq(.25).all()
    assert set(out["atomic"].chemistry) == {"backbone_backbone", "backbone_side_chain"}
    assert out["alpha"].donor_residue.tolist() == ["P:PHE400"]
    assert out["alpha"].occupancy.tolist() == [.25]
    assert out["participation"].query("category == 'interchain'").mean_bonds.tolist() == [.25, .25]
    assert hbond_profiles(events.iloc[:0], counts.assign(hydrogen_bond_total_count=0), axis)["pairs"].empty
    with pytest.raises(ValueError, match="counts disagree"):
        hbond_profiles(events, counts.assign(hydrogen_bond_total_count=0), axis)
    with pytest.raises(ValueError, match="outside sampled frame"):
        hbond_profiles(events.assign(time_ps=10), counts, axis)
    assert hbond_profiles(events, counts, axis.drop(index=2))["alpha"].empty

    save(a, AXIS, axis[["topology_residue_index", "residue"]])
    save(a, EVENTS, events)
    save(a, COUNTS, counts)
    outdir = tmp_path / "statistics"
    outdir.mkdir()
    write_figure_inputs({"analyses": {"hydrogen_bonds": {"enabled": True}}},
                        tmp_path, outdir, outdir, {"A": [a, missing]}, False)
    saved = outdir / "figure_inputs/hydrogen_bonds"
    coverage = pd.read_parquet(saved / "replica_coverage.parquet")
    assert coverage.status.tolist() == ["observed_events_only", "missing_saved_inputs"]
    assert set(pd.read_parquet(saved / "replica_pairs.parquet").replicate) == {"r1"}


@pytest.mark.reference
def test_snapshot_uses_periodic_slab_and_bilayer_origin():
    import MDAnalysis as mda

    snapshot = run_path(str(Path(__file__).resolve().parents[2] / "scripts/extract_density_snapshot.py"))
    universe = mda.Universe.empty(6, n_residues=6, atom_resindex=np.arange(6), trajectory=True)
    universe.add_TopologyAttr("names", ["P"] * 4 + ["X", "X"])
    universe.add_TopologyAttr("resnames", ["LIP"] * 4 + ["LIG", "LIG"])
    universe.dimensions = [20, 20, 40, 90, 90, 90]
    # Asymmetric wrapped leaflets avoid an exact half-box phase ambiguity.
    universe.atoms.positions = np.array([[0, 0, 3], [0, 1, 3], [0, 0, 37], [0, 1, 37],
                                         [19.5, 12, 2], [5, 12, 2]])
    points, selections, _ = snapshot["snapshot_points"](
        universe, {"membrane_center_selection": "name P", "selections": {"target": "name X"}}, 2., 0.)
    assert points.atom_index.tolist() == [4]
    np.testing.assert_allclose(points[["y_A", "z_A"]], [[2., 2.]], atol=1e-6)
    assert selections.n_atoms.tolist() == [2]


@pytest.mark.reference
def test_hbond_zero_needs_both_attested_roles_in_the_same_replica():
    axis = residue_axis(assignments())
    cols = ["time_ps", "donor", "hydrogen", "acceptor", "interaction_class"]
    events = pd.DataFrame([(0., "P:PHE400:N", "P:PHE400:H", "P:GLY200:O", "intra_P"),
                           (1., "P:ILE201:N", "P:ILE201:H", "P:ALA10:O", "intra_P")], columns=cols)
    counts = pd.DataFrame(dict(time_ps=[0., 1., 2., 3.], hydrogen_bond_total_count=[1, 1, 0, 0]))
    base = hbond_profiles(events, counts, axis)
    other = events.assign(acceptor=["P:ALA10:O", "P:SER350:O"])
    candidates = hbond_profiles(other, counts, axis)["atomic"].drop(
        columns=["occupancy", "mean_bonds", "n_frames", "alpha_i_to_i_minus_4"])
    assert base["alpha"].empty
    roles = pd.DataFrame([
        ("donor", 1, "P:PHE400:N", 2, "P:PHE400:H"),
        ("donor", 3, "P:ILE201:N", 4, "P:ILE201:H"),
        ("acceptor", 5, "P:GLY200:O", -1, ""),
        ("acceptor", 6, "P:ALA10:O", -1, ""),
    ], columns=["role", "atom_index", "atom", "hydrogen_index", "hydrogen"])
    eligible_zeros(base, candidates, axis, len(counts), roles)
    assert base["alpha"].occupancy.tolist() == [0.]
    assert base["pairs"].query("residue_1 == 'P:ALA10' and residue_2 == 'P:PHE400'").occupancy.tolist() == [0.]
    assert "P:SER350:O" not in base["atomic"].acceptor.tolist()

    empty = hbond_profiles(events.iloc[:0], counts.assign(hydrogen_bond_total_count=0), axis)
    eligible_zeros(empty, candidates, axis, len(counts), roles)
    assert empty["alpha"].occupancy.tolist() == [0.]
    assert empty["pairs"].occupancy.eq(0).all()


@pytest.mark.reference
def test_dssp_grid_detects_entirely_missing_frame(tmp_path):
    rep = tmp_path / "rep"
    dest = tmp_path / "statistics"
    dest.mkdir()
    save(rep, DSSP, assignments("HH"))
    save(rep, FRAME_GRID, pd.DataFrame({"time_ps": [0., 1., 2.]}))
    cfg = {"analyses": {"dssp": {"enabled": True}}}
    write_figure_inputs(cfg, tmp_path, dest, dest, {"A": [rep]}, False)
    table = pd.read_parquet(dest / "figure_inputs/dssp/replica_diversity.parquet")
    assert table.n_frames.eq(3).all()
    assert table.n_frames_observed.eq(2).all()
    assert table.within_entropy.isna().all()
    assert table.grid_source.eq("replicate_summary").all()
    with pytest.raises(ValueError, match="outside expected"):
        replica_diversity(assignments("HH"), [0., 2.])


@pytest.mark.reference
def test_hbond_roles_supply_zero_in_event_free_replica_without_dssp(tmp_path):
    first, second = tmp_path / "first", tmp_path / "second"
    from mdscope.contracts.statistics import STATISTICS_FAMILIES
    from mdscope.statistics.dispatch import analyze_project

    dest = tmp_path / "project_summary/statistics"
    axis = residue_axis(assignments())[["topology_residue_index", "residue"]]
    roles = pd.DataFrame([
        ("donor", 1, "P:PHE400:N", 2, "P:PHE400:H"),
        ("acceptor", 3, "P:ALA10:O", -1, ""),
    ], columns=["role", "atom_index", "atom", "hydrogen_index", "hydrogen"])
    event = pd.DataFrame([(0., "P:PHE400:N", "P:PHE400:H", "P:ALA10:O", "intra_P")],
                         columns=["time_ps", "donor", "hydrogen", "acceptor", "interaction_class"])
    for rep, observed in [(first, True), (second, False)]:
        save(rep, AXIS, axis)
        save(rep, ROLES, roles)
        save(rep, EVENTS, event if observed else event.iloc[:0])
        save(rep, COUNTS, pd.DataFrame({"time_ps": [0., 1.],
                                        "hydrogen_bond_total_count": [int(observed), 0]}))
    cfg = {"analyses": {"hydrogen_bonds": {"enabled": True}},
           "progress": {"enabled": False},
           "statistics": {"families": dict.fromkeys(STATISTICS_FAMILIES, False)}}
    population = {"A": [first, second]}
    analyze_project(cfg, tmp_path, population)
    path = dest / "figure_inputs/hydrogen_bonds"
    condition = pd.read_parquet(path / "condition_pairs.parquet")
    assert condition.occupancy.tolist() == [.25]
    assert condition.n_replicates_observed.tolist() == [2]
    assert pd.read_parquet(path / "replica_coverage.parquet").status.eq("static_roles_attested").all()
    staged = tmp_path / "staged"
    analyze_project(cfg, tmp_path, population, output_root=staged)
    target = staged / "project_summary/statistics/figure_inputs/hydrogen_bonds/condition_pairs.parquet"
    original = path / "condition_pairs.parquet"
    assert target.stat().st_mtime_ns == original.stat().st_mtime_ns
    original.write_bytes(b"corrupt")
    analyze_project(cfg, tmp_path, population, output_root=staged)
    assert pd.read_parquet(target).occupancy.tolist() == [.25]
    (second / ROLES).unlink()
    analyze_project(cfg, tmp_path, population, output_root=staged)
    assert pd.read_parquet(target).occupancy.isna().all()
    save(second, FRAME_GRID, pd.DataFrame({"time_ps": [0., 1., 2.]}))
    with pytest.raises(ValueError, match="count grid disagrees"):
        analyze_project(cfg, tmp_path, population, output_root=staged)


@pytest.mark.reference
def test_evidence_regions_require_adjacency_in_both_topologies():
    from mdscope.contracts.evidence import synthesis_settings
    from mdscope.statistics.evidence import canonical
    from mdscope.statistics.patterns import detect_patterns

    labels = ["P:ALA10", "P:GLY200", "P:ILE201"]
    first = pd.DataFrame({"system": "A", "residue": labels, "chain": "P",
                          "topology_residue_index": [5, 6, 7]})
    second = first.assign(system="B", topology_residue_index=[15, 16, 17])
    facts = pd.DataFrame([{
        "record_type": "contrast", "pointwise_result": "excludes_reference", "family": "profiles",
        "analysis": "dssp", "metric": "dssp_helix_occupancy", "estimator": "mean", "estimate": .3,
        "system_1": "A", "system_2": "B", "scientific_family": "secondary_structure",
        "observable": canonical({"position_label": label}), "evidence_id": str(i),
    } for i, label in enumerate(labels)])
    settings = synthesis_settings({})
    contiguous = detect_patterns(facts, settings, pd.concat([first, second]))
    assert contiguous.pattern.tolist() == ["contiguous_residue_response"]
    gapped = second.assign(topology_residue_index=[15, 16, 18])
    assert detect_patterns(facts, settings, pd.concat([first, gapped])).empty
