"""Fused observer tests: MDAnalysis detector parity and chunk recovery."""
import json

import MDAnalysis as mda
import numpy as np
import pandas as pd
from MDAnalysis.analysis.hydrogenbonds.hbond_analysis import HydrogenBondAnalysis
from MDAnalysis.coordinates.memory import MemoryReader

from mdscope.interactions.hydrogen_bonds import write_hbond_identity, write_hydrogen_bonds
from mdscope.pipeline.fused_extensions import FusedExtensions


def _universe():
    u = mda.Universe.empty(
        8, n_residues=4, atom_resindex=[0, 0, 0, 1, 1, 1, 2, 3],
        trajectory=True,
    )
    u.add_TopologyAttr("names", ["N", "H", "O", "N", "H", "O", "P", "P"])
    u.add_TopologyAttr("resnames", ["ALA", "ALA", "POPC", "POPE"])
    u.add_TopologyAttr("resids", [1, 2, 3, 4])
    u.add_TopologyAttr("bonds", [(0, 1), (3, 4)])
    base = np.array([
        [1., 1., 1.], [2., 1., 1.], [11.6, 1., 1.],
        [9., 1., 1.], [10., 1., 1.], [3.6, 1., 1.],
        [3., 3., 1.], [7., 3., 1.],
    ], dtype=np.float32)
    frames = np.array([base + [0., .05 * i, 0.] for i in range(5)])
    boxes = np.tile([50., 50., 50., 90., 90., 90.], (5, 1))
    u.load_new(frames, format=MemoryReader, dimensions=boxes)
    return u


def _cfg():
    return {
        "selections": {"protein": "resname ALA"},
        "trajectory": {"start": 0, "stop": 5, "stride": 1, "chunk_frames": 2},
        "time": {"dt_ps": 5., "origin_ps": 10.},
        "analyses": {
            "hydrogen_bonds": {
                "enabled": True, "mode": "protein_protein",
                "donors_sel": "resname ALA and name N",
                "hydrogens_sel": "resname ALA and name H",
                "acceptors_sel": "resname ALA and name O",
                "d_h_cutoff_A": 1.2, "d_a_cutoff_A": 3.,
                "angle_cutoff_deg": 150., "update_selections": False,
            },
            "lipid_hydrogen_bonds": {"enabled": False},
            "dssp": {"enabled": False},
            "sasa": {"enabled": False},
            "local_environment": {
                "enabled": True, "protein_selection": "resname ALA",
                "lipid_selection": "resname POPC POPE",
                "motifs": {}, "contact_cutoff_A": 5.,
            },
        },
    }


def _run(root, resume=False):
    u, cfg = _universe(), _cfg()
    observer = FusedExtensions(u, cfg, root)
    if resume:
        for k in range(3):
            observer.update(u.trajectory[k], k)
            if k == 1:
                observer.flush(0)
        observer.flush(1)  # simulate a chunk written just before a crash
        u, cfg = _universe(), _cfg()
        observer = FusedExtensions(u, cfg, root)
        observer.prune_from(1)
        first, part = 2, 1
    else:
        observer.prune_from(0)
        first, part = 0, 0
    for k in range(first, 5):
        observer.update(u.trajectory[k], k)
        if (k + 1) % 2 == 0:
            observer.flush(part)
            part += 1
    if observer.frames % 2:
        observer.flush(part)
    observer.finalize()
    return u, cfg


def test_hbond_and_local_observers_restart_parity(tmp_path):
    clean, resumed = tmp_path / "clean", tmp_path / "resumed"
    u, cfg = _run(clean)
    _run(resumed, resume=True)
    for path in (
        "interactions/hydrogen_bonds/events.parquet",
        "interactions/hydrogen_bonds/count_timeseries.parquet",
        "interactions/hydrogen_bonds/residue_axis.parquet",
        "interactions/hydrogen_bonds/static_roles.parquet",
        "extensions/local_environment/timeseries.parquet",
        "extensions/local_environment/residue_contacts.parquet",
    ):
        pd.testing.assert_frame_equal(
            pd.read_parquet(clean / path),
            pd.read_parquet(resumed / path),
            check_dtype=False,
        )
    # Independently traverse the same MemoryReader with the stock
    # MDAnalysis HydrogenBondAnalysis.run implementation.
    s = cfg["analyses"]["hydrogen_bonds"]
    hba = HydrogenBondAnalysis(
        u, donors_sel=s["donors_sel"], hydrogens_sel=s["hydrogens_sel"],
        acceptors_sel=s["acceptors_sel"],
        between=["resname ALA", "resname ALA"],
        d_h_cutoff=s["d_h_cutoff_A"], d_a_cutoff=s["d_a_cutoff_A"],
        d_h_a_angle_cutoff=s["angle_cutoff_deg"], update_selections=False,
    )
    hba.run(start=0, stop=5, step=1)
    expected = tmp_path / "reference"
    write_hydrogen_bonds(u, cfg, expected, hba.results.hbonds, hba.frames, hba.times)
    write_hbond_identity(hba, cfg, expected)
    for name in ("events.parquet", "count_timeseries.parquet", "residue_axis.parquet", "static_roles.parquet"):
        pd.testing.assert_frame_equal(
            pd.read_parquet(clean / "interactions/hydrogen_bonds" / name),
            pd.read_parquet(expected / "interactions/hydrogen_bonds" / name),
            check_dtype=False, check_exact=False, rtol=1e-6, atol=1e-6,
        )
    assert len(pd.read_parquet(clean / "extensions/local_environment/timeseries.parquet")) == 5
    timing = json.loads((clean / "fused_extensions_timings.json").read_text())
    assert set(timing["enabled"]) == {"hydrogen_bonds", "local_environment"}


def test_standalone_local_environment_matches_fused_saved_outputs(tmp_path):
    """Both execution paths must save the same frame and residue contracts."""
    from mdscope.config import Replicate
    from mdscope.mechanisms.local_environment import run_local_environment
    from mdscope.pipeline.fused_all import run_fused_only

    u = _universe()
    pdb, dcd = tmp_path / "local.pdb", tmp_path / "local.dcd"
    with mda.Writer(str(pdb), n_atoms=len(u.atoms)) as writer:
        writer.write(u.atoms)
    with mda.Writer(str(dcd), n_atoms=len(u.atoms)) as writer:
        for frame in u.trajectory:
            writer.write(u.atoms)

    cfg = _cfg()
    cfg["analyses"]["hydrogen_bonds"]["enabled"] = False
    rep = Replicate("toy", 1, pdb, dcd, "rep1")
    standalone, fused = tmp_path / "standalone", tmp_path / "fused"
    direct = run_local_environment(rep, cfg, standalone)
    run_fused_only(rep, cfg, fused, only=("local_environment",))
    assert direct["frames"] == 5

    for filename in ("timeseries.parquet", "residue_contacts.parquet"):
        path = "extensions/local_environment/" + filename
        pd.testing.assert_frame_equal(
            pd.read_parquet(standalone / path),
            pd.read_parquet(fused / path),
            check_dtype=False, check_exact=False, rtol=0, atol=1e-12,
        )


def test_local_environment_measurement_returns_topology_residue_contacts():
    """Source-frame contact counts are retained without trajectory execution."""
    from mdscope.mechanisms.local_environment import (
        local_environment_frame,
        prepare_local_environment,
    )

    u, cfg = _universe(), _cfg()
    u.trajectory[0]
    state = prepare_local_environment(u, cfg)
    row, contacts = local_environment_frame(state, u, 10.0)
    assert row["time_ps"] == 10.0
    # Direct Euclidean reference for frame 0: protein residue 0 touches
    # POPC, while residue 1 touches both POPC and POPE within 5 Angstrom.
    assert row["local_protein_lipid_contact_residues_count"] == 2
    assert row["local_POPC_contact_residues_count"] == 2
    assert row["local_POPE_contact_residues_count"] == 1
    assert contacts == [(10.0, 0, 1, 1, 1, 1), (10.0, 1, 2, 2, 3, 1)]


def test_selective_extension_chunk_pruning_preserves_other_completed_analyses(
        tmp_path):
    """A partial SASA replay must not remove completed H-bond/SASA chunks."""
    import types

    cache = tmp_path / "cache"
    for name in ("sasa__environment", "sasa__baseline",
                 "sasa_atoms_environment", "hydrogen_bonds"):
        folder = cache / name
        folder.mkdir(parents=True)
        (folder / "part-000000.parquet").write_bytes(name.encode())

    observer = FusedExtensions.__new__(FusedExtensions)
    observer.cache = cache
    observer.solvation = None
    observer.hydration = None
    observer.hb = {}
    observer.dssp = None
    observer.local = None
    observer.sasa = {"environment": types.SimpleNamespace()}
    observer.prune_from(0)

    assert not (cache / "sasa__environment/part-000000.parquet").exists()
    assert not (cache / "sasa_atoms_environment/part-000000.parquet").exists()
    assert (cache / "sasa__baseline/part-000000.parquet").read_bytes() == b"sasa__baseline"
    assert (cache / "hydrogen_bonds/part-000000.parquet").read_bytes() == b"hydrogen_bonds"


def test_sasa_replay_filters_validated_named_runs(monkeypatch):
    """Keep complete reference validation but process only requested states."""
    import mdscope.pipeline.fused_extensions as extension_module

    all_states = {"baseline": object(), "environment": object()}
    monkeypatch.setattr(extension_module, "sasa_instances",
                        lambda u, cfg: all_states)
    observer = FusedExtensions.__new__(FusedExtensions)
    observer.u = object()
    observer.cfg = {}
    observer.sasa_run_ids = ("environment",)
    observer._setup_sasa()
    assert list(observer.sasa) == ["environment"]


def test_chunked_hbonds_preserve_exact_fractional_time_grid(tmp_path):
    u, cfg = _universe(), _cfg()
    coords = np.repeat(u.atoms.positions[None, ...], 12, axis=0)
    u.load_new(coords, format=MemoryReader,
               dimensions=np.tile([50., 50., 50., 90., 90., 90.], (12, 1)))
    cfg['time'] = {'dt_ps': .1, 'origin_ps': 0.}
    cfg['analyses']['local_environment']['enabled'] = False
    observer = FusedExtensions(u, cfg, tmp_path)
    for i, ts in enumerate(u.trajectory):
        observer.update(ts, i)
        if (i + 1) % 6 == 0:
            observer.flush(i // 6)
    observer.finalize()
    folder = tmp_path / 'interactions/hydrogen_bonds'
    expected = np.arange(12) * .1
    np.testing.assert_array_equal(pd.read_parquet(folder / 'count_timeseries.parquet').time_ps,
                                  expected)
    events = pd.read_parquet(folder / 'events.parquet')
    np.testing.assert_array_equal(events.time_ps.unique(), expected)


def test_hbond_identity_attests_bonded_static_roles_without_dssp(tmp_path):
    u, cfg = _universe(), _cfg()
    spec = cfg["analyses"]["hydrogen_bonds"]
    spec["donors_sel"] = None
    hba = HydrogenBondAnalysis(
        u, hydrogens_sel=spec["hydrogens_sel"], acceptors_sel=spec["acceptors_sel"],
        between=["resname ALA", "resname ALA"], update_selections=False,
    )
    write_hbond_identity(hba, cfg, tmp_path)
    folder = tmp_path / "interactions/hydrogen_bonds"
    roles = pd.read_parquet(folder / "static_roles.parquet")
    assert set(zip(roles.query("role == 'donor'").atom_index,
                   roles.query("role == 'donor'").hydrogen_index)) == {(0, 1), (3, 4)}
    assert set(roles.query("role == 'acceptor'").atom_index) == {2, 5}
    assert pd.read_parquet(folder / "residue_axis.parquet").topology_residue_index.tolist() == [0, 1]
    dynamic = HydrogenBondAnalysis(
        u, hydrogens_sel=spec["hydrogens_sel"], acceptors_sel=spec["acceptors_sel"],
        between=["resname ALA", "resname ALA"], update_selections=True,
    )
    write_hbond_identity(dynamic, cfg, tmp_path)
    assert pd.read_parquet(folder / "static_roles.parquet").empty
    assert len(pd.read_parquet(folder / "residue_axis.parquet")) == 2
