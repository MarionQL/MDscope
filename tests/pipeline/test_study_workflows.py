"""Input attestation, saved-only workflows, replica inputs and saved-generation admission (#372).

Every test writes the small synthetic study of ``tests/study_fixture.py`` and
drives it through ``mdscope``; nothing here is a production selection.
"""

import json
import os
from pathlib import Path

import MDAnalysis as mda
import numpy as np
import pytest
import yaml

from mdscope import cli
from mdscope.core.provenance import file_digest
from tests.study_fixture import write_study


def run(*args):
    return cli.main([str(arg) for arg in args])


def edit(config, change):
    cfg = yaml.safe_load(config.read_text())
    change(cfg)
    config.write_text(yaml.safe_dump(cfg, sort_keys=False))
    return config


def digests(root):
    """Every evidence and receipt file under the study output, by relative path."""
    root = Path(root) / "results" / "replicas"
    return {str(path.relative_to(root)): file_digest(path) for path in sorted(root.rglob("*")) if path.is_file()}


@pytest.fixture
def study(tmp_path):
    config = write_study(tmp_path)
    assert run("execute", config) == 0
    return config


def test_same_size_different_content_cannot_reuse_evidence(study, capsys):
    root = study.parent
    trajectory = root / "plain_r1.xtc"
    before, size, stat = digests(root), trajectory.stat().st_size, trajectory.stat()
    universe = mda.Universe(str(root / "plain.pdb"), str(trajectory))
    rewritten = root / "rewritten.xtc"
    with mda.Writer(str(rewritten), universe.atoms.n_atoms) as writer:
        for ts in universe.trajectory:
            ts.time += 0.5  # only the frame times change
            writer.write(universe.atoms)
    rewritten.replace(trajectory)
    os.utime(trajectory, ns=(stat.st_atime_ns, stat.st_mtime_ns))
    assert trajectory.stat().st_size == size and file_digest(trajectory) != before["plain/r1/inputs.json"]
    capsys.readouterr()
    assert run("execute", study) == 2
    assert "Published evidence is invalid for the configured measurements and was left unchanged" in (
        capsys.readouterr().err)
    assert digests(root) == before  # no evidence or receipt was overwritten
    receipt = json.loads((root / "results/replicas/plain/r1/inputs.json").read_text())
    assert receipt["sources"]["trajectory"]["identity"].startswith("sha256:")


def test_replay_hashes_nothing_and_reopens_no_trajectory(study, monkeypatch, capsys):
    from mdscope.core import provenance
    from mdscope.pipeline import runner

    edit(study, lambda cfg: cfg["analyses"]["membrane"]["runs"].update(
        fixed={"estimator": "lipid_order", "carbons": "name C1 C2 C3", "leaflets": "fixed"}))
    opened = []
    universe = runner._universe

    def track(*paths):
        opened.append(len(paths))
        return universe(*paths)

    monkeypatch.setattr(runner, "_universe", track)
    # Adding a fixed-cohort run binds each replica's cohort once: the necessary initial trajectory read.
    assert run("execute", study) == 0
    assert opened.count(2) == 2 * 4  # cohort frame, then the frame stream for the new run
    opened.clear()
    monkeypatch.setattr(provenance, "file_digest", lambda *a, **k: pytest.fail("replay must not hash inputs"))
    capsys.readouterr()
    assert run("execute", study) == 0
    assert capsys.readouterr().out.count("produced 0") == 4
    # Replay binds topologies and reads the single-frame fit reference, but opens no trajectory
    # and re-derives no cohort: the receipt carries it.
    assert opened == [1, 1] * 4


def test_saved_only_statistics_and_publication_without_inputs(study, tmp_path, monkeypatch, capsys):
    root = study.parent
    assert run("statistics", study, "--output", tmp_path / "first") == 0
    for name in ("plain.pdb", "enriched.pdb", "reference.pdb", *(f"{s}_r{r}.xtc" for s in ("plain", "enriched")
                                                                  for r in (1, 2))):
        (root / name).unlink()
    monkeypatch.setattr(mda, "Universe", lambda *a, **k: pytest.fail("saved-only work opened an input"))
    assert run("plan", study) == 0
    assert run("statistics", study, "--output", tmp_path / "again") == 0
    assert (tmp_path / "again/records.jsonl").read_bytes() == (tmp_path / "first/records.jsonl").read_bytes()
    assert run("publish", study, "--statistics", tmp_path / "again", "--output", tmp_path / "figures") == 0
    assert list((tmp_path / "figures").glob("*.svg"))
    # Commands that read inputs say so.
    capsys.readouterr()
    assert run("validate", study) == 2 and "plain.pdb" in capsys.readouterr().err


def _solvated(root, source, name, extra=10):
    """``source`` topology plus ``extra`` free solvent atoms, and its trajectory or reference."""
    solvent = mda.Universe.empty(extra, n_residues=extra, atom_resindex=np.arange(extra), trajectory=True)
    solvent.add_TopologyAttr("names", ["OW"] * extra)
    solvent.add_TopologyAttr("resnames", ["SOL"] * extra)
    solvent.add_TopologyAttr("resids", np.arange(1, extra + 1))
    solvent.add_TopologyAttr("chainIDs", ["W"] * extra)
    solvent.add_TopologyAttr("elements", ["O"] * extra)
    solvent.add_TopologyAttr("bonds", [])  # so the merged topology keeps the lipids' bonds
    water = np.c_[np.linspace(5, 55, extra), np.full(extra, 5.), np.full(extra, 90.)]
    base = mda.Universe(str(root / source))
    merged = mda.Merge(base.atoms, solvent.atoms)
    merged.atoms.positions = np.r_[base.atoms.positions, water]
    merged.dimensions = base.dimensions
    merged.atoms.write(root / f"{name}.pdb", bonds="all")
    return merged, water


def test_replica_topology_override_with_more_solvent_and_ordered_fit_reference(tmp_path, capsys):
    config = write_study(tmp_path)
    root = tmp_path
    merged, water = _solvated(root, "enriched.pdb", "enriched_solvated")
    trajectory = mda.Universe(str(root / "enriched.pdb"), str(root / "enriched_r2.xtc"))
    with mda.Writer(str(root / "enriched_solvated_r2.xtc"), merged.atoms.n_atoms) as writer:
        for ts in trajectory.trajectory:
            merged.atoms.positions = np.r_[trajectory.atoms.positions, water]
            merged.dimensions = ts.dimensions
            merged.trajectory.ts.time = ts.time
            writer.write(merged.atoms)
    # The same fit-site coordinates as the shared reference, in the solvated atom order.
    _solvated(root, "reference.pdb", "reference_solvated")
    edit(config, lambda cfg: cfg["systems"]["enriched"]["replicas"].update(r2={
        "topology": "enriched_solvated.pdb", "trajectory": "enriched_solvated_r2.xtc",
        "fit_reference": "reference_solvated.pdb"}))
    capsys.readouterr()
    assert run("validate", config, "--bind") == 0
    out = capsys.readouterr().out
    assert "enriched_solvated.pdb): 592 atoms" in out and "fit: 3 sites on reference_solvated.pdb" in out
    assert run("execute", config) == 0 and run("statistics", config) == 0
    receipts = {replica: json.loads((root / f"results/replicas/enriched/{replica}/inputs.json").read_text())
                for replica in ("r1", "r2")}
    assert receipts["r1"]["topology_id"] != receipts["r2"]["topology_id"]
    records = [json.loads(line) for line in (root / "results/statistics/records.jsonl").read_text().splitlines()]
    rmsf = [row for row in records if row["measurement"]["estimator_id"] == "rmsf" and row["record_kind"] == "system"]
    assert {tuple(row["system"]) for row in rmsf} == {("synthetic-bilayer", "plain"), ("synthetic-bilayer", "enriched")}


def test_equal_size_reordered_fit_reference_is_refused(tmp_path, capsys):
    config = write_study(tmp_path)
    reference = mda.Universe(str(tmp_path / "reference.pdb"))
    order = np.arange(reference.atoms.n_atoms)
    order[[0, 1]] = order[[1, 0]]  # first lipid's P and C1 swap places; the atom count is unchanged
    reference.atoms[order].write(tmp_path / "reordered.pdb")
    edit(config, lambda cfg: cfg["fit"].update(reference="reordered.pdb"))
    capsys.readouterr()
    assert run("validate", config, "--bind") == 2
    assert "does not follow the topology's atom order" in capsys.readouterr().err
    assert run("execute", config) == 2 and not (tmp_path / "results").exists()


def test_declared_population_without_anchors_is_refused(tmp_path, capsys):
    config = write_study(tmp_path)

    def declare(cfg):
        for system in cfg["systems"].values():
            system["composition"]["CHOL"] = 5
        cfg["populations"]["CHOL"] = "resname CHOL and name O3"

    edit(config, declare)
    capsys.readouterr()
    assert run("validate", config, "--bind") == 2
    assert "populations.CHOL selects 0 anchors, but systems.plain.composition declares 5" in capsys.readouterr().err


def _burial(root, replica="plain/r1"):
    base = root / "results" / "replicas" / replica
    return next(path.parent for path in base.rglob("manifest.json") if "sasa_burial" in str(path))


def test_damaged_burial_evidence_is_refused_and_kept(study, tmp_path, capsys):
    root = study.parent
    burial = _burial(root)
    part = next(path for path in sorted(burial.iterdir()) if path.name != "manifest.json" and path.is_file())
    data = bytearray(part.read_bytes())
    data[-1] ^= 1
    part.write_bytes(bytes(data))
    before = digests(root)
    capsys.readouterr()
    assert run("execute", study) == 2
    assert "Published burial evidence is invalid for its configured parents and was left unchanged" in (
        capsys.readouterr().err)
    assert run("statistics", study, "--output", tmp_path / "refused") == 2
    assert not (tmp_path / "refused").exists() and digests(root) == before


def test_stale_parent_receipts_refuse_burial_and_keep_siblings(study, tmp_path, capsys):
    root = study.parent
    burial = _burial(root)
    replica = burial.parent
    while replica.parent.name != "plain":
        replica = replica.parent
    others = {key: value for key, value in digests(root).items() if not key.startswith("plain/r1/")}
    # Recompute plain/r1's frame evidence from another sample; its burial keeps the old parent receipts.
    aside = tmp_path / "aside"
    aside.mkdir()
    for path in sorted((replica / "evidence").iterdir()):
        if path.name != "sasa_burial":
            path.rename(aside / path.name)
    edit(study, lambda cfg: cfg.update(frames={"stride": 2}))
    edit(study, lambda cfg: cfg["systems"].update(plain={**cfg["systems"]["plain"],
                                                         "replicas": {"r1": cfg["systems"]["plain"]["replicas"]["r1"]}}))
    stale = file_digest(burial / "manifest.json")
    capsys.readouterr()
    assert run("execute", study, "--system", "plain") == 2
    assert "Published burial evidence is invalid" in capsys.readouterr().err
    assert file_digest(burial / "manifest.json") == stale
    assert {key: value for key, value in digests(root).items() if not key.startswith("plain/r1/")} == others


def test_changed_sampling_refuses_saved_statistics(study, tmp_path, capsys):
    root = study.parent
    assert run("statistics", study, "--output", tmp_path / "first") == 0
    before = digests(root)
    edit(study, lambda cfg: cfg.update(frames={"stride": 2}))
    capsys.readouterr()
    assert run("statistics", study, "--output", tmp_path / "second") == 2
    assert "was executed with frames [0, None, 1], not the configured [0, None, 2]" in capsys.readouterr().err
    assert not (tmp_path / "second").exists()
    # Planning the new sample refuses the existing evidence rather than replacing it.
    assert run("execute", study) == 2
    assert digests(root) == before


def test_unknown_selected_system_is_refused(study, capsys):
    capsys.readouterr()
    assert run("execute", study, "--system", "missing") == 2
    assert "Unknown system 'missing'" in capsys.readouterr().err


def test_oversized_manifest_is_refused_before_it_is_decoded(study, tmp_path, monkeypatch, capsys):
    import mdscope.core.evidence_io as evidence_io

    manifest = next(path for path in (study.parent / "results/replicas").rglob("manifest.json")
                    if "thickness" in str(path))
    manifest.write_bytes(manifest.read_bytes() + b" " * (8 << 20))  # valid JSON, adversarially large
    edit(study, lambda cfg: cfg["statistics"].update(budget_bytes=16 << 20))
    load = evidence_io._load_manifest

    def guard(root):
        assert Path(root) != manifest.parent, "the oversized manifest was decoded"
        return load(root)

    monkeypatch.setattr(evidence_io, "_load_manifest", guard)
    capsys.readouterr()
    assert run("statistics", study, "--output", tmp_path / "refused") == 2
    assert "exceed the statistics metadata budget before they are read; raise statistics.budget_bytes" in (
        capsys.readouterr().err)
    assert not (tmp_path / "refused").exists()
