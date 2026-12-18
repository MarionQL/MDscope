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
from mdscope.core.census import SCHEME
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
    original = file_digest(trajectory)
    universe = mda.Universe(str(root / "plain.pdb"), str(trajectory))
    rewritten = root / "rewritten.xtc"
    with mda.Writer(str(rewritten), universe.atoms.n_atoms) as writer:
        for ts in universe.trajectory:
            ts.time += 0.5  # only the frame times change
            writer.write(universe.atoms)
    rewritten.replace(trajectory)
    os.utime(trajectory, ns=(stat.st_atime_ns, stat.st_mtime_ns))
    assert trajectory.stat().st_size == size and file_digest(trajectory) != original
    capsys.readouterr()
    assert run("statistics", study) == 2
    assert "trajectory has changed filesystem metadata" in capsys.readouterr().err
    assert not (root / "results/statistics").exists()
    assert run("execute", study) == 2
    assert "Published evidence is invalid for the configured measurements and was left unchanged" in (
        capsys.readouterr().err)
    assert digests(root) == before  # no evidence or receipt was overwritten
    receipt = json.loads((root / "results/replicas/plain/r1/inputs.json").read_text())
    assert receipt["sources"]["trajectory"]["identity"].startswith("sha256:")


def test_replay_hashes_nothing_and_reopens_no_trajectory(study, monkeypatch, capsys):
    from mdscope.core import provenance
    from mdscope.pipeline import runner

    edit(study, lambda cfg: cfg["analyses"]["membrane"]["lipid_order"].update(
        fixed={"carbons": "name C1 C2 C3", "leaflets": "fixed"}))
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
        "fit_references": {"peptide": "reference_solvated.pdb"}}))
    capsys.readouterr()
    assert run("validate", config, "--bind") == 0
    out = capsys.readouterr().out
    assert "enriched_solvated.pdb): 592 atoms" in out and "fits.peptide: 3 sites of enriched_solvated.pdb on reference_solvated.pdb" in out
    assert run("execute", config) == 0 and run("statistics", config) == 0
    receipts = {replica: json.loads((root / f"results/replicas/enriched/{replica}/inputs.json").read_text())
                for replica in ("r1", "r2")}
    assert receipts["r1"]["topology_id"] != receipts["r2"]["topology_id"]
    records = [json.loads(line) for line in (root / "results/statistics/records.jsonl").read_text().splitlines()]
    rmsf = [row for row in records if row["measurement"]["estimator_id"] == "rmsf" and row["record_kind"] == "system"]
    assert {row["system"] for row in rmsf} == {"plain", "enriched"}
    assert receipts["r1"]["census"] == receipts["r2"]["census"]


def test_a_replica_writing_each_lipid_in_another_atom_order_binds_the_same_census(tmp_path, capsys):
    """Molecular identity is independent of the order a topology writes each molecule's atoms in (#406)."""
    config = write_study(tmp_path)
    source = mda.Universe(str(tmp_path / "enriched.pdb"), str(tmp_path / "enriched_r2.xtc"))
    order = np.concatenate([residue.atoms.indices[::-1] if residue.resname in ("DPPC", "POPC")
                            else residue.atoms.indices for residue in source.residues])
    assert (order != np.arange(len(order))).any()
    source.atoms[order].write(tmp_path / "enriched_reordered.pdb", bonds="all")
    with mda.Writer(str(tmp_path / "enriched_reordered_r2.xtc"), len(order)) as writer:
        for _ in source.trajectory:
            writer.write(source.atoms[order])
    # A fit reference follows its topology's atom order.
    mda.Universe(str(tmp_path / "reference.pdb")).atoms[order].write(tmp_path / "reference_reordered.pdb")
    edit(config, lambda cfg: cfg["systems"]["enriched"]["replicas"].update(r2={
        "topology": "enriched_reordered.pdb", "trajectory": "enriched_reordered_r2.xtc",
        "fit_references": {"peptide": "reference_reordered.pdb"}}))
    capsys.readouterr()
    assert run("validate", config, "--bind") == 0
    assert run("execute", config) == 0 and run("statistics", config) == 0
    receipts = {replica: json.loads((tmp_path / f"results/replicas/enriched/{replica}/inputs.json").read_text())
                for replica in ("r1", "r2")}
    assert receipts["r1"]["sources"]["topology"]["identity"] != receipts["r2"]["sources"]["topology"]["identity"]
    assert receipts["r1"]["census"] == receipts["r2"]["census"]


def test_a_saved_census_of_another_signature_scheme_is_not_reused(study, tmp_path, capsys):
    path = study.parent / "results/replicas/plain/r1/inputs.json"
    receipt = json.loads(path.read_text())
    # The first canonical-graph scheme, whose first-versus-last check accepted order-dependent forms.
    receipt["census"]["scheme"] = "canonical-molecular-graph/1"
    path.write_text(json.dumps(receipt))
    capsys.readouterr()
    assert run("statistics", study, "--output", tmp_path / "saved") == 2
    assert "plain/r1 needs a fresh input receipt" in capsys.readouterr().err
    assert not (tmp_path / "saved").exists()
    # Execution recomputes the census from the topology and keeps the evidence.
    before = {name: digest for name, digest in digests(study.parent).items() if "/evidence/" in f"/{name}"}
    assert run("execute", study) == 0
    assert json.loads(path.read_text())["census"]["scheme"] == SCHEME != "canonical-molecular-graph/1"
    assert {name: digest for name, digest in digests(study.parent).items() if "/evidence/" in f"/{name}"} == before


def test_replica_specific_solvent_counts_are_admitted_only_where_no_measurement_counts_them(tmp_path, capsys):
    """Owner-approved #406 policy: solvent may differ in count between replicas only where it is declared."""
    config = write_study(tmp_path)
    # Plain replicas hold 12 waters each; enriched replicas 10 and 14.
    waters = {("plain", "r1"): 12, ("plain", "r2"): 12, ("enriched", "r1"): 10, ("enriched", "r2"): 14}
    for (system, replica), extra in waters.items():
        name = f"{system}_{replica}_solvated"
        merged, water = _solvated(tmp_path, f"{system}.pdb", name, extra)
        source = mda.Universe(str(tmp_path / f"{system}.pdb"), str(tmp_path / f"{system}_{replica}.xtc"))
        with mda.Writer(str(tmp_path / f"{name}.xtc"), merged.atoms.n_atoms) as writer:
            for ts in source.trajectory:
                merged.atoms.positions = np.r_[source.atoms.positions, water]
                merged.dimensions = ts.dimensions
                merged.trajectory.ts.time = ts.time
                writer.write(merged.atoms)

    def solvated(cfg):
        cfg["populations"]["SOL"] = "resname SOL and name OW"
        cfg["systems"]["plain"]["composition"]["SOL"] = 12
        cfg["systems"]["enriched"]["composition"] = {"SOL": "replica_specific"}
        for system in ("plain", "enriched"):
            cfg["systems"][system]["replicas"] = {replica: {
                "topology": f"{system}_{replica}_solvated.pdb", "trajectory": f"{system}_{replica}_solvated.xtc"}
                for replica in ("r1", "r2")}
        cfg["analyses"] = {"geometry": cfg["analyses"]["geometry"], "contacts": {"contact_count": {"water": {
            "left": "@peptide", "right": "resname SOL", "cutoff_A": 6.0, "axis_kinds": ["residue", "molecular_type"]}}}}
        for key in ("fits", "publication"):
            cfg.pop(key)

    edit(config, solvated)
    capsys.readouterr()
    assert run("validate", config, "--bind") == 0
    out = capsys.readouterr().out
    assert "enriched_r1_solvated.pdb): 592 atoms; populations DPPC=36, POPC=36, SOL=10" in out
    assert "enriched_r2_solvated.pdb): 596 atoms; populations DPPC=36, POPC=36, SOL=14" in out
    assert run("execute", config) == 0 and run("statistics", config) == 0
    records = [json.loads(line) for line in (tmp_path / "results/statistics/records.jsonl").read_text().splitlines()]
    assert {(row["measurement"]["estimator_id"], row["system"]) for row in records if row["record_kind"] == "system"
            } >= {("contact_count", "enriched"), ("endpoint_distance", "enriched")}
    # A measurement whose eligible population counts the solvent is refused where the counts differ.
    edit(config, lambda cfg: cfg["analyses"].update(structure={"sasa": {"water": {
        "target_selection": "resname SOL", "grouping": "molecular_type", "n_points": 100}}}))
    assert run("execute", config) == 0
    capsys.readouterr()
    assert run("statistics", config, "--output", tmp_path / "counted") == 2
    assert ("sasa/water counts the replica-specific population SOL, whose bound molecules differ between replicas "
            "of enriched") in capsys.readouterr().err
    assert not (tmp_path / "counted").exists()
    # Undeclared, the same replicas are refused before anything is read or written.
    edit(config, lambda cfg: cfg["systems"]["enriched"].pop("composition"))
    assert run("validate", config, "--bind") == 2
    assert ("bind different molecular populations: DPPC=36, POPC=36, SOL=10 versus DPPC=36, POPC=36, SOL=14"
            in capsys.readouterr().err)


def test_a_study_contrast_leaves_single_origin_msd_per_replica(tmp_path):
    """The configured contrast compares systems; a single-origin MSD history is inferred per replica beside it."""
    config = edit(write_study(tmp_path), lambda cfg: (
        cfg["analyses"].update(displacement={"single_origin_msd": {"heads": {"anchors": "@heads"}}}),
        [replica.update(msd_trajectory=replica["trajectory"])
         for system in cfg["systems"].values() for replica in system["replicas"].values()]))
    assert run("execute", config) == 0 and run("statistics", config) == 0
    records = [json.loads(line) for line in (tmp_path / "results/statistics/records.jsonl").read_text().splitlines()]
    msd = [row for row in records if row["measurement"]["estimator_id"] == "single_origin_msd"]
    assert msd and {row["record_kind"] for row in msd} == {"replica"}
    assert {row["reference_system"] for row in records if row["record_kind"] == "contrast"} == {"enriched"}


def test_replicas_binding_different_populations_are_refused_before_any_write(tmp_path, capsys):
    """Replica topologies that bind another molecular census are refused topology-only, before writing (#406)."""
    config = write_study(tmp_path)
    lines = (tmp_path / "enriched.pdb").read_text().splitlines()
    atoms = [line.startswith(("ATOM", "HETATM")) for line in lines]
    # Every POPC's H1A renamed: equal counts, another molecule type for one replica.
    renamed = [line[:12] + " H1X" + line[16:] if atom and line[17:21] == "POPC" and line[12:16] == " H1A" else line
               for line, atom in zip(lines, atoms)]
    (tmp_path / "enriched_renamed.pdb").write_text("\n".join(renamed) + "\n")
    # One POPC relabelled DPPC: its anchor now marks a molecule of another type within DPPC.
    resid = next(line[22:26] for line, atom in zip(lines, atoms) if atom and line[17:21] == "POPC")
    relabelled = [line.replace("POPC", "DPPC") if atom and line[17:21] == "POPC" and line[22:26] == resid else line
                  for line, atom in zip(lines, atoms)]
    (tmp_path / "enriched_relabelled.pdb").write_text("\n".join(relabelled) + "\n")
    cases = {"enriched_renamed.pdb": "Replicas enriched/r1 and enriched/r2 of system enriched bind different "
                                     "molecular populations: equal counts but different molecular signatures",
             "enriched_relabelled.pdb": "populations.DPPC anchors 2 different molecule types (36, 1 molecules)"}
    original = config.read_text()
    for topology, message in cases.items():
        config.write_text(original)
        edit(config, lambda cfg: cfg["systems"]["enriched"]["replicas"]["r2"].update(topology=topology))
        capsys.readouterr()
        assert run("validate", config, "--bind") == 2
        assert message in capsys.readouterr().err
        assert run("execute", config) == 2
        assert message in capsys.readouterr().err
        assert not (tmp_path / "results").exists()


def test_equal_size_reordered_fit_reference_is_refused(tmp_path, capsys):
    config = write_study(tmp_path)
    reference = mda.Universe(str(tmp_path / "reference.pdb"))
    order = np.arange(reference.atoms.n_atoms)
    order[[0, 1]] = order[[1, 0]]  # first lipid's P and C1 swap places; the atom count is unchanged
    reference.atoms[order].write(tmp_path / "reordered.pdb")
    edit(config, lambda cfg: cfg["fits"]["peptide"].update(reference="reordered.pdb"))
    capsys.readouterr()
    assert run("validate", config, "--bind") == 2
    assert "does not follow the topology's atom order" in capsys.readouterr().err
    assert run("execute", config) == 2 and not (tmp_path / "results").exists()


def test_declared_population_without_anchors_is_refused(tmp_path, capsys):
    """A selection that binds nothing is absence only where the composition declares it (#406)."""
    config = write_study(tmp_path)
    edit(config, lambda cfg: cfg["populations"].update(CHOL="resname CHOL and name O3"))
    capsys.readouterr()
    assert run("validate", config, "--bind") == 2
    error = capsys.readouterr().err
    assert "populations.CHOL binds no anchor" in error and "composition: {CHOL: 0}" in error
    edit(config, lambda cfg: cfg["systems"]["plain"]["composition"].update(CHOL=5))
    assert run("validate", config, "--bind") == 2
    assert "populations.CHOL binds 0 molecules, but systems.plain.composition expects 5" in capsys.readouterr().err

    def absent(cfg):
        for system in cfg["systems"].values():
            system.setdefault("composition", {})["CHOL"] = 0

    edit(config, absent)
    assert run("validate", config, "--bind") == 0
    out = capsys.readouterr().out
    assert "systems.plain (plain.pdb): 582 atoms; populations CHOL=0, DPPC=36, POPC=36" in out
    assert not (tmp_path / "results").exists()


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
    assert ("was executed with frames 0 to the end, every frame, not the configured frames 0 to the end, "
            "every 2 frames" in capsys.readouterr().err)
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
    from mdscope.core.resources import Allowance

    monkeypatch.setattr(Allowance, "detect", classmethod(lambda cls, *args, **kwargs: cls(16 << 20)))
    load = evidence_io._load_manifest

    def guard(root):
        assert Path(root) != manifest.parent, "the oversized manifest was decoded"
        return load(root)

    monkeypatch.setattr(evidence_io, "_load_manifest", guard)
    capsys.readouterr()
    assert run("statistics", study, "--output", tmp_path / "refused") == 2
    assert "saved evidence manifest needs" in (
        capsys.readouterr().err)
    assert not (tmp_path / "refused").exists()


def test_saved_generation_checks_source_and_population_declarations_after_relocation(study, tmp_path, monkeypatch,
                                                                                    capsys):
    import shutil

    relocated = tmp_path / "relocated"
    relocated.mkdir()
    shutil.copytree(study.parent / "results", relocated / "results")
    config = relocated / "study.yaml"
    original = study.read_text()
    config.write_text(original)
    monkeypatch.setattr(mda, "Universe", lambda *a, **k: pytest.fail("saved inference opened an input"))
    first = relocated / "valid"
    assert run("statistics", config, "--output", first) == 0
    before = digests(relocated)

    for key, value in (("topology", "other.pdb"), ("trajectory", "other.xtc"), ("msd_trajectory", "unwrapped.xtc")):
        config.write_text(original)
        edit(config, lambda cfg: cfg["systems"]["plain"]["replicas"]["r1"].update({key: value}))
        capsys.readouterr()
        assert run("statistics", config, "--output", relocated / "refused") == 2
        assert f"configured {key} differs from the saved input declaration" in capsys.readouterr().err
    config.write_text(original)
    edit(config, lambda cfg: cfg["populations"].update(DPPC="resname DPPC and name C1"))
    assert run("statistics", config, "--output", relocated / "refused") == 2
    assert "population anchor selections differ" in capsys.readouterr().err
    config.write_text(original)
    edit(config, lambda cfg: cfg["fits"]["peptide"].update(reference="reference_moved.pdb"))
    assert run("statistics", config, "--output", relocated / "refused") == 2
    assert "was not fitted with the configured fits.peptide on this replica" in capsys.readouterr().err
    assert not (relocated / "refused").exists() and digests(relocated) == before


def test_saved_fixed_cohort_requires_original_frame_and_axis(study, tmp_path, monkeypatch, capsys):
    edit(study, lambda cfg: cfg["analyses"]["membrane"]["lipid_order"].update(
        fixed={"carbons": "name C1 C2 C3", "leaflets": "fixed"}))
    assert run("execute", study) == 0
    original = study.read_text()
    before = digests(study.parent)
    for path in (*tmp_path.glob("*.pdb"), *tmp_path.glob("*.xtc")):
        path.unlink()
    monkeypatch.setattr(mda, "Universe", lambda *a, **k: pytest.fail("saved inference opened an input"))
    assert run("statistics", study, "--output", tmp_path / "valid") == 0
    for definition in ({"frame": 1}, {"axis": "x"}):
        study.write_text(original)
        edit(study, lambda cfg: cfg.update(leaflet_cohort=definition))
        capsys.readouterr()
        assert run("statistics", study, "--output", tmp_path / "refused") == 2
        assert "different saved fixed leaflet-cohort frame, definition or binding" in capsys.readouterr().err
    assert not (tmp_path / "refused").exists() and digests(study.parent) == before


def test_fit_reference_identifies_chains_with_repeated_residue_numbers(tmp_path):
    from mdscope.pipeline.runner import fit_reference

    topology = mda.Universe.empty(6, n_residues=6, atom_resindex=np.arange(6), trajectory=True)
    topology.add_TopologyAttr("names", ["CA"] * 6)
    topology.add_TopologyAttr("resnames", ["ALA"] * 6)
    topology.add_TopologyAttr("resids", [1, 2, 3] * 2)
    topology.add_TopologyAttr("chainIDs", ["A"] * 3 + ["B"] * 3)
    topology.atoms.positions = [[0, 0, 0], [1, 1, 0], [0, 2, 0], [0, 0, 5], [1, 1, 5], [0, 2, 5]]

    def write(name, chains, order):
        reference = topology.copy()
        reference.atoms.chainIDs = np.repeat(chains, 3)
        path = tmp_path / f"{name}.pdb"
        reference.atoms[order].write(path)
        return path

    for name, chains in (("ordered", ("A", "B")), ("one_rename", ("X", "B"))):
        fitted = fit_reference("all", topology, write(name, chains, np.arange(6)))
        np.testing.assert_array_equal(fitted.positions, topology.atoms.positions)
    swapped = write("exchanged", ("A", "B"), np.r_[3:6, 0:3])
    with pytest.raises(ValueError, match="does not follow the topology's atom order"):
        fit_reference("all", topology, swapped)
    ambiguous = write("ambiguous", ("X", "Y"), np.arange(6))
    with pytest.raises(ValueError, match="ambiguous or incompatible chain correspondence"):
        fit_reference("all", topology, ambiguous)
    # A unique chemical signature permits both labels to change.
    topology.residues.resnames = ["ALA"] * 3 + ["GLY"] * 3
    renamed = write("renamed", ("X", "Y"), np.arange(6))
    np.testing.assert_array_equal(fit_reference("all", topology, renamed).positions, topology.atoms.positions)


def test_burial_metadata_admits_retained_manifests_and_reload_before_decode(study, monkeypatch):
    from mdscope.core import evidence_io
    from mdscope.pipeline.runner import check_burial, evidence_root, replica_root

    cfg, base, requests = cli._load(study, "statistics")
    burial = next(request for request in requests if request.key.estimator_id == "sasa_burial")
    by_key = {request.key: request for request in requests}
    parents = tuple(by_key[key] for key in burial.dependencies)
    root = replica_root(cfg, base, "plain", "r1")
    paths = [evidence_root(root, request.key) for request in (burial, *parents)]
    parent = paths[1] / "manifest.json"
    parent.write_bytes(parent.read_bytes() + b" " * (256 << 10))
    retained = sum(evidence_io.manifest_retained_bytes(path) for path in paths)
    reload = max(evidence_io.manifest_decode_bytes(path, request.key)
                 for path, request in zip(paths, (burial, *parents)))
    minimum = retained + reload
    load, reads = evidence_io._load_manifest, []

    def record(path):
        reads.append(path)
        return load(path)

    monkeypatch.setattr(evidence_io, "_load_manifest", record)
    with pytest.raises(ValueError, match=f"before manifests are read: needs {minimum} bytes"):
        check_burial(burial, parents, root, budget_bytes=minimum - 1)
    assert not reads
    check_burial(burial, parents, root, budget_bytes=minimum)
    assert reads == [*paths, paths[0]]


def test_saved_binding_admission_includes_live_input_receipt(study, monkeypatch):
    from mdscope.core import evidence_io
    from mdscope.pipeline.runner import evidence_root, receipt_read_bytes, replica_root, saved_sources

    cfg, base, requests = cli._load(study, "statistics")
    plain = cfg["systems"]["plain"]
    cfg["systems"] = {"plain": {**plain, "replicas": {"r1": plain["replicas"]["r1"]}}}
    request = next(item for item in requests if item.key.estimator_id == "thickness")
    replica = replica_root(cfg, base, "plain", "r1")
    path = evidence_root(replica, request.key)
    # Reading needs the live receipt and one whole decode; only the binding is kept, and stays charged.
    minimum = receipt_read_bytes(replica) + evidence_io.manifest_decode_bytes(path, request.key)
    load, decoded = evidence_io._load_manifest, []

    def record(root):
        decoded.append(root)
        return load(root)

    monkeypatch.setattr(evidence_io, "_load_manifest", record)
    with pytest.raises(ValueError, match="manifest needs .* bytes of memory before it is read"):
        saved_sources(cfg, base, requests, {request.key}, budget_bytes=minimum - 1)
    assert not decoded
    sources, remaining = saved_sources(cfg, base, requests, {request.key}, budget_bytes=minimum)
    assert decoded == [path]
    assert sources[request.key]["plain", "r1"].root == path
    binding = sources[request.key]["plain", "r1"].binding
    assert remaining == minimum - evidence_io.binding_retained_bytes(binding)
    assert evidence_io.binding_retained_bytes(binding) < evidence_io.manifest_retained_bytes(path)


def test_saved_generation_rejects_positive_count_for_absent_population(tmp_path, monkeypatch, capsys):
    config = write_study(tmp_path)
    # Replace plain's DPPC with a different synthetic lipid while enriched keeps DPPC.
    topology = tmp_path / "plain.pdb"
    topology.write_text(topology.read_text().replace("DPPC", "DSPC"))

    def with_absence(cfg):
        cfg["systems"]["plain"]["composition"] = {"DSPC": 36, "DPPC": 0, "POPC": 36}
        cfg["systems"]["enriched"]["composition"] = {"DSPC": 0}
        cfg["populations"]["DSPC"] = "resname DSPC and name P"
        cfg["analyses"] = {"membrane": {"area_per_lipid": {"default": {"anchors": "name P"}}}}
        cfg.pop("fits")
        cfg.pop("publication")

    edit(config, with_absence)
    assert run("execute", config) == 0
    receipt = json.loads((tmp_path / "results/replicas/plain/r1/inputs.json").read_text())
    assert {name: entry["count"] for name, entry in receipt["census"]["species"].items()} == {
        "DPPC": 0, "DSPC": 36, "POPC": 36}
    before = digests(tmp_path)
    for path in (*tmp_path.glob("*.pdb"), *tmp_path.glob("*.xtc")):
        path.unlink()
    monkeypatch.setattr(mda, "Universe", lambda *a, **k: pytest.fail("saved inference opened an input"))
    assert run("statistics", config, "--output", tmp_path / "valid") == 0
    assert digests(tmp_path) == before

    edit(config, lambda cfg: cfg["systems"]["plain"]["composition"].update(DPPC=5))
    capsys.readouterr()
    refused = tmp_path / "refused"
    assert run("statistics", config, "--output", refused) == 2
    assert "populations.DPPC binds 0 molecules, but systems.plain.composition expects 5" in capsys.readouterr().err
    assert not refused.exists()
    assert digests(tmp_path) == before


def test_saved_generation_requires_scientific_system_ids_but_allows_presentation(study, monkeypatch, capsys):
    root = study.parent
    before = digests(root)
    for path in (*root.glob("*.pdb"), *root.glob("*.xtc")):
        path.unlink()
    monkeypatch.setattr(mda, "Universe", lambda *a, **k: pytest.fail("saved inference opened an input"))
    valid = root / "valid"
    assert run("statistics", study, "--output", valid) == 0
    original = study.read_text()
    refused = root / "refused"
    for field in ("chemistry", "condition", "role"):
        study.write_text(original)
        edit(study, lambda cfg: cfg["systems"]["plain"].update({field: "different"}))
        capsys.readouterr()
        assert run("statistics", study, "--output", refused) == 2
        assert f"systems.plain.{field} was removed (#406)" in capsys.readouterr().err
        assert not refused.exists()
    study.write_text(original)
    edit(study, lambda cfg: cfg["systems"]["plain"]["composition"].update(POPC=35))
    assert run("statistics", study, "--output", refused) == 2
    assert "populations.POPC binds 36 molecules, but systems.plain.composition expects 35" in capsys.readouterr().err
    assert not refused.exists()

    def restyle(cfg):
        plain = cfg["systems"]["plain"]
        plain.update(label="Renamed plain", color="#224466")
        plain["replicas"]["r1"]["label"] = "First"
        cfg["systems"]["enriched"].update(label="Renamed enriched")

    study.write_text(original)
    edit(study, restyle)
    restyled = root / "restyled"
    assert run("statistics", study, "--output", restyled) == 0
    assert (restyled / "records.jsonl").read_bytes() == (valid / "records.jsonl").read_bytes()
    assert run("publish", study, "--statistics", restyled, "--output", root / "published") == 0
    published = json.loads((root / "published" / "manifest.json").read_text())
    assert published["systems"] == [
        {"system": "plain", "label": "Renamed plain", "color": "#224466", "replicas": {"r1": "First"}},
        {"system": "enriched", "label": "Renamed enriched", "color": "#006971", "replicas": {}}]
    assert digests(root) == before


@pytest.mark.parametrize("generation", ["receipt", "evidence"])
def test_earlier_persisted_generations_are_refused_before_any_write(study, capsys, generation):
    """Version 1 receipts and evidence keyed replicas by project (#406); they are refused, never rewritten."""
    root = study.parent
    replica = root / "results/replicas/plain/r1"
    receipt = json.loads((replica / "inputs.json").read_text())
    assert receipt["version"] == 2 and receipt["replica"] == ["plain", "r1"]
    if generation == "receipt":
        receipt.update(version=1, replica=["synthetic-bilayer", "plain", "r1"])
        (replica / "inputs.json").write_text(json.dumps(receipt))
        message = "is not a version 2 input receipt"
    else:
        path = next(replica.glob("evidence/*/*/manifest.json"))
        manifest = json.loads(path.read_text())
        assert manifest["version"] == 2
        path.write_text(json.dumps({**manifest, "version": 1}))
        message = "this version reads version 2 generations"
    before = digests(root)
    capsys.readouterr()
    for command in (("execute", study), ("statistics", study)):
        assert run(*command) == 2
        assert message in capsys.readouterr().err
    assert digests(root) == before
    assert not (root / "results/statistics").exists()


def test_removed_project_namespace_is_refused_with_its_migration(tmp_path, capsys):
    config = write_study(tmp_path)
    edit(config, lambda cfg: cfg.update(project={"name": "synthetic-bilayer", "output": cfg.pop("output")}))
    assert run("validate", config) == 2
    assert "project was removed (#406)" in capsys.readouterr().err
    assert not (tmp_path / "results").exists()
