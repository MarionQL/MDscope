"""Every catalog estimator through one study and the whole command workflow (#406 S8).

The study runs the selections, analyses and figures of the reference example
(``examples/reference.yaml``: all 49 estimators, both chemistries
of the two shared contact estimators) on a synthetic membrane–protein
system, through ``mdscope execute``, ``statistics`` and ``publish``:

* three systems × three replicas, every system using the same replica names;
* one replica with its own topology holding ions its siblings lack (no population names them);
* physical-time sampling in ns over replicas that store frames every 10 ps or
  every 5 ps, so one request resolves to different frame slices;
* two named fits on one shared reference structure (with the same coordinates in
  the ions replica's own atom order), with a chain measured in its own and in
  the other chain's alignment;
* an interrupted execution that resumes to the evidence of an uninterrupted
  one, a replay that produces nothing, a run added later that is produced
  alone, and a changed fit that is refused without touching evidence;
* saved-only statistics and publication after every input is removed.

The synthetic coordinates are made so that each estimator has support, not
to be physically realistic: a lattice bilayer whose lipids wander
laterally, two four-residue ALA backbones above the upper leaflet and
waters that hydrogen-bond to chain A's amides in some frames. Independent
oracles of the individual estimators are in their own test modules; this
one checks that they compose, with closed-form checks of the thickness,
the sampled time grids and the fitted RMSD.
"""

import json
import shutil
from pathlib import Path

import MDAnalysis as mda
import numpy as np
import pytest
import yaml

from mdscope import cli
from mdscope.config import load_config, resolve_config
from mdscope.config.runs import measurement_path
from mdscope.contracts.measurements import estimator_definitions
from mdscope.core.provenance import file_digest
from mdscope.pipeline import streaming

pytestmark = [pytest.mark.integration, pytest.mark.slow]

ROOT = Path(__file__).resolve().parents[2]
SYSTEMS = ("s0", "s1", "s2")
REPLICAS = ("r1", "r2", "r3")
NX, SPACING, LZ, HALF, CENTER, STEP = 6, 10., 100., 20., 50., 1.
BOX = [NX * SPACING, NX * SPACING, LZ, 90., 90., 90.]
# C→H directions of each tail carbon (normal along z), as in the membrane oracles.
TAILS = {"DPPC": (((0, 0, 1), (0, 0, -1)), ((1, 0, 0), (0, 1, 0))),
         "POPC": (((0, 0, 1), (0, 0, -1)), ((1, 0, 0), (0, 1, 0)), ((np.sqrt(2 / 3), 0, np.sqrt(1 / 3)),))}
# One ALA backbone residue (N, CA, C, O) and the step between residues; H on N and CB on CA.
BACKBONE = np.array([[0., 0., 0.], [1.46, 0., 0.], [2.05, 1.38, 0.], [1.51, 2.42, 0.]])
RESIDUE_STEP = np.array([3.25, .7, 0.])
RESIDUES, WATERS, BULK = 4, 8, 6
# Chain B's center beside chain A, across the interface whose residue contacts form and break.
CHAIN_B = np.array([17., 22., 0.])
SPAN_PS, START_NS, STRIDE_NS = 150., .02, .01


def kinds():
    return ["POPC" if (lipid // NX + lipid % NX) % 2 else "DPPC" for lipid in range(2 * NX * NX)]


def topology(ions=0):
    """Lipids (with a headgroup OH), chains A and B (ALA: N, H, CA, C, O, CB), SOL waters (O, H1, H2) and ``ions`` SOD, with bonds."""
    names, elements, resnames, resids, chains, residues, bonds = [], [], [], [], [], [], []

    def residue(atoms, resname, resid, chain, internal):
        base, index = len(names), (residues[-1] + 1 if residues else 0)
        for name in atoms:
            names.append(name)
            elements.append("Na" if name == "SOD" else name[0])
            residues.append(index)
        resnames.append(resname)
        resids.append(resid)
        chains.append(chain)
        bonds.extend((base + a, base + b) for a, b in internal)
        return base

    for lipid, kind in enumerate(kinds(), 1):
        atoms, internal = ["P"], []
        for k, hydrogens in enumerate(TAILS[kind]):
            carbon = len(atoms)
            internal.append((carbon - (1 + len(TAILS[kind][k - 1]) if k else 1), carbon))
            atoms.append(f"C{k + 1}")
            for h in range(len(hydrogens)):
                internal.append((carbon, len(atoms)))
                atoms.append(f"H{k + 1}{'ABC'[h]}")
        # A headgroup hydroxyl: the donor and acceptor of the lipid–lipid H-bond runs.
        internal += [(0, len(atoms)), (len(atoms), len(atoms) + 1)]
        atoms += ["OH", "HO"]
        residue(atoms, kind, lipid, "L", internal)
    for chain in "AB":
        previous = None
        for resid in range(1, RESIDUES + 1):
            # N, H, CA, C, O, CB
            base = residue(["N", "H", "CA", "C", "O", "CB"], "ALA", resid, chain,
                           [(0, 1), (0, 2), (2, 3), (3, 4), (2, 5)])
            if previous is not None:
                bonds.append((previous + 3, base))
            previous = base
    for resid in range(1, WATERS + BULK + 1):
        residue(["O", "H1", "H2"], "SOL", resid, "W", [(0, 1), (0, 2)])
    for resid in range(1, ions + 1):
        residue(["SOD"], "SOD", resid, "I", [])
    universe = mda.Universe.empty(len(names), n_residues=len(resnames), atom_resindex=residues, trajectory=True)
    for attribute, values in (("names", names), ("elements", elements), ("resnames", resnames),
                              ("resids", resids), ("chainIDs", [chains[r] for r in residues]), ("bonds", bonds)):
        universe.add_TopologyAttr(attribute, values)
    universe.dimensions = BOX
    return universe


def chain_template(origin):
    """Six atoms per residue (N, H, CA, C, O, CB) of an ALA backbone placed at ``origin``."""
    atoms = []
    for index in range(RESIDUES):
        # A zig-zag keeps the CA sites off one line, so a rigid fit on them is defined.
        n, ca, c, o = BACKBONE + RESIDUE_STEP * index + (0., 0., .9 * (index % 2)) + origin
        atoms += [n, n + (-.3, -.95, 0.), ca, c, o, ca + (0., 0., 1.53)]
    return np.asarray(atoms)


def frame(k, rng, drift, ions, state):
    """One frame of system ``k``: thicker by ``k·STEP``, lipids displaced by ``drift``, waters set by ``state``."""
    half = HALF + k * STEP
    positions = []
    for lipid, kind in enumerate(kinds()):
        i, j = (lipid % (NX * NX)) // NX, lipid % NX
        upper = lipid >= NX * NX
        anchor = np.array([(i + .5) * SPACING, (j + .5) * SPACING,
                           CENTER + (half if upper else -half) + rng.normal(0, .2)])
        anchor[:2] = (anchor[:2] + drift[lipid]) % (NX * SPACING)
        inward = np.array([0., 0., -1. if upper else 1.])
        positions.append(anchor)
        for site, hydrogens in enumerate(TAILS[kind]):
            carbon = anchor + inward * 2 * (site + 1)
            positions.append(carbon)
            positions += [carbon + 1.1 * np.asarray(h) for h in hydrogens]
        positions += [anchor + (1.5, 0., 0.), anchor + (2.46, 0., 0.)]
    surface = CENTER + half + 4.
    chain_a = chain_template(np.array([12., 14., surface]) + rng.normal(0, .15, 3))
    chain_a += rng.normal(0, .05, chain_a.shape)
    turn = .02 * state.sum()
    rotation = np.array([[np.cos(turn), -np.sin(turn), 0.], [np.sin(turn), np.cos(turn), 0.], [0., 0., 1.]])
    chain_b = chain_template(np.zeros(3))
    chain_b = (chain_b - chain_b.mean(axis=0)) @ rotation.T + CHAIN_B + (0., 0., surface)
    chain_b += rng.normal(0, .05, chain_b.shape)
    positions += list(chain_a) + list(chain_b)
    for water in range(WATERS + BULK):
        if water < WATERS:
            # Water w faces the amide N–H of residue w mod 4 of chain A: a 2.9 Å linear H-bond, or 8 Å away.
            residue = water % RESIDUES
            nitrogen, hydrogen = chain_a[6 * residue], chain_a[6 * residue + 1]
            bond = (hydrogen - nitrogen) / np.linalg.norm(hydrogen - nitrogen)
            oxygen = nitrogen + bond * (2.9 if state[water] else 8.) + (0., 0., 1.5 * (water // RESIDUES))
        else:
            oxygen = np.array([5. + 8. * (water - WATERS), 50., 90.]) + rng.normal(0, .2, 3)
        positions += [oxygen, oxygen + (.96, 0., 0.), oxygen + (-.24, .93, 0.)]
    positions += [np.array([10. + 12. * ion, 10., 8.]) + rng.normal(0, .2, 3) for ion in range(ions)]
    return np.asarray(positions, dtype=np.float32)


def _protein_reference():
    surface = CENTER + HALF + 4.
    chain_b = chain_template(np.zeros(3))
    chain_b = chain_b - chain_b.mean(axis=0) + CHAIN_B + (0., 0., surface)
    return np.concatenate([chain_template(np.array([12., 14., surface])), chain_b])


PROTEIN_REFERENCE = _protein_reference()


def write_inputs(root):
    """Topologies (their first replica's first frame, with the canonical protein pose) and every trajectory.

    Returns the stored frame interval in ps of each replica.
    """
    intervals = {}
    for k, system in enumerate(SYSTEMS):
        for index, replica in enumerate(REPLICAS):
            extra = 3 if (system, replica) == ("s1", "r3") else 0
            interval = 5. if replica == "r2" else 10.
            intervals[system, replica] = interval
            rng = np.random.default_rng(97 * k + index)
            drift = np.zeros((2 * NX * NX, 2))
            state = rng.random(WATERS) < .5
            frames = []
            for step in range(int(SPAN_PS / interval) + 1):
                if step and step % int(10. / interval) == 0:
                    # Lateral random walk every 10 ps, whatever the stored interval.
                    drift += rng.normal(0, .4, drift.shape)
                    flip = rng.random(WATERS) < .3
                    state = np.where(flip, ~state, state)
                frames.append(frame(k, rng, drift, extra, state))
            universe = topology(extra)
            path = root / (f"{system}_{replica}.pdb" if extra else f"{system}.pdb")
            if extra or index == 0:
                universe.atoms.positions = frames[0]
                # Every topology holds one canonical protein pose: the shared reference of the RMSD contrast.
                universe.select_atoms("chainID A B").positions = PROTEIN_REFERENCE
                universe.atoms.write(path, bonds="all")
            universe = mda.Universe(str(path))
            with mda.Writer(str(root / f"{system}_{replica}.xtc"), universe.atoms.n_atoms) as writer:
                for step, positions in enumerate(frames):
                    universe.atoms.positions = positions
                    universe.dimensions = BOX
                    universe.trajectory.ts.time = step * interval
                    writer.write(universe.atoms)
    # One fit reference structure for the study, and the same coordinates in s1/r3's own atom set.
    shutil.copyfile(root / "s0.pdb", root / "reference.pdb")
    shared = mda.Universe(str(root / "s0.pdb")).atoms.positions
    own = mda.Universe(str(root / "s1_r3.pdb"))
    own.atoms.positions = np.concatenate([shared, own.atoms.positions[len(shared):]])
    own.atoms.write(root / "s1_r3-reference.pdb", bonds="all")
    return intervals


def catalog_config():
    """The reference example's selections, analyses and figures, re-targeted to the synthetic inputs."""
    example = yaml.safe_load((ROOT / "examples" / "reference.yaml").read_text())
    analyses = example["analyses"]
    analyses["structure"]["dssp"]["secondary"].pop("backend_version")
    # Physical times within the synthetic trajectories' 150 ps.
    analyses["displacement"]["diffusion_coefficient"]["lipids"]["fit_window_ps"] = [20, 100]
    analyses["derived"]["defaults"]["horizon_ps"] = 60
    analyses["derived"]["event_survival_function"]["interface_survival"]["duration_step_ps"] = 10
    # A coarse volume: every bin is an estimand of the draws, and its count buys no coverage.
    analyses["distributions"]["density_3d"]["hydration"]["bins"]["width"] = 20
    example["publication"]["figures"]["distributions.density_3d.hydration"]["slices"] = [{"axis": "z", "at": 10}]
    publication = {**example["publication"], "systems": ["s0", "s2"], "contrasts": ["s2_minus_s0"], "formats": ["svg"]}
    # Left to its baseline, which never draws a temporal history.
    publication["figures"].pop("displacement.single_origin_msd.lipids")
    return {
        "output": "results",
        "systems": {system: {
            "topology": f"{system}.pdb", "composition": {"DPPC": 36, "POPC": 36},
            "replicas": {replica: {
                "trajectory": f"{system}_{replica}.xtc",
                **({"topology": f"{system}_{replica}.pdb", "fit_references": {
                    "chain_a_ca": "s1_r3-reference.pdb", "chain_b_ca": "s1_r3-reference.pdb"}}
                   if (system, replica) == ("s1", "r3") else {})}
                for replica in REPLICAS}} for system in SYSTEMS},
        "frames": {"unit": "ns", "start": START_NS, "stride": STRIDE_NS},
        "execution": {"chunk_frames": 5},
        "fits": {"chain_a_ca": {"selection": "chainID A and name CA", "reference": "reference.pdb"},
                 "chain_b_ca": {"selection": "chainID B and name CA", "reference": "reference.pdb"}},
        "leaflet_cohort": example["leaflet_cohort"],
        "selections": example["selections"],
        "populations": example["populations"],
        "analyses": analyses,
        "statistics": {"contrasts": {"s2_minus_s0": ["s0", "s2"]}, "draws": 200, "block_frames": 2, "min_effective": 4,
                       "min_blocks": 3},
        "publication": publication,
    }


def run(*args):
    return cli.main([str(arg) for arg in args])


def evidence(root):
    """Digest of every saved replica file; an input receipt without its files' location stat caches."""
    base, saved = root / "results" / "replicas", {}
    for path in sorted(base.rglob("*")):
        if path.name == "inputs.json":
            receipt = json.loads(path.read_text())
            for source in receipt["sources"].values():
                source.pop("receipt")
            for fit in receipt["fits"].values():
                fit.pop("file_receipt", None)
            for attested in (receipt.get("grids") or {}).get("attested", {}).values():
                attested["trajectory"].pop("receipt")
            saved[str(path.relative_to(base))] = receipt
        elif path.is_file():
            saved[str(path.relative_to(base))] = file_digest(path)
    return saved


def configured(config):
    """The study's canonical requests by measurement path."""
    return {measurement_path(request): request for request in resolve_config(load_config(config, check_paths=False))}


def records(path):
    return [json.loads(line) for line in Path(path).read_text().splitlines()]


@pytest.fixture(scope="module")
def study(tmp_path_factory):
    """The study after an interrupted execution was resumed, and the interrupted system executed uninterrupted."""
    root = tmp_path_factory.mktemp("catalog")
    intervals = write_inputs(root)
    authored = root / "authored.yaml"
    authored.write_text(yaml.safe_dump(catalog_config(), sort_keys=False))
    # The documented workflow: resolve pins the detected mkdssp version and states every default.
    config = root / "study.yaml"
    assert run("resolve", authored, "--output", config) == 0
    # The interrupted system executed without interruption, for comparison.
    reference = tmp_path_factory.mktemp("catalog-reference")
    for path in root.iterdir():
        if path.is_file():
            shutil.copy(path, reference / path.name)
    assert run("execute", reference / "study.yaml", "--system", "s0") == 0
    # Interrupt the first replica after it committed one part, then resume.
    commit, calls = streaming.commit_evidence_part, []

    def interrupted(*args, **kwargs):
        calls.append(True)
        if len(calls) == 2:
            raise KeyboardInterrupt("interrupted")
        return commit(*args, **kwargs)

    streaming.commit_evidence_part = interrupted
    try:
        with pytest.raises(KeyboardInterrupt):
            run("execute", config)
    finally:
        streaming.commit_evidence_part = commit
    assert (root / "results" / "replicas" / "s0" / "r1" / "stream" / "checkpoint.json").is_file()
    assert run("execute", config) == 0
    return root, config, reference, intervals


def test_every_catalog_estimator_is_configured_and_planned(study):
    root, config, _, _ = study
    requests = configured(config)
    assert {request.key.estimator_id for request in requests.values()} == {
        definition.id for definition in estimator_definitions()}
    assert len(estimator_definitions()) == 49
    chemistry = {tuple(path.split(".")[:2]): json.loads(dict(request.criterion_values).get("chemistry", "null"))
                 for path, request in requests.items()}
    for estimator in ("connected_partner_fraction", "shared_entity_bridge_occupancy"):
        assert chemistry["contacts", estimator] == "geometric"
        assert chemistry["hydrogen_bonds", estimator] == "hydrogen_bond"


def test_interrupted_execution_resumes_to_the_uninterrupted_evidence(study):
    root, _, reference, _ = study
    resumed, uninterrupted = evidence(root), evidence(reference)
    assert {path for path in uninterrupted if not path.startswith("s0/")} == set()
    assert {path: saved for path, saved in resumed.items() if path.startswith("s0/")} == uninterrupted
    # Every frame estimator streamed evidence in every replica; saved-only ones are derived later.
    streamed = {path.split("/")[3] for path in resumed if path.split("/")[2:3] == ["evidence"]}
    derived = {definition.id for definition in estimator_definitions()
               if definition.family == "derived" or definition.id == "sasa_burial"}
    assert streamed | derived == {definition.id for definition in estimator_definitions()}
    assert not (root / "results" / "replicas" / "s0" / "r1" / "stream").exists()


def test_each_replica_resolves_the_physical_request_on_its_own_stored_interval(study):
    root, _, _, intervals = study
    for (system, replica), interval in intervals.items():
        receipt = json.loads((root / "results" / "replicas" / system / replica / "inputs.json").read_text())
        resolved = receipt["sampling"]["resolved"]
        step = round(STRIDE_NS * 1000 / interval)
        first = round(START_NS * 1000 / interval)
        assert resolved["frames"] == [first, None, step]
        assert resolved["first_sampled_ps"] == pytest.approx(START_NS * 1000)
        assert resolved["sampled_interval_ps"] == pytest.approx(STRIDE_NS * 1000)
        assert resolved["n_sampled"] == len(range(first, int(SPAN_PS / interval) + 1, step))
        assert receipt["census"]["species"]["DPPC"]["count"] == receipt["census"]["species"]["POPC"]["count"] == 36
    # The replica with extra ions binds the same population census as its siblings.
    receipts = {replica: json.loads((root / "results" / "replicas" / "s1" / replica / "inputs.json").read_text())
                for replica in REPLICAS}
    assert receipts["r3"]["topology_id"] != receipts["r1"]["topology_id"]
    assert receipts["r3"]["census"] == receipts["r1"]["census"]


def test_replay_produces_nothing_and_an_added_run_is_produced_alone(study, tmp_path, capsys):
    root, config, _, _ = study
    work = tmp_path / "work"
    shutil.copytree(root, work, symlinks=True)
    config = work / config.name
    before = evidence(work)
    capsys.readouterr()
    assert run("execute", config) == 0
    assert capsys.readouterr().out.count("produced 0") == len(SYSTEMS) * len(REPLICAS)
    assert evidence(work) == before
    # A run added later, in a new alignment, is produced alone; existing evidence is untouched.
    cfg = yaml.safe_load(config.read_text())
    cfg["fits"]["whole"] = {"selection": "name CA"}
    cfg["analyses"]["structure"]["rmsd"]["a_in_complex"] = {"selection": "chainID A and name CA", "fit": "whole"}
    config.write_text(yaml.safe_dump(cfg, sort_keys=False))
    assert run("execute", config) == 0
    after = evidence(work)
    assert {path: digest for path, digest in after.items() if path in before and "inputs.json" not in path} == {
        path: digest for path, digest in before.items() if "inputs.json" not in path}
    added = {path.split("/")[0] + "/" + path.split("/")[1] for path in set(after) - set(before)}
    assert added == {f"{system}/{replica}" for system in SYSTEMS for replica in REPLICAS}
    assert all("rmsd" in path for path in set(after) - set(before))
    # Changing a fit that saved evidence used is refused before anything is written.
    cfg["fits"]["chain_b_ca"]["selection"] = "chainID B and name CA CB"
    config.write_text(yaml.safe_dump(cfg, sort_keys=False))
    capsys.readouterr()
    assert run("execute", config) == 2
    assert "rmsd" in capsys.readouterr().err
    assert evidence(work) == after


def test_saved_only_statistics_and_publication_cover_every_estimator(study, tmp_path, capsys):
    root, config, _, _ = study
    assert run("statistics", config, "--output", tmp_path / "with-inputs") == 0
    # A copy without any input file: inference and publication read only saved evidence and receipts.
    work = tmp_path / "saved"
    shutil.copytree(root, work, symlinks=True, ignore=shutil.ignore_patterns("*.pdb", "*.xtc"))
    config = work / config.name
    shutil.copytree(tmp_path / "with-inputs", work / "statistics")
    assert run("statistics", config, "--output", work / "statistics-saved") == 0
    assert (work / "statistics-saved" / "records.jsonl").read_bytes() == (
        work / "statistics" / "records.jsonl").read_bytes()
    saved = records(work / "statistics" / "records.jsonl")
    assert {record["measurement"]["estimator_id"] for record in saved} == {
        definition.id for definition in estimator_definitions()}
    for record in saved:
        assert set(record) >= {"system", "reference_system", "replica"} and "project" not in record
        assert record["system"] in SYSTEMS
        if record["record_kind"] == "replica":
            assert record["replica"][0] == record["system"] and record["replica"][1] in REPLICAS
        if record["record_kind"] == "contrast":
            assert (record["reference_system"], record["system"]) == ("s0", "s2")
        else:
            assert record["reference_system"] is None
    # Thickness: twice the configured half-thickness of each system, within the anchors' height noise.
    thickness = {record["system"]: record["value"] for record in saved
                 if record["measurement"]["estimator_id"] == "thickness" and record["record_kind"] == "system"}
    assert thickness == pytest.approx({system: 2 * (HALF + k * STEP) for k, system in enumerate(SYSTEMS)}, abs=.1)
    capsys.readouterr()
    assert run("publish", config, "--statistics", work / "statistics", "--output", work / "publication") == 0
    captured = capsys.readouterr()
    lines = captured.out.splitlines()
    manifest = json.loads((work / "publication" / "manifest.json").read_text())
    assert (work / "publication" / "records.jsonl").read_bytes() == (
        work / "statistics" / "records.jsonl").read_bytes()
    decisions = manifest["decisions"]
    assert {item["measurement"]["estimator_id"] for item in decisions} == {
        definition.id for definition in estimator_definitions()}
    assert {item["status"] for item in decisions} <= {"generated", "skipped", "unsupported"}
    assert all(item["reason"] for item in decisions if item["status"] != "generated")
    # Every figure the reference example asks for is drawn, except the one it disables.
    asked = {path for path, item in catalog_config()["publication"]["figures"].items()
             if not isinstance(item, dict) or item.get("enabled", True)}
    drawn = {item["path"] for item in decisions if item["status"] == "generated"}
    assert asked <= drawn, asked - drawn
    assert all(set(item["artifacts"]) <= set(manifest["artifacts"]) for item in decisions
               if item["status"] == "generated")
    # Temporal histories are supplementary and never a baseline figure.
    history = next(item for item in decisions if item["measurement"]["estimator_id"] == "single_origin_msd")
    assert history["status"] == "unsupported" and "supplementary" in history["reason"]
    # One disposition per decision, then the output directory; the allowance line is a diagnostic on stderr.
    assert lines[-1] == str(work / "publication") and len(lines) == len(decisions) + 1
    assert sum(line.startswith("INFO memory allowance ") for line in captured.err.splitlines()) == 1


def test_fitted_rmsd_matches_an_independent_superposition(study):
    """Chain B measured in its own and in chain A's alignment, against MDAnalysis' superposition."""
    from MDAnalysis.analysis.align import rotation_matrix

    from mdscope.core.evidence_io import iter_evidence, load_evidence_manifest
    from mdscope.pipeline.observers import evidence_root

    root, config, _, intervals = study
    requests = configured(config)
    system, replica = "s1", "r2"
    universe = mda.Universe(str(root / f"{system}.pdb"), str(root / f"{system}_{replica}.xtc"))
    reference = mda.Universe(str(root / f"{system}.pdb"))
    a, b = (universe.select_atoms(f"chainID {chain} and name CA") for chain in "AB")
    ref_a, ref_b = (reference.select_atoms(f"chainID {chain} and name CA").positions.astype(float) for chain in "AB")
    interval = intervals[system, replica]
    oracles = {"b_internal": [], "b_relative_to_a": []}
    for ts in universe.trajectory[round(START_NS * 1000 / interval)::round(STRIDE_NS * 1000 / interval)]:
        for name, fit, fit_ref in (("b_internal", b, ref_b), ("b_relative_to_a", a, ref_a)):
            mobile = fit.positions.astype(float)
            rotation, _ = rotation_matrix(mobile - mobile.mean(axis=0), fit_ref - fit_ref.mean(axis=0))
            moved = (b.positions.astype(float) - mobile.mean(axis=0)) @ rotation.T + fit_ref.mean(axis=0)
            oracles[name].append(np.sqrt(np.mean(np.sum((moved - ref_b) ** 2, axis=1))))
    assert oracles["b_internal"] != pytest.approx(oracles["b_relative_to_a"], abs=1e-3)
    for name, expected in oracles.items():
        key = requests[f"structure.rmsd.{name}"].key
        root_of = evidence_root(root / "results" / "replicas" / system / replica, key)
        manifest = load_evidence_manifest(root_of, key=key)
        values = np.ma.concatenate([batch.values[:, 0] for batch in iter_evidence(
            manifest, root_of, replica=manifest.replica, key=key, window=manifest.window,
            groups=((name,),), roles=(manifest.streams[0].role,), budget_bytes=4 << 20)])
        assert not np.ma.getmaskarray(values).any(), f"{name}: a sampled frame has no fitted RMSD"
        np.testing.assert_allclose(values.filled(np.nan), expected, rtol=0, atol=1e-3)
