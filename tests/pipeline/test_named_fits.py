"""Named fits: several alignments in one trajectory pass, each measured run bound to the fit it names (#406).

Two rigid four-site chains, A and B. Within each chain three bonded CA sites
carry the fit and the fourth, CB, is displaced, so a run fitted on its own
chain's F sites measures exactly that displacement. Chain B also turns about
its own centroid relative to A, so B measured in A's alignment has a closed
form too. The whole complex is checked against MDAnalysis' independent
superposition.
"""
from dataclasses import replace
import json
import shutil

import MDAnalysis as mda
from MDAnalysis.analysis.align import rotation_matrix
from MDAnalysis.coordinates.memory import MemoryReader
import numpy as np
import pytest
import yaml

from mdscope.config import load_config, resolve_config
from mdscope.config.runs import measurement_path, measurement_requests
from mdscope.contracts.outputs import ObservationState
from mdscope.core.evidence_io import iter_evidence
from mdscope.pipeline import runner, streaming
from mdscope.pipeline.observers import build_observers, evidence_root, plan_replica
from mdscope.pipeline.runner import fit_reference
from mdscope.pipeline.streaming import run_replica
from tests.pipeline.test_study_workflows import digests, edit, run
from tests.study_fixture import CONFIG, write_study

BOX, FRAMES, AMBIGUOUS = 100., 6, 4
SHAPE = np.array([[0., 0., 0.], [1.5, 0., 0.], [1.5, 1.5, 0.], [1.5, 1.5, 1.5]])
REFERENCE = np.r_[SHAPE + 20., SHAPE @ np.diag([1., -1., 1.]) + [30., 20., 20.]]
FITS = {"chain_a": "chainID A and name CA", "chain_b": "chainID B and name CA", "complex": "name CA"}
RUNS = {
    "rmsd": {"a_internal": ("chainID A", "chain_a"), "b_internal": ("chainID B", "chain_b"),
             "b_relative_to_a": ("chainID B", "chain_a"), "a_in_complex": ("chainID A", "complex")},
    "rmsf": {"a_sites": ("chainID A and name CA", "chain_a")},
}


def turn(angle):
    c, s = np.cos(angle), np.sin(angle)
    return np.array([[c, -s, 0.], [s, c, 0.], [0., 0., 1.]])


def displacement(chain, frame):
    return np.array([0., 0., (0.4 if chain == "A" else 0.7) * frame])


def b_in_a_frame(frame):
    """Chain B in A's alignment: turned 0.2·frame rad about its centroid, M displaced."""
    b = REFERENCE[4:]
    center = b.mean(axis=0)
    moved = (b - center) @ turn(0.2 * frame).T + center
    moved[3] += displacement("B", frame)
    return moved


def coordinates(frame):
    """The pair turned and translated rigidly, wrapped into the box; frame AMBIGUOUS stretches B's CA–CB bond."""
    a = REFERENCE[:4].copy()
    a[3] += displacement("A", frame)
    pair = np.r_[a, b_in_a_frame(frame)]
    center = REFERENCE[:4].mean(axis=0)
    x = (pair - center) @ turn(0.5 * frame).T @ turn(0.3).T + center + [3. * frame, -2., 95. + frame]
    if frame == AMBIGUOUS:
        x[7] += [BOX / 2, 0., 0.]
    return x % BOX


def topology():
    universe = mda.Universe.empty(8, n_residues=8, atom_resindex=np.arange(8), trajectory=True)
    universe.add_TopologyAttr("names", ["CA", "CA", "CA", "CB"] * 2)
    universe.add_TopologyAttr("chainIDs", ["A"] * 4 + ["B"] * 4)
    universe.add_TopologyAttr("resnames", ["ALA"] * 8)
    universe.add_TopologyAttr("resids", [1, 2, 3, 4] * 2)
    universe.add_TopologyAttr("masses", [1.] * 8)
    universe.add_TopologyAttr("bonds", [(0, 1), (1, 2), (2, 3), (4, 5), (5, 6), (6, 7)])
    universe.atoms.positions = REFERENCE
    return universe


def config(runs=RUNS, fits=FITS, **extra):
    return {"fits": {name: {"selection": selection} for name, selection in fits.items()},
            "analyses": {"structure": {
                **{estimator: {run: {"selection": selection, "fit": fit}
                               for run, (selection, fit) in named.items()} for estimator, named in runs.items()},
                **extra}}}


def requests_for(document):
    return {measurement_path(request): request for request in measurement_requests(document)}


def fits_for(document, requests, universe):
    """Each fitted run's FitReference: the one its named fit binds on this topology, as the runner builds it."""
    by_name = {name: fit_reference(spec["selection"], universe, None, f"fits.{name}")
               for name, spec in document["fits"].items()}
    names = {(estimator, run): spec["fit"] for estimator, named in document["analyses"]["structure"].items()
             for run, spec in named.items() if "fit" in spec}
    return {request.key: by_name[names[request.key.estimator_id, request.key.run_id]]
            for request in requests.values() if request.coordinate_role == "fitted"}


def execute(root, document, opened=None, transforms=None):
    """Measure one replica the way the runner binds it: each fitted run to the FitReference its fit names."""
    universe = topology()
    requests = requests_for(document)
    fits = fits_for(document, requests, universe)
    plan = plan_replica(tuple(requests.values()), universe, root, replica=("pair", "r1"),
                        trajectory_id="pair", fits=fits)

    def reader():
        if opened is not None:
            opened.append(True)
        return topology().load_new(np.stack([coordinates(f) for f in range(FRAMES)]).astype(np.float32),
                                   format=MemoryReader, dimensions=np.tile([BOX] * 3 + [90.] * 3, (FRAMES, 1)))

    manifests = run_replica(plan, build_observers(plan), reader, root, chunk_frames=4, encoding="npy")
    return plan, {path: read(root, manifests[request.key]) for path, request in requests.items()
                  if request.key in manifests}


def read(root, manifest):
    """Every group of the first evidence role: values (missing as NaN) and states, frames first."""
    role = manifest.streams[0].role
    values, states = [], []
    for group in dict.fromkeys(stream.group for stream in manifest.streams if stream.role == role):
        stripes = list(iter_evidence(manifest, evidence_root(root, manifest.binding.key), replica=manifest.replica,
                                     key=manifest.binding.key, window=manifest.window, groups=(group,),
                                     roles=(role,), budget_bytes=4 << 20))
        values.append(np.ma.concatenate([b.values[:, 0] for b in stripes]).filled(np.nan))
        states.append(np.concatenate([b.state[:, 0] for b in stripes]))
    return np.stack(values, axis=1), np.stack(states, axis=1)


def rms(delta):
    return float(np.sqrt(np.mean(np.sum(np.asarray(delta) ** 2, axis=-1))))


def complex_oracle(frame):
    """A measured after an independent least-squares superposition of all six CA sites."""
    x = coordinates(frame)
    sites = [0, 1, 2, 4, 5, 6]
    mobile, target = x[sites] - x[sites].mean(axis=0), REFERENCE[sites] - REFERENCE[sites].mean(axis=0)
    rotation, _ = rotation_matrix(mobile, target)
    fitted = (x[:4] - x[sites].mean(axis=0)) @ rotation.T + REFERENCE[sites].mean(axis=0)
    return rms(fitted - REFERENCE[:4])


def test_several_fits_in_one_pass_match_closed_forms_and_isolate_an_ambiguous_view(tmp_path, monkeypatch):
    calls = []
    transform = streaming.fit_transform
    monkeypatch.setattr(streaming, "fit_transform", lambda *a: calls.append(True) or transform(*a))
    opened = []
    plan, values = execute(tmp_path, config(), opened)
    observed, missing = ObservationState.OBSERVED, ObservationState.MISSING_OBSERVATION
    # One trajectory pass; one transform per distinct fit and frame, shared by every run naming it.
    assert len(opened) == 1
    assert len(plan.fits) == 3 and len(calls) == 3 * FRAMES
    keys = {measurement_path(request): request.key for request in plan.requests.values()}
    assert plan.fit_ids[keys["structure.rmsd.a_internal"]] == plan.fit_ids[keys["structure.rmsf.a_sites"]]
    assert plan.fit_ids[keys["structure.rmsd.a_internal"]] == plan.fit_ids[keys["structure.rmsd.b_relative_to_a"]]
    expected = {
        "a_internal": [rms(displacement("A", f)) / 2 for f in range(FRAMES)],
        "b_internal": [rms(displacement("B", f)) / 2 for f in range(FRAMES)],
        "b_relative_to_a": [rms(b_in_a_frame(f) - REFERENCE[4:]) for f in range(FRAMES)],
        "a_in_complex": [complex_oracle(f) for f in range(FRAMES)],
    }
    # Chain B's stretched CA–CB bond is ambiguous only for views that place B's CB site.
    unsupported = {"b_internal", "b_relative_to_a"}
    for name, oracle in expected.items():
        series, states = values[f"structure.rmsd.{name}"]
        for frame in range(FRAMES):
            if frame == AMBIGUOUS and name in unsupported:
                assert states[frame].tolist() == [missing]
            else:
                assert states[frame].tolist() == [observed]
                assert series[frame, 0] == pytest.approx(oracle[frame], abs=1e-4)
    # A within its own alignment differs from A within the whole complex once B turns.
    assert expected["a_in_complex"][0] == pytest.approx(0, abs=1e-9)
    assert all(abs(complex - internal) > 1e-3
               for complex, internal in zip(expected["a_in_complex"][1:], expected["a_internal"][1:]))


def test_each_run_equals_its_standalone_single_fit_run_and_source_runs_are_unchanged(tmp_path):
    gyration = {"radius_of_gyration": {"a": {"selection": "chainID A", "weights": "equal", "periodic": True}}}
    _, together = execute(tmp_path / "together", config(**gyration))
    for estimator, named in RUNS.items():
        for name, spec in named.items():
            alone = config({estimator: {name: spec}}, {spec[1]: FITS[spec[1]]})
            _, single = execute(tmp_path / f"{estimator}-{name}", alone)
            path = f"structure.{estimator}.{name}"
            np.testing.assert_array_equal(single[path][0], together[path][0])
            np.testing.assert_array_equal(single[path][1], together[path][1])
    _, source_only = execute(tmp_path / "source", {"fits": {}, "analyses": {"structure": gyration}})
    for item in range(2):
        np.testing.assert_array_equal(source_only["structure.radius_of_gyration.a"][item],
                                      together["structure.radius_of_gyration.a"][item])


def test_fit_name_is_a_label_and_fit_content_is_identity():
    base = requests_for(config())
    renamed = requests_for(config(
        {"rmsd": {run: (selection, fit.upper()) for run, (selection, fit) in RUNS["rmsd"].items()},
         "rmsf": {run: (selection, fit.upper()) for run, (selection, fit) in RUNS["rmsf"].items()}},
        {name.upper(): selection for name, selection in FITS.items()}))
    assert {path: request.key.scientific_id for path, request in base.items()} == {
        path: request.key.scientific_id for path, request in renamed.items()}
    # A named selection is expanded before identity: "@a_sites" measures what its expression measures.
    aliased = config(fits={**FITS, "chain_a": "@a_sites"})
    aliased["selections"] = {"a_sites": FITS["chain_a"]}
    assert {path: request.key for path, request in requests_for(aliased).items()} == {
        path: request.key for path, request in base.items()}
    # The same run in another alignment is another measurement.
    moved = requests_for(config(fits={**FITS, "chain_a": "chainID A and name CA and resid 1 2"}))
    changed = {path for path in base if base[path].key != moved[path].key}
    assert changed == {"structure.rmsd.a_internal", "structure.rmsd.b_relative_to_a", "structure.rmsf.a_sites"}


def test_a_measurement_saved_with_another_fit_reference_is_stale(tmp_path):
    execute(tmp_path, config())
    universe = topology()
    requests = requests_for(config())
    fits = fits_for(config(), requests, universe)
    moved = fit_reference(FITS["chain_a"], universe, None)
    moved = replace(moved, positions=moved.positions + [0., 0., 1.],
                    measurement_positions=moved.measurement_positions + [0., 0., 1.])
    fits[requests["structure.rmsd.a_internal"].key] = moved
    with pytest.raises(ValueError, match="different frames, replica or fit reference") as refused:
        plan_replica(tuple(requests.values()), universe, tmp_path, replica=("pair", "r1"), trajectory_id="pair",
                     fits=fits)
    # Only the run measured in the changed alignment is stale; runs sharing its name in another fit are not.
    assert "rmsd/a_internal" in str(refused.value)
    assert not any(f"/{run}" in str(refused.value) for run in ("b_internal", "b_relative_to_a", "a_sites"))


def test_fit_references_must_bind_the_runs_fit_selection(tmp_path):
    universe = topology()
    requests = requests_for(config())
    fits = {request.key: fit_reference(FITS["chain_b"], universe, None)
            for request in requests.values() if request.coordinate_role == "fitted"}
    with pytest.raises(ValueError, match="fit reference sites differ from the run's fit selection"):
        plan_replica(tuple(requests.values()), universe, tmp_path, replica=("pair", "r1"), trajectory_id="pair",
                     fits=fits)


# Configured studies --------------------------------------------------------------------------------------------------

def fixture_document():
    return yaml.safe_load(CONFIG.format(style="{}", composition="category_estimates"))


@pytest.mark.parametrize("change,message", [
    (lambda d: d["analyses"]["structure"]["rmsf"]["backbone"].update(fit="peptid"),
     r"rmsf\.backbone\.fit names fit 'peptid', which fits does not define \(did you mean 'peptide'\?\)"),
    (lambda d: d.pop("fits"), r"names fit 'peptide', which fits does not define; define it under fits"),
    (lambda d: d["analyses"]["structure"]["rmsf"]["backbone"].pop("fit"), r"rmsf\.backbone \(rmsf\) needs fit"),
    (lambda d: d["fits"].update(spare={"selection": "name CA"}),
     r"fits defines spare, which no rmsd or rmsf run names"),
    (lambda d: d["analyses"]["structure"].update(radius_of_gyration={"g": {"selection": "@peptide", "fit": "peptide"}}),
     r"radius_of_gyration\.g \(radius_of_gyration\) does not use 'fit'"),
    (lambda d: d.update(fit={"selection": "name CA"}), r"fit was removed \(#406\): define named alignments under fits"),
    (lambda d: d["systems"]["plain"]["replicas"]["r1"].update(fit_reference="reference.pdb"),
     r"replicas\.r1\.fit_reference was removed \(#406\): set fit_references"),
    (lambda d: d["systems"]["plain"]["replicas"]["r1"].update(fit_references={"other": "reference.pdb"}),
     r"replicas\.r1\.fit_references does not use 'other'; it accepts peptide"),
    (lambda d: d["fits"]["peptide"].pop("selection"), r"fits\.peptide needs selection"),
    (lambda d: d["fits"]["peptide"].update(selection="@nope"), r'fits\.peptide\.selection references "@nope"'),
    (lambda d: d["fits"]["peptide"].update(weights="mass"), r"fits\.peptide does not use 'weights'"),
])
def test_named_fit_configuration_refusals(change, message):
    document = fixture_document()
    change(document)
    with pytest.raises(ValueError, match=message):
        resolve_config(document)


def test_a_family_default_may_name_the_fit_its_rmsd_and_rmsf_runs_share():
    document = fixture_document()
    document["analyses"]["structure"]["rmsf"]["backbone"].pop("fit")
    document["analyses"]["structure"]["defaults"]["fit"] = "peptide"
    assert resolve_config(document) == resolve_config(fixture_document())


def test_replica_fit_references_override_the_fit_reference_and_otherwise_the_topology(tmp_path):
    config = write_study(tmp_path)
    shutil.copyfile(tmp_path / "enriched.pdb", tmp_path / "enriched_reference.pdb")

    def two_fits(cfg):
        cfg["fits"]["chain"] = {"selection": "chainID A"}
        cfg["analyses"]["structure"]["rmsd"] = {"whole": {"selection": "chainID A", "fit": "chain"}}
        cfg["systems"]["enriched"]["replicas"]["r2"]["fit_references"] = {"peptide": "enriched_reference.pdb"}

    edit(config, two_fits)
    cfg = load_config(config)
    definitions = {(system, replica, name): runner.fit_definition(cfg, (system, replica), name)
                   for system in ("plain", "enriched") for replica in ("r1", "r2") for name in ("peptide", "chain")}
    assert definitions["plain", "r1", "peptide"] == {"selection": "chainID A and name CA", "reference": "reference.pdb"}
    assert definitions["enriched", "r2", "peptide"] == {"selection": "chainID A and name CA",
                                                        "reference": "enriched_reference.pdb"}
    assert all(item == {"selection": "chainID A", "reference": None}
               for (_, _, name), item in definitions.items() if name == "chain")
    inputs = {item.key: item.fit_references for item in runner.replicas(cfg, tmp_path)}
    assert inputs["enriched", "r2"] == {"peptide": tmp_path / "enriched_reference.pdb", "chain": None}
    assert inputs["plain", "r1"] == {"peptide": tmp_path / "reference.pdb", "chain": None}


def _two_fit_study(root):
    config = write_study(root)

    def two_fits(cfg):
        # Contrasted RMSD needs one reference across systems, so both fits use the shared reference file.
        cfg["fits"]["chain"] = {"selection": "chainID A", "reference": "reference.pdb"}
        structure = cfg["analyses"]["structure"]
        structure["rmsd"] = {"core": {"selection": "@peptide", "fit": "peptide"},
                             "whole": {"selection": "chainID A", "fit": "chain"}}
        structure["rmsf"]["chain_fitted"] = {"selection": "@peptide_ca", "fit": "chain"}

    return edit(config, two_fits)


def test_two_fits_resume_after_interruption_and_record_their_alignment(tmp_path, monkeypatch, capsys):
    config = _two_fit_study(tmp_path / "study")
    clean = tmp_path / "clean"
    shutil.copytree(config.parent, clean)
    atomic = streaming.atomic_json

    def interrupt(checkpoint, payload):
        if payload.get("next_part") == 2:
            raise RuntimeError("injected checkpoint interruption")
        return atomic(checkpoint, payload)

    with monkeypatch.context() as failure:
        failure.setattr(streaming, "atomic_json", interrupt)
        with pytest.raises(RuntimeError, match="injected checkpoint"):
            run("execute", config)
    opened = []
    universe = runner._universe
    monkeypatch.setattr(runner, "_universe", lambda *paths: opened.append(len(paths)) or universe(*paths))
    assert run("execute", config) == 0
    # The resume reads each replica in at most one trajectory pass, however many fits its runs name.
    assert opened.count(2) <= 4
    assert run("execute", clean / "study.yaml") == 0
    resumed, fresh = digests(config.parent), digests(clean)
    evidence = {name for name in fresh if "/evidence/" in name}
    assert evidence and {name: resumed[name] for name in evidence} == {name: fresh[name] for name in evidence}
    receipt = json.loads((config.parent / "results/replicas/plain/r1/inputs.json").read_text())
    assert set(receipt["fits"]) == {"peptide", "chain"}
    assert receipt["fits"]["peptide"]["selection"] == "chainID A and name CA"
    assert receipt["fits"]["chain"]["selection"] == "chainID A"
    assert receipt["fits"]["peptide"]["fit_reference_id"] != receipt["fits"]["chain"]["fit_reference_id"]
    # Saved-only statistics once every input, the fit references included, is gone.
    for path in list(config.parent.iterdir()):
        if path.suffix in {".pdb", ".xtc"}:
            path.unlink()
    monkeypatch.setattr(mda, "Universe", lambda *a, **k: pytest.fail("saved-only work opened an input"))
    statistics = tmp_path / "statistics"
    assert run("statistics", config, "--output", statistics) == 0
    manifest = json.loads((statistics / "manifest.json").read_text())
    alignments = {(item["measurement"]["estimator_id"], item["measurement"]["run_id"]): item.get("alignment")
                  for item in manifest["scalars"]}
    replicas = ("plain/r1", "plain/r2", "enriched/r1", "enriched/r2")
    bound = {replica: json.loads((config.parent / f"results/replicas/{replica}/inputs.json").read_text())["fits"]
             for replica in replicas}
    assert alignments["rmsd", "core"] == {
        "measurement": "structure.rmsd.core", "fit": "peptide", "selection": "chainID A and name CA",
        "references": {replica: "reference.pdb" for replica in replicas},
        "fit_reference_ids": {replica: bound[replica]["peptide"]["fit_reference_id"] for replica in replicas}}
    # The authored path is shared; the bound content identity is what each replica's evidence carries.
    for (estimator, run_id), alignment in alignments.items():
        if alignment is None:
            continue
        for replica, fit_id in alignment["fit_reference_ids"].items():
            saved = json.loads((config.parent / f"results/replicas/{replica}/evidence/{estimator}/{run_id}"
                                "/manifest.json").read_text())
            assert saved["fit_reference_id"] == fit_id == bound[replica][alignment["fit"]]["fit_reference_id"]
    assert set(alignments["rmsd", "core"]["fit_reference_ids"].values()).isdisjoint(
        alignments["rmsf", "chain_fitted"]["fit_reference_ids"].values())
    assert alignments["rmsf", "chain_fitted"]["fit"] == "chain"
    assert alignments["rmsf", "chain_fitted"]["selection"] == "chainID A"
    assert all(alignment is None for (estimator, _), alignment in alignments.items()
               if estimator not in {"rmsd", "rmsf"})
    # The baseline draws RMSD forests and RMSF profiles; each figure names the alignment of every measurement it draws.
    edit(config, lambda cfg: cfg.update(publication={"formats": ["svg"]}))
    figures = tmp_path / "figures"
    assert run("publish", config, "--statistics", statistics, "--output", figures) == 0
    receipt = json.loads(next(figures.glob("*.json")).read_text())
    drawn = {item["measurement"]: item for entry in receipt["figures"] for item in entry.get("alignment", ())}
    assert {path: item["fit"] for path, item in drawn.items()} == {
        "structure.rmsf.backbone": "peptide", "structure.rmsf.chain_fitted": "chain",
        "structure.rmsd.core": "peptide", "structure.rmsd.whole": "chain"}
    assert drawn["structure.rmsd.core"]["fit_reference_ids"] == alignments["rmsd", "core"]["fit_reference_ids"]


def test_a_fitted_view_superposes_only_the_sites_its_observers_read():
    """A fitted view copies and transforms its image (fit and measured sites) alone; other atoms are NaN.

    The sites equal the superposition of the whole frame, which the view no
    longer computes, and an unsupported frame keeps its sites unfitted.
    """
    from mdscope.core.alignment import apply_transform, fit_transform
    from mdscope.core.coordinate_contracts import FrameView
    from mdscope.core.periodic import SelectionImage

    rng = np.random.default_rng(7)
    positions = rng.normal(0., 10., (40, 3))
    positions.flags.writeable = False
    fit, atoms = np.array([2, 5, 7, 9]), np.array([2, 5, 7, 9, 11, 30])
    image = SelectionImage(np.empty((0, 2), dtype=np.int64), atoms, len(positions))
    rows = np.searchsorted(image.atoms, fit)
    reference = positions[fit] @ turn(0.4).T + 3.
    transform = fit_transform(positions[fit], reference)
    view = FrameView(0, 0, 0., positions, None, "source", True)
    fitted = streaming._fitted_view(view, image, rows, positions[fit], None, transform)
    assert fitted.valid and fitted.coordinate_role == "fitted" and not fitted.positions.flags.writeable
    np.testing.assert_allclose(fitted.positions[atoms], apply_transform(positions, transform)[atoms], rtol=0,
                               atol=1e-12)
    np.testing.assert_allclose(fitted.positions[fit], reference, rtol=0, atol=1e-9)
    assert np.isnan(np.delete(fitted.positions, atoms, axis=0)).all()
    unsupported = streaming._fitted_view(view, image, rows, positions[fit], None, None)
    assert not unsupported.valid
    np.testing.assert_array_equal(unsupported.positions[atoms], positions[atoms])
