"""Automatic distribution grids through execute, resume, statistics and publication.

The synthetic study's replicas have different cells: plain/r2 shrinks in x
after its fifth frame (NPT) and enriched/r1 is narrower in y. The expected
grids are written out by hand from those cells; a resolved run must be the
same measurement as that grid configured explicitly.
"""
import json
import os
from pathlib import Path
import shutil

import MDAnalysis as mda
import numpy as np
import pytest

from mdscope import cli
from mdscope.config import load_config, resolve_config
from mdscope.config.runs import measurement_path
from mdscope.pipeline import grids, streaming
from tests.pipeline.test_study_workflows import digests, edit
from tests.study_fixture import BOX, write_study

REPLICAS = ("plain/r1", "plain/r2", "enriched/r1", "enriched/r2")


def boxes(system, replica, index):
    if (system, replica) == ("plain", 2) and index >= 5:
        return [58.6, BOX[1], BOX[2], 90, 90, 90]
    if (system, replica) == ("enriched", 1):
        return [BOX[0], 55.1, BOX[2], 90, 90, 90]
    return BOX


AUTOMATIC = {
    "density_1d": {"heads": {"population": "@heads", "reference": "membrane", "membrane": "@heads",
                             "bins": {"width": 3}}},
    "density_2d": {"lateral": {"population": "@heads"}},
    "density_3d": {"hyd": {"population": "@heads", "reference": "selection", "center": "@peptide",
                           "bins": {"extent": 10, "width": 5}}},
    "rdf": {"heads": {"target": "@heads", "partner": "@heads", "reference": "bulk", "bins": {"width": .5}}},
}


def regular(start, stop, width):
    return {"start": start, "stop": stop, "width": width}


# The same grids written by hand: z spacing 100 Å → ±48 Å by 3 Å; x is limited by plain/r2's later
# 58.6 Å frames (±28 Å by 2 Å), y by enriched/r1's 55.1 Å (±26 Å); every cell admits RDF radii past 15 Å.
EXPLICIT = {
    "density_1d": {"heads": {"population": "@heads", "reference": "membrane", "membrane": "@heads",
                             "bins": {"z": regular(-48, 48, 3)}}},
    "density_2d": {"lateral": {"population": "@heads", "bins": {"x": regular(-28, 28, 2),
                                                                "y": regular(-26, 26, 2)}}},
    "density_3d": AUTOMATIC["density_3d"],
    "rdf": {"heads": {"target": "@heads", "partner": "@heads", "reference": "bulk", "bins": regular(0, 15, .5)}},
}


def run(*args):
    return cli.main([str(arg) for arg in args])


def automatic_study(root, distributions=AUTOMATIC, **options):
    config = write_study(root, boxes=boxes, **options)

    def change(cfg):
        cfg["analyses"] = {"distributions": distributions}
        cfg.pop("fits")
        cfg["publication"].pop("figures")
        cfg["statistics"]["draws"] = 20
    return edit(config, change)


def receipt(config, replica):
    return json.loads((config.parent / "results/replicas" / replica / "inputs.json").read_text())


@pytest.fixture(scope="module")
def executed(tmp_path_factory):
    """One executed automatic study, copied by tests that change it."""
    config = automatic_study(tmp_path_factory.mktemp("automatic") / "study")
    assert run("execute", config) == 0
    return config


@pytest.fixture(scope="module")
def inferred(executed, tmp_path_factory):
    """``(config, statistics)``: the executed study, its inputs removed, and its saved-only statistics."""
    root = tmp_path_factory.mktemp("inferred")
    config = copy_of(executed, root)
    for path in list(config.parent.iterdir()):
        if path.suffix in {".pdb", ".xtc"}:
            path.unlink()
    with pytest.MonkeyPatch.context() as patch:
        patch.setattr(mda, "Universe", lambda *a, **k: pytest.fail("saved-only work opened an input"))
        patch.setattr(grids, "replica_support", lambda *a: pytest.fail("saved-only work scanned a trajectory"))
        assert run("statistics", config, "--output", root / "statistics") == 0
    return config, root / "statistics"


def copy_of(config, tmp_path):
    shutil.copytree(config.parent, tmp_path / "study")
    return tmp_path / "study" / config.name


def test_one_grid_is_resolved_for_the_whole_study_with_the_identity_of_its_explicit_form(executed, tmp_path):
    records = [receipt(executed, replica)["grids"] for replica in REPLICAS]
    assert all(grids.resolution(record) == grids.resolution(records[0]) for record in records)
    record = records[0]
    runs = record["runs"]
    assert set(runs) == {"distributions.density_1d.heads", "distributions.density_2d.lateral",
                         "distributions.rdf.heads"}  # the 3D extent is explicit
    lateral = runs["distributions.density_2d.lateral"]
    assert [(axis[0], axis[-1]) for axis in lateral["edges_A"]] == [(-28.0, 28.0), (-26.0, 26.0)]
    assert [(item["axis"], item["replica"]) for item in lateral["limits"]] == [("x", "plain/r2"),
                                                                               ("y", "enriched/r1")]
    assert lateral["authored"]["axes"] == [{"automatic": {"width": 2.0}}] * 2
    assert record["replicas"]["plain/r2"]["support"]["orthorhombic_A"][0] == pytest.approx(58.6, abs=1e-5)
    assert record["replicas"]["plain/r2"]["read"] == "frame headers"
    assert {name: entry["trajectory"] for name, entry in record["replicas"].items()} == {
        replica: receipt(executed, replica)["sources"]["trajectory"]["identity"] for replica in REPLICAS}
    # Every saved manifest is bound to the request the explicit grids define.
    cfg = load_config(executed)
    cfg["analyses"] = {"distributions": EXPLICIT}
    explicit = {(request.key.estimator_id, request.key.run_id): request.key for request in resolve_config(cfg)}
    for path in (executed.parent / "results/replicas").glob("*/*/evidence/*/*/manifest.json"):
        binding = json.loads(path.read_text())["binding"]["key"]
        assert binding == explicit[binding["estimator_id"], binding["run_id"]].__dict__


def test_plan_marks_automatic_grids_without_reading_trajectories(executed, capsys, monkeypatch):
    monkeypatch.setattr(mda, "Universe", lambda *a, **k: pytest.fail("plan opened an input"))
    capsys.readouterr()
    assert run("plan", executed, "--json") == 0
    rows = {row["measurement"]: row for row in json.loads(capsys.readouterr().out)}
    assert "resolved at execute" in rows["distributions.density_2d.lateral"]["grid"]
    assert "grid" not in rows["distributions.density_3d.hyd"]


def test_system_specific_execution_resolves_the_combined_grid(executed, tmp_path, capsys):
    config = automatic_study(tmp_path / "separate")
    capsys.readouterr()
    assert run("execute", config, "--system", "plain") == 0
    out = capsys.readouterr().out
    # The unexecuted system's replicas are scanned too: enriched/r1 limits y.
    assert "enriched/r1: grid support from 24 sampled frames (frame headers)" in out
    assert not (config.parent / "results/replicas/enriched").exists()
    assert receipt(config, "plain/r1")["grids"]["runs"] == receipt(executed, "plain/r1")["grids"]["runs"]
    assert run("execute", config, "--system", "enriched") == 0
    assert "(recorded)" in capsys.readouterr().out
    separate, combined = digests(config.parent), digests(executed.parent)
    evidence = {name for name in combined if "/evidence/" in name}
    assert {name: separate[name] for name in evidence} == {name: combined[name] for name in evidence}


def test_resume_after_interruption_scans_nothing_and_keeps_the_grid(executed, tmp_path, monkeypatch):
    config = automatic_study(tmp_path / "study")
    edit(config, lambda cfg: cfg["execution"].update(chunk_frames=4))
    clean = tmp_path / "clean"
    shutil.copytree(config.parent, clean)
    save = streaming.atomic_json

    def interrupt(path, checkpoint):
        if checkpoint.get("next_part") == 2:
            raise OSError("injected checkpoint write failure")
        save(path, checkpoint)

    with monkeypatch.context() as patch:
        patch.setattr(streaming, "atomic_json", interrupt)
        assert run("execute", config) == 2  # the injected OSError is reported, not raised
    scanned = []
    support = grids.replica_support
    monkeypatch.setattr(grids, "replica_support", lambda *args: scanned.append(args[2]) or support(*args))
    assert run("execute", config) == 0
    assert scanned == []  # every support was recorded by the interrupted replica's receipt
    assert receipt(config, "enriched/r2")["grids"]["runs"] == receipt(executed, "enriched/r2")["grids"]["runs"]
    monkeypatch.undo()
    assert run("execute", clean / config.name) == 0
    resumed, fresh = digests(config.parent), digests(clean)
    evidence = {name for name in fresh if "/evidence/" in name}
    assert {name: resumed[name] for name in evidence} == {name: fresh[name] for name in evidence}


def test_statistics_and_publication_use_the_saved_resolution_without_inputs(inferred, tmp_path, monkeypatch,
                                                                           capsys):
    config, statistics = inferred
    manifest = json.loads((statistics / "manifest.json").read_text())
    assert manifest["grids"] == grids.resolution(receipt(config, "plain/r1")["grids"])
    measured = {item["measurement"]["estimator_id"]: item["measurement"]["scientific_id"]
                for item in manifest["scalars"]}
    record = json.loads((config.parent / "results/replicas/plain/r1/evidence/density_2d/lateral/manifest.json")
                        .read_text())
    assert measured["density_2d"] == record["binding"]["key"]["scientific_id"]
    monkeypatch.setattr(mda, "Universe", lambda *a, **k: pytest.fail("publication opened an input"))
    publication = tmp_path / "publication"
    capsys.readouterr()
    assert run("publish", config, "--statistics", statistics, "--output", publication) == 0
    # Figures are bound to the measured identities: no automatic run is unsupported for want of records.
    drawn = capsys.readouterr().out
    assert "generated   distributions.density_1d.heads" in drawn and "generated   distributions.rdf.heads" in drawn
    assert "unsupported distributions.density_2d" not in drawn and "no records" not in drawn


def _refused(capsys, command, message, *paths):
    capsys.readouterr()
    assert run(*command) == 2
    assert message in capsys.readouterr().err
    assert all(not path.exists() for path in paths)


def _rewrite(config, replica, change):
    path = config.parent / "results/replicas" / replica / "inputs.json"
    document = json.loads(path.read_text())
    change(document)
    path.write_text(json.dumps(document))


def test_tampered_stale_or_foreign_resolutions_are_refused(executed, tmp_path, capsys):
    config = copy_of(executed, tmp_path)
    statistics = tmp_path / "statistics"
    before = digests(config.parent)

    def widen(document):
        document["grids"]["runs"]["distributions.density_2d.lateral"]["edges_A"][0][0] = -30.0

    _rewrite(config, "enriched/r2", widen)
    _refused(capsys, ("statistics", config, "--output", statistics), "were executed on 2 different automatic grid "
                                                                     "resolutions: plain/r1, plain/r2, enriched/r1; "
                                                                     "enriched/r2", statistics)
    for replica in REPLICAS:
        _rewrite(config, replica, widen)
    _refused(capsys, ("statistics", config, "--output", statistics), "records grids its supports and the "
                                                                     "configuration do not resolve to", statistics)

    def enlarge(document):
        document["grids"]["replicas"]["plain/r2"]["support"]["orthorhombic_A"][0] = 60.0
        document["grids"]["runs"] = receipt(executed, "plain/r1")["grids"]["runs"]

    for replica in REPLICAS:
        _rewrite(config, replica, enlarge)
    _refused(capsys, ("statistics", config, "--output", statistics), "grids.replicas.plain/r2 does not match its "
                                                                     "support_id: it was altered", statistics)

    def rebound(document):  # the same edit with its support_id recomputed: the supports no longer resolve the runs
        enlarge(document)
        entry = document["grids"]["replicas"]["plain/r2"]
        entry["support_id"] = grids.support_id(entry)

    for replica in REPLICAS:
        _rewrite(config, replica, rebound)
    _refused(capsys, ("statistics", config, "--output", statistics), "do not resolve to", statistics)

    def foreign(document):
        document["grids"] = receipt(executed, "plain/r1")["grids"]
        entry = document["grids"]["replicas"]["enriched/r1"]
        entry["trajectory"] = "sha256:" + "0" * 64
        entry["support_id"] = grids.support_id(entry)

    for replica in REPLICAS:
        _rewrite(config, replica, foreign)
    _refused(capsys, ("statistics", config, "--output", statistics), "enriched/r1: its grid support was not "
                                                                     "scanned from its attested trajectory", statistics)
    shutil.rmtree(config.parent)
    config = copy_of(executed, tmp_path)
    assert digests(config.parent) == before
    # A changed configuration never reuses the grids its evidence was measured on.
    edit(config, lambda cfg: cfg["analyses"]["distributions"]["density_2d"]["lateral"].update(bins={"width": 4}))
    _refused(capsys, ("statistics", config, "--output", statistics), "do not resolve to", statistics)
    edit(config, lambda cfg: cfg["analyses"]["distributions"]["density_2d"]["lateral"].pop("bins"))
    edit(config, lambda cfg: cfg["systems"]["plain"]["replicas"].update(r3={"trajectory": "plain_r1.xtc"}))
    _refused(capsys, ("statistics", config, "--output", statistics), "has no input receipt", statistics)


def test_every_distinct_saved_resolution_is_named(executed, tmp_path, capsys):
    config = copy_of(executed, tmp_path)
    for replica, edge in (("plain/r2", -30.0), ("enriched/r2", -32.0)):
        _rewrite(config, replica, lambda document, edge=edge: document["grids"]["runs"][
            "distributions.density_2d.lateral"]["edges_A"][0].__setitem__(0, edge))
    _refused(capsys, ("statistics", config, "--output", tmp_path / "statistics"),
             "The replicas were executed on 3 different automatic grid resolutions: plain/r1, enriched/r1; plain/r2; "
             "enriched/r2 (their trajectories, frames or configuration changed in between)", tmp_path / "statistics")


def test_a_tampered_statistics_resolution_is_refused_by_publication(inferred, tmp_path, capsys):
    executed, saved = inferred
    statistics = tmp_path / "statistics"
    shutil.copytree(saved, statistics)
    manifest = json.loads((statistics / "manifest.json").read_text())
    manifest["grids"]["runs"]["distributions.rdf.heads"]["edges_A"][0] = [0.0, 0.5]
    (statistics / "manifest.json").write_text(json.dumps(manifest))
    publication = tmp_path / "publication"
    _refused(capsys, ("publish", executed, "--statistics", statistics, "--output", publication),
             "records grids its supports and the configuration do not resolve to", publication)
    del manifest["grids"]
    (statistics / "manifest.json").write_text(json.dumps(manifest))
    _refused(capsys, ("publish", executed, "--statistics", statistics, "--output", publication),
             "records no automatic grid resolution", publication)
    # A study with another replica than the generation was inferred on cannot publish its grids.
    shutil.copyfile(saved / "manifest.json", statistics / "manifest.json")
    config = shutil.copy(executed, tmp_path / "grown.yaml")
    edit(config, lambda cfg: cfg["systems"]["plain"]["replicas"].update(r3={"trajectory": "plain_r1.xtc"}))
    _refused(capsys, ("publish", config, "--statistics", statistics, "--output", publication),
             "resolved its grids over replicas enriched/r1, enriched/r2, plain/r1, plain/r2, not the configured "
             "enriched/r1, enriched/r2, plain/r1, plain/r2, plain/r3", publication)


def test_a_changed_trajectory_narrows_the_grid_and_leaves_measured_evidence_in_place(executed, tmp_path, capsys):
    config = copy_of(executed, tmp_path)
    narrow = mda.Universe(str(config.parent / "enriched.pdb"), str(config.parent / "enriched_r2.xtc"))
    with mda.Writer(str(tmp_path / "narrow.xtc"), narrow.atoms.n_atoms) as writer:
        for ts in narrow.trajectory:
            ts.dimensions = [50., BOX[1], BOX[2], 90, 90, 90]
            writer.write(narrow.atoms)
    narrow.trajectory.close()
    shutil.move(tmp_path / "narrow.xtc", config.parent / "enriched_r2.xtc")
    before = digests(config.parent)
    capsys.readouterr()
    assert run("execute", config) == 2
    err = capsys.readouterr().err
    assert "Published evidence is invalid for the configured measurements and was left unchanged" in err
    assert digests(config.parent) == before


def test_only_sampled_frames_support_the_grid(tmp_path):
    def odd_frames_narrow(system, replica, index):
        return [40., BOX[1], BOX[2], 90, 90, 90] if index % 2 else BOX

    config = write_study(tmp_path, boxes=odd_frames_narrow)
    edit(config, lambda cfg: cfg.update(frames={"stride": 2},
                                        analyses={"distributions": {"density_2d": {"lateral": {
                                            "population": "@heads"}}}}) or cfg.pop("fits")
         or cfg["publication"].pop("figures"))
    assert run("execute", config) == 0
    record = receipt(config, "plain/r1")["grids"]
    assert record["replicas"]["plain/r1"]["frames"] == [0, None, 2]
    assert record["replicas"]["plain/r1"]["support"]["frames"] == 12
    assert record["runs"]["distributions.density_2d.lateral"]["edges_A"][0][-1] == 30.0


def test_header_boxes_are_the_decoded_boxes_of_triclinic_and_fluctuating_cells(tmp_path, monkeypatch):
    from MDAnalysis.coordinates.memory import MemoryReader

    universe = mda.Universe.empty(3, trajectory=True)
    path = tmp_path / "cells.xtc"
    cells = [[30.1, 31.7, 45.2, 90, 90, 90], [24., 23.77, 40., 90, 90, 75.4], [29.5, 33.1, 44.9, 90, 90, 90],
             [30.5, 30.5, 30.5, 70.5, 109.47, 70.5]]
    with mda.Writer(str(path), 3) as writer:
        for index, dimensions in enumerate(cells * 3):
            universe.atoms.positions = np.full((3, 3), index, dtype=np.float32)
            universe.dimensions = dimensions
            writer.write(universe.atoms)
    trajectory = mda.Universe.empty(3)
    trajectory.load_new(str(path))
    headers = grids.replica_support(trajectory, (1, None, 2), "cells")
    assert headers[1] == "frame headers"
    monkeypatch.setattr(grids, "_header_scan", lambda *args: False)
    decoded = grids.replica_support(trajectory, (1, None, 2), "cells")
    assert decoded == (headers[0], "decoded frames")
    # Frames 1, 3, 5, …: the sheared cell (no orthorhombic support) and the fully triclinic cell.
    assert headers[0]["frames"] == 6 and headers[0]["orthorhombic_frames"] == 0
    monkeypatch.undo()
    aligned = grids.replica_support(trajectory, (0, None, 2), "cells")
    assert aligned[1] == "frame headers" and aligned[0]["orthorhombic_frames"] == 6
    monkeypatch.setattr(grids, "_header_scan", lambda *args: False)
    assert grids.replica_support(trajectory, (0, None, 2), "cells") == (aligned[0], "decoded frames")
    monkeypatch.undo()
    memory = mda.Universe.empty(3, trajectory=True)
    memory.load_new(np.zeros((2, 3, 3), dtype=np.float32), format=MemoryReader,
                    dimensions=np.array([cells[0], cells[2]], dtype=np.float32))
    support, read = grids.replica_support(memory, (0, None, 1), "memory")
    assert read == "decoded frames" and support["orthorhombic_A"] == pytest.approx([29.5, 31.7, 44.9], abs=1e-5)
    with pytest.raises(ValueError, match="the configured frames sample nothing"):
        grids.replica_support(memory, (5, None, 1), "memory")


def test_physical_time_sampling_is_resolved_once_for_the_grid_and_the_measurement(tmp_path, monkeypatch):
    from mdscope.pipeline import runner

    def late_frames_narrow(system, replica, index):
        # Frame 23 (230 ps) is outside the 15–200 ps window and never limits the grid.
        return [40., BOX[1], BOX[2], 90, 90, 90] if index == 23 else BOX

    config = write_study(tmp_path, boxes=late_frames_narrow)
    edit(config, lambda cfg: cfg.update(frames={"unit": "ps", "start": 15, "stop": 200, "stride": 20},
                                        analyses={"distributions": {"density_2d": {"lateral": {
                                            "population": "@heads"}}}}) or cfg.pop("fits")
         or cfg["publication"].pop("figures"))
    reads = []
    time_grid = runner.time_grid
    monkeypatch.setattr(runner, "time_grid", lambda *args: reads.append(args[1]) or time_grid(*args))
    assert run("execute", config) == 0
    assert sorted(reads) == sorted(REPLICAS)  # once per replica, shared by the preflight and planning
    record = receipt(config, "plain/r1")["grids"]
    assert record["replicas"]["plain/r1"]["frames"] == receipt(config, "plain/r1")["frames"] == [2, 20, 2]
    assert record["replicas"]["plain/r1"]["support"]["frames"] == 9
    assert record["runs"]["distributions.density_2d.lateral"]["edges_A"][0][-1] == 30.0


def test_aligned_header_boxes_converted_together_are_the_readers_boxes(tmp_path):
    universe = mda.Universe.empty(2, trajectory=True)
    path = tmp_path / "npt.xtc"
    rng = np.random.default_rng(3)
    with mda.Writer(str(path), 2) as writer:
        for _ in range(3):
            universe.atoms.positions = np.zeros((2, 3), dtype=np.float32)
            universe.dimensions = [50., 50., 50., 90, 90, 90]
            writer.write(universe.atoms)
    reader = mda.Universe.empty(2).load_new(str(path)).trajectory
    raws = np.zeros((500, 3, 3), dtype=np.float32)
    raws[:, [0, 1, 2], [0, 1, 2]] = rng.uniform(0.5, 30, (500, 3))
    raws[::7, 1, 0] = 0.4  # sheared: converted one by one
    raws[::11, 2, 2] = 0.  # no cell
    aligned, lengths = grids._aligned_lengths(raws, reader)
    assert aligned.sum() == len(lengths) and not aligned[::7].any() and not aligned[::11].any()
    expected = [grids._header_box(raw, reader) for raw in raws[aligned]]
    assert all(np.array_equal(np.diag(row), box) for row, box in zip(lengths, expected, strict=True))



# Receipt admission ----------------------------------------------------------------------------------------------

def test_a_modified_cached_support_never_resolves_a_new_grid(tmp_path, capsys):
    """An automatic RDF study, then one receipt's cached support of another replica altered (same trajectory and
    frames), then an automatic Cartesian density added: the altered support must not resolve the new grid."""
    config = automatic_study(tmp_path / "study", {"rdf": AUTOMATIC["rdf"]})
    assert run("execute", config) == 0
    path = config.parent / "results/replicas/plain/r1/inputs.json"
    original = path.read_text()
    edit(config, lambda cfg: cfg["analyses"]["distributions"].update(density_2d=AUTOMATIC["density_2d"]))

    def narrow(document):  # plain/r1's receipt records a narrower x for plain/r2
        document["grids"]["replicas"]["plain/r2"]["support"]["orthorhombic_A"][0] = 30.0

    _rewrite(config, "plain/r1", narrow)
    before = digests(config.parent)
    _refused(capsys, ("execute", config), "grids.replicas.plain/r2 does not match its support_id: it was altered")
    assert digests(config.parent) == before

    def rebound(document):  # the same edit, consistent with its own support_id
        narrow(document)
        entry = document["grids"]["replicas"]["plain/r2"]
        entry["support_id"] = grids.support_id(entry)

    path.write_text(original)
    _rewrite(config, "plain/r1", rebound)
    before = digests(config.parent)
    _refused(capsys, ("execute", config), "hold different supports of one trajectory's sampled frames of plain/r2; "
                                          "one was altered")
    assert digests(config.parent) == before
    # Restored, the receipts resolve the scanned cells: x reaches ±28 Å, and every receipt records that.
    path.write_text(original)
    assert run("execute", config) == 0
    for replica in REPLICAS:
        record = receipt(config, replica)["grids"]
        assert record["runs"]["distributions.density_2d.lateral"]["edges_A"][0][-1] == 28.0
        assert record["replicas"]["plain/r2"]["support"]["orthorhombic_A"][0] == pytest.approx(58.6)


def test_admission_keeps_one_copy_of_what_every_receipt_records(executed, tmp_path):
    from mdscope.pipeline.runner import replicas

    config = copy_of(executed, tmp_path)
    cfg = load_config(config)
    keys = [inputs.key for inputs in replicas(cfg, config.parent)]
    admission = grids.Admission(cfg, config.parent, keys)
    # Four receipts each record four supports and attestations: one of each is kept, and one resolution.
    assert {label: len(found) for label, found in admission.supports.items()} == dict.fromkeys(REPLICAS, 1)
    assert {label: len(found) for label, found in admission.attestations.items()} == dict.fromkeys(REPLICAS, 1)
    (record, labels), = admission.resolutions.values()
    assert sorted(labels) == sorted(REPLICAS) and record == grids.resolution(receipt(executed, "plain/r1")["grids"])
    sizes = sum((config.parent / "results/replicas" / replica / "inputs.json").stat().st_size for replica in REPLICAS)
    assert admission.charged < 24 * sizes / 2
    with pytest.raises(ValueError, match=r"distinct grid metadata exceeds its 4096-byte admission allowance"):
        grids.Admission(cfg, config.parent, keys, budget_bytes=4096)
    # Two receipts that attest one unchanged file to different contents are refused, not chosen between.
    _rewrite(config, "enriched/r2", lambda document: document["grids"]["attested"]["plain/r1"]["trajectory"].update(
        identity="sha256:" + "1" * 64))
    with pytest.raises(ValueError, match="hold different attestations of one unchanged trajectory file of plain/r1"):
        grids.Admission(cfg, config.parent, keys)


def test_malformed_or_miscounted_supports_are_refused_with_their_remedy(executed):
    entry = receipt(executed, "plain/r1")["grids"]["replicas"]["plain/r2"]
    assert grids.checked_entry(entry, "here") is entry
    for change, message in ((lambda item: item.pop("read"), "is not a periodic-support/2 support record"),
                            (lambda item: item.update(frames=[0, None, 0]), "has no frame slice"),
                            (lambda item: item["support"].update(orthorhombic_A=None), "holds a malformed support"),
                            (lambda item: item.update(trajectory_frames=item["trajectory_frames"] + 4),
                             "counts 24 sampled frames, but its slice selects 28")):
        altered = json.loads(json.dumps(entry))
        change(altered)
        if "support_id" in altered:
            altered["support_id"] = grids.support_id(altered) if "read" in altered else altered["support_id"]
        with pytest.raises(ValueError, match=rf"here {message}.*remove that input receipt"):
            grids.checked_entry(altered, "here")
    # A support whose counts disagree with the replica's attested physical sampling is refused.
    sampling = {"resolved": {"n_sampled": 23}, "time_grid": {"n_frames": 24}}
    with pytest.raises(ValueError, match="counts 24 of 24 frames, but its attested sampling resolves 23 of 24"):
        grids._check_sampling(entry, sampling, "plain/r2")


def test_a_trajectory_changed_while_its_cells_are_read_is_refused(tmp_path, monkeypatch, capsys):
    """An unselected replica's trajectory changes during its support scan: nothing is measured on that preflight."""
    config = automatic_study(tmp_path / "study")
    scan = grids.replica_support

    def changing(universe, frames, where):
        found = scan(universe, frames, where)
        if where == "enriched/r1":
            with open(config.parent / "enriched_r1.xtc", "ab") as stream:
                stream.write(b"\0")
        return found

    monkeypatch.setattr(grids, "replica_support", changing)
    _refused(capsys, ("execute", config, "--system", "plain"),
             "enriched_r1.xtc changed while its periodic cells or times were read for the automatic grids; nothing "
             "was written", config.parent / "results")


def test_a_trajectory_changed_after_its_scan_while_a_later_replica_is_read_is_refused(tmp_path, monkeypatch, capsys):
    """Unselected enriched/r1 is scanned completely, then changes while enriched/r2 is scanned: the final study-wide
    attestation refuses ``execute --system plain`` before any evidence is published or valid receipt replaced."""
    config = automatic_study(tmp_path / "study", EXPLICIT)
    assert run("execute", config) == 0  # valid receipts and evidence, with no grid supports recorded
    edit(config, lambda cfg: cfg["analyses"].update(distributions=AUTOMATIC))
    scan, scanned = grids.replica_support, []

    def changing(universe, frames, where):
        scanned.append(where)
        if where == "enriched/r2":
            with open(config.parent / "enriched_r1.xtc", "ab") as stream:
                stream.write(b"\0")
        return scan(universe, frames, where)

    monkeypatch.setattr(grids, "replica_support", changing)
    before = digests(config.parent)
    _refused(capsys, ("execute", config, "--system", "plain"),
             "enriched/r1: " + str((config.parent / "enriched_r1.xtc").resolve()) + " changed after its grid support "
             "was taken, while the study's automatic grids were resolved; nothing was written")
    assert scanned == list(REPLICAS)
    assert digests(config.parent) == before


def test_the_final_attestation_hashes_no_unchanged_trajectory(executed, tmp_path, monkeypatch):
    from mdscope.core import provenance

    config = copy_of(executed, tmp_path)
    hashed, digest = [], provenance.file_digest
    monkeypatch.setattr(provenance, "file_digest", lambda path, *a, **k: hashed.append(Path(path).name)
                        or digest(path, *a, **k))
    assert run("execute", config) == 0  # a copy has new filesystem receipts: its inputs are attested anew once
    hashed.clear()
    published = digests(config.parent)
    assert run("execute", config) == 0
    assert hashed == [] and digests(config.parent) == published
    # A trajectory touched without a content change is hashed once, by the first attestation, and admitted.
    os.utime(config.parent / "enriched_r1.xtc")
    assert run("execute", config, "--system", "plain") == 0
    assert hashed == ["enriched_r1.xtc"]


# Publication identity -------------------------------------------------------------------------------------------

def test_publication_pins_automatic_grids_to_their_resolved_identity(executed, inferred, tmp_path, monkeypatch,
                                                                     capsys):
    saved, statistics = inferred
    config = copy_of(saved, tmp_path / "saved")  # no inputs: publication reads saved statistics alone
    checked = copy_of(executed, tmp_path / "inputs")  # validation reads the inputs
    path = "distributions.density_1d.heads"
    resolved = receipt(config, "plain/r1")["grids"]["runs"][path]["scientific_id"]
    provisional, = (request.key.scientific_id for request in resolve_config(load_config(config, check_paths=False))
                    if measurement_path(request) == path)
    assert provisional != resolved

    def pin(identity):
        for study in (config, checked):
            edit(study, lambda cfg: cfg["publication"].update(figures={path: {
                **({} if identity is None else {"scientific_id": identity})}}))

    monkeypatch.setattr(mda, "Universe", lambda *a, **k: pytest.fail("publication opened an input"))
    # No pin, and a pin of the resolved grid, publish the measured run from saved statistics alone.
    for index, identity in enumerate((None, resolved)):
        pin(identity)
        assert run("validate", checked) == 0
        capsys.readouterr()
        assert run("publish", config, "--statistics", statistics, "--output", tmp_path / f"published{index}") == 0
        assert f"generated   {path}" in capsys.readouterr().out
    # The configured placeholder is never a measurement: refused before and after execution.
    pin(provisional)
    _refused(capsys, ("validate", checked), f"{provisional} is the provisional identity of {path}")
    _refused(capsys, ("publish", config, "--statistics", statistics, "--output", tmp_path / "placeholder"),
             "pin the resolved scientific_id its input receipts record", tmp_path / "placeholder")
    # Any other identity is accepted while the grid is unresolved, and refused as stale against the measured one.
    pin("0" * 64)
    assert run("validate", checked) == 0
    _refused(capsys, ("publish", config, "--statistics", statistics, "--output", tmp_path / "stale"),
             f"the scientific_id is stale for {path}", tmp_path / "stale")


def test_explicit_grid_figures_keep_their_publication_check(tmp_path, capsys):
    config = automatic_study(tmp_path / "study", EXPLICIT)
    path = "distributions.density_2d.lateral"
    edit(config, lambda cfg: cfg["publication"].update(figures={path: {"scientific_id": "0" * 64}}))
    _refused(capsys, ("validate", config), f"the scientific_id is stale for {path}")
