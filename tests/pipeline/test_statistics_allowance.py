"""Saved inference and publication under one process allowance (#411, slice 3).

``mdscope statistics`` and ``mdscope publish`` detect the allowance as
``execute`` does. Tiles are sized from it and never change a record, so the
records are byte-identical whatever the allowance, including tiles of one
pair group and one bin. An interrupted command leaves no generation, and its
rerun is identical to an uninterrupted one. The optional process ceiling
does not change the scientific result.
"""
import hashlib
import json

import pytest
import yaml

from mdscope.core.resources import Allowance
from mdscope.reporting import production
from mdscope.statistics import distributions, pairwise, scalar
from tests.pipeline.test_automatic_grid_workflow import run
from tests.study_fixture import write_study


@pytest.fixture(scope="module")
def executed(tmp_path_factory):
    """The two-system study with a lipid × lipid contact count, executed once."""
    config = write_study(tmp_path_factory.mktemp("allowance") / "study")
    cfg = yaml.safe_load(config.read_text())
    cfg.pop("fits")
    cfg["publication"].pop("figures")
    cfg["statistics"]["draws"] = 20
    cfg["analyses"] = {"membrane": {"defaults": {"anchors": "@heads"}, "thickness": {"thick": {}}},
                       "distributions": cfg["analyses"]["distributions"],
                       "contacts": {"contact_count": {"lipids": {
                           "left": "resname DPPC", "right": "resname POPC", "axis_kinds": ["residue", "residue"],
                           "cutoff_A": 5.0}}}}
    config.write_text(yaml.safe_dump(cfg, sort_keys=False))
    assert run("execute", config) == 0
    return config


def _with(config, **settings):
    cfg = yaml.safe_load(config.read_text())
    for path, value in settings.items():
        *parents, name = path.split("__")
        node = cfg
        for parent in parents:
            node = node.setdefault(parent, {})
        node[name] = value
    config.write_text(yaml.safe_dump(cfg, sort_keys=False))
    return config


def _allowance(monkeypatch, total):
    monkeypatch.setattr(Allowance, "detect", classmethod(lambda cls, memory=None: cls(total)))


def _digest(path):
    return hashlib.sha256((path / "records.jsonl").read_bytes()).hexdigest()


def _tiles(monkeypatch):
    """Count pair tiles and bin tiles as they are decoded."""
    counts = {"pairs": 0, "bins": 0}
    read_tile, tile = pairwise._read_tile, distributions._tile

    def pairs(*args, **kw):
        counts["pairs"] += 1
        return read_tile(*args, **kw)

    def bins(*args, **kw):
        counts["bins"] += 1
        return tile(*args, **kw)

    monkeypatch.setattr(pairwise, "_read_tile", pairs)
    monkeypatch.setattr(distributions, "_tile", bins)
    return counts


@pytest.fixture(scope="module")
def reference(executed, tmp_path_factory):
    """Statistics under the detected allowance, with its tile counts."""
    output = tmp_path_factory.mktemp("reference") / "statistics"
    with pytest.MonkeyPatch.context() as patch:
        counts = _tiles(patch)
        assert run("statistics", executed, "--output", output) == 0
    return output, counts


def test_records_are_identical_whatever_the_allowance_and_tiling(executed, reference, tmp_path, monkeypatch):
    output, detected = reference
    rows = [json.loads(line) for line in (output / "records.jsonl").read_text().splitlines()]
    groups = {tuple(row["group"]) for row in rows if row["measurement"]["estimator_id"] == "contact_count"}
    assert len(groups) > 1 and detected["pairs"] and detected["bins"]
    # A smaller allowance, and the finest tiling it may choose: one pair group and one bin per tile.
    _allowance(monkeypatch, 256 << 20)
    assert run("statistics", executed, "--output", tmp_path / "small") == 0
    counts = _tiles(monkeypatch)
    monkeypatch.setitem(pairwise.infer_pairwise.__kwdefaults__, "tile_groups", 1)
    monkeypatch.setattr(distributions, "SCRATCH_CAP", 1)
    assert run("statistics", executed, "--output", tmp_path / "finest") == 0
    assert counts["pairs"] > detected["pairs"] and counts["bins"] > detected["bins"], (counts, detected)
    assert _digest(tmp_path / "small") == _digest(tmp_path / "finest") == _digest(output)


def test_explicit_memory_preserves_statistics(executed, reference, tmp_path, capsys):
    original = executed.read_text()
    try:
        config = _with(executed, memory="2GiB")
        assert run("statistics", config, "--output", tmp_path / "statistics") == 0
        assert _digest(tmp_path / "statistics") == _digest(reference[0])
        capsys.readouterr()
        assert run("publish", config, "--statistics", tmp_path / "statistics", "--output", tmp_path / "out") == 0
        # Publication logs its allowance before figure work and keeps dispositions on stdout.
        captured = capsys.readouterr()
        assert "INFO memory allowance " in captured.err
        assert "generated " in captured.out
        assert "memory allowance " not in captured.out
    finally:
        executed.write_text(original)


def test_interrupted_statistics_leave_no_generation_and_rerun_identically(executed, reference, tmp_path,
                                                                          monkeypatch):
    calls, draw = [0], scalar.hierarchical_mean

    def interrupted(*args, **kw):
        calls[0] += 1
        if calls[0] == 3:
            raise KeyboardInterrupt
        return draw(*args, **kw)

    output = tmp_path / "statistics"
    with monkeypatch.context() as patch:
        patch.setattr(scalar, "hierarchical_mean", interrupted)
        with pytest.raises(KeyboardInterrupt):
            run("statistics", executed, "--output", output)
    assert calls[0] == 3 and not output.exists()
    assert sorted(path.name for path in tmp_path.iterdir()) == []
    assert run("statistics", executed, "--output", output) == 0
    assert _digest(output) == _digest(reference[0])


def test_interrupted_publication_leaves_no_generation_and_reruns_identically(executed, reference, tmp_path,
                                                                            monkeypatch):
    statistics = reference[0]
    assert run("publish", executed, "--statistics", statistics, "--output", tmp_path / "first") == 0
    calls = [0]

    def interrupted(path):  # every figure is drawn; the receipt is not yet written
        calls[0] += 1
        raise KeyboardInterrupt

    output = tmp_path / "second"
    with monkeypatch.context() as patch:
        patch.setattr(production, "sync_file", interrupted)
        with pytest.raises(KeyboardInterrupt):
            run("publish", executed, "--statistics", statistics, "--output", output)
    assert calls[0] == 1 and not output.exists()
    assert sorted(path.name for path in tmp_path.iterdir()) == ["first"]
    assert run("publish", executed, "--statistics", statistics, "--output", output) == 0
    first, second = (json.loads((tmp_path / name / "manifest.json").read_text()) for name in ("first", "second"))
    assert first["decisions"] == second["decisions"]
    assert {name: entry for name, entry in first["artifacts"].items() if name == "records.jsonl"} == {
        name: entry for name, entry in second["artifacts"].items() if name == "records.jsonl"}
