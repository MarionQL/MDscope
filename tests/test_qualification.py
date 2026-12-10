"""Synthetic checks for the #325 topology-only qualification boundaries."""

import json
from pathlib import Path

import pytest
import yaml

from mdscope import cli
from mdscope.config import load_config, resolve_config
from mdscope.pipeline.runner import configured_frames, replicas
from scripts.qualification.make_arc_configs import make_configs
from scripts.qualification.topology_audit import hydrophobic_names, matches
from tests.study_fixture import write_study


def test_arc_configs_preserve_science_and_resolve_overrides(tmp_path):
    source = write_study(tmp_path / "approved")
    cfg = yaml.safe_load(source.read_text())
    cfg["frames"] = {"start": 3, "stop": 39, "stride": 2}
    cfg["statistics"] = {"draws": 10000, "min_effective": 20, "min_blocks": 10,
                         "window_ps": [40, 180], "contrast": ["plain", "enriched"]}
    cfg["fit"]["reference"] = "./reference.pdb"
    cfg["systems"]["plain"]["replicas"]["r2"].update(
        topology="plain.pdb", fit_reference="reference.pdb", msd_trajectory="plain_r2.xtc")
    source.write_text(yaml.safe_dump(cfg, sort_keys=False))
    selection = {name: ["r1", "r2"] for name in cfg["systems"]}
    destination = tmp_path / "review"
    topology, representative = make_configs(source, destination, selection)
    left, right = [load_config(path, check_paths=False) for path in (topology, representative)]
    assert left["statistics"] == right["statistics"] == cfg["statistics"]
    assert left["populations"] == right["populations"] == cfg["populations"]
    assert resolve_config(left) == resolve_config(right) == resolve_config(cfg)
    assert configured_frames(left) == configured_frames(right) == (3, 39, 2)
    assert left["project"]["output"] != right["project"]["output"]
    dry, staged = (list(replicas(config, destination)) for config in (left, right))
    assert [(item.key, item.topology, item.fit_reference) for item in dry] == [
        (item.key, item.topology, item.fit_reference) for item in staged
    ]
    for left_item, right_item in zip(dry, staged, strict=True):
        assert not left_item.trajectory.exists()
        assert left_item.trajectory.parent == destination / "unstaged"
        assert right_item.trajectory.is_file()
        if right_item.key[1:] == ("plain", "r2"):
            assert right_item.topology == source.parent / "plain.pdb"
            assert right_item.fit_reference == source.parent / "reference.pdb"
            assert right_item.msd_trajectory == source.parent / "plain_r2.xtc"
            assert left_item.msd_trajectory.parent == destination / "unstaged"
            assert not left_item.msd_trajectory.exists()
    assert not (destination / left["project"]["output"]).exists()
    assert not (destination / right["project"]["output"]).exists()
    assert cli.main(["plan", str(topology), "--bind"]) == 0
    with pytest.raises(FileExistsError):
        make_configs(source, destination, selection)


def test_exact_atom_membership_rejects_count_preserving_substitution():
    expected = {11, 14, 19}
    altered = {11, 15, 19}
    check = matches(expected, altered)
    assert not check["pass"]
    assert check["expected"]["count"] == check["actual"]["count"]
    assert check["missing_atom_indices"] == [14]
    assert check["extra_atom_indices"] == [15]
    assert len(hydrophobic_names("CER160")) == 30
    with pytest.raises(KeyError):
        # The canonical pinned species map has no separate CER1 population.
        json.loads((Path(__file__).parents[1] / "scripts/qualification/topology-selectors.json")
                   .read_text())["anchors"]["CER1"]


def test_disjoint_system_writers_preserve_joint_saved_inference(tmp_path):
    import subprocess
    import sys

    from mdscope.core.provenance import file_digest

    serial = write_study(tmp_path / "serial")
    parallel = write_study(tmp_path / "parallel")
    assert cli.main(["execute", str(serial)]) == 0
    workers = [
        subprocess.Popen([sys.executable, "-c",
                          "import sys; from mdscope.cli import main; raise SystemExit(main(sys.argv[1:]))",
                          "execute", str(parallel), "--system", system],
                         stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        for system in ("plain", "enriched")
    ]
    for worker in workers:
        stdout, _ = worker.communicate(timeout=120)
        assert worker.returncode == 0, stdout

    def inventory(config):
        root = config.parent / "results" / "replicas"
        return {str(path.relative_to(root)): file_digest(path) for path in root.rglob("*")
                if path.is_file() and "evidence" in path.parts}

    assert inventory(serial) == inventory(parallel)
    for config in (serial, parallel):
        # Exercise saved admission with every replica and both systems.
        assert cli.main(["statistics", str(config), "--output", str(config.parent / "stats")]) == 0
    for name in ("manifest.json", "records.jsonl"):
        assert (serial.parent / "stats" / name).read_bytes() == (parallel.parent / "stats" / name).read_bytes()
