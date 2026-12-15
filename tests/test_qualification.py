"""Synthetic checks for the #325 topology-only qualification boundaries."""

import json
from pathlib import Path

import pytest
import yaml

from mdscope import cli
from mdscope.config import load_config, resolve_config
from mdscope.pipeline.runner import configured_sampling, replicas
from scripts.qualification.make_arc_configs import make_configs
from scripts.qualification.topology_audit import hydrophobic_names, matches
from tests.study_fixture import write_study


def test_arc_configs_preserve_science_and_resolve_overrides(tmp_path):
    source = write_study(tmp_path / "approved")
    cfg = yaml.safe_load(source.read_text())
    cfg["frames"] = {"start": 3, "stop": 39, "stride": 2}
    cfg["statistics"] = {"draws": 10000, "min_effective": 20, "min_blocks": 10,
                         "window_ps": [40, 180], "contrasts": {"enrichment": ["plain", "enriched"]}}
    cfg["fits"]["peptide"]["reference"] = "./reference.pdb"
    cfg["systems"]["plain"]["replicas"]["r2"].update(
        topology="plain.pdb", fit_references={"peptide": "reference.pdb"}, msd_trajectory="plain_r2.xtc")
    source.write_text(yaml.safe_dump(cfg, sort_keys=False))
    selection = {name: ["r1", "r2"] for name in cfg["systems"]}
    destination = tmp_path / "review"
    topology, representative = make_configs(source, destination, selection)
    left, right = [load_config(path, check_paths=False) for path in (topology, representative)]
    assert left["statistics"] == right["statistics"] == cfg["statistics"]
    assert left["populations"] == right["populations"] == cfg["populations"]
    assert resolve_config(left) == resolve_config(right) == resolve_config(cfg)
    assert configured_sampling(left) == configured_sampling(right) == {"unit": "frame", "start": 3, "stop": 39, "stride": 2}
    assert left["output"] != right["output"]
    dry, staged = (list(replicas(config, destination)) for config in (left, right))
    assert [(item.key, item.topology, item.fit_references) for item in dry] == [
        (item.key, item.topology, item.fit_references) for item in staged
    ]
    for left_item, right_item in zip(dry, staged, strict=True):
        assert not left_item.trajectory.exists()
        assert left_item.trajectory.parent == destination / "unstaged"
        assert right_item.trajectory.is_file()
        if right_item.key == ("plain", "r2"):
            assert right_item.topology == source.parent / "plain.pdb"
            assert right_item.fit_references == {"peptide": source.parent / "reference.pdb"}
            assert right_item.msd_trajectory == source.parent / "plain_r2.xtc"
            assert left_item.msd_trajectory.parent == destination / "unstaged"
            assert not left_item.msd_trajectory.exists()
    assert not (destination / left["output"]).exists()
    assert not (destination / right["output"]).exists()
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
        # Evidence below the results root, whatever directory the study itself sits in.
        return {str(path.relative_to(root)): file_digest(path) for path in root.rglob("*")
                if path.is_file() and "evidence" in path.relative_to(root).parts}

    serial_evidence = inventory(serial)
    assert serial_evidence and serial_evidence == inventory(parallel)
    for config in (serial, parallel):
        # Exercise saved admission with every replica and both systems.
        assert cli.main(["statistics", str(config), "--output", str(config.parent / "stats")]) == 0
    for name in ("manifest.json", "records.jsonl"):
        assert (serial.parent / "stats" / name).read_bytes() == (parallel.parent / "stats" / name).read_bytes()


@pytest.mark.parametrize("mode", ["alias", "copied_bytes", "shared_topology_and_same_replica_msd"])
def test_replica_preflight_rejects_only_cross_replica_inputs(tmp_path, monkeypatch, mode):
    from types import SimpleNamespace

    import scripts.qualification.make_arc_configs as arc

    source1 = tmp_path / "first.xtc"
    source2 = tmp_path / "second.xtc"
    source1.write_bytes(b"synthetic first")
    source2.write_bytes(b"synthetic second")
    if mode == "alias":
        source2.unlink()
        source2.symlink_to(source1)
    if mode == "copied_bytes":
        source2.write_bytes(source1.read_bytes())
    shared = tmp_path / "shared.tpr"
    inputs = [SimpleNamespace(key=("study", "system", "r1"), topology=shared,
                              trajectory=source1, msd_trajectory=source1),
              SimpleNamespace(key=("study", "system", "r2"), topology=shared,
                              trajectory=source2, msd_trajectory=None)]
    with monkeypatch.context() as patch:
        def reject_reads(*_):
            pytest.fail("path-only preflight read trajectory contents")

        patch.setattr(arc, "file_digest", reject_reads)
        if mode == "alias":
            with pytest.raises(ValueError, match="Duplicate resolved trajectory path"):
                arc.check_replica_inputs(inputs)
            return
        assert arc.check_replica_inputs(inputs) == []
    if mode == "copied_bytes":
        with pytest.raises(ValueError, match="Duplicate trajectory content"):
            arc.check_replica_inputs(inputs, verify_content=True)
    else:
        assert len(arc.check_replica_inputs(inputs, verify_content=True)) == 2


def test_disjoint_ownership_reports_exact_overlap():
    from scripts.qualification.topology_audit import disjoint_ownership

    assert disjoint_ownership({1, 3}, {4}, {7})["pass"]
    failed = disjoint_ownership({1, 3}, {3, 4}, {1, 4, 7})
    assert not failed["pass"]
    assert {name: check["extra_atom_indices"] for name, check in failed["pairs"].items()} == {
        "protein / HS": [3], "protein / whole lipids": [1], "HS / whole lipids": [4],
    }


def test_production_mapping_compares_exact_canonical_bound_roles():
    from types import SimpleNamespace

    from mdscope.contracts.measurements import MeasurementKey
    from scripts.qualification.topology_audit import compare_bound_selections

    key = MeasurementKey("contact_occupancy", "interface", "synthetic-id")
    target = SimpleNamespace(selection=SimpleNamespace(id="target", expression="index 1 2"), atom_indices=(1, 2))
    bound = {key: SimpleNamespace(selections=[target])}
    role = "contact_occupancy/interface/target"
    references = {"protein": {1}, "whole_lipids": {2}, "hs": {3}}
    report = compare_bound_selections(bound, {role: ["protein", "whole_lipids"]}, references)
    assert report[role]["pass"]
    assert report[role]["bound_selector"] == "index 1 2"
    wrong = compare_bound_selections(bound, {role: ["protein", "hs"]}, references)
    assert wrong[role]["missing_atom_indices"] == [3]
    assert wrong[role]["extra_atom_indices"] == [2]
    with pytest.raises(ValueError, match="cover all bound roles"):
        compare_bound_selections(bound, {}, references)


@pytest.mark.parametrize(("defect", "error"), [
    (None, None),
    ("wheel", "approved identity"),
    ("installed", "Installed package differs"),
    ("lock", "approved lock"),
])
def test_native_installation_receipt(tmp_path, monkeypatch, defect, error):
    from types import SimpleNamespace
    from zipfile import ZipFile

    import mdscope
    from scripts.qualification import native_receipt as native

    wheel = tmp_path / "approved.whl"
    with ZipFile(wheel, "w") as archive:
        archive.writestr("mdscope/__init__.py", "approved bytes")
    installed = tmp_path / "mdscope" / "__init__.py"
    installed.parent.mkdir()
    installed.write_text("altered bytes" if defect == "installed" else "approved bytes")
    lock = tmp_path / "lock.txt"
    lock.write_text("numpy==0\n" if defect == "lock" else "numpy==1\n")
    monkeypatch.setattr(mdscope, "__file__", str(installed))
    monkeypatch.setattr(native.metadata, "distribution", lambda _: SimpleNamespace(locate_file=lambda n: tmp_path / n))
    outputs = {("git", "rev-parse", "HEAD"): "candidate",
               ("git", "status", "--porcelain", "--untracked-files=no"): "",
               (native.sys.executable, "-m", "pip", "freeze", "--all", "--exclude-editable"): "numpy==1",
               (native.sys.executable, "-m", "pip", "check"): "No broken requirements found."}
    monkeypatch.setattr(native, "run", lambda *command: outputs[command])
    args = SimpleNamespace(wheel=wheel, revision="candidate", packages=lock,
                           wheel_sha256="0" * 64 if defect == "wheel" else native.digest(wheel))
    if error:
        with pytest.raises(ValueError, match=error):
            native.verify_installation(args)
    else:
        verified = native.verify_installation(args)
        assert verified["verified_wheel_members"] == 1
        assert verified["wheel_sha256"] == native.digest(wheel)
        assert verified["package_lock_sha256"] == native.digest(lock)


def test_native_receipt_comparison_reports_cross_task_settings():
    from copy import deepcopy
    from scripts.qualification.native_receipt import environment_differences

    snapshot = dict(python="3", numpy="2", scipy="1", mdanalysis="2", mkdssp="4", mkdssp_sha256="hash",
                    affinity=[1], cpu="Model name: CPU", native_libraries=[],
                    environment={"OMP_NUM_THREADS": "1", "SLURM_JOB_ID": "123"})
    first = dict(revision="r", wheel_sha256="w", package_lock_sha256="p",
                 before=snapshot, after=deepcopy(snapshot))
    second = deepcopy(first)
    second["before"]["environment"]["SLURM_JOB_ID"] = "456"
    assert not environment_differences([first, second])
    second["after"]["affinity"] = [2]
    assert {row["phase"] for row in environment_differences([first, second])} == {"after", "during_task"}


def test_generator_refuses_duplicate_source_across_systems(tmp_path):
    source = write_study(tmp_path / "approved")
    cfg = yaml.safe_load(source.read_text())
    cfg["systems"]["enriched"]["replicas"]["r1"]["trajectory"] = "./plain_r1.xtc"
    source.write_text(yaml.safe_dump(cfg))
    review = tmp_path / "review"
    with pytest.raises(ValueError, match="Duplicate resolved trajectory path"):
        make_configs(source, review, {name: ["r1", "r2"] for name in cfg["systems"]})
    assert not review.exists()
