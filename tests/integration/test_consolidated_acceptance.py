"""Integrated synthetic #373 evidence and publication from a recovered named study."""

import json
import resource
import shutil

import MDAnalysis as mda
import pytest
import yaml

from mdscope import cli
from mdscope.contracts.measurements import estimator_definitions
from mdscope.core.provenance import file_digest
from mdscope.pipeline import streaming
from mdscope.reporting import production
from mdscope.statistics.dispatch import inference_availability
from tests.study_fixture import write_study


def test_catalog_has_a_saved_inference_route_for_every_approved_estimator():
    definitions = estimator_definitions()
    assert len(definitions) == 49
    assert [(d.id, reason) for d in definitions
            for route, reason in (inference_availability(d.id),) if route is None] == []


def _hashes(root):
    return {path.relative_to(root).as_posix(): file_digest(path)
            for path in root.rglob("*") if path.is_file()}


def test_consolidated_named_study_recovery_and_saved_export(tmp_path_factory, monkeypatch):
    root = tmp_path_factory.getbasetemp() / "publication-review-373"
    # Keep all four torsion sites and the three fit anchors within a single
    # compact image so the publication verifies observed physical estimates.
    path = write_study(root, peptide_targets=((27., 27., 48.), (30., 28., 48.), (30., 32., 51.)))
    cfg = yaml.safe_load(path.read_text())
    cfg["statistics"].update(draws=24, window_ps=[40, 180])
    path.write_text(yaml.safe_dump(cfg, sort_keys=False))
    assert cli.main(["execute", str(path)]) == 0

    original = _hashes(root / "results" / "replicas")
    sites = [f"chainID A and resid {n} and name {atom}" for n, atom in
             ((1, "CA"), (1, "CB"), (2, "CA"), (3, "CA"))]
    geometry = cfg["analyses"]["geometry"]["runs"]
    geometry["span_second"] = {"estimator": "endpoint_distance", "sites": sites[2:]}
    geometry["torsion"] = {"estimator": "dihedral_angle", "sites": sites}
    geometry["bins"] = {"estimator": "conformational_categories", "sites": sites,
                        "bins": [["negative", -180, 0], ["positive", 0, 180]]}
    cfg["analyses"]["rmsd"] = {"runs": {"peptide": {"selection": "chainID A and name CA"}}}
    cfg["saved_publication"]["formats"] = ["png", "svg"]
    cfg["saved_publication"]["figures"].append(
        {"measurement": {"estimator_id": "conformational_categories", "run_id": "bins"}, "family": "categorical"})
    path.write_text(yaml.safe_dump(cfg, sort_keys=False))

    atomic = streaming.atomic_json
    commits = []

    def stop_before_second_checkpoint(checkpoint, payload):
        if payload.get("next_part") == 2:
            raise RuntimeError("injected checkpoint interruption")
        commits.append(payload.get("next_part"))
        return atomic(checkpoint, payload)

    with monkeypatch.context() as failure:
        failure.setattr(streaming, "atomic_json", stop_before_second_checkpoint)
        with pytest.raises(RuntimeError, match="injected checkpoint"):
            cli.main(["execute", str(path)])
    assert 1 in commits
    assert cli.main(["execute", str(path)]) == 0
    replica_root = root / "results" / "replicas"
    resumed = _hashes(replica_root)
    clean = tmp_path_factory.mktemp("373-uninterrupted")
    for item in root.iterdir():
        if item.is_file() and item.suffix in {".yaml", ".pdb", ".xtc"}:
            shutil.copyfile(item, clean / item.name)
    assert cli.main(["execute", str(clean / path.name)]) == 0
    fresh = _hashes(clean / "results" / "replicas")
    assert {name: digest for name, digest in resumed.items() if "/evidence/" in name} == {
        name: digest for name, digest in fresh.items() if "/evidence/" in name}
    uninterrupted = clean / "statistics"
    assert cli.main(["statistics", str(clean / path.name), "--output", str(uninterrupted)]) == 0
    for relative, digest in original.items():
        if "/evidence/" in relative:
            assert resumed[relative] == digest

    before = root / "baseline"
    assert cli.main(["statistics", str(path), "--output", str(before)]) == 0
    loaded, _, requests = cli._load(path, "plan")
    catalog = cli.plan(loaded, requests)
    roles = {row["run_id"]: row["coordinates"] for row in catalog}
    assert roles["torsion"] == "source" and roles["peptide"] == "fitted"

    for suffix in ("*.pdb", "*.xtc"):
        for raw in root.glob(suffix):
            raw.unlink()
    monkeypatch.setattr(mda, "Universe", lambda *a, **k: pytest.fail("saved work opened an input"))
    stats = root / "statistics"
    assert cli.main(["statistics", str(path), "--output", str(stats)]) == 0
    assert _hashes(stats) == _hashes(before) == _hashes(uninterrupted)
    rows = [json.loads(line) for line in (stats / "records.jsonl").read_text().splitlines()]
    assert {(row["window"]["start_ps"], row["window"]["stop_ps"]) for row in rows} == {(40, 180)}
    required = {"peptide", "torsion", "bins", "span_second"}
    assert {r["measurement"]["run_id"] for r in rows if r["record_kind"] == "system"
            and r["value"] is not None} >= required

    cfg["statistics"]["contrast"].reverse()
    reversed_config = root / "reversed.yaml"
    reversed_config.write_text(yaml.safe_dump(cfg, sort_keys=False))
    reverse_stats = root / "reversed"
    assert cli.main(["statistics", str(reversed_config), "--output", str(reverse_stats)]) == 0
    def identity(row):
        return (row["measurement"]["scientific_id"], tuple(row["group"]), tuple(row["metric_coordinate"]))
    contrasts = {identity(row): row for row in rows if row["record_kind"] == "contrast"}
    for line in (reverse_stats / "records.jsonl").read_text().splitlines():
        row = json.loads(line)
        if row["record_kind"] != "contrast":
            continue
        previous = contrasts.pop(identity(row))
        assert row["reference_system"] == previous["system"]
        assert row["system"] == previous["reference_system"]
        point, bounds = previous["value"], previous["confidence_interval"]
        expected = None if point is None else ((180 - point) % 360 - 180 if row["circular_period"] else -point)
        assert row["value"] == expected
        assert row["confidence_interval"] == ([-bounds[1], -bounds[0]] if bounds else None)
    assert not contrasts

    output = root / "publication"
    publish = ["publish", str(path), "--statistics", str(stats), "--output", str(output)]
    render = production.render_spatial

    def interrupt_publication(*args, **kwargs):
        render(*args, **kwargs)
        raise RuntimeError("injected publication interruption")

    with monkeypatch.context() as failure:
        failure.setattr(production, "render_spatial", interrupt_publication)
        with pytest.raises(RuntimeError, match="publication interruption"):
            cli.main(publish)
    assert not output.exists()
    assert cli.main(publish) == 0
    assert (output / "records.jsonl").read_bytes() == (stats / "records.jsonl").read_bytes()
    assert _hashes(replica_root) == resumed

    scalar = root / "scalar.yaml"
    cfg.pop("saved_publication")
    cfg["scalar_publication"] = {"formats": ["png", "svg"], "compositions": {
        "source_and_fitted": [["dihedral_angle", "torsion", "torsion"], ["rmsd", "peptide", "peptide"]],
    }}
    scalar.write_text(yaml.safe_dump(cfg, sort_keys=False))
    scalar_output = root / "scalar-publication"
    assert cli.main(["publish", str(scalar), "--statistics", str(stats), "--output", str(scalar_output)]) == 0
    assert (scalar_output / "records.jsonl").read_bytes() == (stats / "records.jsonl").read_bytes()

    summary = {
        "recovered_checkpoint": 1,
        "unchanged_evidence_files": sum("/evidence/" in name for name in original),
        "records": len(rows),
        "numerical_export_sha256": file_digest(output / "records.jsonl"),
        "retained_manifest_bytes_on_disk": sum(p.stat().st_size for p in replica_root.rglob("manifest.json")),
        "process_max_rss_kib_linux": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        "budget_bytes": 64 << 20,
        "validation_scope": "Synthetic study. RSS includes earlier tests in the same process.",
    }
    (root / "recovery-and-resources.json").write_text(json.dumps(summary, indent=2) + "\n")
