"""Integrated synthetic #373 evidence and publication from a recovered named study."""

import json
import resource
import shutil

import MDAnalysis as mda
import numpy as np
import pytest
import yaml

from mdscope import cli
from mdscope.contracts.measurements import estimator_definitions
from mdscope.core.provenance import file_digest
from mdscope.pipeline import runner, streaming
from mdscope.reporting import production, render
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


def _file_revision(path):
    stat = path.stat()
    return stat.st_ino, stat.st_mtime_ns, stat.st_ctime_ns


def _geometry_oracles(root, system, replica):
    """Independent Cartesian references for the compact selected sites."""
    universe = mda.Universe(str(root / f"{system}.pdb"), str(root / f"{system}_{replica}.xtc"))
    selected = universe.select_atoms("chainID A")
    columns = {}
    for frame in universe.trajectory:
        if not 40 <= frame.time <= 180:
            continue
        a, b, c, d, e, f = selected.positions.astype(float)
        ca, cb = np.array([a, c, e]), np.array([b, d, f])
        forward, second = c - a, f - e
        handedness = np.dot(np.cross(forward, second), e - a)
        angle = np.degrees(np.arccos(np.clip(
            np.dot(forward, second) / np.linalg.norm(forward) / np.linalg.norm(second), -1., 1.)))
        eigenvalues = np.linalg.eigvalsh(np.cov(ca, rowvar=False, bias=True))
        trace = eigenvalues.sum()
        points = {
            ("projection", "projection"): forward[2],
            ("offset", "normal"): (a - c)[2],
            ("orientation", "orientation"): forward[2] / np.linalg.norm(forward),
            ("length", "length"): abs(a[0] - b[0]),
            ("gyration", "gyration"): np.sqrt(trace),
            ("anisotropy", "anisotropy"): 1.5 * np.sum((eigenvalues / trace)**2) - .5,
            ("crossing", "crossing"): np.sign(handedness) * angle,
        }
        for index, distance in enumerate(np.linalg.norm(ca[:, None] - cb, axis=2).min(axis=1), 1):
            points["nearest", f"A:ALA:{index}"] = distance
        for key, value in points.items():
            columns.setdefault(key, []).append(value)
    return columns


def _check_oracles(rows, oracle):
    def reduce(values, circular):
        return (np.degrees(np.angle(np.exp(1j * np.deg2rad(values)).mean()))
                if circular else np.mean(values))

    expected_keys = set(next(iter(oracle.values())))
    covered = set()
    for row in rows:
        run = row["measurement"]["run_id"]
        group = row["group"]
        label = group[0] if run == "nearest" else group[-1]
        key = (run, label)
        if key not in expected_keys:
            continue
        circular = run == "crossing"
        system = row["system"][-1]
        if row["record_kind"] == "replica":
            _, _, replica = row["replica"]
            point = reduce(oracle[system, replica][key], circular)
        else:
            def system_point(name):
                return reduce([reduce(columns[key], circular) for (owner, _), columns in oracle.items()
                               if owner == name], circular)

            point = system_point(system)
            if row["record_kind"] == "contrast":
                point -= system_point(row["reference_system"][-1])
                if circular:
                    point = (point + 180.) % 360 - 180.
        assert row["value"] == pytest.approx(point, abs=1e-5), (run, row["system"], row["record_kind"])
        assert row["confidence_interval"] is not None, (run, row["system"], row["record_kind"])
        covered.add((key, row["record_kind"]))
    assert covered == {(key, kind) for key in expected_keys for kind in ("replica", "system", "contrast")}


def test_consolidated_named_study_recovery_and_saved_export(tmp_path_factory, monkeypatch):
    root = tmp_path_factory.getbasetemp() / "publication-review-373"
    # Keep all four torsion sites and the three fit anchors within a single
    # compact image so the publication verifies observed physical estimates.
    path = write_study(root, peptide_targets=((27., 27., 48.), (30., 28., 48.), (30., 32., 51.)))
    cfg = yaml.safe_load(path.read_text())
    cfg["statistics"].update(draws=24, window_ps=[40, 180], block_frames=2, min_effective=2)
    path.write_text(yaml.safe_dump(cfg, sort_keys=False))
    assert cli.main(["execute", str(path)]) == 0

    replica_root = root / "results" / "replicas"
    original = _hashes(replica_root)
    sibling_files = {name: _file_revision(replica_root / name) for name in original if "/evidence/" in name}
    _, _, existing = cli._load(path, "plan")
    completed = {request.key for request in existing}
    sites = [f"chainID A and resid {n} and name {atom}" for n, atom in
             ((1, "CA"), (1, "CB"), (2, "CA"), (3, "CA"))]
    geometry = cfg["analyses"]["geometry"]["runs"]
    geometry["span_second"] = {"estimator": "endpoint_distance", "sites": sites[2:]}
    geometry["torsion"] = {"estimator": "dihedral_angle", "sites": sites}
    geometry["bins"] = {"estimator": "conformational_categories", "sites": sites,
                        "bins": [["negative", -180, 0], ["positive", 0, 180]]}
    cb3 = "chainID A and resid 3 and name CB"
    geometry.update(
        projection={"estimator": "projected_endpoint_displacement", "sites": sites[::2], "axis": [0, 0, 1]},
        offset={"estimator": "relative_position", "sites": sites[::2], "frame": [["normal", [0, 0, 1]]]},
        orientation={"estimator": "orientation_relative_to_reference", "sites": sites[::2],
                     "axis": [0, 0, 1], "output": "cosine"},
        length={"estimator": "spatial_span", "sites": ["chainID A and resid 1"], "axis": [1, 0, 0]},
        nearest={"estimator": "minimum_distance_proximity",
                 "sites": ["chainID A and name CA", "chainID A and name CB"]},
        crossing={"estimator": "signed_axis_crossing_angle", "sites": [sites[0], sites[2], sites[3], cb3]},
    )
    for estimator, run in (("radius_of_gyration", "gyration"), ("shape_anisotropy", "anisotropy")):
        cfg["analyses"][estimator] = {"runs": {run: {
            "selection": "chainID A and name CA", "weights": "equal", "periodic": False}}}
    cfg["analyses"]["rmsd"] = {"runs": {"peptide": {"selection": "chainID A and name CA"}}}
    cfg["saved_publication"]["formats"] = ["png", "svg"]
    cfg["saved_publication"]["figures"].append(
        {"measurement": {"estimator_id": "conformational_categories", "run_id": "bins"}, "family": "categorical"})
    for family in ("categorical", "profile"):
        cfg["saved_publication"]["figures"].append({
            "measurement": {"estimator_id": "minimum_distance_proximity", "run_id": "nearest"}, "family": family})
    path.write_text(yaml.safe_dump(cfg, sort_keys=False))

    atomic = streaming.atomic_json
    commits = []

    def stop_before_second_checkpoint(checkpoint, payload):
        if payload.get("next_part") == 2:
            raise RuntimeError("injected checkpoint interruption")
        commits.append(payload.get("next_part"))
        return atomic(checkpoint, payload)

    builds = []
    build = runner.build_observers

    def build_new_only(plan):
        observers = build(plan)
        keys = {key for observer in observers for key in observer.keys}
        assert keys.isdisjoint(completed)
        assert keys == plan.pending
        builds.append(keys)
        return observers

    with monkeypatch.context() as retry:
        retry.setattr(runner, "build_observers", build_new_only)
        with monkeypatch.context() as failure:
            failure.setattr(streaming, "atomic_json", stop_before_second_checkpoint)
            with pytest.raises(RuntimeError, match="injected checkpoint"):
                cli.main(["execute", str(path)])
        assert 1 in commits
        assert cli.main(["execute", str(path)]) == 0
    assert len(builds) == 5

    def refuse_replay(*args, **kwargs):
        pytest.fail("A completed study must not build observers or replay frames")

    with monkeypatch.context() as ready:
        ready.setattr(runner, "build_observers", refuse_replay)
        ready.setattr(runner, "run_replica", refuse_replay)
        assert cli.main(["execute", str(path)]) == 0
    resumed = _hashes(replica_root)
    assert {name: _file_revision(replica_root / name) for name in sibling_files} == sibling_files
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

    oracle = {(system, replica): _geometry_oracles(root, system, replica)
              for system in cfg["systems"] for replica in cfg["systems"][system]["replicas"]}
    for suffix in ("*.pdb", "*.xtc"):
        for raw in root.glob(suffix):
            raw.unlink()
    monkeypatch.setattr(mda, "Universe", lambda *a, **k: pytest.fail("saved work opened an input"))
    stats = root / "statistics"
    assert cli.main(["statistics", str(path), "--output", str(stats)]) == 0
    assert _hashes(stats) == _hashes(before) == _hashes(uninterrupted)
    rows = [json.loads(line) for line in (stats / "records.jsonl").read_text().splitlines()]
    assert {(row["window"]["start_ps"], row["window"]["stop_ps"]) for row in rows} == {(40, 180)}
    _check_oracles(rows, oracle)
    new_routes = {run for run, _ in next(iter(oracle.values()))}
    required = {"peptide", "torsion", "bins", "span_second"} | new_routes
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
    short = root / "short.yaml"
    cfg["statistics"]["window_ps"] = [40, 41]
    short.write_text(yaml.safe_dump(cfg, sort_keys=False))
    short_stats = root / "short"
    assert cli.main(["statistics", str(short), "--output", str(short_stats)]) == 0
    short_rows = [json.loads(line) for line in (short_stats / "records.jsonl").read_text().splitlines()]
    assert all(row["confidence_interval"] is None for row in short_rows
               if row["measurement"]["run_id"] in new_routes)
    cfg["statistics"]["window_ps"] = [40, 180]

    output = root / "publication"
    publish = ["publish", str(path), "--statistics", str(stats), "--output", str(output)]
    render_spatial = production.render_spatial

    def interrupt_publication(*args, **kwargs):
        render_spatial(*args, **kwargs)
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
    save = render.save_figure
    distance_figures = []

    def check_scalar_distance(figure, identifier, *args, **kwargs):
        title = figure.axes[0].title
        if title.get_text().startswith("A  Minimum distance proximity"):
            figure.canvas.draw()
            forest = figure.axes[-1]
            assert forest.bbox.width > .4 * figure.bbox.width
            for text in (title, forest.xaxis.label, *forest.get_yticklabels()):
                bounds = text.get_window_extent()
                assert 0 < bounds.x0 < bounds.x1 < figure.bbox.width
            distance_figures.append(identifier)
        return save(figure, identifier, *args, **kwargs)

    with monkeypatch.context() as visual:
        visual.setattr(render, "save_figure", check_scalar_distance)
        assert cli.main(["publish", str(scalar), "--statistics", str(stats), "--output", str(scalar_output)]) == 0
    assert len(distance_figures) == 3
    assert (scalar_output / "records.jsonl").read_bytes() == (stats / "records.jsonl").read_bytes()
    panels = set()
    for bundle in (output, scalar_output):
        manifest = json.loads((bundle / "manifest.json").read_text())
        for figure in manifest["figures"]:
            assert figure["plan"]["eligible"] and figure["artifacts"]
            for artifact in figure["artifacts"]:
                assert manifest["artifacts"][artifact] == file_digest(bundle / artifact)
            for key, _, _ in figure["plan"]["record_keys"]:
                panels.add((key["run_id"], figure["plan"]["family"]))
    assert new_routes <= {run for run, _ in panels}
    assert {("nearest", family) for family in ("scalar", "categorical", "profile")} <= panels

    summary = {
        "recovered_checkpoint": 1,
        "unchanged_evidence_files": len(sibling_files),
        "records": len(rows),
        "numerical_export_sha256": file_digest(output / "records.jsonl"),
        "retained_manifest_bytes_on_disk": sum(p.stat().st_size for p in replica_root.rglob("manifest.json")),
        "process_max_rss_kib_linux": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        "budget_bytes": 64 << 20,
        "validation_scope": "Synthetic study. RSS includes earlier tests in the same process.",
    }
    (root / "recovery-and-resources.json").write_text(json.dumps(summary, indent=2) + "\n")
