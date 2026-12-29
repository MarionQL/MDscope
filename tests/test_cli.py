"""End-to-end authoring workflow through ``mdscope``: the #372 demonstrations.

One synthetic two-system study (``tests/study_fixture.py``) is validated,
planned, executed, replayed and inferred once; each test then publishes from
the same saved statistics.
"""
import json
import shutil
import subprocess
import sys
from pathlib import Path

import pytest
import yaml

from mdscope import cli
from mdscope.config import load_config, resolve_config
from mdscope.errors import ResourceRefusal
from tests.study_fixture import write_study


def run(*args):
    return cli.main([str(arg) for arg in args])


@pytest.fixture(scope="module")
def study(tmp_path_factory):
    root = tmp_path_factory.mktemp("study")
    config = write_study(root)
    assert run("validate", config, "--bind") == 0
    assert run("execute", config) == 0
    assert run("statistics", config) == 0
    return config, root / "results" / "statistics"


def overrides(figures):
    """publication.figures from a list of {measurement: path, …}: one override per path, or a list of several."""
    mapping = {}
    for figure in figures:
        figure = dict(figure)
        mapping.setdefault(figure.pop("measurement"), []).append(figure)
    return {path: items[0] if len(items) == 1 else items for path, items in mapping.items()}


def configure(study, tmp_path, **changes):
    """A copy of the study configuration with the publication section changed."""
    config, _ = study
    cfg = yaml.safe_load(config.read_text())
    if isinstance(changes.get("figures"), list):
        changes["figures"] = overrides(changes["figures"])
    cfg["publication"].update(changes)
    path = config.parent / f"{tmp_path.name}.yaml"
    path.write_text(yaml.safe_dump(cfg, sort_keys=False))
    return path


def publish(study, tmp_path, name="figures", **changes):
    config, statistics = study
    destination = tmp_path / name
    assert run("publish", configure(study, tmp_path, **changes), "--statistics", statistics,
               "--output", destination) == 0
    return destination


def test_plan_reads_back_exact_named_runs_and_execution_replays_nothing(study, capsys):
    config, statistics = study
    capsys.readouterr()
    assert run("plan", config, "--bind", "--json") == 0
    captured = capsys.readouterr()
    assert "populations" in captured.err
    rows = json.loads(captured.out)
    requests = resolve_config(load_config(config))
    assert [(row["estimator_id"], row["run_id"], row["scientific_id"]) for row in rows] == [
        (r.key.estimator_id, r.key.run_id, r.key.scientific_id) for r in requests]
    assert {row["run_id"]: row["inference"] for row in rows}["span"] == "framewise"
    # Missing-only replay: every replica keeps its published evidence.
    assert run("execute", config) == 0
    assert capsys.readouterr().out.count("produced 0") == 4
    records = [json.loads(line) for line in (statistics / "records.jsonl").read_text().splitlines()]
    assert {row["measurement"]["estimator_id"] for row in records} == {
        "area_per_lipid", "thickness", "lipid_order", "density_1d", "sasa", "sasa_burial", "rmsf", "endpoint_distance"}


def section(study, tmp_path, name, spec):
    """A copy of the study configuration whose publication section is replaced by ``spec``."""
    config, _ = study
    cfg = yaml.safe_load(config.read_text())
    cfg["publication"] = spec
    path = config.parent / f"{tmp_path.name}-{name}.yaml"
    path.write_text(yaml.safe_dump(cfg, sort_keys=False))
    return path


BASELINE = {"structure.sasa.isolated": "structural_profile", "structure.sasa.environment": "structural_profile",
            "structure.sasa_burial.environment": "structural_profile", "structure.rmsf.backbone": "structural_profile",
            "membrane.area_per_lipid.default": "scalar_forest", "membrane.thickness.thick": "scalar_forest",
            "geometry.endpoint_distance.span": "scalar_forest", "membrane.lipid_order.order": "category_estimates",
            "distributions.density_1d.heads": "ordered_profile"}


def test_minimal_publication_draws_every_baseline_figure_and_records_each_decision(study, tmp_path):
    config, statistics = study
    exact = (statistics / "records.jsonl").read_bytes()
    output = tmp_path / "baseline"
    assert run("publish", section(study, tmp_path, "minimal", {"formats": ["svg"]}), "--statistics", statistics,
               "--output", output) == 0
    manifest = json.loads((output / "manifest.json").read_text())
    # Every measurement gets its baseline figure from its saved result shape; the exact export keeps every record.
    assert (output / "records.jsonl").read_bytes() == exact
    assert {item["path"]: (item["status"], item["composition"]) for item in manifest["decisions"]} == {
        path: ("generated", composition) for path, composition in BASELINE.items()}
    assert not manifest["not_drawn"]
    drawn = {key[0]["estimator_id"]: figure["plan"]["composition"] for figure in manifest["figures"]
             for key in figure["plan"]["record_keys"]}
    assert set(drawn.values()) == set(BASELINE.values())
    assert all(figure["artifacts"] for figure in manifest["figures"])
    # baseline: false draws only what figures names, and says why the rest is not drawn.
    explicit = tmp_path / "explicit"
    assert run("publish", section(study, tmp_path, "explicit", {
        "formats": ["svg"], "baseline": False, "figures": {"structure.rmsf.backbone": {}}}),
        "--statistics", statistics, "--output", explicit) == 0
    manifest = json.loads((explicit / "manifest.json").read_text())
    assert {figure["plan"]["composition"] for figure in manifest["figures"]} == {"structural_profile"}
    assert {item["path"] for item in manifest["not_drawn"]} == set(BASELINE) - {"structure.rmsf.backbone"}
    assert all("baseline is false" in item["reason"] for item in manifest["not_drawn"])
    assert (explicit / "records.jsonl").read_bytes() == exact


def test_overrides_choose_compositions_disable_figures_and_draw_several_per_measurement(study, tmp_path):
    config, statistics = study
    exact = (statistics / "records.jsonl").read_bytes()
    saved = publish(study, tmp_path, "saved", baseline=False, figures=[
        {"measurement": "membrane.lipid_order.order", "composition": "category_estimates"},
        {"measurement": "distributions.density_1d.heads", "family": "profile"},
        {"measurement": "structure.rmsf.backbone", "composition": "structural_profile"},
        {"measurement": "structure.rmsf.backbone", "composition": "sequence_profile"},
        {"measurement": "structure.sasa_burial.environment", "family": "profile"}])
    manifest = json.loads((saved / "manifest.json").read_text())
    assert (saved / "records.jsonl").read_bytes() == exact
    assert sorted(figure["plan"]["composition"] for figure in manifest["figures"]) == [
        "category_estimates", "ordered_profile", "sequence_profile", "sequence_profile", "structural_profile"]
    assert all(figure["artifacts"] for figure in manifest["figures"])
    # Disabling one baseline figure leaves every other baseline figure and the export unchanged.
    disabled = publish(study, tmp_path, "disabled", figures={"geometry.endpoint_distance.span": {"enabled": False}})
    manifest = json.loads((disabled / "manifest.json").read_text())
    decisions = {item["path"]: item for item in manifest["decisions"]}
    assert decisions["geometry.endpoint_distance.span"]["status"] == "skipped"
    assert all(item["status"] == "generated" for path, item in decisions.items()
               if path != "geometry.endpoint_distance.span")
    assert all(key[0]["estimator_id"] != "endpoint_distance"
               for figure in manifest["figures"] for key in figure["plan"]["record_keys"])
    assert (disabled / "records.jsonl").read_bytes() == exact


def test_presentation_preserves_scientific_identity_and_exact_exports(study, tmp_path):
    config, _ = study
    requests = resolve_config(load_config(config))
    styled = configure(study, tmp_path, style={"dpi": 200, "font_size": 12}, formats=["png", "svg"],
                       study_label="Renamed")
    cfg = load_config(styled)
    cfg["systems"]["plain"]["label"] = "Relabelled"
    assert resolve_config(cfg) == requests
    first, second = publish(study, tmp_path, "default"), publish(study, tmp_path, "styled",
                                                                 style={"dpi": 200, "font_size": 12})
    assert (first / "records.jsonl").read_bytes() == (second / "records.jsonl").read_bytes()
    manifests = [json.loads((path / "manifest.json").read_text()) for path in (first, second)]
    assert [m["statistics_records_sha256"] for m in manifests] == [manifests[0]["statistics_records_sha256"]] * 2
    assert [figure["plan"]["record_keys"] for figure in manifests[0]["figures"]] == [
        figure["plan"]["record_keys"] for figure in manifests[1]["figures"]]
    assert manifests[1]["style"]["dpi"] == 200 and manifests[0]["style"]["dpi"] == 160


def test_style_change_propagates_across_figure_families(study, tmp_path, monkeypatch):
    from mdscope.reporting import spatial

    seen = []
    save = spatial.save_figure

    def capture(figure, identifier, destination, formats, style):
        texts = [text.get_fontsize() for text in figure.findobj(lambda a: hasattr(a, "get_fontsize"))
                 if getattr(text, "get_text", lambda: "")()]
        widths = [line.get_linewidth() for line in figure.findobj(lambda a: hasattr(a, "get_xydata"))]
        seen[-1][identifier] = (min(texts), max(texts), max(widths, default=0))
        return save(figure, identifier, destination, formats, style)

    monkeypatch.setattr(spatial, "save_figure", capture)
    seen.append({})
    publish(study, tmp_path, "default")
    seen.append({})
    publish(study, tmp_path, "styled", style={"font_size": 14, "small_font_size": 12, "line_scale": 2})
    default, styled = seen
    assert default.keys() == styled.keys() and len(default) == 2
    for identifier, (small, large, width) in default.items():
        # Categorical and profile pages both take the common sizes and line widths.
        assert styled[identifier][0] == 12 > small and styled[identifier][1] > large
        assert styled[identifier][2] == pytest.approx(2 * width)


def test_dimensions_and_dpi_enter_page_admission(study, tmp_path, capsys, monkeypatch):
    from mdscope.core.resources import Allowance
    from mdscope.contracts.reporting import figure_style
    from mdscope.reporting.layout import admit_page, category_page, page_charge

    default, large = figure_style(), figure_style({"dpi": 600, "size_scale": 3})
    size = category_page(2, 4, default)
    assert category_page(2, 4, large) == (3 * size[0], 3 * size[1])
    assert page_charge(*category_page(2, 4, large), 10, large) > 100 * page_charge(*size, 10, default)
    admit_page(*size, 10, 64 << 20, default)
    with pytest.raises(ResourceRefusal, match="lower style.dpi or style.size_scale"):
        admit_page(*category_page(2, 4, large), 10, 64 << 20, large)
    config, statistics = study
    capsys.readouterr()
    # Within a 128 MiB allowance every oversized figure is skipped with its remedy; the exact export is
    # still published.
    monkeypatch.setattr(Allowance, "detect", classmethod(lambda cls, *args, **kwargs: cls(128 << 20)))
    assert run("publish", configure(study, tmp_path, style={"dpi": 600, "size_scale": 3}),
               "--statistics", statistics, "--output", tmp_path / "large") == 0
    lines = [line for line in capsys.readouterr().out.splitlines() if line.startswith(("generated", "skipped "))]
    assert lines and all(line.startswith("skipped") and "lower style.dpi or style.size_scale" in line
                         for line in lines)
    assert (tmp_path / "large/records.jsonl").read_bytes() == (Path(statistics) / "records.jsonl").read_bytes()


def test_alternative_composition_consumes_the_same_saved_statistics(study, tmp_path):
    estimates = publish(study, tmp_path, "estimates", baseline=False)
    contrasts = publish(study, tmp_path, "contrasts", baseline=False, figures=[
        {"measurement": "membrane.lipid_order.order", "composition": "category_contrasts"},
        {"measurement": "distributions.density_1d.heads", "family": "profile"}])
    manifests = [json.loads((path / "manifest.json").read_text()) for path in (estimates, contrasts)]
    assert manifests[0]["statistics_records_sha256"] == manifests[1]["statistics_records_sha256"]
    assert (estimates / "records.jsonl").read_bytes() == (contrasts / "records.jsonl").read_bytes()
    compositions = [{figure["plan"]["composition"] for figure in manifest["figures"]} for manifest in manifests]
    assert compositions == [{"category_estimates", "ordered_profile"}, {"category_contrasts", "ordered_profile"}]
    figures = [{path.name for path in root.glob("*.svg")} for root in (estimates, contrasts)]
    assert len(figures[0] & figures[1]) == 1  # the unchanged profile keeps its identity


def test_presentation_regeneration_reads_no_trajectory_and_infers_nothing(study, tmp_path, monkeypatch):
    import MDAnalysis

    from mdscope.statistics import dispatch

    def refuse(*args, **kwargs):
        raise AssertionError("presentation-only publication must not read trajectories or infer")

    monkeypatch.setattr(MDAnalysis, "Universe", refuse)
    monkeypatch.setattr(dispatch, "infer_configured", refuse)
    monkeypatch.setattr(dispatch, "infer_measurement", refuse)
    for name in ("membrane", "distributions", "pairwise", "composition", "derived", "surface", "rmsf"):
        module = __import__(f"mdscope.statistics.{name}", fromlist=["_"])
        for attribute in dir(module):
            if attribute.startswith("infer_"):
                monkeypatch.setattr(module, attribute, refuse)
    publish(study, tmp_path, "restyled", style={"line_scale": 1.5}, formats=["png"])
    assert list((tmp_path / "restyled").glob("*.png"))


@pytest.mark.parametrize("change,message", [
    ({"analyses": {"membrane": {"defaults": {"axes": "z"}}}}, "did you mean 'axis'"),
    ({"analyses": {"geometry": {"endpoint_distance": {"g": {"sites": ["a", "b"],
                                                "planar": True}}}}}, "endpoint_distance.*does not use 'planar'"),
    ({"analyses": {"geometry": {"end_distance": {"g": {"sites": ["a", "b"]}}}}},
     "did you mean 'endpoint_distance'"),
    ({"analyses": {"membrane": {"lipid_order": {"o": {"carbons": "name C1"}}}}},
     "needs leaflets .*dynamic, fixed"),
    ({"statistic": {}}, "did you mean 'statistics'"),
    ({"statistics": {"contrasts": {"effect": ["plain", "missing"]}}},
     r"statistics.contrasts.effect must name two different configured systems"),
    ({"statistics": {"contrasts": {"effect": ["plain", "plain"]}}}, "two different configured systems"),
    ({"statistics": {"contrasts": {"bad name": ["plain", "enriched"]}}}, "only letters, digits"),
    ({"statistics": {"contrast": ["plain", "enriched"]}},
     r"statistics.contrast was replaced: name every direct contrast under statistics.contrasts"),
    ({"populations": {"CHOL": "resname CHOL"}}, "systems.plain.composition does not use 'DPPC', 'POPC'; it accepts CHOL"),
    ({"publication": {"figures": {"membrane.lipid_order.order": {"colour": "red"}}}},
     "did you mean 'color'|does not use 'colour'"),
    ({"saved_publication": {"formats": ["svg"]}}, r"saved_publication was removed \(#406\): use one publication"),
])
def test_unsupported_configuration_fails_with_actionable_diagnostics(study, tmp_path, capsys, change, message):
    config, _ = study
    cfg = yaml.safe_load(config.read_text())
    for section, value in change.items():
        cfg[section] = value if section != "statistics" else {**cfg["statistics"], **value}
    path = tmp_path / "bad.yaml"
    path.write_text(yaml.safe_dump(cfg))
    capsys.readouterr()
    assert run("plan", path) == 2
    error = capsys.readouterr().err
    assert pytest.importorskip("re").search(message, error), error


@pytest.mark.parametrize("figure,message", [
    ({"measurement": "distributions.density_1d.heads", "composition": "category_contrasts"},
     "composition category_contrasts cannot draw density_1d; choose ordered_profile"),
    ({"measurement": "membrane.lipid_order.nope"}, "not a configured, enabled measurement"),
    ({"measurement": "membrane.lipid_order.order", "scientific_id": "0" * 64,
      "family": "categorical"}, "scientific_id is stale"),
    ({"measurement": "membrane.lipid_order.order", "composition": "lollipop"},
     r"composition must be one of .*category_estimates.*; got 'lollipop'"),
])
def test_unsupported_figure_requests_fail_before_publication(study, tmp_path, capsys, figure, message):
    import re

    config, statistics = study
    capsys.readouterr()
    assert run("publish", configure(study, tmp_path, figures=[figure]), "--statistics", statistics,
               "--output", tmp_path / "out") == 2
    assert re.search(message, capsys.readouterr().err)
    assert not (tmp_path / "out").exists()


def test_statistics_reuses_saved_inference_deterministically(study, tmp_path, capsys, monkeypatch):
    config, _ = study
    from mdscope.pipeline import runner

    reads = []
    real = runner.read_receipt
    monkeypatch.setattr(runner, "read_receipt", lambda root, **kw: reads.append(root) or real(root, **kw))
    assert run("statistics", config, "--output", tmp_path / "again", "--log-level", "DEBUG") == 0
    # Each replica's input receipt is decoded once, however many measurements are inferred.
    assert len(reads) == len(set(reads)) == 4
    output = capsys.readouterr()
    assert "inferring endpoint_distance/span" in output.err
    assert "statistics: measurements" in output.err
    assert output.out.strip() == str(tmp_path / "again")
    assert (tmp_path / "again" / "records.jsonl").read_bytes() == (study[1] / "records.jsonl").read_bytes()
    receipt = json.loads((tmp_path / "again" / "manifest.json").read_text())
    assert not receipt.get("unavailable")
    assert run("statistics", config, "--output", tmp_path / "again") == 2


def test_execute_log_level_hides_progress_but_keeps_replay_summary(study, capsys):
    config, _ = study
    assert run("execute", config, "--log-level", "WARNING") == 0
    captured = capsys.readouterr()
    assert "produced 0" in captured.out
    assert "execute: checking topologies" not in captured.err


def test_statistics_names_the_running_measurement_and_stops_reporting_when_a_write_fails(
        study, tmp_path, monkeypatch):
    from contextlib import contextmanager

    from mdscope import cli
    from mdscope.statistics import manifest

    events = []

    @contextmanager
    def phase(logger, label):
        events.append(label)
        try:
            yield
        finally:
            events.append("ended")

    monkeypatch.setattr(cli, "phase", phase)
    assert run("statistics", study[0], "--output", tmp_path / "named") == 0
    assert events[0].startswith("statistics: ") and "(1 of " in events[0]
    assert events[1::2] == ["ended"] * (len(events) // 2)

    def refuse(record):
        raise OSError("injected write failure")

    events.clear()
    monkeypatch.setattr(manifest, "_record_line", refuse)
    assert run("statistics", study[0], "--output", tmp_path / "failed") == 2
    assert len(events) == 2 and events[1] == "ended"


def test_statistics_summarizes_adaptive_caps_in_its_receipt(study, tmp_path, monkeypatch, capsys):
    from dataclasses import replace

    from mdscope.contracts.statistics import BootstrapPrecision
    from mdscope.statistics import dispatch

    infer = dispatch.infer_configured

    def capped(*args, **kwargs):
        for record in infer(*args, **kwargs):
            if record.bootstrap_draws:
                precision = BootstrapPrecision("test", "cap_reached", record.bootstrap_draws, record.bootstrap_draws)
                record = replace(record, bootstrap_precision=precision)
            yield record

    monkeypatch.setattr(dispatch, "infer_configured", capped)
    destination = tmp_path / "capped"
    assert run("statistics", study[0], "--output", destination, "--log-level", "WARNING") == 0
    warnings = json.loads((destination / "manifest.json").read_text())["warnings"]
    assert all(item["code"] == "bootstrap_draw_cap" and item["context"]["stage"] == "statistics"
               for item in warnings)
    assert len({item["context"]["measurement"] for item in warnings}) == len(warnings)
    assert capsys.readouterr().err.count("WARNING bootstrap_draw_cap") == len(warnings)


def test_published_artifacts_reach_stable_storage_before_their_manifest(study, tmp_path, monkeypatch):
    from mdscope.reporting import production

    events = []
    sync, write = production.sync_file, production.atomic_json
    monkeypatch.setattr(production, "sync_file", lambda path: events.append(("sync", path.name)) or sync(path))
    monkeypatch.setattr(production, "atomic_json",
                        lambda path, value: events.append(("manifest", path.name)) or write(path, value))
    output = tmp_path / "durable"
    assert run("publish", section(study, tmp_path, "minimal", {"formats": ["svg"]}), "--statistics", study[1],
               "--output", output) == 0
    artifacts = json.loads((output / "manifest.json").read_text())["artifacts"]
    manifest = events.index(("manifest", "manifest.json"))
    assert artifacts and {name for kind, name in events[:manifest] if kind == "sync"} == set(artifacts)


def test_cached_receipts_are_charged_and_refused_once_removed(study):
    from mdscope.pipeline import runner

    cfg, base, requests = cli._load(study[0], "statistics")
    receipts = {}
    _, first = runner.saved_sources(cfg, base, requests, (), budget_bytes=64 << 20, receipts=receipts)
    retained = sum(entry[2] for entry in receipts.values())
    assert len(receipts) == 4 and retained > 0
    # A later call is charged for every projection the command still holds.
    _, second = runner.saved_sources(cfg, base, requests, (), budget_bytes=64 << 20, receipts=receipts)
    assert second == first == (64 << 20) - retained
    with pytest.raises(ValueError, match="retained input receipts need"):
        runner.saved_sources(cfg, base, requests, (), budget_bytes=retained - 1, receipts=receipts)
    # A receipt removed after it was cached is refused, not served from the cache.
    root = next(iter(receipts))
    (root / runner.RECEIPT).rename(root / "moved-aside.json")
    try:
        with pytest.raises(ValueError, match="has no input receipt"):
            runner.saved_sources(cfg, base, requests, (), budget_bytes=64 << 20, receipts=receipts)
    finally:
        (root / "moved-aside.json").rename(root / runner.RECEIPT)
    # The restored receipt (a new change time) is read again rather than served from the cache.
    reads = []
    real = runner.read_receipt
    runner.read_receipt = lambda path, **kw: reads.append(path) or real(path, **kw)
    try:
        runner.saved_sources(cfg, base, requests, (), budget_bytes=64 << 20, receipts=receipts)
    finally:
        runner.read_receipt = real
    assert reads == [root]


def test_generated_reference_schema_and_catalog_advertise_only_supported_capabilities():
    from jsonschema import Draft202012Validator

    from mdscope.config.options import ANALYSES, json_schema
    from mdscope.contracts.measurements import estimator_definitions
    from mdscope.contracts.reporting import COMPOSITIONS, draws
    from mdscope.statistics.dispatch import inference_availability

    document = cli.reference()
    references = Path(__file__).parents[1] / "docs/reference"
    config, _, publication = document.partition("\n## Publication\n")
    assert (references / "configuration.md").read_text().split("\n\n", 2)[2] == (
        config.split("\n\n", 2)[2].rstrip() + "\n")
    assert (references / "figures.md").read_text().split("\n\n", 2)[2] == publication.lstrip()
    sections = document.split("\n### ")
    table, = (section for section in sections if section.startswith("Compositions"))
    assert {line.split("`")[1] for line in table.splitlines() if line.startswith("| `")} == set(COMPOSITIONS)
    table, = (section for section in document.split("\n## ") if section.startswith("Saved inference"))
    for line in table.splitlines()[4:]:
        estimator, _, availability = (cell.strip() for cell in line.strip("|").split("|"))
        adapter, _ = inference_availability(estimator.strip("`"))
        assert (adapter is not None) == availability.startswith("`"), line
    assert "| `dssp` | `structure` | `framewise` |" in table
    catalog = cli.catalog()
    configurable = {name for entry in ANALYSES.values() for name in entry.estimators}
    assert {item["estimator"] for item in catalog["measurements"]} == {d.id for d in estimator_definitions()}
    assert configurable == {d.id for d in estimator_definitions()}
    for item in catalog["measurements"]:
        assert (item["inference"] is None) == (inference_availability(item["estimator"])[0] is None)
        # Only compositions that can draw this estimator's saved records are advertised.
        if item["inference"] is None:
            assert item["compositions"] == [] and item["unavailable"]
        assert all(draws(name, item["estimator"]) for name in item["compositions"])
        assert ("structural_profile" in item["compositions"]) == (item["estimator"] in {"rmsf", "sasa", "sasa_burial"})
    validator = Draft202012Validator(json_schema())
    examples = sorted((Path(__file__).parents[1] / "examples").glob("*.yaml"))
    assert examples
    for path in examples:
        document = yaml.safe_load(path.read_text())
        assert not list(validator.iter_errors(document)), path
        resolve_config(document)
    assert list(validator.iter_errors({"project": {"name": "x"}}))


def test_console_script_and_pure_preparation_imports():
    script = shutil.which("mdscope", path=str(Path(sys.executable).parent))
    assert script, "install the package so the mdscope console script exists"
    out = subprocess.run([script, "catalog", "--json"], check=True, capture_output=True, text=True).stdout
    assert {item["id"] for item in json.loads(out)["compositions"]} >= {"category_contrasts", "pair_atlas"}
    code = ("import sys, mdscope.reporting.prepare, mdscope.reporting.pairwise, mdscope.reporting.layout, "
            "mdscope.reporting.interpretation, mdscope.config, mdscope.config.options, mdscope.cli; "
            "assert 'matplotlib' not in sys.modules, sorted(m for m in sys.modules if 'matplotlib' in m)")
    subprocess.run([sys.executable, "-c", code], check=True, env={"PYTHONPATH": str(Path(cli.__file__).parents[1]),
                                                                  "PATH": ""})


def test_text_catalog_lists_every_estimator_with_its_families(capsys):
    assert cli.main(["catalog"]) == 0
    out = capsys.readouterr().out
    for item in cli.catalog()["measurements"]:
        line = next(line for line in out.splitlines() if f" {item['estimator']} " in f" {line} ")
        assert line.split()[0].rstrip(",") == item["configured_in"][0]
    assert "compositions:" in out


def test_filesystem_refusals_are_reported_without_a_traceback(tmp_path, capsys, monkeypatch):
    config = write_study(tmp_path / "study")

    def refused(*args, **kwargs):
        raise PermissionError(13, "Permission denied", str(tmp_path / "study" / "results"))

    monkeypatch.setattr("mdscope.pipeline.runner.execute", refused)
    assert cli.main(["execute", str(config)]) == 2
    assert "mdscope execute: [Errno 13] Permission denied" in capsys.readouterr().err


def test_topology_free_planning_loads_no_trajectory_library(tmp_path):
    config = write_study(tmp_path / "study")
    code = ("import sys; from mdscope import cli; "
            f"assert cli.main(['plan', {str(config)!r}]) == 0; "
            "assert 'MDAnalysis' not in sys.modules, sorted(m for m in sys.modules if m.startswith('MDAnalysis'))[:5]")
    subprocess.run([sys.executable, "-c", code], check=True, capture_output=True,
                   env={"PYTHONPATH": f"{Path(cli.__file__).parents[1]}:{Path(__file__).parents[1]}", "PATH": ""})


@pytest.mark.parametrize(("estimator", "run_id"), [("thickness", "thick"), ("sasa", "isolated")])
def test_study_publication_excludes_old_scientific_identity(study, tmp_path, estimator, run_id):
    path = section(study, tmp_path, estimator, {"formats": ["svg"]})
    cfg = yaml.safe_load(path.read_text())
    if estimator == "thickness":
        cfg["analyses"]["membrane"]["thickness"][run_id]["axis"] = "x"
        cfg["publication"]["compositions"] = {"thickness": [[estimator, run_id, "bilayer"]]}
    else:
        cfg["analyses"]["structure"]["sasa"][run_id]["n_points"] = 120
    path.write_text(yaml.safe_dump(cfg, sort_keys=False))
    _, statistics = study
    output = tmp_path / "exact"
    assert run("publish", path, "--statistics", statistics, "--output", output) == 0
    manifest = json.loads((output / "manifest.json").read_text())
    skipped = next(item for item in manifest["not_drawn"]
                   if (item["measurement"]["estimator_id"], item["measurement"]["run_id"]) == (estimator, run_id))
    assert "does not match an exact configured measurement" in skipped["reason"]
    assert manifest["figures"]
    assert all(key[0] != skipped["measurement"]
               for figure in manifest["figures"] for key in figure["plan"]["record_keys"])
    assert (output / "records.jsonl").read_bytes() == (statistics / "records.jsonl").read_bytes()
