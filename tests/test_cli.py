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


def configure(study, tmp_path, **changes):
    """A copy of the study configuration with the saved_publication section changed."""
    config, _ = study
    cfg = yaml.safe_load(config.read_text())
    cfg["saved_publication"].update(changes)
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
    assert run("plan", config, "--json") == 0
    rows = json.loads(capsys.readouterr().out)
    requests = resolve_config(load_config(config))
    assert [(row["estimator_id"], row["run_id"], row["scientific_id"]) for row in rows] == [
        (r.key.estimator_id, r.key.run_id, r.key.scientific_id) for r in requests]
    assert {row["run_id"]: row["inference"] for row in rows}["span"].startswith("unavailable")
    # Missing-only replay: every replica keeps its published evidence.
    assert run("execute", config) == 0
    assert capsys.readouterr().out.count("produced 0") == 4
    records = [json.loads(line) for line in (statistics / "records.jsonl").read_text().splitlines()]
    assert {row["measurement"]["estimator_id"] for row in records} == {
        "area_per_lipid", "thickness", "lipid_order", "density_1d", "sasa", "sasa_burial", "rmsf"}


def section(study, tmp_path, name, spec):
    """A copy of the study configuration publishing one other section."""
    config, _ = study
    cfg = yaml.safe_load(config.read_text())
    cfg.pop("saved_publication")
    cfg[name] = spec
    path = config.parent / f"{tmp_path.name}-{name}.yaml"
    path.write_text(yaml.safe_dump(cfg, sort_keys=False))
    return path


def test_mixed_family_generation_publishes_through_every_compatible_section(study, tmp_path):
    config, statistics = study
    exact = (statistics / "records.jsonl").read_bytes()
    measured = {json.loads(line)["measurement"]["estimator_id"] for line in exact.splitlines()}
    drawn = {}
    for name in ("scalar_publication", "structural_publication"):
        output = tmp_path / name
        assert run("publish", section(study, tmp_path, name, {"formats": ["svg"]}), "--statistics", statistics,
                   "--output", output) == 0
        manifest = json.loads((output / "manifest.json").read_text())
        # The fixed section draws its compatible records; the exact export keeps all of them.
        assert (output / "records.jsonl").read_bytes() == exact
        drawn[name] = {key[0]["estimator_id"] for figure in manifest["figures"] for key in figure["plan"]["record_keys"]}
        skipped = {item["measurement"]["estimator_id"]: item["drawn_by"] for item in manifest["not_drawn"]}
        assert drawn[name].isdisjoint(skipped) and drawn[name] | skipped.keys() == measured
        assert all(sections and name not in sections for sections in skipped.values())
        assert all(figure["artifacts"] for figure in manifest["figures"])
    assert drawn == {"scalar_publication": {"area_per_lipid", "thickness"},
                     "structural_publication": {"sasa", "sasa_burial", "rmsf"}}
    saved = publish(study, tmp_path, "saved", figures=[
        {"measurement": {"estimator_id": "lipid_order", "run_id": "order"}, "composition": "category_estimates"},
        {"measurement": {"estimator_id": "density_1d", "run_id": "heads"}, "family": "profile"},
        {"measurement": {"estimator_id": "rmsf", "run_id": "backbone"}, "composition": "sequence_profile"},
        {"measurement": {"estimator_id": "sasa_burial", "run_id": "environment"}, "family": "profile"}])
    manifest = json.loads((saved / "manifest.json").read_text())
    assert (saved / "records.jsonl").read_bytes() == exact
    assert [figure["plan"]["composition"] for figure in manifest["figures"]] == [
        "category_estimates", "ordered_profile", "sequence_profile", "sequence_profile"]
    assert all(figure["artifacts"] for figure in manifest["figures"])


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


def test_dimensions_and_dpi_enter_page_admission(study, tmp_path, capsys):
    from mdscope.contracts.reporting import figure_style
    from mdscope.reporting.layout import admit_page, category_page, page_charge

    default, large = figure_style(), figure_style({"dpi": 600, "size_scale": 3})
    size = category_page(2, 4, default)
    assert category_page(2, 4, large) == (3 * size[0], 3 * size[1])
    assert page_charge(*category_page(2, 4, large), 10, large) > 100 * page_charge(*size, 10, default)
    admit_page(*size, 10, 64 << 20, default)
    with pytest.raises(ValueError, match="lower style.dpi or style.size_scale"):
        admit_page(*category_page(2, 4, large), 10, 64 << 20, large)
    config, statistics = study
    capsys.readouterr()
    assert run("publish", configure(study, tmp_path, style={"dpi": 600, "size_scale": 3}),
               "--statistics", statistics, "--output", tmp_path / "large") == 2
    assert "lower style.dpi or style.size_scale" in capsys.readouterr().err
    assert not (tmp_path / "large").exists()


def test_alternative_composition_consumes_the_same_saved_statistics(study, tmp_path):
    estimates = publish(study, tmp_path, "estimates")
    contrasts = publish(study, tmp_path, "contrasts", figures=[
        {"measurement": {"estimator_id": "lipid_order", "run_id": "order"}, "composition": "category_contrasts"},
        {"measurement": {"estimator_id": "density_1d", "run_id": "heads"}, "family": "profile"}])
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
    ({"analyses": {"membrane": {"headgroup_selection": "name P", "axes": "z"}}}, "did you mean 'axis'"),
    ({"analyses": {"geometry": {"runs": {"g": {"estimator": "endpoint_distance", "sites": ["a", "b"],
                                                "planar": True}}}}}, "endpoint_distance.*does not use 'planar'"),
    ({"analyses": {"geometry": {"runs": {"g": {"estimator": "end_distance", "sites": ["a", "b"]}}}}},
     "did you mean 'endpoint_distance'"),
    ({"analyses": {"membrane": {"runs": {"o": {"estimator": "lipid_order", "carbons": "name C1"}}}}},
     "needs leaflets .*dynamic, fixed"),
    ({"statistic": {}}, "did you mean 'statistics'"),
    ({"statistics": {"contrast": ["plain", "missing"]}}, "two different configured systems"),
    ({"populations": {"CHOL": "resname CHOL"}}, "populations does not use 'CHOL'"),
    ({"saved_publication": {"figures": [{"measurement": {"estimator_id": "lipid_order", "run_id": "order"},
                                         "colour": "red"}]}}, "did you mean 'color'|does not use 'colour'"),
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
    ({"measurement": {"estimator_id": "density_1d", "run_id": "heads"}, "composition": "category_contrasts"},
     "density_1d results draw as profile figures, not categorical; choose ordered_profile"),
    ({"measurement": {"estimator_id": "lipid_order", "run_id": "nope"}}, "not a configured run"),
    ({"measurement": {"estimator_id": "lipid_order", "run_id": "order", "scientific_id": "0" * 64},
      "family": "categorical"}, "scientific_id is stale"),
    ({"measurement": {"estimator_id": "lipid_order", "run_id": "order"}, "composition": "lollipop"},
     "composition must be one of category_estimates, category_contrasts"),
])
def test_unsupported_figure_requests_fail_before_publication(study, tmp_path, capsys, figure, message):
    import re

    config, statistics = study
    capsys.readouterr()
    assert run("publish", configure(study, tmp_path, figures=[figure]), "--statistics", statistics,
               "--output", tmp_path / "out") == 2
    assert re.search(message, capsys.readouterr().err)
    assert not (tmp_path / "out").exists()


def test_statistics_reports_unavailable_inference_explicitly(study, tmp_path, capsys):
    config, _ = study
    assert run("statistics", config, "--output", tmp_path / "again") == 0
    output = capsys.readouterr().out
    assert "skipped endpoint_distance/span: required baseline product" in output
    assert (tmp_path / "again" / "records.jsonl").read_bytes() == (study[1] / "records.jsonl").read_bytes()
    # The omission is part of the generation's receipt, never only a log line.
    receipt = json.loads((tmp_path / "again" / "manifest.json").read_text())
    assert [(item["measurement"]["estimator_id"], item["measurement"]["run_id"])
            for item in receipt["unavailable"]] == [("endpoint_distance", "span")]
    assert "no saved inference adapter exists" in receipt["unavailable"][0]["reason"]
    assert run("statistics", config, "--output", tmp_path / "again") == 2


def test_generated_reference_schema_and_catalog_advertise_only_supported_capabilities():
    from jsonschema import Draft202012Validator

    from mdscope.config.options import ANALYSES, json_schema
    from mdscope.contracts.measurements import estimator_definitions
    from mdscope.contracts.reporting import COMPOSITIONS, draws
    from mdscope.statistics.dispatch import inference_availability

    document = cli.reference()
    assert (Path(__file__).parents[1] / "docs" / "CONFIGURATION.md").read_text() == document, (
        "Regenerate docs/CONFIGURATION.md with `mdscope reference > docs/CONFIGURATION.md`")
    sections = document.split("\n### ")
    table, = (section for section in sections if section.startswith("Compositions"))
    assert {line.split("`")[1] for line in table.splitlines() if line.startswith("| `")} == set(COMPOSITIONS)
    table, = (section for section in document.split("\n## ") if section.startswith("Saved inference"))
    for line in table.splitlines()[4:]:
        estimator, _, availability = (cell.strip() for cell in line.strip("|").split("|"))
        adapter, _ = inference_availability(estimator.strip("`"))
        assert (adapter is not None) == availability.startswith("`"), line
    assert "dssp" in table and "mandatory #373 deliverable" in table
    catalog = cli.catalog()
    configurable = {name for entry in ANALYSES.values() for name in entry.estimators} | {
        "area_per_lipid", "sasa_burial"}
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
    assert list(validator.iter_errors({"project": {"name": "x"}, "analysis": {}}))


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


@pytest.mark.parametrize(("section_name", "estimator", "run_id"), [
    ("scalar_publication", "thickness", "thick"),
    ("structural_publication", "sasa", "isolated"),
])
def test_study_publication_excludes_old_scientific_identity(study, tmp_path, section_name, estimator, run_id):
    path = section(study, tmp_path, section_name, {"formats": ["svg"]})
    cfg = yaml.safe_load(path.read_text())
    if estimator == "thickness":
        cfg["analyses"]["membrane"]["runs"][run_id]["axis"] = "x"
        cfg[section_name]["compositions"] = {"thickness": [[estimator, run_id, "bilayer"]]}
    else:
        cfg["analyses"]["sasa"]["runs"][run_id]["n_points"] = 120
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
