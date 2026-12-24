"""``mdscope resolve`` (#406 S7): the explicit form of a study and where each resolved value came from."""
import json
import shutil
from pathlib import Path

import pytest
import yaml
from jsonschema import Draft202012Validator

from mdscope import cli
from mdscope.config import load_config, resolve_config
from mdscope.config.options import json_schema
from tests.test_dssp_version import mock_backend

EXAMPLES = sorted((Path(__file__).parents[1] / "examples").glob("*.yaml"))


def resolve(tmp_path, source, name="study", *, receipt=True):
    output, record = tmp_path / f"{name}.explicit.yaml", tmp_path / f"{name}.resolution.json"
    arguments = ["resolve", str(source), "--output", str(output)] + (["--receipt", str(record)] if receipt else [])
    assert cli.main(arguments) == 0
    return output, (json.loads(record.read_text()) if receipt else None)


def body(path):
    """The explicit YAML without its two-line header, which names the source file."""
    return path.read_text().split("\n", 2)[2]


@pytest.mark.parametrize("example", EXAMPLES, ids=lambda path: path.stem)
def test_every_example_resolves_to_an_explicit_schema_valid_equivalent(example, tmp_path, monkeypatch):
    mock_backend(monkeypatch)
    source = tmp_path / example.name
    shutil.copyfile(example, source)
    explicit, receipt = resolve(tmp_path, source)
    document = yaml.safe_load(explicit.read_text())
    Draft202012Validator(json_schema()).validate(document)
    # The same canonical requests, with nothing left to look up: no "@" references, family defaults or library.
    assert resolve_config(load_config(explicit, check_paths=False)) == resolve_config(
        load_config(source, check_paths=False))
    assert "selections" not in document
    assert "@" not in json.dumps(document.get("analyses", {})) + json.dumps(document.get("populations", {}))
    assert all("defaults" not in family for family in document.get("analyses", {}).values())
    assert {"seed", "window_ps", "contrasts"} <= document["statistics"].keys()
    assert document["statistics"].get("draws") == (yaml.safe_load(source.read_text()).get("statistics") or {}).get("draws")
    # Resolving the explicit form again changes nothing: one normalization path, idempotent.
    again, second = resolve(tmp_path, explicit, "again")
    assert body(again) == body(explicit)
    assert [item["scientific_id"] for item in second["measurements"] if "scientific_id" in item] == [
        item["scientific_id"] for item in receipt["measurements"] if "scientific_id" in item]


STUDY = """
output: results
systems:
  control:
    topology: control.pdb
    replicas:
      r1: {trajectory: r1.xtc, fit_references: {domain: r1-reference.pdb}}
      r2: {trajectory: r2.xtc}
selections:
  ca: chainID A and name CA
  core: "@ca"
populations:
  POPC: resname POPC and name P
fits:
  domain: {selection: "@core", reference: reference.pdb}
  whole: {selection: protein and name CA}
analyses:
  structure:
    defaults: {fit: domain, n_points: 200}
    rmsd:
      core: {selection: "@core"}
      whole: {selection: "@ca", fit: whole}
    rmsf:
      core: {selection: "@ca"}
    sasa:
      isolated: {target_selection: "@ca"}
    dssp:
      helix: {selection: protein}
  distributions:
    rdf:
      bulk: {target: "@ca", partner: resname POPC and name P, partner_name: lipid, reference: bulk,
             bins: {start: 0, stop: 10, width: 2}}
"""


def write(tmp_path, text=STUDY, name="study.yaml"):
    path = tmp_path / name
    path.write_text(text)
    return path


def test_receipt_records_where_each_value_came_from(tmp_path, monkeypatch):
    mock_backend(monkeypatch, "4.4.0")
    explicit, receipt = resolve(tmp_path, write(tmp_path))
    assert receipt["format"] == "mdscope-resolution" and receipt["version"] == 1
    assert receipt["selections"] == {"ca": "chainID A and name CA", "core": "chainID A and name CA"}
    measurements = {item["path"]: item for item in receipt["measurements"]}
    core = measurements["structure.rmsd.core"]
    assert core["options"] == {"selection": "chainID A and name CA", "fit": "domain"}
    assert core["sources"] == {"selection": "run", "fit": "family default"}
    assert measurements["structure.rmsd.whole"]["sources"]["fit"] == "run"
    sasa = measurements["structure.sasa.isolated"]
    assert sasa["sources"]["n_points"] == "family default" and sasa["options"]["n_points"] == 200
    assert {sasa["sources"][key] for key in sasa["options"]
            if key not in ("target_selection", "n_points")} == {"estimator default"}
    # A default the run cannot use stays omitted: a bulk RDF has no axis.
    assert "axis" not in measurements["distributions.rdf.bulk"]["options"]
    assert receipt["backends"]["dssp"] == {"structure.dssp.helix": {"backend_version": "4.4.0",
                                                                    "source": "detected mkdssp"}}
    # Each fit's reference per replica, by precedence: replica > fit > topology coordinates.
    assert receipt["fits"]["domain"]["replicas"] == {
        "control/r1": {"reference": "r1-reference.pdb", "source": "replica fit_references"},
        "control/r2": {"reference": "reference.pdb", "source": "fits reference"}}
    assert receipt["fits"]["whole"]["replicas"]["control/r2"] == {"reference": None,
                                                                  "source": "topology coordinates"}
    assert receipt["fits"]["domain"]["measurements"] == ["structure.rmsd.core", "structure.rmsf.core"]
    assert receipt["fits"]["domain"]["selection"] == "chainID A and name CA"
    # Topology and trajectory facts are not invented here.
    assert receipt["sampling"]["request"] == {"unit": "frame", "start": 0, "stop": None, "stride": 1}
    assert "inputs.json" in receipt["not_resolved_here"]["topology census and bound atom identities"]
    document = yaml.safe_load(explicit.read_text())
    assert document["fits"]["domain"] == {"selection": "chainID A and name CA", "reference": "reference.pdb"}
    assert document["analyses"]["structure"]["dssp"]["helix"]["backend_version"] == "4.4.0"
    assert document["systems"] == yaml.safe_load(STUDY)["systems"]   # relative paths as authored


def test_resolution_is_deterministic_and_alias_names_do_not_matter(tmp_path, monkeypatch):
    mock_backend(monkeypatch)
    first, receipt = resolve(tmp_path, write(tmp_path))
    renamed = STUDY.replace("core: \"@ca\"", "inner: \"@alpha\"").replace("ca: chainID", "alpha: chainID").replace(
        "\"@core\"", "\"@inner\"").replace("\"@ca\"", "\"@alpha\"")
    second, other = resolve(tmp_path, write(tmp_path, renamed, "renamed.yaml"), "renamed")
    assert body(first) == body(second)
    assert [item["scientific_id"] for item in receipt["measurements"]] == [
        item["scientific_id"] for item in other["measurements"]]
    repeat, again = resolve(tmp_path, tmp_path / "study.yaml", "repeat")
    assert repeat.read_text() == first.read_text()
    assert {**again, "resolved": None} == {**receipt, "resolved": None}
    assert again["resolved"]["sha256"] == receipt["resolved"]["sha256"]


def test_resolve_never_replaces_or_writes_elsewhere_and_writes_nothing_on_refusal(tmp_path, monkeypatch):
    mock_backend(monkeypatch)
    source = write(tmp_path)
    (tmp_path / "taken.resolution.json").write_text("{}")
    assert cli.main(["resolve", str(source), "--output", str(tmp_path / "taken.yaml"),
                     "--receipt", str(tmp_path / "taken.resolution.json")]) == 2
    assert not (tmp_path / "taken.yaml").exists()
    elsewhere = tmp_path / "elsewhere"
    elsewhere.mkdir()
    assert cli.main(["resolve", str(source), "--output", str(tmp_path / "beside.yaml"),
                     "--receipt", str(elsewhere / "receipt.json")]) == 2
    assert not (tmp_path / "beside.yaml").exists() and not list(elsewhere.iterdir())
    assert cli.main(["resolve", str(write(tmp_path, STUDY.replace("@ca\"}", "@missing\"}"), "bad.yaml")),
                     "--output", str(tmp_path / "bad.explicit.yaml")]) == 2
    assert not (tmp_path / "bad.explicit.yaml").exists()


def test_resolve_reads_no_topology_or_trajectory(tmp_path, monkeypatch):
    import MDAnalysis

    mock_backend(monkeypatch)

    def refuse(*args, **kwargs):
        raise AssertionError("resolution is syntax only: it must not open a topology or trajectory")

    monkeypatch.setattr(MDAnalysis, "Universe", refuse)
    resolve(tmp_path, write(tmp_path))   # none of the configured inputs exist


def test_explicit_form_reuses_evidence_and_statistics_of_its_source(tmp_path):
    from tests.study_fixture import write_study

    config = write_study(tmp_path)
    assert cli.main(["execute", str(config)]) == 0
    explicit, _ = resolve(tmp_path, config, receipt=False)
    receipts = sorted((tmp_path / "results/replicas").rglob("*.json"))
    before = {path: path.read_bytes() for path in receipts}
    # Executing the explicit form finds every measurement already complete and rewrites no evidence.
    assert cli.main(["execute", str(explicit)]) == 0
    assert {path: path.read_bytes() for path in receipts} == before
    assert cli.main(["statistics", str(explicit), "--output", str(tmp_path / "explicit-statistics")]) == 0
    assert cli.main(["statistics", str(config), "--output", str(tmp_path / "source-statistics")]) == 0
    assert ((tmp_path / "explicit-statistics/records.jsonl").read_bytes()
            == (tmp_path / "source-statistics/records.jsonl").read_bytes())
