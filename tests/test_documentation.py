"""Offline regressions for the generated manual and its checked-in gallery."""

import json
import shutil
from pathlib import Path

import pytest
import yaml

from mdscope.cli import catalog
from mdscope.config import resolve_config
from scripts import architecture_map, docs_figures, generate_docs


def test_references_repeat_and_preserve_example_data(monkeypatch):
    monkeypatch.setenv("COLUMNS", "32")
    first = generate_docs.references()
    monkeypatch.setenv("COLUMNS", "140")
    assert generate_docs.references() == first
    # One example, holding every estimator.
    assert [path for path in first if path.suffix == ".yaml"] == [generate_docs.EXAMPLE]
    assert sorted(generate_docs.EXAMPLE.parent.iterdir()) == [generate_docs.EXAMPLE]
    example = yaml.safe_load(first[generate_docs.EXAMPLE])
    assert yaml.safe_load(generate_docs.EXAMPLE.read_text()) == example
    assert {request.key.estimator_id for request in resolve_config(example)} == {
        item["estimator"] for item in catalog()["measurements"]}


@pytest.mark.parametrize("removed, missing", [
    ("        probe_radius_A: 1.4\n", "analyses.structure.sasa.probe_radius_A"),
    ("        half_width_A: 30\n", "analyses.distributions.rdf.half_width_A"),
    ("  seed: 0\n", "statistics.seed"),
    ("  # draws: 2000\n", "statistics.draws"),
    ("        neutral_difference: 0.1\n", "publication.neutral_difference"),
])
def test_the_example_must_show_every_option(removed, missing):
    source = generate_docs.EXAMPLE.read_text()
    assert generate_docs.missing_options(source, yaml.safe_load(source)) == []
    assert source.count(removed) == 1
    source = source.replace(removed, "")
    assert generate_docs.missing_options(source, yaml.safe_load(source)) == [missing]


@pytest.mark.parametrize("page", ["README.md", "docs/user/configuration.md"])
def test_the_minimal_study_of_the_manual_is_a_complete_study(page, tmp_path):
    from mdscope.config import load_config

    text = (generate_docs.ROOT / page).read_text()
    study = tmp_path / "study.yaml"
    study.write_text(text.split("```yaml\n", 1)[1].split("```", 1)[0])
    assert len(resolve_config(load_config(study, check_paths=False))) == 1


def test_reference_check_refuses_stale_and_orphaned_files(tmp_path, capsys):
    reference = tmp_path / "reference"
    generated = reference / "current.md"
    text = generate_docs.generated("Current", "Body")
    expected = {generated: text}
    assert generate_docs.sync_references(expected, reference, check=False)
    assert generate_docs.sync_references(expected, reference, check=True)
    generated.write_text("stale")
    orphan = reference / "deleted-family.md"
    orphan.write_text(generate_docs.generated("Deleted", "Old body"))
    assert not generate_docs.sync_references(expected, reference, check=True)
    assert generated.read_text() == "stale"
    assert orphan.is_file()
    errors = capsys.readouterr().err
    assert "stale files" in errors and "orphaned generated files" in errors


def test_gallery_checks_inventory_digests_and_decodability(tmp_path):
    root = generate_docs.ROOT
    assets = tmp_path / docs_figures.ASSETS
    shutil.copytree(root / docs_figures.ASSETS, assets)
    page = Path("docs/science/figures.md")
    (tmp_path / page).parent.mkdir(parents=True)
    shutil.copyfile(root / page, tmp_path / page)
    docs_figures.check_gallery(tmp_path)
    path = assets / "gallery.json"
    receipt = json.loads(path.read_bytes())

    image = assets / "scalar_forest.png"
    image.write_bytes(b"Invalid image")
    with pytest.raises(ValueError, match="Invalid gallery receipt"):
        docs_figures.check_gallery(tmp_path)

    from PIL import UnidentifiedImageError

    receipt["figures"]["scalar_forest"]["image_sha256"] = docs_figures.digest(image)
    path.write_text(json.dumps(receipt))
    with pytest.raises(UnidentifiedImageError):
        docs_figures.check_gallery(tmp_path)

    del receipt["figures"]["scalar_forest"]
    path.write_text(json.dumps(receipt))
    with pytest.raises(ValueError, match="cover the current compositions"):
        docs_figures.check_gallery(tmp_path)


def test_gallery_contains_informative_supported_examples():
    assets = generate_docs.ROOT / docs_figures.ASSETS
    gallery = json.loads((assets / "gallery.json").read_bytes())["figures"]

    def contrast(name):
        item = gallery[name]
        return [row for row in map(json.loads, (assets / item["export"]).read_bytes().splitlines())
                if row["measurement"]["estimator_id"] == item["estimator"]
                and row["measurement"]["run_id"] == item["run"] and row["record_kind"] == "contrast"]

    for name in ("scalar_forest", "structural_profile"):
        rows = contrast(name)
        assert rows and all(row["confidence_level"] == .95 and row["confidence_interval"][0] <
                            row["confidence_interval"][1] for row in rows)
    assert len({row["value"] for row in contrast("structural_profile")}) > 1
    pairs = contrast("pair_atlas")
    assert len({row["group"][0] for row in pairs}) == 3
    assert len({row["group"][1] for row in pairs}) == 4
    assert any(row["confidence_interval"] is not None for row in pairs)


def test_contributor_family_map_lists_every_family_and_existing_code():
    """docs/developer/extending.md maps each configured family to an expander and paths that exist."""
    import re

    from mdscope.config import runs
    from mdscope.config.options import ANALYSES

    path = Path(__file__).resolve().parents[1] / "docs" / "developer" / "extending.md"
    text = path.read_text()
    table = text.split("## Where each family lives", 1)[1].split("\n\n## ", 1)[0]
    rows = [line for line in table.splitlines() if re.match(r"\| `[a-z_]+` \|", line)]
    assert [re.match(r"\| `([a-z_]+)`", row)[1] for row in rows] == list(ANALYSES)
    for row in rows:
        expander = re.search(r"\| `(_[a-z_]+_requests)`", row)[1]
        assert callable(getattr(runs, expander)), expander
    for target in re.findall(r"\]\(([^)#]+)\)", text):
        assert (path.parent / target).resolve().exists(), target


def test_source_map_page_embeds_the_graph_without_markup_from_docstrings(tmp_path):
    package = tmp_path / "sample"
    package.mkdir()
    (package / "__init__.py").write_text("")
    (package / "work.py").write_text('def inner():\n    """Ends </script><b>early</b>."""\n\n\ndef outer():\n    inner()\n')
    graph = architecture_map.inspect_package(package)
    page = tmp_path / "architecture.html"
    architecture_map.write_page(page, graph, "abc123")
    data = page.read_text().split('id="data">')[1].split("</script>")[0]
    saved = json.loads(data)
    assert saved["calls"] == [["sample.work.outer", "sample.work.inner"]]
    assert saved["source_index"] == graph["source_index"] and saved["revision"] == "abc123"
