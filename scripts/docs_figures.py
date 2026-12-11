"""Build the manual gallery using real MDscope publication and synthetic fixtures."""

from hashlib import file_digest
from importlib.util import find_spec
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

import yaml

from mdscope.cli import catalog
from mdscope.contracts.measurements import estimator_definition


BEGIN = "<!-- BEGIN GENERATED figure gallery -->"
END = "<!-- END GENERATED figure gallery -->"
ASSETS = Path("docs/assets/figures")
BILAYER = "tests/study_fixture.py::write_study"
DSSP = "tests/statistics/test_saved_states.py::test_dssp_saved_codes_profiles_and_supported_sequence_differences"
CONNECTIVITY = ("tests/reporting/test_actual_saved_publication.py"
                "::test_ordered_connectivity_from_saved_local_long_and_cross_chain_contacts")
MSD = ("tests/reporting/test_actual_saved_publication.py"
       "::test_actual_distribution_and_displacement_publication")
EXTRAS = {"dssp_sequence": "sequence_profile", "pair_connectivity": "pair_atlas",
          "population_diagnostics": "ordered_profile"}

# Editorial choices for this fixture. Coverage is checked against the reporting contract.
EXAMPLES = {
    "scalar_forest": ("endpoint_distance", "span", "Compare the Cα separation in Å. The forest shows the bootstrap interval for Plain minus Enriched."),
    "structural_profile": ("rmsf", "backbone", "Compare fitted Cα fluctuations by residue on chain A."),
    "category_estimates": ("lipid_order", "order", "Compare signed C–H order by lipid type and leaflet."),
    "category_contrasts": ("lipid_order", "order", "The compact view shows only direct differences."),
    "ordered_profile": ("density_1d", "heads", "The peaks locate headgroups along the box normal."),
    "sequence_profile": ("rmsf", "backbone", "Each residue has its own pointwise interval. The displayed direct contrast intervals include zero."),
    "spatial_map": ("density_2d", "peptide_xy", "The occupied bins locate the peptide in the projected xy plane."),
    "pair_atlas": ("contact_occupancy", "peptide_pairs", "Peptide residues are compared with four nearby lower-leaflet anchors. Color in the contrast panel is a difference in percentage points."),
    "dssp_sequence": ("dssp", "joined", "Shading marks runs of adjacent pointwise intervals excluding zero. Hollow points lack an interval."),
    "pair_connectivity": ("contact_occupancy", "ordered_demo", "Arrowheads retain pair direction. Dashed links mark unavailable intervals."),
    "population_diagnostics": ("multi_origin_msd", "review_msd",
                               "Absent lipid populations appear as labeled panels. Hollow points show observed MSD "
                               "estimates without an interval."),
}


def gallery_path(estimator, run):
    """The measurement path family.estimator.run of a gallery example."""
    return f"{estimator_definition(estimator).family}.{estimator}.{run}"


def digest(path):
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def gallery_text(receipt):
    descriptions = {item["id"]: item for item in catalog()["compositions"]}
    lines = [BEGIN, ""]
    for name, example in receipt["figures"].items():
        composition = descriptions[example["composition"]]
        link = f"../assets/figures/{name}.png"
        measurement = gallery_path(example["estimator"], example["run"])
        settings = ({"figures": [{"measurement": measurement, "composition": example["composition"]}]}
                    if composition["section"] == "saved_publication" else {"formats": ["png"]})
        if name == "pair_connectivity":
            settings["figures"][0]["connectivity"] = yaml.safe_load(example["connectivity"])
        snippet = yaml.safe_dump({composition["section"]: settings}, sort_keys=False).rstrip()
        lines.extend((f"### {name.replace('_', ' ').capitalize()}", "", EXAMPLES[name][2], "",
                      f"[![{name.replace('_', ' ')}]({link})]({link})", "",
                      f"[Exact numerical export](../assets/figures/{example['export']}) · "
                      f"[Fixture configuration](../assets/figures/{example['configuration']})", "",
                      "```yaml", snippet, "```", ""))
    return "\n".join((*lines, END))


def check_gallery(root):
    from PIL import Image

    assets = root / ASSETS
    receipt = json.loads((assets / "gallery.json").read_bytes())
    expected = {item["id"]: item["id"] for item in catalog()["compositions"]} | EXTRAS
    if {name: item["composition"] for name, item in receipt["figures"].items()} != expected:
        raise ValueError("Gallery does not cover the current compositions")
    if {path.stem for path in assets.glob("*.png")} != set(expected) | {"montage"}:
        raise ValueError("Unexpected gallery image inventory")
    if gallery_text(receipt) not in (root / "docs/science/figures.md").read_text(encoding="utf-8"):
        raise ValueError("Stale gallery page")
    payloads = {"montage.png": receipt["montage_sha256"]}
    for name, item in receipt["figures"].items():
        if (item["estimator"], item["run"]) != EXAMPLES[name][:2]:
            raise ValueError(f"Unexpected gallery measurement for {name}")
        payloads[f"{name}.png"] = item["image_sha256"]
        for role in ("configuration", "export"):
            path, expected_hash = item[role], item[f"{role}_sha256"]
            if payloads.setdefault(path, expected_hash) != expected_hash:
                raise ValueError(f"Conflicting gallery receipts for {path}")
    for name, expected_hash in payloads.items():
        path = assets / name
        if digest(path) != expected_hash:
            raise ValueError(f"Invalid gallery receipt for {name}")
        if path.suffix == ".png":
            with Image.open(path) as image:
                image.verify()


def fixture_bundles(work, run):
    study = work / "study"
    run("-c", "from tests.study_fixture import write_study; import sys; "
        "write_study(sys.argv[1], peptide_targets=((27.,27.,48.),(30.,28.,48.),(30.,32.,51.)))", study)
    original = yaml.safe_load((study / "study.yaml").read_bytes())
    original["statistics"].update(block_frames=2, min_effective=4, min_blocks=3)
    structure = original["analyses"]["structure"]
    for estimator in ("sasa", "sasa_burial"):
        structure.pop(estimator)
    structure["defaults"] = {key: value for key, value in structure["defaults"].items()
                             if key not in ("n_points", "target_selection")}
    if not structure["defaults"]:
        structure.pop("defaults")
    distributions = original["analyses"]["distributions"]
    distributions["density_1d"]["heads"]["edges_A"] = [[-30, -24, -20, -16, 0, 16, 20, 24, 30]]
    distributions["density_2d"] = {"peptide_xy": {
        "population": "chainID A and name CA",
        "bins": {axis: {"start": -6, "stop": 6, "width": 2} for axis in ("x", "y")},
    }}
    original["analyses"]["contacts"] = {"contact_occupancy": {"peptide_pairs": {
        "left": "chainID A and name CA", "right": "chainID L and resid 15 16 21 22 and name P",
        "cutoff_A": 22.0, "axis_kinds": ["residue", "residue"],
    }}}
    original.pop("saved_publication")
    config = study / "study.yaml"
    config.write_text(yaml.safe_dump(original, sort_keys=False), encoding="utf-8")
    cli = Path(sys.executable).with_name("mdscope")
    run(cli, "validate", config, "--bind")
    run(cli, "plan", config)
    run(cli, "execute", config)
    run(cli, "statistics", config)
    stats = study / "results/statistics"
    for name, (estimator, measurement_run, _) in EXAMPLES.items():
        if name in EXTRAS:
            continue
        section = next(item["section"] for item in catalog()["compositions"] if item["id"] == name)
        settings = {"formats": ["png"]}
        if section == "saved_publication":
            settings["study_label"] = "Synthetic lattice bilayer"
            settings["figures"] = [{"measurement": gallery_path(estimator, measurement_run), "composition": name}]
        if name == "ordered_profile":
            settings.pop("study_label")
            settings["style"] = {"font_size": 8}
        if name == "spatial_map":
            settings["budget_bytes"] = 256 << 20
        config = study / f"{name}.yaml"
        config.write_text(yaml.safe_dump({**original, section: settings}, sort_keys=False), encoding="utf-8")
        bundle = study / name
        run(cli, "publish", config, "--statistics", stats, "--output", bundle)
        if digest(bundle / "records.jsonl") != digest(stats / "records.jsonl"):
            raise ValueError(f"Publication changed the numerical export for {name}")
        yield name, BILAYER, config, bundle, "bilayer"
    fixture_root = work / "pytest"
    run("-m", "pytest", "-q", f"--basetemp={fixture_root}", DSSP, CONNECTIVITY, MSD)
    for name, fixture, path, directory in (
        ("dssp_sequence", DSSP, "publication-review-373-dssp", "figures"),
        ("pair_connectivity", CONNECTIVITY, "publication-review-connectivity", "publication"),
        ("population_diagnostics", MSD, "publication-review-physical", "publication"),
    ):
        source = fixture_root / path
        yield name, fixture, source / "publication.yaml", source / directory, name


def save_entry(assets, name, fixture, configuration, bundle, export):
    estimator, run, _ = EXAMPLES[name]
    publication = json.loads((bundle / "manifest.json").read_bytes())
    composition = EXTRAS.get(name, name)
    for figure in publication["figures"]:
        plan = figure["plan"]
        keys = {(item[0]["estimator_id"], item[0]["run_id"]) for item in plan["record_keys"]}
        if plan["composition"] != composition or (estimator, run) not in keys:
            continue
        for artifact in figure["artifacts"]:
            if artifact.endswith(".png") and ("_connections" in artifact) == (name == "pair_connectivity"):
                image = bundle / artifact
                break
        else:
            continue
        break
    else:
        raise ValueError(f"No publication artifact for {name}")

    image_hash = digest(image)
    records = bundle / "records.jsonl"
    records_hash = digest(records)
    if image_hash != publication["artifacts"][artifact] or records_hash != publication["statistics_records_sha256"]:
        raise ValueError(f"Invalid source publication receipt for {name}")
    shutil.copyfile(image, assets / f"{name}.png")
    shutil.copyfile(records, assets / f"{export}.jsonl")
    shutil.copyfile(configuration, assets / f"{name}.yaml")
    entry = {"fixture": fixture, "estimator": estimator, "run": run, "composition": composition,
             "figure_id": plan["id"], "image_sha256": image_hash, "export": f"{export}.jsonl",
             "export_sha256": records_hash, "configuration": f"{name}.yaml",
             "configuration_sha256": digest(configuration)}
    if name == "pair_connectivity":
        entry["connectivity"] = yaml.safe_dump(
            yaml.safe_load(configuration.read_bytes())["saved_publication"]["figures"][0]["connectivity"])
    return entry


def montage(assets):
    from PIL import Image, ImageDraw, ImageFont

    choices = {
        "scalar_forest": "Endpoint distance and direct contrast",
        "ordered_profile": "Headgroup density",
        "pair_atlas": "Pairwise contact occupancy",
        "dssp_sequence": "Secondary structure occupancy",
    }
    sheet = Image.new("RGB", (1200, 760), "white")
    draw = ImageDraw.Draw(sheet)
    mpl = Path(find_spec("matplotlib").origin).parent
    font = ImageFont.truetype(str(mpl / "mpl-data/fonts/ttf/DejaVuSans.ttf"), size=20)
    for index, (name, caption) in enumerate(choices.items()):
        x, y = 600 * (index % 2), 380 * (index // 2)
        with Image.open(assets / f"{name}.png") as source:
            figure = source.convert("RGB")
            figure.thumbnail((580, 338), Image.Resampling.LANCZOS)
        sheet.paste(figure, (x + (600 - figure.width) // 2, y + 28))
        draw.text((x + 12, y + 4), caption, fill="#223844", font=font)
    sheet.save(assets / "montage.png")


def build_gallery(root):
    with TemporaryDirectory(prefix="mdscope-docs-") as temporary:
        work = Path(temporary)
        env = {**os.environ, "MPLBACKEND": "Agg", "MPLCONFIGDIR": str(work / "mpl"),
               "OPENBLAS_NUM_THREADS": "1", "OMP_NUM_THREADS": "1", "MKL_NUM_THREADS": "1",
               "PYTHONHASHSEED": "0", "SOURCE_DATE_EPOCH": "0"}

        def run(*args):
            command = args if isinstance(args[0], Path) else (sys.executable, *args)
            subprocess.run(command, cwd=root, env=env, check=True)

        assets = work / "gallery"
        assets.mkdir()
        figures = {name: save_entry(assets, name, *source)
                   for name, *source in fixture_bundles(work, run)}
        montage(assets)
        receipt = {"figures": figures, "montage_sha256": digest(assets / "montage.png")}
        (assets / "gallery.json").write_text(json.dumps(receipt, indent=2, ensure_ascii=False) + "\n",
                                             encoding="utf-8")
        shutil.copytree(assets, root / ASSETS, dirs_exist_ok=True)
        page = root / "docs/science/figures.md"
        original = page.read_text(encoding="utf-8")
        page.write_text(original[:original.index(BEGIN)] + gallery_text(receipt) +
                        original[original.index(END) + len(END):], encoding="utf-8")
        check_gallery(root)
