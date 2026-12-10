"""Build the manual gallery from the same saved publication fixtures as tests."""

import hashlib
from importlib.util import find_spec
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

from mdscope.cli import catalog


BEGIN = "<!-- BEGIN GENERATED figure gallery -->"
END = "<!-- END GENERATED figure gallery -->"
FIXTURES = (
    "tests/reporting/test_actual_saved_publication.py::test_actual_distribution_and_displacement_publication",
    "tests/reporting/test_actual_saved_publication.py::test_ordered_connectivity_from_saved_local_long_and_cross_chain_contacts",
    "tests/statistics/test_saved_states.py::test_dssp_saved_codes_profiles_and_supported_sequence_differences",
    "tests/reporting/test_structural_publication.py::test_structural_publication_workflow",
)


def read_figures(bundle):
    receipt = json.loads((bundle / "manifest.json").read_text(encoding="utf-8"))
    for figure in receipt["figures"]:
        for name in figure["artifacts"]:
            if name.endswith(".png"):
                path = bundle / name
                digest = hashlib.sha256(path.read_bytes()).hexdigest()
                if digest != receipt["artifacts"][name]:
                    raise ValueError(f"Incorrect receipt for {name}")
                keys = figure["plan"]["record_keys"]
                yield figure["plan"]["composition"], keys[0][0]["estimator_id"], path


def gallery_text():
    description = {item["id"]: item["summary"] for item in catalog()["compositions"]}
    description["pair_connectivity"] = "Optional ordered view of contact differences in the atlas fixture."
    description["dssp_sequence"] = "Per-residue occupancy and direct contrast from synthetic saved DSSP states."
    lines = [BEGIN, ""]
    for name, summary in description.items():
        link = f"../assets/figures/{name}.png"
        lines.extend((f"### {name.replace('_', ' ').capitalize()}", "", summary, "",
                      f"[![{name.replace('_', ' ')}]({link})]({link})", ""))
    return "\n".join((*lines, END)), set(description)


def check_gallery(root):
    expected, names = gallery_text()
    page = (root / "docs/science/figures.md").read_text(encoding="utf-8")
    assets = root / "docs/assets/figures"
    if expected not in page or {path.stem for path in assets.glob("*.png")} != names | {"montage"}:
        raise ValueError("Gallery does not cover the current compositions. Run generate_docs.py --figures.")


def fixture_bundles(work, run):
    import yaml

    study = work / "study"
    run("-c", "from tests.study_fixture import write_study; import sys; write_study(sys.argv[1])", study)
    config = study / "study.yaml"
    cli = Path(sys.executable).with_name("mdscope")

    def command(*args):
        run(cli, *args)

    command("validate", config, "--bind")
    command("plan", config)
    command("execute", config)
    command("statistics", config)
    stats = study / "results/statistics"
    original = yaml.safe_load(config.read_text(encoding="utf-8"))
    for label, section, spec in (
        ("saved", "saved_publication", original["saved_publication"]),
        ("contrast", "saved_publication", {"figures": [
            {"measurement": {"estimator_id": "lipid_order", "run_id": "order"}, "composition": "category_contrasts"}]}),
        ("scalar", "scalar_publication", {}),
    ):
        configured = dict(original)
        configured.pop("saved_publication")
        configured[section] = {**spec, "formats": ["png"]}
        config.write_text(yaml.safe_dump(configured, sort_keys=False), encoding="utf-8")
        bundle = study / label
        command("publish", config, "--statistics", stats, "--output", bundle)
        if (bundle / "records.jsonl").read_bytes() != (stats / "records.jsonl").read_bytes():
            raise ValueError(f"Publication changed the numerical export for {label}")
        yield bundle
    fixture_root = work / "pytest"
    run("-m", "pytest", "-q", f"--basetemp={fixture_root}", *FIXTURES)
    for path in ("publication-review-physical/publication", "publication-review-connectivity/publication",
                 "publication-review-373-dssp/figures"):
        yield fixture_root / path
    structural, = (path for path in fixture_root.glob("test_structural_publication*/publication")
                   if not path.parent.is_symlink())
    yield structural
    yield structural.with_name("publication-saved")


def montage(assets):
    from PIL import Image, ImageDraw, ImageFont

    choices = {
        "scalar_forest": "System estimates and contrasts",
        "ordered_profile": "Lateral displacement profile",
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

        chosen = {}
        for bundle in fixture_bundles(work, run):
            for composition, estimator, path in read_figures(bundle):
                if composition == "scalar_forest" and estimator != "thickness":
                    continue
                if composition == "pair_atlas" and "connections" in path.stem:
                    chosen.setdefault("pair_connectivity", path)
                    continue
                if composition == "sequence_profile" and estimator == "dssp":
                    chosen.setdefault("dssp_sequence", path)
                    continue
                if composition in ("structural_profile", "sequence_profile") and estimator != "rmsf":
                    continue
                if composition == "ordered_profile" and estimator != "multi_origin_msd":
                    continue
                if composition == "spatial_map":
                    chosen[composition] = path  # Use the last slice, which contains the moved water site.
                else:
                    chosen.setdefault(composition, path)
        gallery, expected = gallery_text()
        if set(chosen) != expected:
            raise ValueError(f"Unexpected gallery composition inventory: {sorted(chosen)}")
        assets = root / "docs/assets/figures"
        assets.mkdir(parents=True, exist_ok=True)
        for name, path in chosen.items():
            shutil.copyfile(path, assets / f"{name}.png")
        montage(assets)
        page = root / "docs/science/figures.md"
        original = page.read_text(encoding="utf-8")
        page.write_text(original[:original.index(BEGIN)] + gallery +
                        original[original.index(END) + len(END):], encoding="utf-8")
