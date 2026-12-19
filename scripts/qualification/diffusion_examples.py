"""Regenerate the diffusion example figures in docs/assets/diffusion from the synthetic NPT study.

Runs the 400 ns, 2 x 2, three-replica study of ``tests/membrane_motion_fixture.py`` through
``mdscope execute``, ``statistics`` and ``publish``, qualifies it with ``diffusion.py`` and copies
the figures the Syndecan-4 README shows, with a receipt of their digests. About 4 minutes.

    python scripts/qualification/diffusion_examples.py          # rewrite figures and receipt
    python scripts/qualification/diffusion_examples.py --check  # receipt matches the files
"""

import argparse
from hashlib import file_digest
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parents[2]
ASSETS = Path("docs/assets/diffusion")
RECEIPT = "receipt.json"
FIXTURE = {"frames": 4000, "dt_ps": 100., "start_ns": 20, "stride_ns": 1, "seed": 0}
FACTORIAL = ("sdc4_gl", "membrane_gl", "sdc4_nogl", "membrane_nogl")
BASELINE = ("multi_origin_msd", "leaflet_membrane")
QUALIFICATION = ("msd_leaflet_membrane", "msd_species_membrane", "frames_leaflet", "alpha_leaflet_membrane",
                 "fit_window_leaflet_membrane", "diffusion_leaflet_membrane", "diffusion_species_membrane",
                 "effects_leaflet_membrane")


def digest(path):
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def baseline_figure(publication):
    """The publication page of the baseline MSD run (one page: two leaflets)."""
    manifest = json.loads((publication / "manifest.json").read_bytes())
    for figure in manifest["figures"]:
        runs = {(key[0]["estimator_id"], key[0]["run_id"]) for key in figure["plan"]["record_keys"]}
        if runs == {BASELINE}:
            (page,) = figure["artifacts"]
            return publication / page
    raise ValueError(f"No publication figure for {'.'.join(BASELINE)}")


def build(root):
    sys.path.insert(0, str(root))
    from scripts.qualification import diffusion
    from tests.membrane_motion_fixture import write_study

    env = dict(os.environ, PYTHONPATH=os.pathsep.join(filter(None, (str(root), os.environ.get("PYTHONPATH")))))
    with TemporaryDirectory() as work:
        work = Path(work)
        config = write_study(work, **FIXTURE)
        for command in (["execute"], ["statistics"],
                        ["publish", "--statistics", "results/statistics", "--output", "publication"]):
            subprocess.run([sys.executable, "-m", "mdscope.cli", command[0], str(config), *command[1:]],
                           check=True, cwd=work, env=env)
        diffusion.analyse(work / "results" / "statistics", config, work / "qualification", FACTORIAL)
        sources = {"baseline_msd_leaflet_membrane": baseline_figure(work / "publication")}
        sources |= {name: work / "qualification" / f"{name}.png" for name in QUALIFICATION}
        assets = root / ASSETS
        for old in assets.glob("*.png"):
            old.unlink()
        for name, source in sources.items():
            shutil.copyfile(source, assets / f"{name}.png")
    receipt = {"generator": "scripts/qualification/diffusion_examples.py", "fixture": FIXTURE,
               "factorial": FACTORIAL, "figures": {name: digest(assets / f"{name}.png") for name in sources}}
    (assets / RECEIPT).write_text(json.dumps(receipt, indent=1) + "\n")


def check(root):
    from PIL import Image

    assets = root / ASSETS
    receipt = json.loads((assets / RECEIPT).read_bytes())
    if {path.stem for path in assets.glob("*.png")} != set(receipt["figures"]):
        raise ValueError("Diffusion example images differ from their receipt")
    for name, expected in receipt["figures"].items():
        path = assets / f"{name}.png"
        if digest(path) != expected:
            raise ValueError(f"Stale diffusion example {name}: rerun {receipt['generator']}")
        with Image.open(path) as image:
            image.verify()


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--check", action="store_true", help="verify the figures against their receipt")
    args = parser.parse_args()
    (check if args.check else build)(ROOT)


if __name__ == "__main__":
    main()
