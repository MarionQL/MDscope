"""Validate YAML/CLI contracts and optionally export the verified plans."""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import subprocess
import sys
import tempfile

import yaml

from mdscope.config import load_config, resolve_config
from mdscope.core.provenance import config_hash
from mdscope.planning import build_plan

REPO = Path(__file__).resolve().parents[1]
CASES = {
    "minimal": {"systems": {"one": {
        "topology": "example.pdb", "replicates": ["rep1.xtc"]}}},
    "membrane_order": {
        "systems": {"one": {"topology": "example.pdb", "replicates": ["rep1.xtc"]}},
        "analyses": {"membrane_order": {"enabled": True, "tail_preset": "charmm36",
                                      "lipid_selection": "resname POPC",
                                      "leaflet_anchor_selection": "name P"}}},
    "density": {
        "systems": {"one": {"topology": "example.pdb", "replicates": ["rep1.xtc"]}},
        "analyses": {"density_1d": {"enabled": True, "selections": {"protein": "protein"}}}},
}


def validate(path):
    cfg = load_config(path, check_paths=False)
    resolved = resolve_config(cfg, base=path.parent)
    if cfg != resolved or config_hash(cfg) != config_hash(resolved):
        raise AssertionError(f"{path.name}: resolved configuration/hash is not stable")
    expected = build_plan(cfg, path, validation_mode="schema_only")
    process = subprocess.run(
        [sys.executable, "-m", "mdscope.cli", "plan", str(path), "--format", "json"],
        capture_output=True, text=True, check=True, cwd=REPO,
    )
    if json.loads(process.stdout) != expected:
        raise AssertionError(f"{path.name}: CLI and planning API differ")
    print(f"{path.name}: current schema, resolved hash and CLI/API plan PASS")
    return expected


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path,
                        help="Export validated maintained-YAML plans and option schema")
    args = parser.parse_args()
    maintained = sorted(REPO.glob("synd4_*.yaml"))
    if not maintained:
        raise RuntimeError("No maintained synd4_*.yaml files found")
    with tempfile.TemporaryDirectory(prefix="mdscope-config-contracts-") as scratch:
        for name, raw in CASES.items():
            path = Path(scratch) / f"{name}.yaml"
            path.write_text(yaml.safe_dump(raw))
            validate(path)
    plans = {path.name: validate(path) for path in maintained}
    if args.output is not None:
        from mdscope.config.defaults import DEFAULTS
        from mdscope.config_schema import option_schema
        from mdscope.config.editor import editor_schema

        args.output.mkdir(parents=True, exist_ok=True)
        (args.output / "mdscope.schema.json").write_text(
            json.dumps(editor_schema(), indent=2, sort_keys=True) + "\n", encoding="utf-8")
        for name, plan in plans.items():
            (args.output / Path(name).with_suffix(".plan.json")).write_text(
                json.dumps(plan, indent=2, sort_keys=True) + "\n", encoding="utf-8")
        for name, data in (("option-schema.yaml", option_schema(DEFAULTS)),
                           ("defaults.yaml", DEFAULTS)):
            (args.output / name).write_text(
                yaml.safe_dump(data, sort_keys=True), encoding="utf-8")
    print(f"Validated {len(CASES)} fixtures and {len(maintained)} maintained YAMLs")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
