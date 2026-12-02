#!/usr/bin/env python3
"""Replay accepted deterministic saved fixtures through the production CLI.

Capture fixtures with MDSCOPE_CAPTURE_PRODUCTION_FIXTURES during catalog tests.
This tool seals synthetic fixture receipts, then invokes the unmodified CLI
without inference, trajectories, or a production validation bypass.
"""
import argparse
import json
from pathlib import Path
import subprocess
import sys

import yaml

from mdscope.config.defaults import DEFAULTS, merge
from mdscope.contracts.reporting import COMPOSITION_BINDINGS
from mdscope.core.persistence import atomic_json
from mdscope.statistics.dependencies import output_receipt
from mdscope.statistics.evidence import file_digest


def prepare_fixture(folder):
    request = json.loads((folder / "request.json").read_text())
    root = folder / "project"
    statistics = root / "project_summary/statistics"
    cfg = merge(DEFAULTS, request["config"])
    cfg["systems"] = {system: {"topology": str(root / system / "SYNTHETIC-NO-TOPOLOGY.pdb"),
                               "replicates": [{"label": "r1", "trajectory": "SYNTHETIC-NO-TRAJECTORY.xtc"}]}
                      for system in request["systems"]}
    cfg["plots"] = {"enabled": True, "include": [request["figure_id"]], "tables": [],
                    "reports": ["scientific", "quality_control"]}
    # These are deterministic fixture products, with no trajectory inputs.
    manifest = statistics / "manifest.json"
    facts = json.loads(manifest.read_text()) if manifest.is_file() else {}
    facts.update(status="complete", synthetic=True)
    facts.setdefault("methods", {})
    atomic_json(manifest, facts)
    for family in (statistics / "figure_inputs").glob("*"):
        if family.is_dir():
            atomic_json(family / "dependencies.json", {
                "dependencies": {"schema_version": 2, "inputs": [], "synthetic": True},
                "outputs": output_receipt(family)})
    evidence = statistics / "evidence"
    atomic_json(evidence / "manifest.json", {
        "schema_version": 1, "status": "complete", "synthetic": True,
        "statistics_manifest_sha256": file_digest(statistics / "manifest.json"),
        "sources": [], "products": {path.relative_to(evidence).as_posix(): file_digest(path)
                                      for path in evidence.rglob("*.parquet")}})
    config = folder / "synthetic.yaml"
    config.write_text(yaml.safe_dump(cfg, sort_keys=False))
    (folder / "README.txt").write_text("SYNTHETIC FIXTURES — NOT MD RESULTS. Production entry-point validation only.\n")
    return config, root


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("fixtures", type=Path)
    args = parser.parse_args()
    executed = []
    failures = {}
    for identifier in COMPOSITION_BINDINGS:
        folder = args.fixtures / identifier
        if not (folder / "request.json").is_file():
            failures[identifier] = "No captured accepted fixture"
            continue
        config, root = prepare_fixture(folder)
        process = subprocess.run([sys.executable, "-m", "mdscope.cli", "plotting", str(config),
                                  "--results-dir", str(root)], text=True, capture_output=True)
        (folder / "execution.log").write_text(process.stdout + process.stderr)
        if process.returncode:
            failures[identifier] = process.stderr
        else:
            executed.append(identifier)
            print(identifier, "PASS", flush=True)
    atomic_json(args.fixtures / "production_acceptance.json", {"executed_ids": executed, "failures": failures})
    if failures:
        raise SystemExit(json.dumps(failures, indent=2))


if __name__ == "__main__":
    main()
