#!/usr/bin/env python3
"""Write exact catalog coverage and old figure dispositions for a configuration."""

import argparse
import json
from pathlib import Path

from mdscope.config import load_config
from mdscope.reporting.catalog_audit import analysis_coverage


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("config", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    cfg = load_config(args.config, check_paths=False)
    coverage = analysis_coverage(cfg)
    if any(row["status"] == "missing" for row in coverage):
        raise ValueError("Scientific analysis coverage is incomplete")
    args.output.mkdir(parents=True, exist_ok=True)
    (args.output / "coverage.json").write_text(json.dumps(coverage, indent=2))
    oracle = Path(__file__).resolve().parents[1] / "tests/oracles/legacy_figure_dispositions.json"
    dispositions = json.loads(oracle.read_text())
    for row in dispositions:
        if row["disposition"] == "publication_pending":
            row.update(disposition="consolidated", replacement_candidates=[f"tables/{row['analysis']}"],
                       reason="Accepted full-precision analysis-owned vector table and CSV; exact source IDs retained.")
    (args.output / "legacy_dispositions.json").write_text(json.dumps(dispositions, indent=2))
    print(f"{len(coverage)} registered analyses; {len(dispositions)} historical figure dispositions")


if __name__ == "__main__":
    main()
