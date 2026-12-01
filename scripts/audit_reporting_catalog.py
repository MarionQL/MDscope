#!/usr/bin/env python3
"""Write exact catalog coverage and old figure dispositions for a configuration."""

import argparse
import json
from pathlib import Path

from mdscope.config import load_config
from mdscope.planning import authoring_catalog
from mdscope.reporting.catalog_audit import analysis_coverage, legacy_dispositions


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("config", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--runtime-ids", type=Path, help="JSON list of exact saved-data legacy IDs")
    args = parser.parse_args()
    cfg = load_config(args.config, check_paths=False)
    ids = {item["id"] for group in authoring_catalog(cfg, include_inactive=True)["figures"].values() for item in group}
    if args.runtime_ids:
        ids.update(json.loads(args.runtime_ids.read_text()))
    coverage = analysis_coverage(cfg)
    if any(row["status"] == "missing" for row in coverage):
        raise ValueError("Scientific analysis coverage is incomplete")
    args.output.mkdir(parents=True, exist_ok=True)
    (args.output / "coverage.json").write_text(json.dumps(coverage, indent=2))
    (args.output / "legacy_dispositions.json").write_text(json.dumps(legacy_dispositions(cfg, ids), indent=2))
    from collections import Counter

    dispositions = legacy_dispositions(cfg, ids)
    print(f"{len(coverage)} analysis keys; {len(ids)} exact legacy figure dispositions; "
          f"{dict(sorted(Counter(row['disposition'] for row in dispositions).items()))}")


if __name__ == "__main__":
    main()
