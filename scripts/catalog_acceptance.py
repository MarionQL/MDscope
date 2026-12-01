#!/usr/bin/env python3
"""Measure and inventory the executed synthetic catalog fixtures."""

import argparse
import json
from pathlib import Path

from mdscope.reporting.catalog import COMPOSITIONS


def summarize(root):
    """Exclude archived/symlink pytest copies and require all selected IDs to have pages."""
    manifests = {path.resolve() for path in root.rglob("catalog.json") if ".archives" not in path.parts}
    records, selected = [], set()
    for manifest in sorted(manifests):
        config = json.loads(manifest.read_text())
        folder = manifest.parent
        for identifier in config["figure_ids"]:
            composition = folder / identifier.split(".", 1)[0] / identifier
            files = list(composition.glob("*"))
            if not any(p.suffix == ".png" for p in files):
                raise ValueError(f"Selected composition has no rendered page: {identifier}")
        selected.update(config["figure_ids"])
        records.append({
            "fixture": str(folder), "figure_ids": config["figure_ids"],
            "logical_count": len(config["figure_ids"]), "png_pages": len(list(folder.rglob("*.png"))),
            "svg_pages": len(list(folder.rglob("*.svg"))), "bytes": sum(p.stat().st_size for p in folder.rglob("*") if p.is_file()),
            "saved_table_reads": config.get("saved_table_reads"), "cache_hits": config.get("saved_table_cache_hits"),
        })
    return {"implemented_ids": sorted(COMPOSITIONS), "executed_ids": sorted(selected),
            "missing_ids": sorted(set(COMPOSITIONS) - selected), "fixtures": records}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("fixtures", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    record = summarize(args.fixtures)
    args.output.write_text(json.dumps(record, indent=2))
    if record["missing_ids"]:
        raise SystemExit(f"Unexecuted compositions: {record['missing_ids']}")
    print(f"Executed {len(record['executed_ids'])} exact IDs across {len(record['fixtures'])} fixtures")


if __name__ == "__main__":
    main()
