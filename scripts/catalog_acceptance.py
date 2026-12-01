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
    # A few established isolated review fixtures publish directly through the
    # same rendering functions. Their exact figure IDs are visible in the
    # canonical page stems even without a catalog.json wrapper.
    for folder in sorted(root.iterdir()):
        if not folder.is_dir() or (folder / "catalog.json").is_file():
            continue
        pages = [path for path in folder.glob("*.png") if path.is_file()]
        direct = sorted(identifier for identifier in COMPOSITIONS
                        if any(page.name.startswith(identifier + "__") for page in pages))
        if not direct:
            continue
        if not any(path.suffix == ".csv" for path in folder.iterdir()):
            raise ValueError(f"Direct catalog fixture has no numerical exports: {folder}")
        selected.update(direct)
        records.append({
            "fixture": str(folder), "figure_ids": direct,
            "logical_count": len(direct), "png_pages": len(pages),
            "svg_pages": len(list(folder.glob("*.svg"))),
            "bytes": sum(path.stat().st_size for path in folder.rglob("*") if path.is_file()),
            "saved_table_reads": None, "cache_hits": None,
        })
    records.sort(key=lambda record: record["fixture"])
    return {
        "implemented_ids": sorted(COMPOSITIONS), "executed_ids": sorted(selected),
        "missing_ids": sorted(set(COMPOSITIONS) - selected),
        "totals": {"unique_logical_ids": len(selected),
                   "rendered_fixture_instances": sum(row["logical_count"] for row in records),
                   "png_pages": sum(row["png_pages"] for row in records),
                   "svg_pages": sum(row["svg_pages"] for row in records),
                   "bytes": sum(row["bytes"] for row in records)},
        "fixtures": records,
    }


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
