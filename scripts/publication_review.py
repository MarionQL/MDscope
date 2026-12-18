#!/usr/bin/env python3
"""Index deterministic synthetic publication fixtures and build contact sheets."""

import argparse
import json
from pathlib import Path

from PIL import Image, ImageDraw


def build_review(root, generations, *, index="publication-review-index"):
    destination = root / index
    destination.mkdir()
    thumbnails = []
    blocks = [
        "# Synthetic scientific publication review",
        "",
        "The scientific examples use accepted inference paths with synthetic evidence. The stress fixtures"
        " exercise missingness, ordering and pagination with deliberately artificial groups.",
        "Use the original figures for embedded legends and the publication receipts for exact measurement keys,"
        " settings, source digests and saved support diagnostics.",
        "The full-size files are authoritative for visual review.",
        "",
    ]
    for name in generations:
        bundle = root / name
        receipt = json.loads((bundle / "manifest.json").read_text(encoding="utf-8"))
        path = f"../{name}"
        blocks.extend((f"## {name.split('/')[0]}", "",
                       "| Figure | Exact measurement and figure ID | Data and provenance | Original files |",
                       "| --- | --- | --- | --- |"))
        for entry in receipt["figures"]:
            plan = entry["plan"]
            measurements = ([plan["measurement"]] if "measurement" in plan
                            else [key[0] for key in plan["record_keys"]])
            names = list(dict.fromkeys(f"{m['estimator_id']}/{m['run_id']}" for m in measurements))
            title = entry.get("title", ", ".join(names)).split(" · ", 1)[-1]
            identifier = " · ".join(f"`{name}`" for name in (*names, plan["id"]))
            figure_files = ", ".join(f"[{Path(file).suffix[1:].upper()} {i + 1}]({path}/{file})"
                                     for i, file in enumerate(entry["artifacts"]))
            if not figure_files:
                figure_files = plan.get("eligibility_reason") or entry["unavailable_reason"]
            sources = f"[Numbers]({path}/records.jsonl) · [Receipt]({path}/manifest.json)"
            blocks.append(f"| {title} | {identifier} | {sources} | {figure_files} |")
            for file in entry["artifacts"]:
                if file.endswith(".png"):
                    thumbnails.append((title, bundle / file))
        blocks.append("")
    blocks.extend(("## Contact sheets", ""))
    for start in range(0, len(thumbnails), 12):
        sheet = Image.new("RGB", (1200, 1040), "white")
        draw = ImageDraw.Draw(sheet)
        for i, (title, path) in enumerate(thumbnails[start:start + 12]):
            x, y = 400 * (i % 3), 260 * (i // 3)
            with Image.open(path) as figure:
                sample = figure.convert("RGB")
                sample.thumbnail((384, 222))
            sheet.paste(sample, (x + (400 - sample.width) // 2, y + 8))
            draw.text((x + 10, y + 237), f"{start + i + 1}. {title[:55]}", fill="#28323a")
        filename = f"sheet-{start // 12 + 1:02}.png"
        sheet.save(destination / filename)
        blocks.append(f"- [Contact sheet {start // 12 + 1}]({filename})")
    (destination / "REVIEW.md").write_text("\n".join(blocks) + "\n", encoding="utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("generations", nargs="+")
    parser.add_argument("--index", default="publication-review-index")
    arguments = parser.parse_args()
    build_review(arguments.root, arguments.generations, index=arguments.index)
