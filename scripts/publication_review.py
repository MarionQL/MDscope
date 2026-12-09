#!/usr/bin/env python3
"""Index deterministic synthetic publication fixtures and build contact sheets."""

import argparse
import json
from pathlib import Path

from PIL import Image, ImageDraw


def build_review(root, generations):
    destination = root / "publication-review-index"
    destination.mkdir()
    thumbnails = []
    blocks = [
        "# Synthetic scientific publication review",
        "",
        "The scientific examples use accepted inference paths with synthetic evidence. The stress fixtures"
        " exercise missingness, ordering and pagination with deliberately artificial groups.",
        "The original figure files and exact numerical exports are linked under each generation's caption legend.",
        "",
        "For each figure, use the caption to check its question and quantity, population and conditions,"
        " quantitative units and reference values, visual encodings, uncertainty and unavailable support.",
        "The full-size files are authoritative for visual review.",
        "",
    ]
    for name in generations:
        bundle = root / name
        receipt = json.loads((bundle / "manifest.json").read_text(encoding="utf-8"))
        path = f"../{name}"
        blocks.extend((f"## {name.split('/')[0]}", "",
                       f"[Numerical records]({path}/records.jsonl) · [Publication receipt]({path}/manifest.json)",
                       "", "| Figure and scientific question | Caption | Original files |",
                       "| --- | --- | --- |"))
        for entry in receipt["figures"]:
            title = entry["title"].split(" · ", 1)[-1]
            caption = entry["caption"]
            figure_files = ", ".join(f"[{Path(file).suffix[1:].upper()} {i + 1}]({path}/{file})"
                                     for i, file in enumerate(entry["artifacts"]))
            question = f"How does {title[0].lower()}{title[1:]} vary over the displayed groups or conditions?"
            if not figure_files:
                question = f"{title} — availability check"
                figure_files = "Unavailable"
            blocks.append(f"| {question} | [Legend]({path}/{caption['path']}#{caption['anchor']}) | {figure_files} |")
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
    arguments = parser.parse_args()
    build_review(arguments.root, arguments.generations)
