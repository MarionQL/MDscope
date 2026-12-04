"""Summarize #359 evidence audit directories into one JSON and Markdown table.

Usage: summarize.py BENCH_ROOT  (each child is one benchmark_workflow.py --audit directory)
"""
import json
from pathlib import Path
from statistics import median
import sys

root = Path(sys.argv[1])
rows = []
for audit in sorted(path for path in root.iterdir() if (path / "audit.json").is_file()):
    runs = json.loads((audit / "audit.json").read_text())["runs"]
    results = [json.loads(path.read_text()) for path in sorted(audit.glob("command-w1-r*/result.json"))]
    if not results or len(results) != len(runs) or any(run["status"] != "complete" for run in runs):
        rows.append(dict(label=audit.name, status="failed"))
        continue
    first = results[0]
    rows.append(dict(
        label=audit.name, status="complete", codec=first["codec"], mode=first.get("mode", "shipped"),
        frames=first["frames"], repeats=len(results), samples_per_repeat=first.get("repeats", 1),
        publication_ms=1e3 * median(x for r in results for x in r["publication_seconds"]),
        admission_ms=(1e3 * median(x for r in results for x in r["admission_seconds"])
                      if first["admission_seconds"] else None),
        read_ms=1e3 * median(r["reader_seconds"] for r in results),
        persisted_bytes=first["persisted_bytes"], selected_part_bytes=first["selected_part_bytes"],
        peak_tree_rss_mib=median(run["peak_tree_rss_bytes"] for run in runs) / 2**20,
        command_wall_s=[round(run["wall_seconds"], 3) for run in runs],
        scientific_ids=sorted({r["scientific_id"] for r in results if r["scientific_id"]}),
        peak_tree_rchar=median(run["sampled_tree_io_max"]["rchar"] for run in runs),
        peak_tree_wchar=median(run["sampled_tree_io_max"]["wchar"] for run in runs),
        publication_io=first.get("publication_io_median"), admission_io=first.get("admission_io_median"),
        read_io=first.get("read_io"), admission_memory=first.get("admission_memory"),
    ))
(root / "summary.json").write_text(json.dumps(rows, indent=2))
lines = ["| Audit | Frames | Publication ms | Admission ms | Read ms | Bytes | Peak RSS MiB | Scientific ID |",
         "|---|---:|---:|---:|---:|---:|---:|---|"]
for row in rows:
    if row["status"] != "complete":
        lines.append(f"| {row['label']} | failed | | | | | | |")
        continue
    adm = "" if row["admission_ms"] is None else f"{row['admission_ms']:.1f}"
    ids = ", ".join(i[:16] for i in row["scientific_ids"])
    lines.append(f"| {row['label']} | {row['frames']} | {row['publication_ms']:.1f} | {adm} | {row['read_ms']:.1f} "
                 f"| {row['persisted_bytes']:,} | {row['peak_tree_rss_mib']:.1f} | {ids} |")
lines += ["", "| Audit | Publication read / written bytes | Admission read bytes | Projected-read bytes "
          "| Traced admission peak | Single / combined role stripe decoded bytes |",
          "|---|---:|---:|---:|---:|---:|"]
for row in rows:
    if row["status"] != "complete" or row.get("publication_io") is None:
        continue
    memory = row["admission_memory"] or {}
    pub, adm, read = row["publication_io"], row["admission_io"] or {}, row["read_io"]
    lines.append(
        f"| {row['label']} | {pub['rchar']:,} / {pub['wchar']:,} | {adm.get('rchar', 0):,} | {read['rchar']:,} "
        f"| {memory.get('traced_peak_bytes', 0):,} | {memory.get('largest_single_role_stripe_decoded_bytes', 0):,}"
        f" / {memory.get('largest_combined_role_stripe_decoded_bytes', 0):,} |")
(root / "summary.md").write_text("\n".join(lines) + "\n")
print("\n".join(lines))
