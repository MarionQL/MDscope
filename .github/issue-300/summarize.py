"""Summarize #300 lifecycle audit directories into one JSON and Markdown table.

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
    row = dict(
        label=audit.name, status="complete", mode=first["mode"], frames=first["frames"],
        chunk=first["chunk"], repeats=len(results),
        seconds=median(r["seconds"] for r in results),
        peak_tree_rss_mib=median(run["peak_tree_rss_bytes"] for run in runs) / 2**20,
        peak_tree_rchar=median(run["sampled_tree_io_max"]["rchar"] for run in runs),
        peak_tree_wchar=median(run["sampled_tree_io_max"]["wchar"] for run in runs),
        products_digests=sorted({r["products_digest"] for r in results}),
    )
    for key in ("resume_seconds", "interrupted_seconds"):
        if key in first:
            row[key] = median(r[key] for r in results)
    for key in ("committed_after_crash", "uncommitted_evidence_on_disk", "evidence_parts", "evidence_files",
                "evidence_bytes", "evidence_digest", "reader_opens", "frames_decoded", "unique_frames_decoded",
                "noop_reader_opens", "noop_frames_decoded", "staging_left", "replay_restored_products"):
        values = {json.dumps(r[key]) for r in results if key in r}
        if values:
            row[key] = [json.loads(v) for v in sorted(values)]
    rows.append(row)
(root / "summary.json").write_text(json.dumps(rows, indent=1))
print("| Audit | Mode | Median s | Resume s | Peak RSS MiB | rchar | wchar | Digest | Reader opens / frames decoded | No-op opens / frames | Committed after crash |")
print("|---|---|---:|---:|---:|---:|---:|---|---|---|---|")
for row in rows:
    if row["status"] != "complete":
        print(f"| {row['label']} | FAILED |  |  |  |  |  |  |  |  |  |")
        continue
    print(f"| {row['label']} | {row['mode']} | {row['seconds']:.2f} | "
          f"{row.get('resume_seconds', float('nan')):.2f} | {row['peak_tree_rss_mib']:.0f} | "
          f"{row['peak_tree_rchar']:,.0f} | {row['peak_tree_wchar']:,.0f} | "
          f"{','.join(d[:16] for d in row['products_digests'])} | "
          f"{row.get('reader_opens', '')} / {row.get('frames_decoded', '')} | "
          f"{row.get('noop_reader_opens', '')} / {row.get('noop_frames_decoded', '')} | "
          f"{row.get('committed_after_crash', '')} |")
evidence_rows = [row for row in rows if row.get("evidence_digest")]
if evidence_rows:
    print()
    print("| Audit | Evidence parts | Files | Bytes | Evidence inventory digest | Uncommitted part on disk after crash |")
    print("|---|---:|---:|---:|---|---|")
    for row in evidence_rows:
        print(f"| {row['label']} | {row['evidence_parts']} | {row['evidence_files']} | {row['evidence_bytes']} | "
              f"{','.join(d[:16] for d in row['evidence_digest'])} | {row.get('uncommitted_evidence_on_disk', '')} |")
failed = [row["label"] for row in rows if row["status"] != "complete" or len(row["products_digests"]) != 1]
if failed:
    raise SystemExit(f"Failed or nondeterministic audits: {failed}")
