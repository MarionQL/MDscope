"""Append the owner-reviewed reconciliation to the existing Chunk B outputs."""

import ast
import csv
import json
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path

source, baseline, previous, inputs, packet = map(Path, sys.argv[1:])
package = source / "src/mdscope"
checks = []


def check(assertion, expected, observed):
    passed = expected == observed
    checks.append(dict(assertion=assertion, expected=str(expected), observed=str(observed),
                       result="PASS" if passed else "FAIL"))


def read(path):
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write(path, items):
    with path.open("w", newline="") as handle:
        output = csv.DictWriter(handle, fieldnames=list(items[0]), delimiter="\t")
        output.writeheader()
        output.writerows(items)


def parts(text):
    return text.split("; ") if text else []


def ids(text):
    return text.split(",") if text else []


git = lambda *args: subprocess.check_output(["git", "-C", str(source), *args], text=True).strip()
check("Pinned clean source checkout", "3ae46b28322f420200ebf3546be07ba1a8fb24b1", git("rev-parse", "HEAD"))
check("Pinned approved specification blob", "7f152b0ebe26df376cec395ad93645317bbcf852",
      git("rev-parse", "HEAD:docs/MEASUREMENTS.md"))
check("Source working-tree status", "", git("status", "--porcelain=v1"))
document = (source / "docs/MEASUREMENTS.md").read_text()
section = document.split("## 3. Measurement inventory", 1)[1].split("## 4. Special estimator contracts", 1)[0]
approved = [line.split("|")[2].strip() for line in section.splitlines()
            if line.startswith("|") and "Approved" in line]
forward = read(previous / "forward.tsv")
legacy = read(previous / "reverse.tsv")
layer_rows = read(inputs / "estimator-layers.tsv")
groups = read(inputs / "ownership.tsv")
dynamics = read(inputs / "dynamic-products.tsv")
edges = read(inputs / "call-edges.tsv")
decisions = read(inputs / "decisions.tsv")
review_ids = {item["decision"] for item in decisions}
group_by_id = {item["group"]: item for item in groups}
layer_by_id = {item["row"]: item for item in layer_rows}
valid_ids = [f"{i:02}" for i in range(1, 50)]
check("Approved specification has 49 unique estimator rows", 49, len(set(approved)))
check("Original estimator names and order equal the pinned inventory", approved,
      [item["estimator"] for item in forward])
check("Layer matrix covers each original row exactly once and in order", valid_ids,
      [item["row"] for item in layer_rows])
check("Layer matrix has seven effect codes and complete scientific fields", [], [
    row["row"] for row in layer_rows
    if len(row["effort"]) != 7 or set(row["effort"]) - set("ImSCN")
    or row["bootstrap"] not in "BJMCDPOK" or not all(row.values())
])
check("Valid dispositions and target rows on each ownership group", [], [
    item["group"] for item in groups if
    item["disposition"] not in {"Retain", "Consolidate", "Extend", "Defer", "Retire", "Unresolved"}
    or set(ids(item["rows"])) - set(valid_ids)
])
check("Unique ownership group keys", len(groups), len(group_by_id))
check("Prior declaration inventory preserved", 456, len(legacy))
check("Prior unresolved declaration count preserved for comparison", 336,
      sum(item["disposition"] == "Unresolved" for item in legacy))
check("Owner discussion record includes D01 through D10", {f"D{i:02}" for i in range(1, 11)}, review_ids)

arch = json.loads((baseline / "architecture/architecture.json").read_text())
source_index = {entry["path"]: (module, entry["symbols"])
                for module, entry in arch["source_index"].items()}
refs = set()
for item in groups + layer_rows + dynamics:
    for field in ("writer", "reader", "reuse", "producer", "consumer"):
        refs.update(item[field].split(";") if field in item else [])
for item in edges:
    refs.update(item.values())

parsed = {}


def symbols(nodes, prefix=""):
    for node in nodes:
        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
            yield prefix + node.name, node.lineno
            if isinstance(node, ast.ClassDef):
                yield from symbols(node.body, prefix + node.name + ".")


def qualified(ref):
    file, symbol = ref.split(":", 1)
    return source_index[file][0] + "." + symbol


symbol_rows = []
missing_symbols = []
for ref in sorted(refs):
    file, symbol = ref.split(":", 1)
    if file not in parsed:
        parsed[file] = dict(symbols(ast.parse((package / file).read_text()).body))
    declaration = source_index.get(file, ("", {}))[1].get(symbol, {})
    actual = parsed[file].get(symbol)
    if not actual or actual != declaration.get("line"):
        missing_symbols.append(ref)
        continue
    symbol_rows.append(dict(reference=ref, file="src/mdscope/" + file, line=actual,
                            signature=declaration.get("signature", symbol)))
check("Referenced symbols exist at the Chunk A AST source lines", [], missing_symbols)
calls = {tuple(edge) for edge in arch["calls"]}
check("Direct caller edges are in the generated architecture map", [], [
    f"{e['caller']} → {e['callee']}" for e in edges if
    (qualified(e["caller"]), qualified(e["callee"])) not in calls
])
check("Dynamic routes have known owner groups and complete schema notes", [], [
    row["file family"] for row in dynamics if row["group"] not in group_by_id or not all(row.values())
])

milestones = {"350", "351", "352", "353", "354", "355", "356", "357"}
check("All row and owner-group milestones are in #350–#357", [], [
    item for item in [r["milestone"] for r in forward + groups]
    if not ids(item) or set(ids(item)) - milestones
])

owner_map = {}
for group in groups:
    for owner in ids(group["owners"]):
        if owner in owner_map:
            raise ValueError(f"Duplicate ownership alias {owner}")
        owner_map[owner] = group["group"]

roles = {
    "analysis": "configuration", "named-run capability": "configuration",
    "selection-group capability": "configuration", "resolved analysis run": "configuration instance",
    "declared output descriptor": "registry declaration", "declared mechanism companion": "registry declaration",
    "replica artifact": "evidence or derived product", "observable contract": "observable declaration",
    "statistics family": "inference routing", "statistics artifact": "inference evidence or result",
    "figure composition": "presentation", "report collection": "presentation container",
    "table analysis": "presentation", "statistical control": "inference configuration",
}
presentation = {"figure composition", "report collection", "table analysis"}


def route(item):
    kind, name = item["kind"], item["identity"]
    owners = parts(item["owners"])
    if kind == "report collection":
        return ["publication"]
    if name in {"summary/timeseries.parquet", "summary/group_timeseries.parquet"}:
        return ["structural-scalars", "membrane-scalars", "displacement"]
    if name.startswith("project_summary/statistics/diffusion/"):
        return ["displacement"]
    if owners == ["membrane"]:
        if "diffusion" in name or "msd" in name:
            return ["displacement"]
        return ["membrane-scalars"]
    return sorted({owner_map[owner] for owner in owners if owner in owner_map})


declarations = []
unrouted = []
for item in legacy:
    kind, name = item["kind"], item["identity"]
    routed = route(item)
    role = roles.get(kind)
    if kind == "replica artifact" and any(token in name for token in
            ("audit", "target_metadata", "target_atoms", "target_residues", "reference.json",
             "residue_axis", "static_roles", "selection_audit", "profile_index", "site_mapping",
             "membrane_atom_indices", "glycan_attachments", "time_ps.npy")):
        role = "prerequisite or audit metadata"
    if kind == "figure composition" and ("temporal" in name or ".diagnostics" in name
                                        or "single_origin_diffusion" in name or name.startswith("quality_control.")):
        role = "optional diagnostic presentation"
    if not routed or not role:
        unrouted.append(f"{kind}: {name}")
        continue
    owners = [group_by_id[key] for key in routed]
    dispositions = {owner["disposition"] for owner in owners}
    disposition = next(iter(dispositions)) if len(dispositions) == 1 else "Consolidate"
    rationale = "Group disposition. Individual files require identity and schema parity before replacement."
    if kind in presentation:
        rationale = "Use the owner's scientific outputs through the new publication contract; revise or replace this binding."
    if role in {"configuration", "configuration instance", "registry declaration"}:
        rationale = "Configuration or contract route inherits the scientific owner's disposition."
    if role == "prerequisite or audit metadata":
        rationale = "Preserve required identity, time and support semantics through the target owner's contract."
    declarations.append({
        **item, "prior disposition": item["disposition"], "disposition": disposition,
        "group": "; ".join(routed), "role": role, "group rationale": rationale,
        "downstream": ",".join(sorted({m for group in owners for m in ids(group["milestone"])})),
        "decision": "D10" if disposition == "Unresolved" else "",
    })
check("Each previous declaration links to a reviewed ownership group", [], unrouted)
previous_keys = {(row["kind"], row["identity"]) for row in legacy}
reconciled_keys = {(row["kind"], row["identity"]) for row in declarations}
check("Previous declaration keys preserved exactly", [], sorted(previous_keys ^ reconciled_keys))
check("Every reconciled declaration occurs exactly once", len(legacy), len(declarations))
check("Any unresolved ownership is traceable to a decision", [], [
    row["identity"] for row in declarations
    if row["disposition"] == "Unresolved" and row["decision"] not in review_ids
])

# Keep source schemas and their quality flags, including conditional/partial schemas.
schema_sources = defaultdict(set)
stat_schemas = defaultdict(set)
for path in sorted((baseline / "config").glob("*.plan.json")):
    plan = json.loads(path.read_text())
    for field in ("registered_replica_outputs", "conditional_replica_outputs", "structural_profile_outputs"):
        for entry in plan[field]:
            if "path_within_replica" not in entry:
                continue
            schema_sources[entry["path_within_replica"]].add(json.dumps(
                {key: value for key, value in entry.items()
                 if key not in {"reason", "description"}}, sort_keys=True))
    for entry in plan["statistics_families"]:
        family = entry.get("family")
        if family:
            stat_schemas[family].add(json.dumps(entry.get("output_schema", {}), sort_keys=True))
(packet / "source-schemas.json").write_text(json.dumps({
    "replica paths": {key: [json.loads(x) for x in sorted(value)] for key, value in sorted(schema_sources.items())},
    "statistics schemas": {key: [json.loads(x) for x in sorted(value)] for key, value in sorted(stat_schemas.items())},
}, indent=2) + "\n")
check("Source schema inventory covers all paths from the existing plans", 126, len(schema_sources))

bootstrap = {
    "B": "Moving temporal blocks within each selected replica, then replica-aware aggregation.",
    "J": "Resample matched frame values and denominators together; recompute the specified ratio or weighting within draws.",
    "M": "Resample fitted positional evidence on the approved blocks and recompute nonlinear RMSF inside each draw.",
    "C": "Moving temporal blocks of angles, circular reduction and circular contrasts on supported draws.",
    "D": "Descriptive; no bootstrap CI for this approved product.",
    "P": "Paired moving temporal blocks with common valid support; recompute the paired estimator inside draws.",
    "O": "Dependence-preserving origin/displacement resampling; never cross synthetic coordinate-block joins.",
    "K": "Cluster bootstrap over supported replica KM curves; never resample episodes independently.",
}
effort = {"I": "unchanged", "m": "minor extension", "S": "substantial modification",
          "C": "consolidation", "N": "new implementation"}
layers = ("kernel", "config", "identity", "evidence", "inference", "reporting", "execution")
complete = []
for row in forward:
    item = layer_by_id[row["row"]]
    if item["bootstrap"] not in bootstrap or set(item["effort"]) - set(effort) or len(item["effort"]) != 7:
        continue
    complete.append({
        "row": row["row"], "estimator": row["estimator"], "family": row["family"],
        "prior disposition": row["disposition"], "measurement resolution": item["resolution"],
        "minimum saved evidence": item["minimum"], "resampling": bootstrap[item["bootstrap"]],
        "statistical reduction": item["reduction"], "default report": item["default"],
        "optional diagnostic": item["optional"], "existing reusable functions": item["reuse"],
        "downstream": row["milestone"], "source-level changes": row["existing-behavior-and-gap"],
        **{k: effort[v] for k, v in zip(layers, item["effort"], strict=True)},
    })
check("Every estimator has a rendered implementation record", 49, len(complete))
check("Each estimator is covered by an inspected ownership group", [], sorted(
    set(valid_ids) - {i for g in groups for i in ids(g["rows"])}))
check("Estimator diagnostics and inference keep distinct scope", ["D", "D", "O", "M", "K", "K"], [
    layer_by_id[i]["bootstrap"] for i in ("07", "08", "09", "35", "46", "47")
])
check("Existing targeted test files recorded in preserved forward inventory", [], sorted({
    path for row in forward for path in parts(row["test_entry_points"])
    if not (source / path).is_file()
}))

write(packet / "completeness.tsv", checks)
write(packet / "source-symbols.tsv", symbol_rows)
write(packet / "estimator-implementation.tsv", complete)
if declarations:
    write(packet / "reverse-ownership.tsv", declarations)
counts = dict(Counter(row["disposition"] for row in declarations))
summary = {
    "groups": len(groups), "declarations": len(declarations), "dispositions": counts,
    "source_symbol_references": len(symbol_rows), "direct_edges": len(edges),
    "dynamic_routes": len(dynamics), "passed_checks": sum(c["result"] == "PASS" for c in checks),
    "failed_checks": sum(c["result"] == "FAIL" for c in checks),
}
(packet / "completion-summary.json").write_text(json.dumps(summary, indent=2) + "\n")

report = (inputs / "review-notes.md").read_text()
report += "\n## Verified coverage\n\n"
report += f"The overlay maps {len(declarations)} previous declarations to {len(groups)} ownership groups. "
report += ", ".join(f"{k.lower()} {v}" for k, v in sorted(counts.items())) + ". "
report += "Counts describe declaration routes. The ownership ledger records why each product family is retained, consolidated, extended, deferred or retired.\n"
group_counts = Counter(g["disposition"] for g in groups)
report += "\nOwnership groups by disposition: " + ", ".join(
    f"{k.lower()} {v}" for k, v in sorted(group_counts.items())) + ".\n"
report += "\n| Check | Expected | Observed | Result |\n|---|---:|---:|---|\n"
for c in checks:
    expected = c["expected"]
    observed = c["observed"]
    if len(expected) > 80:
        expected = "See completeness.tsv"
    if len(observed) > 80:
        observed = "See completeness.tsv"
    report += f"| {c['assertion']} | {expected or 'empty'} | {observed or 'empty'} | {c['result']} |\n"
report += "\n## Estimator changes by family\n\n"
report += "The linked matrix expands each row across seven implementation layers. "
report += "Numbers follow the order in the pinned specification.\n"
by_family = defaultdict(list)
for row in complete:
    by_family[row["family"]].append(row)
for family, rows in by_family.items():
    report += f"\n### {family.replace('_', ' ').capitalize()}\n"
    for full in rows:
        ident = full["row"]
        item = layer_by_id[ident]
        report += f"\n**{ident} {full['estimator']}** — {item['resolution']}. "
        report += f"{full['source-level changes']} "
        report += f"Save {item['minimum'].rstrip('.')}. "
        report += f"{bootstrap[item['bootstrap']]} {item['reduction'].rstrip('.')}. "
        report += f"Default: {item['default']}. Optional: {item['optional']}. "
        report += f"Reuse: `{item['reuse'].replace(';', '`; `')}`. #{full['downstream']}.\n"
(packet / "REVIEW.md").write_text(report)
for c in checks:
    print(f"{c['result']}\t{c['assertion']}\texpected={c['expected']}\tobserved={c['observed']}")
print(json.dumps(summary, indent=2))
sys.exit(bool(summary["failed_checks"]))
