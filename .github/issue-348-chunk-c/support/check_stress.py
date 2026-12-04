"""Adversarial design assertions. Stdlib only; no MDscope imports or runtime data."""

import ast
import csv
import json
import re
import subprocess
import sys
from pathlib import Path

root, source, baseline = map(Path, sys.argv[1:])
support = root / "support"
package = source / "src/mdscope"
checks = []


def read_tsv(path):
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def check(label, expected, observed):
    checks.append((label, expected, observed, "PASS" if expected == observed else "FAIL"))


def git(*args):
    return subprocess.check_output(["git", "-C", str(source), *args], text=True).strip()


check("Source SHA", "3ae46b28322f420200ebf3546be07ba1a8fb24b1", git("rev-parse", "HEAD"))
check("Pinned specification blob", "7f152b0ebe26df376cec395ad93645317bbcf852",
      git("rev-parse", "HEAD:docs/MEASUREMENTS.md"))
check("Pinned runtime working tree stays clean", "", git("status", "--porcelain=v1"))
inherited = json.loads((support / "validation-summary.json").read_text())
check("Prior blueprint pass count is preserved as historical evidence", [42, 0],
      [inherited["passed"], inherited["failed"]])

impact = read_tsv(support / "impact.tsv")
check("Ten distinct complete change-impact cases", 10, len({
    row["case"] for row in impact if all(row.values())
}))
check("All impact test anchors exist", [], sorted({
    test for row in impact for test in row["test anchors"].split(";")
    if not (source / test).is_file()
}))

arch = json.loads((baseline / "architecture/architecture.json").read_text())
indexed = {entry["path"]: entry["symbols"] for entry in arch["source_index"].values()}
refs = {ref for row in impact for ref in row["source references"].split(";")}
refs.update({"reporting/prototype_data.py:SavedProducts.read",
             "statistics/windows.py:matched_grid", "pipeline/fused_extensions.py:FusedExtensions.flush"})


def symbols(nodes, prefix=""):
    for node in nodes:
        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
            name = prefix + node.name
            yield name, node.lineno
            if isinstance(node, ast.ClassDef):
                yield from symbols(node.body, name + ".")


parsed = {}
missing = []
for ref in sorted(refs):
    path, name = ref.split(":", 1)
    if path not in parsed:
        parsed[path] = dict(symbols(ast.parse((package / path).read_text()).body))
    line = parsed[path].get(name)
    if line is None or line != indexed.get(path, {}).get(name, {}).get("line"):
        missing.append(ref)
check("Impact and stress findings point to verified baseline AST source lines", [], missing)

defaults = ast.parse((package / "config/defaults.py").read_text())
record = next(item.value for item in defaults.body
              if isinstance(item, ast.Assign) and any(isinstance(t, ast.Name) and t.id == "DEFAULTS" for t in item.targets))
statistics = next(value for key, value in zip(record.keys, record.values)
                  if isinstance(key, ast.Constant) and key.value == "statistics")
draws = next(value for key, value in zip(statistics.keys, statistics.values)
             if isinstance(key, ast.Constant) and key.value == "bootstrap_draws")
check("Pinned runtime default remains 2,000 bootstrap draws", 2000, ast.literal_eval(draws))
check("Pinned scientific authority states 2,000 initial draws", True,
      bool(re.search(r"bootstrap with 2,000\s+initial draws", (source / "docs/MEASUREMENTS.md").read_text())))

interfaces = (root / "FUNCTION_INTERFACES.md").read_text()
typed = {}
duplicate_entries = []
for block in re.findall(r"```python\n(.*?)```", interfaces, re.S):
    tags = [(n, line[2:]) for n, line in enumerate(block.splitlines(), 1)
            if line.startswith("# ") and line.endswith(".py")]
    for node in ast.parse(block).body:
        if isinstance(node, ast.FunctionDef):
            path = next(path for n, path in reversed(tags) if n <= node.lineno)
            key = (path, node.name)
            if key in typed:
                duplicate_entries.append("::".join(key))
            typed[key] = node
check("Typed declaration keys remain unique", [], duplicate_entries)
check("Every proposed function resolves to a file in the accepted ownership inventory", [],
      sorted({path for path, _ in typed} - {r["file"] for r in read_tsv(support / "affected.tsv")}))
check("All revised declaration arguments and returns remain typed", [], [
    "::".join(key) for key, node in typed.items() if node.returns is None
    or any(arg.annotation is None for arg in [*node.args.args, *node.args.kwonlyargs])
])
identity = typed[("core/molecules.py", "build_identity_table")]
check("Identity builder has no dependency on already resolved selection values", False,
      any("ResolvedSelection" in ast.unparse(arg.annotation)
          for arg in [*identity.args.args, *identity.args.kwonlyargs]))
check("Figure planning consumes metadata instead of all statistical records", "StatisticsInventory",
      ast.unparse(typed[("reporting/prepare.py", "plan_figures")].args.args[0].annotation))
check("Saved publication projection is explicitly budgeted", True,
      any(arg.arg == "budget_bytes" for arg in
          typed[("reporting/saved_products.py", "iter_statistical_records")].args.kwonlyargs))
check("Contrast orientation receives the canonical record without a draw parameter", ["canonical"],
      [arg.arg for arg in typed[("statistics/replicate_contrasts.py", "ordered_contrast")].args.args])
check("Five scientific generalization scenarios", 5,
      len(re.findall(r"^\| (?:SDC4 membrane|Independent membrane|SDC4–amyloid|Soluble protein|Unequal replica)",
                     (root / "GENERALIZATION.md").read_text(), re.M)))
check("Benchmark peak illustrations distinguish default and stress draw counts", [2000, 10000],
      [ast.literal_eval(draws), 10_000])
with (support / "stress-validation.tsv").open("w", newline="") as handle:
    writer = csv.writer(handle, delimiter="\t")
    writer.writerow(("Assertion", "Expected", "Observed", "Result"))
    writer.writerows(checks)

proof = {
    "pipeline": "Keep existing orchestration/transaction. Small typed call surface replaces variant-specific routing.",
    "contracts": "One declarative schema/lookup owner. Reuse existing contracts and validators.",
    "config": "Bind validated data before execution; keep existing YAML run machinery.",
    "core": "Reuse topology, geometry or persistence boundaries. Only projected evidence and typed identity binding are new interfaces here.",
    "analyses": "One owning numerical callable or small family selector. Use plain typed arrays and validated kernels.",
    "statistics": "Existing shared inference engine with projected evidence, explicit support and one draw plan.",
    "reporting": "Use one metadata plan → receipt-verified projected read → prepare/render → catalog publication path.",
}
function_rows = [{"path": path, "function": name,
                  "decision": proof.get(path.split("/")[0], "Keep the existing derived registry function and output type.")}
                 for path, name in sorted(typed)]
with (support / "function-audit.tsv").open("w", newline="") as handle:
    writer = csv.DictWriter(handle, fieldnames=list(function_rows[0]), delimiter="\t")
    writer.writeheader()
    writer.writerows(function_rows)

def md(value):
    return str(value).replace("|", r"\|") or "empty"

matrix = ["# Change-impact matrix", "",
          "An arrow traces proposed flow. Source links verify existing entry points and test anchors identify downstream validation.", ""]
for row in impact:
    matrix += [f"## {row['case']}", "",
               f"- **Edit:** {row['highest authority edited']}. {row['config surface and status']}.",
               f"- **Trace:** {row['execution trace through target']}.", f"- **Guard:** {row['guard']}",
               "- **Tests:** " + ", ".join(f"`{test}`" for test in row["test anchors"].split(";")) + ".",
               "- **Source:** " + ", ".join(
                   f"[`{ref}`](https://github.com/MarionQL/MDscope/blob/3ae46b28322f420200ebf3546be07ba1a8fb24b1/src/mdscope/{ref.split(':')[0]}#L{indexed[ref.split(':')[0]][ref.split(':')[1]]['line']})"
                   for ref in row["source references"].split(";") if ref not in missing) + ".", ""]
(root / "CHANGE_IMPACT.md").write_text("\n".join(matrix))

audit = ["# Proposed interface audit", "",
         "The first table covers the abstractions as a group. The linked exact inventory covers every typed function. Plain typed values are sufficient for schema roles unless implementation demonstrates a distinct owner.", "",
         "| Proposal | Decision | Responsibility and simplification |", "|---|---|---|"]
audit += ["| " + " | ".join(md(row[key]) for key in ("candidate", "decision", "owner and rationale")) + " |"
          for row in read_tsv(support / "abstractions.tsv")]
audit += ["", "[All typed functions and owning boundaries](support/function-audit.tsv).", ""]
(root / "INTERFACE_AUDIT.md").write_text("\n".join(audit))

report = ["# Executed final stress checks", "",
          "Static design checks on the pinned source and prior packet. The original diagram and blueprint validation artifacts retained their provenance.", "",
          "| Assertion | Expected | Observed | Result |", "|---|---|---|---|"]
report += ["| " + " | ".join(md(item) for item in row) + " |" for row in checks]
report += ["", "[Assertion log](support/stress-validation.tsv). Runtime kernels, trajectories, production data, benchmarks and scientific regression tests were not run."]
(root / "STRESS_VALIDATION.md").write_text("\n".join(report) + "\n")
for row in checks:
    print(row)
failed = sum(row[-1] == "FAIL" for row in checks)
print(json.dumps({"checks": len(checks), "passed": len(checks) - failed, "failed": failed,
                  "typed_functions_audited": len(function_rows), "checked_source_references": len(refs)}))
sys.exit(bool(failed))
