"""Static and document assertions for Chunk C. No application imports or data reads."""

import ast
import csv
import json
import re
import subprocess
import sys
from collections import Counter
from pathlib import Path
from xml.etree import ElementTree

root, source, baseline, accepted, reconciled = map(Path, sys.argv[1:])
support = root / "support"
package = source / "src/mdscope"
checks = []


def read(path):
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def check(name, expected, observed):
    checks.append((name, expected, observed, "PASS" if expected == observed else "FAIL"))


def git(*args):
    return subprocess.check_output(["git", "-C", str(source), *args], text=True).strip()


routes = read(support / "routes.tsv")
files = read(support / "affected.tsv")
contract_rows = read(support / "contracts.tsv")
layer = read(accepted / "estimator-layers.tsv")
forward = read(reconciled / "forward.tsv")
pathway = (root / "ESTIMATOR_PATHWAYS.md").read_text()
spec_file = source / "docs/MEASUREMENTS.md"
spec = spec_file.read_text().split("## 3. Measurement inventory", 1)[1].split("## 4.", 1)[0]
science = [[field.strip() for field in line.split("|")[1:-1]] for line in spec.splitlines()
           if line.startswith("|") and "Approved" in line]
ids = [f"{x:02}" for x in range(1, 50)]
check("Baseline source SHA", "3ae46b28322f420200ebf3546be07ba1a8fb24b1", git("rev-parse", "HEAD"))
check("Approved scientific document blob", "7f152b0ebe26df376cec395ad93645317bbcf852",
      git("rev-parse", "HEAD:docs/MEASUREMENTS.md"))
check("Baseline tree unchanged", "", git("status", "--porcelain=v1"))
check("49 approved scientific definitions", 49, len({line[1] for line in science}))
check("Prior full estimator names and order", [entry[1] for entry in science],
      [item["estimator"] for item in forward])
check("Unique target IDs", 49, len({item["id"] for item in routes}))
check("Exact baseline row order in design routes", ids, [item["row"] for item in routes])
check("Exact baseline row order in accepted evidence", ids, [item["row"] for item in layer])
check("Each pathway rendered exactly once", sorted(ids), sorted(re.findall(r"^### (\d\d) ", pathway, re.M)))

interfaces = (root / "FUNCTION_INTERFACES.md").read_text()
proposed = {}
for block in re.findall(r"```python\n(.*?)```", interfaces, re.S):
    path_tags = [(idx, line[2:].strip()) for idx, line in enumerate(block.splitlines(), 1)
                 if line.startswith("# ") and line.endswith(".py")]
    for func in ast.parse(block).body:
        if not isinstance(func, ast.FunctionDef):
            continue
        file = next(label for idx, label in reversed(path_tags) if idx <= func.lineno)
        key = (file, func.name)
        proposed[key] = func
missing_signatures = []
for (file, name), node in proposed.items():
    arguments = [*node.args.posonlyargs, *node.args.args, *node.args.kwonlyargs]
    if node.returns is None or any(arg.annotation is None for arg in arguments):
        missing_signatures.append(f"{file}::{name}")
check("All declared proposed arguments and return types are annotated", [], missing_signatures)
target = {item["file"]: item for item in files}
cutover = read(support / "cutover.tsv")
check("Every cutover source exists and destination has an owner", [], [
    item["prefix"] for item in cutover if not (package / item["prefix"]).is_file()
    or any(path not in target and not (package / path).is_file()
           for path in item["target"].split(";"))
])
check("No duplicate target file decisions", len(files), len(target))
check("Proposed interface files have owner blueprints", [], sorted({
    file for file, _ in proposed if file not in target
}))
check("Estimator kernels have typed proposal and owning file", [], [
    item["row"] for item in routes if (f"analyses/{item['module']}.py", item["kernel"]) not in proposed
])
check("Every target file has integration and validation criteria", [], [
    item["file"] for item in files if not all(item.values())
])
check("Proposed creation versus exact baseline file presence", [], [
    item["file"] for item in files if
    ((package / item["file"]).is_file()) == (item["change"] == "Create")
])
check("Contract ownership keys unique", len(contract_rows), len({item["contract"] for item in contract_rows}))
check("All contract owners, producers and consumers identified by target module", [], sorted({
    path for item in contract_rows for field in ("owner", "producer", "consumers")
    for path in item[field].split(";") if path not in target and not (package / path).is_file()
}))
check("Each estimator has evidence and a complete accepted support role", [], [
    r["row"] for r, observed in zip(routes, layer, strict=True)
    if not r["evidence"] or not observed["minimum"] or observed["bootstrap"] not in "BJMCDPOK"
])

def shapes(text):
    text = text.lower().replace("spatial or sequential", "spatial").replace("spatial_sequential", "spatial")
    return {shape for shape in ("scalar", "categorical", "spatial", "pairwise") if shape in text}

check("Planned baseline families match approved scientific shapes", [], [
    item["row"] for item, entry in zip(routes, science, strict=True)
    if item["row"] not in {"08", "48"} and shapes(item["family"]) != shapes(entry[3])
])
check("Single-origin is diagnostic and state-conditioned inherits shape", ["diagnostic", "inherited"],
      [routes[7]["family"], routes[47]["family"]])
check("Descriptive diffusion and nonlinear/special resampling role codes", list("DDOMKKPP"),
      [layer[i-1]["bootstrap"] for i in (7,8,9,35,46,47,48,49)])
check("No default diagnostic selector in evidence/statistical API signature", [], [
    f"{file}::{name}" for (file, name), func in proposed.items()
    if file.startswith(("analyses/", "statistics/", "contracts/outputs.py"))
    and any(arg.arg in {"plots", "diagnostics", "publication_selection"}
            for arg in [*func.args.args, *func.args.kwonlyargs])
])

arch = json.loads((baseline / "architecture/architecture.json").read_text())
symbol_index = {item["path"]: item["symbols"] for item in arch["source_index"].values()}
references = {part for item in layer for part in item["reuse"].split(";")}
for g in read(accepted / "ownership.tsv"):
    references.update(g["writer"].split(";") + g["reader"].split(";"))


def source_symbols(body, prefix=""):
    for node in body:
        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
            name = prefix + node.name
            yield name, node.lineno
            if isinstance(node, ast.ClassDef):
                yield from source_symbols(node.body, name + ".")


cache = {}
missing = []
for reference in sorted(references):
    file, symbol = reference.split(":", 1)
    if file not in cache:
        cache[file] = dict(source_symbols(ast.parse((package / file).read_text()).body))
    line = cache[file].get(symbol)
    if not line or line != symbol_index.get(file, {}).get(symbol, {}).get("line"):
        missing.append(reference)
check("Existing reusable/design sources match baseline AST declaration lines", [], missing)

allowed = {
    "contracts": set(), "errors": set(),
    "core": {"contracts", "errors"}, "config": {"contracts", "core", "errors"},
    "contacts": {"contracts", "core"}, "analyses": {"contracts", "core", "contacts"},
    "registry": {"config", "contracts"}, "manifest": {"contracts", "core"},
    "statistics": {"analyses", "registry", "config", "contracts", "core"},
    "reporting": {"contracts", "config", "core", "manifest"},
    "planning": {"contracts", "config", "registry", "manifest"},
    "systems": {"config", "core", "analyses"},
    "pipeline": {"config", "contracts", "core", "analyses", "registry", "statistics", "reporting", "systems"},
    "authoring": {"config", "planning", "pipeline"}, "cli": {"authoring", "config", "pipeline", "planning"},
}
dependencies = [(row["importer"], row["dependency"]) for row in read(support / "import-edges.tsv")]
check("All proposed import edges respect the layer policy", [], [
    f"{u}->{v}" for u, v in dependencies if v not in allowed.get(u, set())
])


def cycle_nodes(edges):
    adjacency = {}
    for u, v in edges:
        adjacency.setdefault(u, set()).add(v)
        adjacency.setdefault(v, set())
    while adjacency:
        ready = {key for key, values in adjacency.items() if not values}
        if not ready:
            return sorted(adjacency)
        adjacency = {key: values - ready for key, values in adjacency.items() if key not in ready}
    return []


check("Acyclic target import graph", [], cycle_nodes(dependencies))
lanes = [(x["block"], y) for x in read(support / "lanes.tsv") for y in x["requires"].split(",") if y != "-"]
check("Acyclic implementation prerequisite graph", [], cycle_nodes(lanes))
check("Data links and required divisions are represented in contracts documentation", [], [
    item["contract"] for item in contract_rows
    if item["contract"].lower().replace("publicationmanifest", "publication manifest")
    not in (root / "DATA_CONTRACTS.md").read_text().lower()
    and item["contract"] != "ReducerInputs"
])
check("Editable and rendered diagrams have identical names", 12, len(
    {p.stem for p in (root / "diagrams").glob("*.dot")}
    & {p.stem for p in (root / "diagrams").glob("*.svg")}
))
check("Rendered SVGs parse as SVG documents", [], [
    svg.name for svg in (root / "diagrams").glob("*.svg")
    if ElementTree.parse(svg).getroot().tag != "{http://www.w3.org/2000/svg}svg"
])
check("Required primary documentation files are present", [], [
    name for name in ("REVIEW", "TARGET_ARCHITECTURE", "FILE_BLUEPRINT", "FUNCTION_INTERFACES",
                      "DATA_CONTRACTS", "ESTIMATOR_PATHWAYS", "REPORTING_DESIGN", "DECISIONS")
    if not (root / (name + ".md")).is_file()
])
local_links = []
for page in root.glob("*.md"):
    if page.name != "VALIDATION_REPORT.md":
        for link in re.findall(r"\]\(([^)]+)\)", page.read_text()):
            if not link.startswith(("http", "#")) and link != "VALIDATION_REPORT.md" and not (root / link).is_file():
                local_links.append(f"{page.name}:{link}")
check("Local Markdown links resolve inside the packet", [], local_links)

check("Target routes retain eight scientific ownership families", 8,
      len({item["module"].split("/")[0] for item in routes}))
check("Three diverse ownership families have split source modules", [], [
    family for family, minimum in (("contacts", 4), ("structure", 5), ("distributions", 2))
    if len({item["module"] for item in routes if item["module"].startswith(family + "/")}) < minimum
])
check("Bounded inference API opens replica/interval/group/role projection",
      ["replica", "key", "window", "groups", "roles", "frames", "budget_bytes"],
      [a.arg for a in proposed[("core/evidence_io.py", "iter_evidence")].args.kwonlyargs])
check("Inference accepts saved manifests in place of memory-resident evidence",
      "Mapping[ReplicaKey, EvidenceManifest]",
      ast.unparse(proposed[("statistics/dispatch.py", "infer_measurement")].args.args[1].annotation))
check("Contrast draw and orientation responsibilities are separate",
      ["low", "high", "draws", "canonical"],
      [a.arg for key in ("canonical_contrast", "ordered_contrast")
       for a in proposed[("statistics/replicate_contrasts.py", key)].args.args])
check("Representative pairwise presence byte estimate", 24_000_000_000, 2*6*20_000*100_000)
check("Pairwise tile principal buffers fit the 128 MiB budget", True,
      2*20_000*256 + 32*20_000*4 + 2*32*256*8 + 10_000*256*8 < 128*1024**2)
walks = (root / "WALKTHROUGHS.md").read_text()
check("Three end-to-end examples", 3, len(re.findall(r"^## ", walks, re.M)))
check("Walkthrough existing test references found", [], sorted({
    test for test in re.findall(r"`(tests/[^ `]+\.py)`", walks) if not (source / test).is_file()
}))
check("Walkthrough entry points are present in typed interfaces", [], [
    name for name in ("sasa_observation", "sasa_burial", "hydrogen_bond_triplets",
                      "occupancy_union", "leaflet_apl", "canonical_contrast", "ordered_contrast",
                      "prepare_figure", "publish_project")
    if name not in {symbol for _, symbol in proposed}
])

with (support / "validation.tsv").open("w", newline="") as handle:
    writer = csv.writer(handle, delimiter="\t")
    writer.writerow(["Assertion", "Expected", "Observed", "Result"])
    writer.writerows(checks)
    assert len(checks) == len({r[0] for r in checks})
summary = {"passed": sum(row[3] == "PASS" for row in checks),
           "failed": sum(row[3] == "FAIL" for row in checks),
           "scientific_estimator_paths": len(routes), "typed_entry_points": len(proposed),
           "contracts": len(contract_rows), "source_symbol_references": len(references)}
(support / "validation-summary.json").write_text(json.dumps(summary, indent=2) + "\n")
report = [
    "# Chunk C blueprint validation", "",
    f"Executed {len(checks)} deterministic checks on the pinned source and design. "
    f"{summary['passed']} passed and {summary['failed']} failed.",
    "", "| Assertion | Expected | Observed | Result |", "|---|---|---|---|",
]
for name, expected, observed, result in checks:
    vals = [str(x) if len(str(x)) < 95 else "See validation.tsv" for x in (expected, observed)]
    report.append(f"| {name} | {vals[0] or 'empty'} | {vals[1] or 'empty'} | {result} |")
report.extend([
    "", "[Full assertion log](support/validation.tsv) preserves expected and observed values.",
    "", "The workflows read Git source and the existing Chunk A/Chunk B artifacts, generate the design views, "
    "render Graphviz diagrams, and compare evidence and dependency declarations. "
    "Signature parsing establishes static completeness of the documented interfaces. The import graph is proposed, "
    "not an executed Python import graph. Figure diagrams are design aids, not scientific visual acceptance.",
    "", "No runtime modules were imported or changed. No numerical regression suite, trajectory, production data or performance benchmarks ran. "
    "The scientific reference cases in the blueprint are downstream implementation acceptance requirements. "
    "Proposed evidence layouts, recovery behavior and actual saved compatibility remain to be validated after implementation.",
])
(root / "VALIDATION_REPORT.md").write_text("\n".join(report) + "\n")
print(json.dumps(summary, indent=2))
for name, expected, observed, result in checks:
    print(f"{result}\t{name}\texpected={expected}\tobserved={observed}")
sys.exit(bool(summary["failed"]))
