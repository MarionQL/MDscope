"""Build the temporary design views from the accepted Chunk B inputs."""

import csv
import json
import re
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path

root, source, a, b = map(Path, sys.argv[1:])
support = root / "support"
pkg = source / "src/mdscope"


def rows(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def q(value):
    return json.dumps(value)


routes = rows(support / "routes.tsv")
files = rows(support / "affected.tsv")
old = {item["row"]: item for item in rows(b / "forward-evidence.tsv")}
layers = {item["row"]: item for item in rows(b / "estimator-layers.tsv")}
owners = rows(b / "ownership.tsv")
architecture = json.loads((a / "architecture/architecture.json").read_text())
symbols = {item["path"]: item["symbols"] for item in architecture["source_index"].values()}
spec = (source / "docs/MEASUREMENTS.md").read_text().split("## 3. Measurement inventory", 1)[1].split("## 4.", 1)[0]
science = [line.split("|")[1:-1] for line in spec.splitlines() if line.startswith("|") and "Approved" in line]
milestone = dict(contacts="350", hydrogen_bonds="351", geometry="352", structure="352",
                 membrane="353", distributions="353", displacement="354", derived="355")
test_roots = {
    "350": "tests/statistics/test_lipid_contact_class_bootstrap.py; tests/observables/test_glycan_hydration.py",
    "351": "tests/statistics/test_interaction_statistics_reference.py",
    "352": "tests/mechanisms/test_sdc4_geometry_references.py; tests/integration/test_fused_sasa.py",
    "353": "tests/observables/test_lipid_order_reference.py; tests/observables/test_density_profile_grid.py; tests/observables/test_aqueous_reference.py",
    "354": "tests/observables/test_msd_correctness.py; tests/observables/test_multi_origin_msd.py",
    "355": "tests/mechanisms/test_motif_residence.py; tests/observables/test_solvation_postprocess.py; tests/statistics/test_residue_correlations.py",
}
bootstrap = {
    "B": "Ordered moving blocks and equal independent replicas.",
    "J": "Joint moving blocks of the paired numerators, denominators or exposures. Recompute the specified ratio/weighting.",
    "M": "Resample aligned positions or sampler-equivalent moments before recomputing site variance and residue RMSF.",
    "C": "Moving blocks and circular means/differences with appropriate support.",
    "D": "Descriptive only. No bootstrap interval.",
    "P": "Paired moving temporal blocks. Recompute the matched statistic before aggregating replicas.",
    "O": "Dependence-preserving origin/displacement resampling. No displacement across artificial joins.",
    "K": "Resample independent replica curves on the common supported horizon. No episode bootstrap.",
}
pathways = ["# Target estimator pathways", "",
            "Proposed identifiers are review keys until #349 accepts the contract. Every request passes through the validated named-run configuration, exact evidence contract, saved-only inference and publication selection. Measurement and saved evidence may use different resolution. All applicable contrasts are direct ordered B minus A using compatible independent or genuinely paired units, with circular differences when required. Screened pairs keep unfiltered points. Support gates apply to every interval. Physical layout is provisional."]
for family in milestone:
    pathways.extend(["", f"## {family.replace('_', ' ').title()}"])
    for r in (item for item in routes if item["module"].split("/")[0] == family):
        key = r["row"]
        row = layers[key]
        _, name, _, approved_shape, grouping, definition, units, _, _, validation = [x.strip() for x in science[int(key)-1]]
        reuse = []
        for reference in row["reuse"].split(";"):
            file, symbol = reference.split(":", 1)
            entry = symbols[file][symbol]
            link = "https://github.com/MarionQL/MDscope/blob/3ae46b28322f420200ebf3546be07ba1a8fb24b1/src/mdscope/"
            reuse.append(f"[`{reference}`]({link}{file}#L{entry['line']})")
        agg = ("Diagnostic retained per replica at its elapsed-time points. No baseline contrast."
               if key == "08" else
               "Equal-supported-replica descriptive coefficient and compatible ordered point contrast."
               if key == "07" else
               "Equal-replica aggregation of supported estimates under the estimator-specific rule. "
               "Direct compatible ordered contrasts and pointwise uncertainty when supported.")
        pathways.extend([
            "", f"### {key} {name}", "",
            f"`{r['id']}` → `analyses/{r['module']}.py::{r['kernel']}` (#{milestone[family]}).",
            f"**Selection and observation.** {grouping}. {row['resolution']}. Units {units}. {definition.rstrip('.')}.",
            f"**Evidence.** `{r['evidence']}`. {row['minimum'].rstrip('.')}.",
            f"**Inference.** {row['reduction'].rstrip('.')}. {bootstrap[row['bootstrap']]} {agg}",
            f"**Publication.** {row['default']}. Optional {row['optional'].rstrip('.')}. Approved shape: {approved_shape}.",
            f"**Validation.** {validation.rstrip('.')}. Reuse " + ", ".join(reuse) + ".",
        ])
(root / "ESTIMATOR_PATHWAYS.md").write_text("\n".join(pathways) + "\n")

# Existing implementation routes are baseline evidence, not candidate additions.
baseline_routes = defaultdict(list)
for group in owners:
    for field in ("writer", "reader"):
        for ref in group[field].split(";"):
            file, symbol = ref.split(":", 1)
            baseline_routes[file].append((group["group"], symbol, group["handoff"], group["milestone"]))
blue = ["# File blueprint", "",
        "All paths are relative to `src/mdscope`. Signatures for changed architectural entry points and new scientific family kernels are in [FUNCTION_INTERFACES.md](FUNCTION_INTERFACES.md). Existing unlisted functions remain internal to their owner until an affected caller is changed. Rows about consolidating files are cutover proposals, subject to current source and oracle checks.",
        "", "## Changed and retained target files"]
for item in files:
    file = item["file"]
    selected = [r["row"] for r in routes if file == f"analyses/{r['module']}.py"]
    effort_tests = sorted({test_roots[m] for m in item["milestone"].split(",") if m in test_roots})
    blue.extend([
        "", f"### `{file}`", "",
        f"**{item['change']} · #{item['milestone'].replace(',', ', #')}.** {item['responsibility']}.",
        f"**Current evidence.** {item['sources']}.",
        f"**Retain.** {item['keep']}.",
        f"**Change.** {item['change_detail']}",
        f"**Callers and integration.** {item['consumers']}.",
        f"**Inputs and imports.** Follow the {file.split('/')[0] if '/' in file else 'facade'} import direction in [TARGET_ARCHITECTURE.md](TARGET_ARCHITECTURE.md).",
        f"**Validation.** {item['validation']}" + (" Start from " + "; ".join(effort_tests) + "." if effort_tests else ""),
    ])
    if selected:
        blue.append("**Estimator rows.** " + ", ".join(selected) + ".")
    for group, symbol, handoff, _ in sorted(set(baseline_routes[file])):
        blue.append(f"- Existing `{symbol}` (line {symbols[file][symbol]['line']}, {group}). {handoff}")
blue.extend(["", "## Existing producer and consumer routes at cutover", "",
    "The following are exact current-path decision points from the accepted Chunk B inventory. The handoff supplies the required replacement or retention boundary. Shared source modules listed in multiple rows are split at function-level ownership, then removed only when remaining callers and recovery behavior permit. No permanent aliases.",
])
retire_modules = {entry["prefix"] for entry in rows(support / "cutover.tsv")}
for file, found in sorted(baseline_routes.items()):
    if file in {item["file"] for item in files}:
        continue
    first = file.split("/")[0]
    if first in {"observables", "mechanisms", "interactions"}:
        retire_modules.add(file)
    blue.extend(["", f"### `{file}`", ""])
    for group, symbol, handoff, issue in sorted(set(found)):
        md = symbols[file][symbol]
        blue.append(f"- `{md.get('signature', symbol)}` (line {md['line']}, #{issue.replace(',', ', #')}, {group}). {handoff}")
(root / "FILE_BLUEPRINT.md").write_text("\n".join(blue) + "\n")

existing = {str(p.relative_to(pkg)) for p in pkg.rglob("*.py")}
created = {item["file"] for item in files if item["change"] == "Create"}
retired_facades = {f"{p}/__init__.py" for p in ("mechanisms", "observables", "interactions")}
retained = sorted((existing - retire_modules - retired_facades) | created | {"analyses/__init__.py", "analyses/contacts/__init__.py", "analyses/structure/__init__.py", "analyses/distributions/__init__.py"})
with (root / "FILE_BLUEPRINT.md").open("a") as handle:
    handle.write("\n## Source files consolidated at cutover\n\n")
    handle.write("These are planned migrations. Until the exact callers, saved evidence and recovery oracles pass, retain the source route. The three legacy numerical package facades can be removed after all their callers move.\n\n")
    handle.write("| Source | Destination | Owner |\n|---|---|---|\n")
    for entry in rows(support / "cutover.tsv"):
        handle.write(f"| `{entry['prefix']}` | {entry['target']} | #{entry['milestone'].replace(',', ', #')} |\n")
    handle.write("\n[Cutover evidence and behavior by file](support/cutover.tsv).\n")
tree = ["# Target package and module structure", "",
        "Scientific execution stays in the existing role-based system. Eight scientific ownership families sit under `analyses/`. Contacts, structure and distributions split at distinct kernel, dependency and test boundaries. Legacy numerical producer files move as listed in the cutover ledger and are omitted from the proposed steady-state tree. Their actual removal is conditional on migrated callers and validation at #358. Unlisted support modules retain their paths, with no duplicate target scientific ownership. Some specialized legacy statistical/reporting submodules are retained only for the supported numerical or rendering primitives; final filename cleanup follows caller migration. Exact ownership and status for affected files are in the [file blueprint](FILE_BLUEPRINT.md).",
        "", "## Tree", "", "```text", "src/mdscope/"]
previous_dirs = []
for file in retained:
    dirs = file.split("/")
    label = "  " + "  "*(len(dirs)-1) + dirs[-1]
    for depth, directory in enumerate(dirs[:-1]):
        if previous_dirs[:depth + 1] != dirs[:depth + 1]:
            tree.append("  " + "  " * depth + directory + "/")
    if file in created or file.startswith("analyses/") and file.endswith("/__init__.py"):
        label += "  [create]"
    if file in retire_modules or file == "core/residence.py":
        label += "  †"
    tree.append(label)
    previous_dirs = dirs[:-1]
tree.extend(["```", "", "## Dependency and ownership rules", "",
             "`contracts` owns definitions and schema primitives and has no MDscope imports. `core` owns numerical primitives, identity tools and atomic primitives. `config` owns validated YAML, defaults and request expansion. `registry` and `planning` derive views. `pipeline` owns observers, trajectory access, checkpoint and replay. `statistics` owns read-only saved-data inference and canonical receipts. `reporting` consumes the narrow read-only manifest interface, handles presentation only and owns figure publication. `systems` holds optional recipes outside numerical ownership. The reporting manifest node represents `statistics/manifest.py` only. All presentation and planning module imports of statistics are restricted to the import-light read/identity boundary after cutover.", "",
             "Arrows in the [package diagram](diagrams/package.svg) mean importer → permitted dependency. `contacts` is shown separately from the other analysis modules because H-bond reducers may call shared physical-pair reducers, while contacts never imports the H-bond detector. Existing cycles described by Chunk A are removed by making contract facts import-light and moving shared helpers downward or restricting call direction. Diagrams describe design edges. Cutover import-layer tests must prove all actual imports conform.", "",
             "## Execution and recovery", "",
             "Preflight validates scientific identities, exact enabled requests, topology roles, artifact manifests and saved compatibility before mutating output. For each replica, classify ready, missing and invalid separately. A primary stream processes shared source observations before fitting; independent fitted roles follow. Compatible expensive searches share one request-qualified observation, only within its justified frame, selection and criterion. Trigger specialized computations solely for exact pending output keys. All phases close readers.", "",
             "Record ordered chunks, stable key, digests and replay checkpoints. Validate every committed dependency. If an input fingerprint changes incompatibly, use a separate output generation after authorization rather than reinterpret existing results. Missing-only replay draws one compatible pass for all pending siblings, skips ready outputs and reuses valid upstream evidence where possible. Source corruption fails visibly and leaves the latest valid generation intact. Finalization and publishing are separate saved-only transactions. Per-project locks, staged receipts and rollback through the completion record protect readers against partial generations.", "",
             "## Implementation prerequisites", "",
             "Follow #347 dependencies and allow one sequential owner-reviewed implementation chunk at a time. The [prerequisite diagram](diagrams/implementation.svg) distinguishes scientific dependency from coordination. Contract stabilization in #349 comes first. #351 needs the stable #350 reduction interface. #353 coordinates with #350 on ownership without inheriting unrelated contact execution. #355 needs its applicable accepted producers. #356 and #357 can use fixtures for design validation before full upstream acceptance. Integration #358 and real acceptance #325 are distinct gates."])
(root / "TARGET_ARCHITECTURE.md").write_text("\n".join(tree) + "\n")
(root / "support/counts.json").write_text(json.dumps({
    "target_affected_files": dict(Counter(item["change"] for item in files)),
    "transition_candidates_in_existing_producer_packages": len(retire_modules),
    "estimator_count": len(routes),
    "baseline_symbol_routes": len({(file, symbol) for file, group in baseline_routes.items() for _, symbol, _, _ in group}),
}, indent=2) + "\n")

diagrams = root / "diagrams"


def diagram(name, title, legend, links, *, direction="LR", nodes=None, clusters=()):
    content = ["digraph G {", f"  rankdir={direction};",
               '  graph [fontname="DejaVu Sans", fontsize=16, labelloc=t, bgcolor="white", pad=0.22];',
               f"  label={q(title + chr(10) + legend)};",
               '  node [shape=box, style="rounded,filled", color="#527078", fillcolor="#EDF4F5", fontname="DejaVu Sans", fontsize=11];',
               '  edge [color="#527078", fontname="DejaVu Sans", fontsize=9];']
    for node, label in (nodes or {}).items():
        content.append(f"  {q(node)} [label={q(label)}];")
    for i, (label, members) in enumerate(clusters):
        content.extend([f"  subgraph cluster_{i} {{ label={q(label)}; color=\"#AABBC0\";",
                        "    " + "; ".join(q(item) for item in members) + ";", "  }"])
    for left, right, label in links:
        settings = f" [label={q(label)}]" if label else ""
        content.append(f"  {q(left)} -> {q(right)}{settings};")
    content.append("}")
    dot = diagrams / f"{name}.dot"
    svg = diagrams / f"{name}.svg"
    dot.write_text("\n".join(content) + "\n")
    subprocess.run(["dot", "-Tsvg", str(dot), "-o", str(svg)], check=True)


diagram("package", "Target package imports", "Importer → permitted dependency",
        [(e["importer"], e["dependency"], "") for e in rows(support / "import-edges.tsv")], direction="TB")
diagram("modules", "Principal affected modules", "Importer → permitted principal dependency",
        [("registry", "runs", ""), ("runs", "defs", ""), ("stream", "factory", ""), ("factory", "registry", ""),
         ("factory", "science", ""), ("science", "outputs", ""), ("science", "mol", ""),
         ("stream", "checkpoint", ""), ("dispatch", "science", ""), ("dispatch", "common", ""), ("dispatch", "reader", "bounded evidence"),
         ("dispatch", "stats_contract", ""), ("production", "catalog", ""), ("catalog", "prepare", ""),
         ("catalog", "render", ""), ("render", "prepare", "prepared type"), ("prepare", "fig_contract", ""),
         ("production", "manifest", ""), ("runner", "stream", ""), ("runner", "dispatch", ""), ("runner", "production", "")],
        nodes={"defs":"contracts/measurements.py","outputs":"contracts/outputs.py","stats_contract":"contracts/statistics.py",
               "fig_contract":"contracts/reporting.py","runs":"config/runs.py","registry":"registry.py",
               "stream":"pipeline/streaming.py","factory":"pipeline/fused_all.py","runner":"pipeline/runner.py",
               "science":"analyses/ family kernels","reader":"core/evidence_io.py","mol":"core/molecules.py","checkpoint":"core/checkpoints.py",
               "dispatch":"statistics/dispatch.py","common":"statistics/common.py","manifest":"statistics/manifest.py",
               "production":"reporting/production.py","catalog":"reporting/catalog.py",
               "prepare":"reporting/prepare.py","render":"reporting/render.py"},
        clusters=[("Contracts",["defs","outputs","stats_contract","fig_contract"]),("Execution",["runner","stream","factory"]),
                  ("Saved inference and publication",["dispatch","common","manifest","production","catalog","prepare","render"])])
diagram("scientific-flow", "Scientific data flow", "Producer → next stage, edge identifies data",
        [("YAML","Planning","Validated requests"),("Planning","Observers","Run and coordinate phase"),
         ("Observers","Frame contributions","Reduced values + validity"),("Frame contributions","Evidence","Accumulate, flush, commit"),("Evidence","Inference","Manifests and scientific roles"),
         ("Inference","Canonical records","Estimates, contrasts and support"),
         ("Canonical records","Aggregate publication","Four-family plans"),
         ("Evidence","Optional diagnostics","Compatible saved histories"),
         ("Explicit opt-in","Optional diagnostics","Requested identities"),
         ("Canonical records","Optional diagnostics","Source receipts"),
         ("Aggregate publication","Generation","Figures and numeric exports"),
         ("Optional diagnostics","Generation","Separate requested views")])
diagram("config-calls","Configuration and planning","Caller → callee",
        [("load_config","resolve_config",""),("resolve_config","measurement_requests",""),
         ("resolve_config","validate_measurement_requests",""),("measurement_requests","analysis_runs",""),
         ("measurement_requests","estimator_definition",""),("build_plan","analysis_output_plan",""),
         ("analysis_output_plan","measurement_requests","")])
diagram("execution-calls","Shared observation execution","Caller → callee or lifecycle callback",
        [("run_replicate","run_streaming_pass","core pending"),("run_replicate","run_fused_only","compatible pending"),
         ("run_replicate","specialized_tasks","non-fused"),("run_streaming_pass","build_observers",""),
         ("run_fused_only","build_observers",""),("run_streaming_pass","observer.update","source, then fitted"),
         ("observer.update","family observation",""),("run_streaming_pass","commit_evidence_part","bounded flush")])
diagram("replay-calls","Evidence persistence and replay","Caller → callee",
        [("run_replicate","validate_saved_evidence",""),("run_replicate","run_fused_only","pending only"),
         ("run_fused_only","validate_artifact_inventory",""),("run_fused_only","prune_artifact_orphans",""),
         ("commit_evidence_part","validate_evidence_batch",""),("commit_evidence_part","atomic persistence",""),
         ("commit_evidence_part","checkpoint commit","after digest verification")])
diagram("inference-calls","Saved inference","Caller → callee",
        [("analyze_project","infer_measurement",""),("infer_measurement","supported_window",""),
         ("infer_measurement","iter_evidence","replica + window + group + role"),("infer_measurement","point reducer","unfiltered"),("infer_measurement","occupancy_union","applicable pairs"),
         ("infer_measurement","draw_batches","supported only"),("infer_measurement","family reducer","each draw"),
         ("infer_measurement","canonical_contrast","one draw plan"),("canonical_contrast","ordered_contrast","reverse same distribution")])
diagram("publication-calls","Figure planning and publication","Caller → callee",
        [("publish_project","read_statistics_manifest",""),("publish_project","publication_plan",""),
         ("publish_project","publish_catalog",""),("publish_catalog","plan_figures",""),
         ("publish_catalog","prepare_figure",""),("publish_catalog","render_figure",""),
         ("publish_catalog","publish staged generation","after receipts")])
diagram("contracts","Contracts and consumers","Component → contract writes or validates. Contract → component feeds.",
        [("config/runs","MeasurementRequest","writes"),("MeasurementRequest","registry","feeds"),
         ("core/molecules","IdentityTable","writes"),("IdentityTable","observers","feeds"),
         ("observers","EvidenceBatch","writes"),("persisted_inputs","EvidenceBatch","validates"),
         ("EvidenceBatch","statistics","feeds"),("statistics","StatisticalRecord","writes"),
         ("StatisticalRecord","reporting/prepare","feeds"),("reporting/prepare","FigurePlan","writes"),
         ("FigurePlan","publisher","feeds"),("publisher","PublicationManifest","writes")])
diagram("implementation","Implementation prerequisites","Accepted milestone → dependent milestone. #351 needs stable #350 interface.",
        [(need, item["block"], "") for item in rows(support / "lanes.tsv")
         for need in item["requires"].split(",") if need != "-"],
        nodes={"348":"#348 Baseline and plan","349":"#349 Contracts","350":"#350 Contacts","351":"#351 H-bonds",
               "352":"#352 Geometry/structure","353":"#353 Membrane/distributions","354":"#354 Displacement",
               "355":"#355 Derived","356":"#356 Inference","357":"#357 Reporting","358":"#358 Cutover","325":"#325 Production gate"})

diagram("family-kernels", "Scientific family decomposition", "Resolved execution or saved-data reducer selects a kernel; H-bonds reuse physical pair reduction",
        [("Bound execution route","Contacts","source"),("Bound execution route","Structure","source / fitted"),
         ("Bound execution route","Distributions","source"),("Bound execution route","Other five families","source / fitted / saved"),
         ("Contacts","Pairs","physical / atom"),("Contacts","Coordination","site / unique"),
         ("Contacts","Enrichment","matched exposure"),("Contacts","Bridges","same partner"),
         ("Structure","Alignment and RMSF","reference / fitted"),("Structure","Gyration","tensor"),
         ("Structure","DSSP","assignment"),("Structure","SASA","library / paired burial"),
         ("Distributions","Cartesian density","area / volume"),("Distributions","RDF","shell exposure"),
         ("Hydrogen-bond adapter","Pairs","qualified hits")], direction="TB")
