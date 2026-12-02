# Architecture and implementation

## Architecture

How `src/mdscope/` is organized, why, and where each decision lives. Design criteria and the rejected alternatives are recorded in [ADR-0002](#architectural-decision). **Internal module aliases are not retained**: CLI commands, YAML keys, `mdscope plan --format json` and persisted outputs are the public contracts.

### Data flow

```mermaid
flowchart TD
    A["YAML + TPR/XTC"] --> B["config: resolve + validate"]
    B --> C["pipeline.preflight: topology and selections"]
    C --> D["pipeline.runner: per replica"]
    D --> E["One shared source-frame pass (pipeline.streaming)"]
    E --> F["Fused observers: membrane, extensions, distances, independent mechanisms"]
    D --> G["One selected replay for missing fused outputs (pipeline.fused_all)"]
    D --> H["Specialized tasks: DSSP/SASA profiles, potassium audit, multi-origin MSD"]
    F --> I["Per-replica raw / cache / summary / profiles / extensions"]
    G --> I
    H --> I
    I --> J["Offline statistics (saved products only)"]
    J --> K["Findings and optional figures"]
```

Trajectories are read only inside `pipeline/` and by the specialized tasks it schedules. Statistics, reporting, planning and Studio work from YAML and saved products and never open an XTC. Membrane observers consume **source coordinates before protein fitting**; never rotate or recenter the shared frames ([Scientific contracts](MEASUREMENTS.md#scientific-and-numerical-contracts)).

### Packages and dependency direction

Packages are grouped by role. Lower layers never import higher ones; `tests/contracts/test_import_layering.py` enforces this, including function-level imports.

```text
contracts/      dependency-free: output descriptors, statistics/figure family lists, option schemas
config/         YAML loading, defaults, named runs, enabled-analysis predicates, ordered validators
core/           geometry/PBC, selections, sequence and glycan identity, persistence, checkpoints
observables/    physical measurements (structure, membrane, lipid, SASA, DSSP, MSD, density, hydration)
interactions/   chemically distinct contact detectors (H bonds, salt bridges, ligand/lipid contacts)
mechanisms/     generic derived mechanisms (local environment, motif residence, occlusion, states)
systems/sdc4/   SDC4-specific potassium-bridge audit; selections and sequences are configuration presets
statistics/     replica-aware inference from saved products
reporting/      findings, tables and figures from saved results
pipeline/       when and how analyses run: streaming, replay, tasks, restart, finalization
cli.py, studio/ user entry points; planning.py, registry.py, config_schema.py are read-only views
```

Allowed direction: `contracts` ← `config`/`core` ← `observables`/`interactions` ← `mechanisms` ← `systems` ← `statistics`/`reporting` ← `pipeline` ← `cli`/`studio`. `contracts/` imports nothing from `mdscope`, which keeps planning, validation and Studio import-light; `config/` may import only `core` and `contracts`. Generic sampled contact episodes live in `core/residence.py`, below both solvation and motif residence.

The diagram below is generated from the source, so it cannot drift: an arrow means the upper unit imports the lower one (dashed: only inside functions), and an import already implied by a longer path is not drawn. `tests/contracts/test_architecture_map.py` fails when it is stale; regenerate it with `python scripts/architecture_map.py --write-docs`.

<!-- BEGIN GENERATED package dependencies; regenerate with: python scripts/architecture_map.py --write-docs -->
```mermaid
flowchart TD
    cli["cli.py"]
    config_config_schema["config/ + config_schema.py"]
    contracts["contracts/"]
    core["core/"]
    errors["errors.py"]
    interactions["interactions/"]
    mechanisms["mechanisms/"]
    observables["observables/"]
    pipeline["pipeline/"]
    planning["planning.py"]
    registry["registry.py"]
    reporting["reporting/"]
    statistics["statistics/"]
    studio["studio/"]
    systems["systems/"]
    cli -.-> pipeline
    config_config_schema --> core
    config_config_schema --> errors
    core --> contracts
    interactions --> core
    mechanisms --> interactions
    mechanisms --> observables
    observables --> config_config_schema
    pipeline -.-> planning
    pipeline --> systems
    planning -.-> reporting
    registry --> config_config_schema
    reporting --> statistics
    statistics --> mechanisms
    statistics --> registry
    studio -.-> pipeline
    systems --> observables
```

- `config/ + config_schema.py` import each other and are drawn as one node.
<!-- END GENERATED package dependencies -->

Design rationale: [ADR-0002](#architectural-decision). Keep role-based packages, one owner per fact, system-specific science above generic kernels, and scheduling separate from measurement.

### Test architecture

Test modules live under `tests/` by primary responsibility: `core`, `observables`, `interactions`, `mechanisms`, `statistics`, `pipeline`, `reporting`, `interfaces`, `contracts`, `integration`, `benchmarks` and `real_data`. Cross-cutting fixtures remain at the test root, pinned assets under `tests/data/`; responsibility-specific builders live beside their consumers in non-test support modules. Split oversized modules when their contracts differ, not by line count. Studio authoring/lifecycle/catalog/topology/UI and saved results, planning (general/figures/statistics), persisted-input validation/reuse/recovery, and scientific mechanism/order references have separate owners. Integration and independent scientific oracles may cross production layers; location is not a claim about execution cost or coverage. Retain independent references and recovery boundaries even when tests share a fixture.

The architecture map derives test imports, declarations and fixture requests from source syntax, traverses production and test dependencies in reverse, and adds conservative rules at dynamic execution, configuration, persisted-schema and scientific boundaries. It is not a second analysis registry or a coverage guarantee. See [affected-test selection](VALIDATION.md#affected-test-selection) for commands and escalation policy.

### One owner per fact

| Fact | Owner | Consumers |
|---|---|---|
| YAML defaults, named runs, group-filter and multi-run capabilities (`GROUP_ANALYSES`, `MULTI_RUN_ANALYSES`) | `config/defaults.py` | validators, option schema, streaming, planning, Studio |
| Whether an analysis or family is enabled | `config/runs.py` | registry, pipeline, `systems/sdc4` |
| Validation order and messages | `config/validation.py` dispatching to `config/validators/` | `mdscope validate`, Studio |
| Editor option schema | `config_schema.py` | Studio, unknown-key validation |
| Persisted paths, companions, column/array schemas, producer constants | `contracts/outputs.py` | producers, registry, persisted-input checks |
| Configuration-dependent outputs and required companions | `registry.py` (`analysis_output_plan`, `fused_output_plan`, `saved_output_plan`, `required_artifacts`) | runner, planning, Studio |
| Statistics families → output folders; figure families | `contracts/statistics.STATISTICS_FAMILIES`, `contracts/plot_validation.FIGURE_FAMILIES` | YAML validation, `statistics/dispatch.py`, planning |
| Saved statistics catalog and analysis display metadata | `contracts/statistics.py` (statistics metadata), `planning.py` (`ANALYSIS_METADATA`, `authoring_catalog`) | `mdscope plan`, Studio |
| Figure IDs and renderer destinations | `contracts/plot_validation.py` (IDs and metadata), `registry.figure_descriptor` (producer ownership), `reporting/plot_ids.py` (reversible saved-path identity) | plotting, inventory, planning |
| Validity of existing outputs (schema, time grid, provenance) | `pipeline/persisted_inputs.py` | runner, Studio, finalization |
| Atomic writes, archiving, checkpoint inventory | `core/persistence.py`, `core/checkpoints.py` | all producers (kernels never write files directly) |
| Covalent glycan chains; sequence motifs | `core/glycans.py`; `core/motifs.py` + `core/sequence.py` | Independent mechanisms, hydration, solvation, K-bridge audit, Studio |

Tests pin the single-owner rules that have regressed before: every statistics and figure family is configurable and catalogued, the group-filter and named-run capability sets match the schema, and analysis metadata names only contract-owned families.

Static statistics schemas, identities, estimator capabilities and candidate filenames live together in `contracts/statistics.py`; planning and runtime selection consume that owner directly.

### Replica execution and recovery

`pipeline/runner.run_replicate` makes one registry-derived decision per replica:

1. **Preflight** validates every existing output and companion (`persisted_inputs`); an invalid committed product fails before anything is rewritten.
2. **Primary stream** (`streaming.run_streaming_pass`) runs when core per-frame products are missing. It drives core measurements and every enabled fused observer from the same frames, with chunked, checkpointed commits.
3. **Fused replay** (`fused_all.run_fused_only`) recomputes exactly the pending `(analysis, run ID)` outputs in **one** source-frame pass, whatever families they belong to. Completed siblings are never recomputed or rewritten. This is the only fused replay loop.
4. **Specialized tasks** (`replica_tasks.specialized_tasks`) run work that cannot share the stream (DSSP/SASA profiles, potassium-bridge audit). Each `AnalysisTask` declares the registered outputs it `produces` and runs only when one of them is absent, the same readiness rule as fused outputs; a missing marker alone does not force recomputation.
5. **Summary** consolidates saved chunks; `finalize_project` runs statistics from saved products.

The primary stream and fused replay close their readers; MDAnalysis keeps Universes reachable, and an open reader locks the file on Windows. Measured on real data, deleting three products from a completed project and resuming decodes 44 frames in one pass instead of 126 frames in four passes, with identical outputs ([#279](https://github.com/MarionQL/MDscope/issues/279)).

### Failure boundaries

- Invalid existing primary/companion artifacts fail before replacement; absence can schedule missing work.
- Completed checkpoints must pass inventory validation. Incomplete lipid footprints without a commit reference can be rebuilt; SDC4 residue occlusion supports companion-only completion.
- Replay checks the saved frame grid when available, stages scratch chunks separately and removes them after successful publication. Completed sibling runs remain untouched.
- Topology preflight reads no XTC; statistics and plotting read saved products.

| Boundary | Condition | What to inspect / safe next action |
|---|---|---|
| `validate`, `plan --check-topology`, `replicate` | Unreadable topology or invalid/empty MDAnalysis selection | Check the reported topology path, system and selection; correct the YAML/topology before running |
| `replicate` resume | Corrupt checkpoint or committed chunk inventory | Inspect the reported replica checkpoint and committed artifacts; archive the affected replica before any clean restart rather than deleting chunks to bypass validation |
| `statistics` / `finalize` | Missing, invalid or nonmonotonic saved replica summary/required companion | Finish or inspect the named replica and file; never interpret missing data as zero or silently overwrite earlier results |
| `plotting` | Selected statistical figure lacks completed statistics | Complete statistics first, or select a descriptive-only figure supported by the saved replicas; plotting does not infer missing CIs |
| `report STATISTICS_DIR` | Missing/invalid manifest or contrast-coverage file | Inspect the named statistics directory; complete the statistical export before regenerating findings; preserve existing findings |

Independent mechanism ownership, complete measurement inventory and numerical
reuse boundaries: [Mechanism decomposition](MEASUREMENTS.md#independent-molecular-mechanism-measurements).

### Adding an analysis

A **source-frame scalar** (shaped like `radius_of_gyration`):

1. Default and enabled flag in `config/defaults.py`; a validator in `config/validators/` only if it has parameters.
2. The kernel in the package that matches its science (`observables/`, `interactions/`, …), free of file I/O.
3. Bind it to the shared pass in `pipeline/streaming.py`.
4. Declare its saved identity, units and summary storage in `registry.py` / `contracts/outputs.py`.
5. Add display metadata to `planning.ANALYSIS_METADATA`. Generic time-series statistics and plots then pick up the new column; custom statistics or figures are optional extensions.

A **named-run profile** (shaped like `residue_membrane_distance`) additionally needs `MULTI_RUN_ANALYSES`, option schema and validator entries, a fused observer in `pipeline/fused_*.py`, a descriptor with companions in `contracts/outputs.py`, and run-scoped figure patterns. Test with two configured runs and one disabled run: exact run IDs and paths, no output for the disabled run, and replay of only the missing run after deleting one.

No step should require copying a list that another module already owns; if it does, move the fact to its owner instead.

### Files and lifecycle

| `project.output` path | Purpose | Keep? |
|---|---|---|
| `resolved_config.yaml`, `run_metadata.json` | Reproducibility and provenance | Yes |
| `.state/rep-*.json` | Completion markers and required-artifact inventory | While restarting |
| `<system>/<replicate>/raw/` | Chunked primary frame series and events | Until finalized |
| `<system>/<replicate>/cache/` | Stream checkpoint, fused chunks, optional aligned arrays | **Keep for restart** |
| `<system>/<replicate>/summary/` | Consolidated scalar series, diffusion, per-replica statistics | Scientific output |
| `<system>/<replicate>/profiles/` | SASA, DSSP, density, RMSF, membrane order, residue distances | Scientific output |
| `<system>/<replicate>/interactions/` | Events, occupancy, lifetimes, presence | Scientific output |
| `<system>/<replicate>/extensions/` | Lipid, HS, solvation, SDC4 and K⁺ measurements | Scientific output |
| `project_summary/statistics/` | Comparisons, uncertainty, coverage, manifest | Regenerable from valid replicas |
| `project_summary/shared_states/` | State model, assignments, populations | Derived output |
| `project_summary/figures/` | Presentation | Regenerable |
| `.archives/` | Previous numerical products moved aside on rerun | Audit for storage |

A file's existence or a completion marker is not proof of validity: `registry.required_artifacts` names the companions and `persisted_inputs` checks identity, schema and sampling. Relative paths written into saved tables and manifests always use `/`, on every OS.

### Statistics

- Finalization builds inference, shared states, diffusion summaries and findings in a same-filesystem staging directory. Successful publication archives the previous `project_summary`; computation failures leave it intact.
- `.state/finalization.json` tracks the latest attempt. An unfinished attempt keeps prior files recoverable but prevents readers from advertising them as current. Rerun finalization to complete publication.
- Serialize finalization/plotting writers. Directory publication uses two renames with rollback through the completion-record commit, not a cross-process atomic swap.

All inference reads saved replica products. Replicas, not frames, are the independent units. `statistics/__init__.py` imports nothing heavy; `statistics/dispatch.py` owns project inference and imports estimators only when a family runs. `statistics/manifest.py` is the read-only manifest reader: planning, plotting and findings require an explicitly `complete` manifest.

The generated configuration reference and `mdscope plan --format json`
expose registered family paths, candidates and schemas from
`contracts.statistics`. `statistics/common.py` owns shared inference
primitives; `statistics/shared_states.py` fits one saved-feature model across
replicas. Contrast coverage is saved under `statistics/coverage/`.

`statistics/evidence.py` normalizes completed saved estimates and ranks a
separate review view; `statistics/patterns.py` derives exploratory patterns.
Neither reruns inference nor reads trajectories. Family receipts support
independent reuse, and cross-project integration verifies observable identities
and provenance. See [Evidence synthesis](STATISTICS.md#deterministic-saved-data-evidence) and
[Scientific contracts](MEASUREMENTS.md#scientific-and-numerical-contracts).

### Reporting and Studio

The accepted composition identities and renderer bindings are owned by
`contracts.reporting.COMPOSITION_BINDINGS`. The contract is independent of
plotting and topology imports. `reporting.catalog` derives its callable bindings
from that contract.
The cutover publisher resolves one exact request and stages all configured
condition comparisons under a project publication lock.

The staged #323 replacement catalog publishes selected exact-ID figure pages and
analysis-owned statistical tables in one source-validated transaction. The
table renderer is the existing `statistical_tables` collector and paginated
layout, with a second publication destination, not another table registry.
Single-page vector PDFs form scientific/QC books without rasterizing figures;
table-only selections are allowed and empty owners are recorded as unavailable
without creating directories. Current production figure selectors and legacy
table reports remain authoritative only until the cohesive #324 cutover.

Offline statistics owns the [figure input products](STATISTICS.md#numerical-inputs-for-scientific-figures).
Its DSSP and protein H-bond reducers publish through statistics staging, with
their own source and output receipts. The H-bond producer owns its protein axis
and static role metadata; the reducer does not depend on DSSP. The optional density snapshot extractor
has a separate entry point and opens only the explicitly requested source frame.

- `contracts.plot_validation` owns figure prerequisites, tiers and canonical path encoding; `registry.figure_descriptor` joins exact producer ownership; `plot_ids.save_figure` applies shared destinations and presentation text. `figure_generation` stages PNG/PDF/CSV writers, publishes with rollback, archives obsolete selected pages and preserves numerical products. Presets expand over saved identities through planning; descriptive lipid species matrices can use raw saved products, while class, pair-count and comparison figures require completed statistics.
- `reporting/` renders saved results only. `table_reports` owns transactional PDF/CSV publication and its manifest; `statistical_tables` joins and paginates selected saved rows into analysis-owned reports using registry variable ownership; `record_generated_figures` alone writes `figure_provenance.json`; `figure_inventory` lists published figures and marks legacy PDFs without publication identity as unverified. Panels of the same observable share axis limits via `reporting.shared_scales`.
- Studio authors YAML and never runs trajectories, inference or production rendering. `studio.model` owns the detached draft, group/run edits and export reconciliation; `studio.app` renders widgets; figure candidates come from `planning.authoring_catalog`, topology checks from `pipeline.preflight`, and saved-output checks from `pipeline.persisted_inputs`. User guide: [Studio](USAGE.md#mdscope-studio).

The isolated #321 review lets `reporting.prototype_data` prepare exact saved identities and `reporting.prototype_draw` render fixed-canvas pages. `reporting.prototype_review` reuses `core.persistence.publish_directory` for the page, value and receipt transaction. The explicit review script is independent of the production figure catalog, CLI and Studio.

The density, DSSP diversity, and lipid atlas review modes share the same
saved-input reader and page transaction. Density identities come from
`configured_profile_variables`; the lipid metrics come from the existing
statistics producer. The replacement catalog in `reporting.catalog` binds exact composition IDs to
these renderers. Its review entry point remains outside legacy production figure
selection until cutover.

### Change map

| Editing | Check together | Target tests |
|---|---|---|
| Scalar/profile observable | Kernel, streaming binding, registry, summary, statistics family | `test_streaming_smoke.py`, `test_statistics_modes.py`, the numerical oracle |
| Contacts/chemistry | Detector, interaction tables, identity fields, statistics | `test_interaction_statistics_reference.py` |
| HS, lipid, solvation or SDC4 | Mechanism/observable, selections, YAML, companion plan | `test_sdc4_geometry_references.py`, `test_solvation.py`, `test_scientific_reference_oracles.py` |
| Statistical estimator | Family, common kernels, coverage | `test_publication_references.py`, `test_statistics_controls.py` |
| Restart and completeness | Checkpoints, runner, registry, persistence | `test_checkpoint_integrity.py`, `test_mixed_observer_restart.py`, `test_restart_artifact_contract.py` |
| Figures, CLI, packaging | Reporting or CLI, scripts | `test_report.py`, `test_cli_end_to_end.py`, `test_package_contract.py` |

Which checks a change needs before merge: [Check policy](VALIDATION.md#check-policy).

### Inspecting the code graph

```bash
python scripts/architecture_map.py --output /tmp/mdscope-architecture   # modules, imports, calls, cycles
python scripts/architecture_map.py --write-docs                         # regenerate the package diagram above
```

CI publishes `mdscope-architecture-map`:

- `architecture.json`: revision, static dependencies/calls, source paths, signatures, line ranges and existing docstrings (null if missing).
- `documentation_review.json`: advisory package counts and missing public declarations.
- `documentation_index.json`, `documentation.dot`: heading ranges, local links and directed reference graph.

Use `--docs-section FILE[#ANCHOR]` to list headings or retrieve a section, and `--check-links` to validate inline local links and heading anchors. External URLs, fenced examples, reference-style links and HTML anchors are excluded or unsupported. Static edges do not prove runtime execution; docstring counts do not measure scientific quality. Do not gate CI on counts or commit generated inventories.

### Memory and integrity reuse

- Persistence streams Parquet record batches and publishes NPZ archives atomically; H-bond tabulation processes one committed chunk at a time.
- Large individual order profiles use disk-backed staging; normal profiles retain the batched fast path. Other scientific derivatives may still materialize tables.
- Bootstrap weights preserve eight-key eviction and RNG scheduling, with a 128 MiB memory budget and disk-backed overflow. Batched reductions avoid whole-matrix float temporaries.

- Preflight/final audit reuse successful integrity scans only within one invocation while device/inode, size, mtime and ctime match. Changed files are rescanned; schema/time/missing-product checks remain mandatory. No cache persists across runs.

## Architectural decision

**Status:** accepted (2026-11-22); implemented through [#269](https://github.com/MarionQL/MDscope/issues/269) and [#279](https://github.com/MarionQL/MDscope/issues/279). Supersedes ADR-0001's mandatory `analyses/` · `engine/` · `interfaces/` migration (removed; see git history). The current layout is described in [Architecture](#architecture).

### Context

- Repeated ownership required many edits to add one runnable, resumable, selectable and plottable analysis.
- Independent scheduling paths reread trajectories; folder moves and forwarding layers did not reduce either cost.
- Reject mandatory domain-folder migration: moving files alone does not reduce edit count or trajectory passes.

### Decision

Keep role-based packages and fix *ownership* instead:

1. **One owner per fact.** Each scheduling decision, output identity, family list or capability set is defined once and imported elsewhere. A test pins every rule that has regressed.
2. **Correct dependency direction.** Lower layers never import higher ones; `contracts/` is dependency-free; system-specific science sits above generic science and below `pipeline/`. `tests/contracts/test_import_layering.py` enforces it.
3. **One execution decision per replica.** The runner derives pending work from registered outputs and replays compatible missing work in a single source-frame pass.
4. **Move or split modules only on evidence**: a demonstrated independent reason to change, a forbidden dependency, or real duplication. Size alone is never a reason.

### Hard gates for any architectural change

- Preserve current CLI/YAML keys, defaults, plan contracts and persisted schemas. Deliberate retirements require migrating maintained configurations and consumers, documenting recalculation, and rejecting removed keys. The SDC4 monolithic interface is retired in the [mechanism decomposition](MEASUREMENTS.md#independent-molecular-mechanism-measurements); no permanent adapter or main-branch parity allowlist is required. Internal import paths are not public.
- Preserve coordinate frames (membrane observers see source coordinates before protein fitting), PBC, units, identities, temporal order, replica independence and missing-versus-zero meaning.
- Preserve restart safety: atomic publication, failure before mutation, no-op reruns that reread nothing, and no additional full trajectory traversal without measured justification.
- Keep planning, validation and the CLI import-light.
- Verify with config/plan parity on the maintained configurations, the Python 3.11–3.13 matrix, a built wheel/sdist, and real-data checks when execution changes ([Check policy](VALIDATION.md#check-policy)).

### Design test before adding a module or abstraction

Before adding a module or abstraction, identify:

- Its owner and independent reason to change.
- The duplication/dependency it removes and navigation cost it saves.
- Any adapters it would require.

Without specific benefits, keep the cohesive owner. All analyses ship together; plugin entry points, per-analysis base classes and extra registries have no demonstrated need.

### Historical evidence

See the [original decision and measured outcomes](https://github.com/MarionQL/MDscope/blob/dd7b1d57e63c6cac8f2d87faff29fe2c45f7d601/docs/developer/adr/0002-evidence-first-architecture.md).

### Consequences

- Adding an analysis still touches several owners (YAML, kernel, scheduling, output contract, metadata) because those change for different reasons, but no step copies a fact owned elsewhere ([Adding an analysis](#adding-an-analysis)).
- A domain folder for one area remains possible later, if a measured change-map shows it would reduce the edit surface.

## Figure organization and validation

### Contract

- Scientific owner and presentation tier are independent of storage/statistics family.
- `contracts/plot_validation.py`: IDs, prerequisites, tiers, legacy and canonical destinations.
- `registry.figure_descriptor`: exact configured variable ownership, reusing the statistics/table owner. Unrecognized identities are `unmapped`; ambiguous normalized identities fail before publication.
- `reporting/plot_ids.py`: reversible filenames, presentation text and disk saving. Existing IDs survive migration.
- `reporting/templates.py`: paginated, unit-explicit heatmaps shared by interaction, lipid-contact and standardized residue-response renderers. `overview.py`: replica violins and saved-effect intervals; existing profile/trace drawing paths remain shared production renderers.
- `figure_generation`: prepare, validate and publish with rollback; obsolete selected pages retire only after successful rendering. Unselected user files survive. Per-analysis tables share `<analysis>/secondary/` with detail plots.

The generated [historical migration matrix](https://github.com/MarionQL/MDscope/blob/6d3895f3030cbb846a488c4b73c3251eebf92dd6/docs/developer/figure-migration.csv) audits maintained YAML identities plus synthetic saved-data examples. It is review evidence, not a metadata registry. Unknown dynamic identities remain visible instead of acquiring an owner from a guessed biological label. Diffusion/shared-state PNGs move into the hierarchy; their numerical tables stay in place. Historical replica SDC4 PNGs remain rejected legacy products. PDFs retain exact source-row/page identities.

### Reproduce visual review

```bash
python scripts/plot_preview.py --output /tmp/mdscope-full
python scripts/plot_preview.py --output /tmp/mdscope-primary --preset primary
python scripts/plot_preview.py --output /tmp/mdscope-generic-primary --preset primary --generic
python scripts/plot_preview.py --output /tmp/mdscope-generic-full --generic
python scripts/preview_gallery.py --preview /tmp/mdscope-full --output /tmp/mdscope-full/index.html
python scripts/figure_gallery.py --base /tmp/mdscope-before --head /tmp/mdscope-full --output /tmp/mdscope-review/index.html
```

- Previews use production renderers and deterministic saved Parquet/NPZ fixtures; each image says **SYNTHETIC EXAMPLE — NOT MD RESULTS**. Different revisions match by stable ID even when files move.
- Primary views preserve zeros, signed effects and finite replica support. Units/estimands get separate facets. Diamonds on effect plots mean finite ordered CI excludes zero, independently of FDR; distributions show one violin and mean per replica, never frame-pooled inferential CIs.
- Large interaction/species/residue heatmaps and saved table views paginate without ranking away rows. Solvation RDF, trace and survival pages preserve every supported group. Configured occupancy filtering and documented zero-only footprint suppression remain explicit legacy display policies.
- Review includes named groups, uneven/missing replicas, invalid/NaN bounds, all-zero matrices, 61×61 species matrices, source/config staleness, migration, interrupted publication and page-count shrinkage.
- This validates saved-data rendering and organization. Full six-replica production readability/convergence remains an ARC review; no synthetic fixture establishes biological significance.

### Evidence

See [PR #301](https://github.com/MarionQL/MDscope/pull/301) and [PR #303](https://github.com/MarionQL/MDscope/pull/303) for historical measurements and visual reviews. Use the current generated `preview_manifest.json` and CI review artifact for exact figure counts, timings and coverage.

### Scalar contrast product audit — #302

All eligible differences are copied as saved `system_2 − system_1`; time-series
uses `mean_difference_*`, the other products use `difference_*`. Only the saved
mean contrast is selected, never the additional time-series median contrast.
`contracts.statistics.CONTRAST_SOURCES` owns exact keys/paths (coverage reuses it); `contracts.statistics` owns product
eligibility; `registry.statistical_variable_owner` supplies analysis and units.
The forest is independent of #298 report selection/publication.

| Product (under statistics/) | Exact row identity, plus condition pair | Estimand / units / ownership | Native view and eligibility |
|---|---|---|---|
| time_series/system_comparisons | group, metric | Saved mean contrast; registered physical units and analysis; unknown namespaces isolated | Existing forest extended; scalar summaries eligible, bilayer QC excluded |
| interactions/system_interaction_comparisons | interaction_type, interaction, metric | Replica interaction summary; occupancy fraction, event rate 1/ns, lifetimes ps; kind owner | Native occupancy/lifetime views do not display these contrast CIs; eligible, metric estimands separated |
| diffusion/common_lag_comparisons | metric | Mean common-lag diffusion coefficient contrast, nm²/ns; membrane | Native diffusion figure has condition values, not contrast uncertainty; eligible |
| solvation/rdf_shell_comparisons | solvent, target_class, site_class, normalization, shell_cutoff_A | Shell-volume-weighted mean RDF contrast; dimensionless; solvation | Native radial curves are descriptive mean/SD, not shell contrast CIs; eligible |
| coupling/system_comparisons | mechanism, x, y | Mean block Pearson r contrast; dimensionless association; coupling_screen | No equivalent native CI plot; eligible, exploratory not causal |
| profiles/system_comparisons | profile, aligned position | Position-dependent estimand/units; registered owner | Native position/residue CI curves/screens; excluded |
| lipid_contacts/system_comparisons | level, leaflet, species_a, species_b, metric | Pair matrices with normalization-dependent units | Native CI-aware difference matrices; excluded; independently produced scalar time-series totals remain distinct |
| matched_time_series/system_comparisons | group, metric | Alternate matched-window mean/median estimand | Excluded from full-window primary forests; retains its existing saved coverage |
| ../shared_states | state, condition, replicate | State population summaries | No independent saved condition-contrast CI product; excluded |

`ci_level`, `ci_method`, `ci_status`, nullable tests and replica coverage are retained
verbatim in figure coverage. Generic replicate contrasts save `replicate_percentile`;
time-series/interaction producers do not currently save a per-row method, so the
figure says **method not saved**, rather than inventing one. Invalid/reversed or
nonfinite intervals and producer-unavailable statuses draw no interval or diamond.
Unknown ownership and entirely unavailable groups are audited, not manufactured.
Legacy missing manifests remain explicitly unverified under the existing reader
policy; the plotting entry point requires completed publication. Source fingerprints
(including the statistics manifest) invalidate rerendered forests when inputs change.

The expanded synthetic preview includes every eligible product and the four exact
bilayer example intervals from #302. Before/after counts must use this same fixture
script on both revisions; these counts differ from the historical #171 fixture above.
Full production cardinality, trajectory convergence and six-replica science remain
separate validation obligations. No new inference or trajectory read is introduced.

### Compact statistics-table PDFs

- `plots.table_reports_pdf: true` publishes one paginated PDF and full-precision CSV per analysis under `project_summary/figures/<analysis>/secondary/statistics_tables.*`. Reports read saved Parquet statistics only; plot-only runs need no trajectories and perform no inference.
- Historical `*:bootstrap_table` / `*:comparison_table` IDs select exact source rows within the consolidated report. Selecting multiple IDs produces one report with all selected sources; it does not expand to sibling metrics. `bootstrap_tables: false` suppresses descriptive/bootstrap and diagnostic sections while keeping comparisons. `table_reports_pdf: false` (the unchanged default) retains legacy per-metric PNGs. Enable PDF mode for consolidated reports.
- Comparison tables join condition means/CIs and available replica support on exact saved identities. Separate sections retain condition/replica summaries and saved diagnostics. Integrated autocorrelation, effective N and block summaries are included; full lag curves remain in their original Parquet and dedicated autocorrelation plots rather than being copied into PDF tables. Unregistered metrics remain visible under `unmapped`; no top-N filter is applied. Lipid order has pointwise six-column tail/leaflet contrast-CI matrices, with N-acyl/sphingosine kept separate from sn1/sn2. Absent/unselected entries are N/A, not zero.
- Red contrast intervals strictly exclude zero (finite, ordered bounds); bold q values fall below `statistics.hypothesis_tests.alpha` (default `0.05`). These criteria are distinct. PDF values are rounded for display; classification and CSV use full precision. The interval's saved `ci_level` is included; no fixed confidence level is assumed.
- PDF, CSV and manifest publish together with rollback; prior reports and selected old table PNGs are archived after rendering succeeds. The manifest records every source ID and input digest. Inventory rejects changed/missing sources or damaged companions. Incomplete/invalid statistics cannot replace existing reports. Legacy statistics without a publication manifest retain the existing unverified policy.
- `plots.bootstrap_tables` controls bootstrap pages; comparison pages remain eligible independently. Exact includes and family switches still apply; saved statistics are required.
- After successful PDF publication, superseded table PNGs move to `.archives/figure_tables/`. Other figures and full-precision Parquet remain unchanged.
- Each PDF's `statistics_tables.manifest.json` records ordered page identities, count, completion and digest. Inventory includes PDFs and PNGs; `formats=('png',)` restricts it.
- Rerenders archive each superseded PDF/manifest together under `.archives/figure_tables/pdf_reports/<figure directory>/<UTC timestamp>/`.
- Empty/unselected/disabled sessions archive stale PDFs and leave a manifest with status, old identities and archive path. Repeated runs preserve that state without archiving twice; `include_rejected=True` exposes it. Inventory paths are project-relative POSIX paths.
- Publication failure preserves the previous PDF/metadata. Use one table-report writer per project; overlapping plotting sessions are unsupported.
- `plots.enabled: false` renders nothing; inventory marks its products disabled. PDFs are presentation, not numerical exports.

## Contributing

### Branches and issues

- Use GitHub Flow: branch from current `main`, open a focused PR, review and squash-merge after relevant checks. Delete merged branches.
- Example branches: `feat/statistics-metric-selection-179`, `fix/resume-cache-123`. Resolve conflicts by checking both behaviors and rerunning affected tests.
- Issue title: `[P0-P3][Area] Imperative, testable outcome`.
- Priority: P0 = correctness/data-loss blocker; P1 = important defect/required capability; P2 = routine improvement; P3 = polish.
- One issue per observable outcome: goal, current behavior, acceptance criteria, scope/non-goals, dependencies and reproducer where applicable.
- Reuse established labels. Issues/PRs own status; use Projects only with an actively maintained board and milestones for actual releases.
- Use `Closes #N` only when every acceptance criterion is met; otherwise use `Refs #N` and name the remaining work.

### Cohesion and scope

Keep related behavior together; split only for distinct ownership, dependencies, invariants or change lifecycles. Measure navigation, imports, cycles and edit surfaces before refactoring. Add abstractions/dependencies only for demonstrated value; inline trivial wrappers.

Migrate callers and remove superseded paths unless public compatibility or a tracked migration requires them. Reuse equivalent algorithms, not distinct estimands or independent oracles. Validate at boundaries; report actionable failures instead of silent fallbacks. Keep scientific choices in [validated YAML](USAGE.md#yaml-contract-for-generalization). Follow [agent delivery rules](../AGENTS.md#delivery).

### Figures

- Same observable and units: shared y limits after drawing series and uncertainty bands. Missing text-only panels inherit limits without determining them.
- Center signed contrast/autocorrelation axes symmetrically where applicable. Different observables/units keep separate scales.
- Same-quantity heatmaps share color limits and a colorbar. Use `reporting.shared_scales.synchronize_y_axes` for comparable panels.
- Dense categorical figures: aggregate each replica independently, keep region order, use one external legend, short display names and full source-table identities.
- Put repeated categorical labels on the final row and use a shared y title.
- Keep zeros in numerical outputs. Record omitted zero-only series; if all region series are zero, omit the figure and archive stale PNGs.
- Test high-cardinality cases through the production renderer.

#### Visual review

```bash
python scripts/plot_preview.py --output /tmp/mdscope-preview
```

- Inspect PNGs in `/tmp/mdscope-preview/project_summary/figures` for labels, legends, axes, units and clipping.
- Previews use production renderers and deterministic saved fixtures; no trajectories or inference. Each image is labeled **SYNTHETIC EXAMPLE — NOT MD RESULTS**.
- Extend these fixtures for new renderers; do not build substitute plotting functions.
- Dispatch `MDscope figure review` for plotting PRs. The default comparison is the merge base with `main`; `base_ref` selects another revision.

| Path in `mdscope-figure-review` artifact | Purpose |
|---|---|
| `index.html` | Updated-code gallery organized by biological condition |
| `review/index.html` | Code-revision comparison |
| `review/selection/index.html` | One-plot comparison |
| `current/table_previews/table_inventory.csv` | Synthetic Parquet inputs; adjacent `*.columns.csv` and `*.sample.csv` give schema and ≤5 rows |
| `review/previous`, `current`, `review/previous-selected`, `review/updated-selected` | Code-review inputs, not biological conditions |

Visual review does not certify scientific validity.

## Restart, completeness and verification

`registry.required_artifacts` describes companion files for configured analyses, not all possible outputs. Required products are checked before resume/finalization: primary columns and Parquet metadata, JSON objects, NPY shapes, NPZ CRC and relevant time/identity agreement. Disabled/optional products are not required.

- A *readable* artifact may still be scientifically stale. Compatible legacy results are reusable without hash-based gating; changed scientific definitions require deliberate regeneration.
- Missing/corrupt required companions must produce safe failure or reconstruction **without destroying valid outputs**.
- Checkpoint fingerprints use metadata, not a cryptographic content guarantee. Parquet footer integrity is not proof every data page or chemical selection is correct.
- Streaming contact-episode extraction is bounded; **other** finalization stages may still materialize tables. Do not infer production memory from toy tests.

The replacement catalog shares receipt-checked readers, profile interval/evidence
primitives and a bounded 64 MiB table cache scoped to one catalog render. Each
composition exports its original scientific identities. The catalog receipt
records physical reads and cache hits. `catalog_audit` generates owner coverage
and explicit legacy retention/consolidation records from existing planning and
registry contracts.

The staged figure-and-table publisher uses a single exclusive lock per output directory, acquired before reading any inputs or reusing previously published products. Concurrent publishers fail without touching a committed generation. A normal exception releases the lock and preserves the last committed catalog; recovery from an OS kill can leave a stale lock requiring explicit inspection, and an interrupted multi-rename swap still requires an external recovery policy rather than an automatic deletion of archives.
