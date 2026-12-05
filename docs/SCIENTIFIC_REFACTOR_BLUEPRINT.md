# Scientific refactor implementation blueprint

The [approved scientific specification](https://github.com/MarionQL/MDscope/blob/8d4016c2f7e32d716ad369e7fe8d7b2625ea49b2/docs/MEASUREMENTS.md) remains authoritative for scientific scope and semantics. This revision preserves the accepted Chunk C scientific design and supersedes incremental migration with an owner-authorized clean rebuild. Historical blueprint: `9ea9a266f2b7737616a0be13663090772f3b4563`. Accepted reusable foundation and reference source: `3d98d426f6a51fb5f762f79f36e4a3a71dc6f699` (#349/#359). #347 owns sequential implementation and acceptance. #348 records baseline evidence. The replacement integration branch is `rebuild/scientific-contract`; main and historical branches remain unchanged.

This is a target blueprint. Types, function names and target paths describe implementation contracts. Numerical parity, operational budgets and storage encodings remain subject to their owning issues' validation.



- [Target architecture](#target-architecture)
- [Logical data contracts](#logical-data-contracts)
- [Function interfaces and algorithms](#function-interfaces-and-algorithms)
- [Observer and evidence lifecycle](#observer-and-evidence-lifecycle)
- [Bounded inference and exact reversal](#bounded-inference-and-exact-reversal)
- [Reporting architecture](#reporting-architecture)
- [Estimator pathways](#estimator-pathways)



## Target architecture

Build the target directly on the replacement branch, retaining accepted contracts and extracting only validated necessary numerical kernels, utilities and independent scientific oracles. Eight scientific ownership families sit under `analyses/`. Contacts, structure and distributions split at distinct kernel, dependency and test boundaries. No backward compatibility with historical YAML, CLI, internal APIs, output layouts or saved schemas is required. Do not retain legacy scientific owners, observer groups, compatibility adapters or parallel registries. Historical code and data are reference material, not runtime dependencies. Do not delete research data. The tree is an ownership guide, not a requirement to create empty modules or preserve every support file; add only what implemented functionality needs.

### Tree

```text
src/mdscope/
  __init__.py
  analyses/
    __init__.py  [create]
    contacts/
      __init__.py  [create]
      bridges.py  [create]
      coordination.py  [create]
      enrichment.py  [create]
      pairs.py  [create]
    derived.py  [create]
    displacement.py  [create]
    distributions/
      __init__.py  [create]
      density.py  [create]
      rdf.py  [create]
    geometry.py  [create]
    hydrogen_bonds.py  [create]
    membrane.py  [create]
    structure/
      __init__.py  [create]
      alignment.py  [create]
      dssp.py  [create]
      gyration.py  [create]
      rmsf.py  [create]
      sasa.py  [create]
  authoring.py
  cli.py
  config/
    __init__.py
    defaults.py
    editor.py
    options.py
    reporting.py
    runs.py
    validation.py
    validators/
      __init__.py
      common.py
      inputs.py
      mechanisms.py
      membrane.py
      plots.py
      solvation.py
      statistics.py
      structure.py
  config_schema.py
  contracts/
    __init__.py
    evidence.py
    measurements.py  [create]
    outputs.py
    reporting.py
    sasa.py
    sequence_annotations.py
    statistics.py
  core/
    __init__.py
    alignment.py
    atom_selection.py
    checkpoints.py
    chemical_sites.py
    coordinate_contracts.py
    evidence_io.py  [create]
    geometry.py
    glycans.py
    leaflet_partition.py
    lipid_geometry.py
    molecules.py
    motifs.py
    persistence.py
    profiling.py
    progress.py
    provenance.py
    sequence.py
    topology_inspection.py
    trajectory_sources.py
  errors.py
  pipeline/
    __init__.py
    observers.py
    persisted_inputs.py
    preflight.py
    replica_tasks.py
    runner.py
    streaming.py
  planning.py
  registry.py
  reporting/
    __init__.py
    catalog.py
    catalog_audit.py
    labels.py
    prepare.py  [create]
    production.py
    render.py  [create]
    replica_products.py
    report.py
    saved_curves.py
    saved_products.py  [create]
    sequence_review.py
    statistical_tables.py
    table_reports.py
    temporal_review.py
  statistics/
    __init__.py
    common.py
    coverage.py
    dependencies.py
    dispatch.py
    evidence.py
    interactions.py
    lipid_contacts.py
    manifest.py
    permutation_resolution.py
    profiles.py
    projects.py
    replicate_contrasts.py
    residue_regions.py
    secondary_structure.py
    selection.py
    solvation.py
    support.py
    time_series.py
    windows.py
  systems/
    __init__.py
    sdc4/
      __init__.py
      potassium_bridge_audit.py
```

### Dependency and ownership rules

`contracts` owns definitions and schema primitives and has no MDscope imports. `core` owns numerical primitives, identity tools and atomic primitives. `config` owns validated YAML, defaults and request expansion. `registry` and `planning` derive views. `pipeline` owns observers, trajectory access, checkpoint and replay. `statistics` owns read-only saved-data inference and canonical receipts. `reporting` consumes the narrow read-only manifest interface, handles presentation only and owns figure publication. `systems` holds optional recipes outside numerical ownership. The reporting manifest node represents `statistics/manifest.py` only. All presentation and planning module imports of statistics are restricted to the import-light read/identity boundary from the first slice.

Arrows in the dependency rules below mean importer → permitted dependency. `contacts` is shown separately from the other analysis modules because H-bond reducers may call shared physical-pair reducers, while contacts never imports the H-bond detector. Existing cycles described by Chunk A are removed by making contract facts import-light and moving shared helpers downward or restricting call direction. Diagrams describe design edges. Import-layer tests must prove the implemented dependency boundaries conform.

### Execution and recovery

Preflight validates scientific identities, exact enabled requests, topology roles, artifact manifests and saved compatibility before mutating output. For each replica, classify ready, missing and invalid separately. A primary stream processes shared source observations before fitting; independent fitted roles follow. Compatible expensive searches share one request-qualified observation, only within its justified frame, selection and criterion. Trigger specialized computations solely for exact pending output keys. All phases close readers.

Record ordered chunks, stable key, digests and replay checkpoints. Validate every committed dependency. If an input fingerprint changes incompatibly, use a separate output generation after authorization rather than reinterpret existing results. Missing-only replay draws one compatible pass for all pending siblings, skips ready outputs and reuses valid upstream evidence where possible. Source corruption fails visibly and leaves the latest valid generation intact. Finalization and publishing are separate saved-only transactions. Per-project locks, staged receipts and rollback through the completion record protect readers against partial generations.

### Implementation prerequisites

Follow the single sequential checklist in #347. #349 and #359 are accepted inputs, subject to focused extraction checks. #300 builds the clean execution foundation; #360, #356 and #357 establish the first APL vertical slice. Subsequent scientific producers and figure compositions extend the same contracts; #373 validates integrated synthetic science and #325 gates production release. There are no separate legacy caller cutover assignments.

## Clean implementation and review policy

- Keep main, the previous integration branch and PR #377 as historical references. Remove obsolete code, tests and workflows on the replacement branch without migrating their callers. Preserve independent scientific oracles and applicable integrity/recovery tests; add tests as functionality is introduced. Do not require tests for deliberately removed interfaces. CI must validate all implemented functionality, packaging and supported dependency versions; no silently weakened gates.
- Use focused PRs, one agent and one accepted milestone at a time. Prioritize maintainability/extensibility 35%, scientific correctness/reproducibility 25%, usability 25%, efficiency 10%, documentation 5%. Blueprint adherence, scientific correctness, data integrity, recovery, bounded resources, scope and executed validation are mandatory gates. Record justified interface deviations before acceptance; no literal signature matching at the expense of equivalent simpler design.
- Audit unnecessary wrappers, forwarding functions, adapters, factories, duplicate declarations and dependencies. Demonstrate extension locality: #300 observer without frame-loop edits; #360 canonical analysis; #357 plot without science changes; #373 end-to-end extension. Avoid speculative frameworks. Keep the approved 49 estimators, four reporting families, palette, inference and missingness rules unchanged.

## Logical data contracts

These are proposed Python and table interfaces for review. Typed records are logical. Arrays and tables may be stored in different physical layouts after #349/#325 benchmarks. Keep one authority for each fact. Column types below are logical, with nullable numbers represented using a validity mask or null. Physical Parquet, NPY and NPZ choices are benchmark candidates.

| Contract and owner | Required fields and invariant | Valid example | Invalid example |
|---|---|---|---|
| `EstimatorDefinition`, `contracts/measurements.py` (#349) | `id: str`, `family`, `group_axes: tuple[Axis,…]`, `intrinsic_axes`, `units`, coordinate role, criterion and reduction method, required evidence roles, support policy, allowed figure families. One stable ID per definition. Declarative only, with no callable registry. | `contact_occupancy`, fraction, residue × lipid type, source, presence and eligibility | `contact_occupancy` declared in both config and planning with different units |
| `MeasurementRequest`, `config/runs.py` (#349) | `key: MeasurementKey`, validated selection and criterion values, grouping, coordinate role and dependencies, including internal matching presence. Full key includes estimator, named run, and canonical scientific identity. Keep `AnalysisRun` as YAML expansion input. Exclude presentation and runtime knobs from scientific identity. | Occupancy run `headgroups`, 4 Å, residue × type, exact selection hash | Two instances sharing key with different cutoff or grouping |
| `IdentityTable`, `core/molecules.py` (#349) | Atom index, topology residue index, chain identity, optional bonded molecule ID/type, optional site role; stable topology/provenance identifier. Eligible axes use identities, labels are display metadata. Cross-system alignment uses explicit correspondence. | Chain A residue index 7 and chain B residue index 107 both label 12 | Join atom IDs from different topologies or pool sugar residues by label |
| `FrameGrid`, `contracts/outputs.py` (#349) | Replica key `(project, system, replica)`, strictly increasing sampled source indices, finite increasing `time_ps[f]`, frame validity, source hash, start/stop/stride, box provenance, `source|fitted|validated_msd_source`, topology order and fit reference if applicable. Cross-replica matching uses actual time intersection and intended cohort. | Sampled indices [0,2,4] at [0,10,20] ps, third decode flagged missing | Renumber after a failed decode or use fitted positions as MSD source |
| `EvidenceBatch`, `contracts/outputs.py` (#349) | `MeasurementKey`, frame slice, axis identity tables, typed values or sparse index/value arrays, per-row observation state, eligibility, denominators and required support. Time-first dense arrays `[frame,*group_dims,*intrinsic_dims]`; sparse coordinates unique and in range. Role-specific arrays have declared shape and units. | Omitted sparse occupancy with attested eligible pair and valid frame resolves to zero | Missing frame or absent population reconstructed as zero |
| `EvidenceManifest`, `contracts/outputs.py` (#349) | Version, complete state, requests, topology/time/coordinate hashes, coverage, artifact names and digests, immutable dependency receipts, exact physical-to-logical decoder. Partial chunks are checkpoint state. | Committed manifest for named run and complete verified parts | Complete manifest points to a missing part or different scientific hash |
| Reducer inputs, `contracts/outputs.py` (#349, extended by producer) | Typed roles with a common frame axis when applicable. Linear/event presence, joint count/exposure, aligned evidence, lag-origin terms, ordered state/event records. Paired fields resampled jointly. See [pathways](#estimator-pathways). | `counts[f,bin]` and `exposure[f,bin]` sharing one grid | Mean ratio plus number of frames used to infer a nonlinear paired ratio |
| `StatisticalRecord`, `contracts/statistics.py` (#349, #356) | `key`, exact compatible identity/units/window, metric coordinate(s), system and contributing/expected replicas, record kind (replica/system/contrast), unfiltered value, observation status, support and replica SD, nullable CI bounds/level/method, paired or independent design, expected units and tests, seed/block metadata, separate screening and uncertainty statuses, coverage and source receipts. Ordered contrast has explicit reference and target systems. | B minus A, value 0.20 fraction, CI [−0.03,0.32], eligible, ordered system keys | Contrast constructed by subtracting CI endpoints, or p-value populated from CI |
| `FigurePlan`, `contracts/reporting.py` (#349/#357) | `id`, family, exact row keys, scalar composition key if any, system order, physical axes, style and optional diagnostics, eligibility/reason. No measurement settings. | Ordered profile keyed by replica-aggregated chain positions, matching contrast | Requested profile silently discarded or selector rewrites scientific grid |
| `PreparedFigure`, `reporting/prepare.py` (#357) | Family, aligned presentation arrays, masks, units, axis labels, shared scaling, panels, numerical record refs, annotations, selection receipt. Missing and screened cells distinct; displayed values equal supplied records before unit display conversion. | Two chain panels, explicit gap with no line join, original CI exported | Interpolated band across absent residue or implied zero |
| Publication manifest, `contracts/reporting.py` (#357) | Version, complete state, exact request and source receipts, figure/table/export paths/digests, reasons per unavailable or screened request, generation and rollback identity. Existing publisher owns the transaction. | Manifest lists figure generation and reason for unavailable CI | Figure file with no source receipt or a stale prior generation advertised as current |

`MeasurementKey` is declared with `EstimatorDefinition` and value-comparable. Compatible correspondence across distinct systems preserves declared grouping, criterion, units, normalization and scientific definition. Per-system topology hashes remain provenance. Replica IDs never collapse across projects.

### State propagation

- `observed` with finite value includes measured zero. Sparse zero requires an explicitly valid frame and eligible identity and a producer attestation that omitted eligible values are zeros for that role.
- `absent_population`, `missing_observation` and `invalid_denominator` are distinct, with no finite estimator value. Required invalid selections fail before mutation. Optional absence yields a reason and support accounting.
- `uncertainty=unsupported` is independent of point validity. The point may still be a measured zero. Bounds and p/q remain null.
- `screen=screened` suppresses applicable inference and display only. Retain all observations and unfiltered points. `screen=unresolved` indicates insufficient eligibility evidence. An unscreened or unaffected estimator declares its status.
- Validity and coverage are passed through interfaces, never inferred from a floating-point NaN or a missing file. A manifest can separately distinguish missing artifacts and scientific missingness.

### Interface argument details

| Type | Owner and fields |
|---|---|
| `ResolvedSelection`, `config/runs.py` | Ordered int64 topology indices, logical selection ID, coordinate role, required/optional flag, group correspondence and exact scientific fingerprint. Resolve selections against a validated topology in preflight. |
| `FrameView`, `core/coordinate_contracts.py` | Borrowed `float64[n_atoms,3]` or validated backend float dtype, sampled int index, `time_ps: float`, box matrix `float64[3,3]`, source role, topology key and validity. A no-box geometry request must be explicitly supported. |
| `EligibleAxes`, `contracts/outputs.py` | Ordered group IDs and masks on the requested scientific axes, per-frame valid flags, numerator/denominator eligibility and omitted-zero policy. Complete axis identity is required for pairwise screening. |
| `ContactCriterion`, `contracts/measurements.py` | Distance cutoff in Å, explicit equality inclusion, identity pair direction and exclusions, optional compatible chemistry predicate. Required cutoff finite and positive. `HBondCriterion` adds role pairs and angle threshold in degrees with D–H topology constraints. |
| `PairHits` and `TripletHits`, family modules | Borrowed or bounded transient integer rows. Pair indices reference exact declared left/right atom axes; triplets carry donor, H and acceptor indexes. Chemical roles and optional distance/angle qualification values travel with aligned hit rows. A failed detector produces missing coverage, distinct from valid empty hits. |
| `GapPolicy` and `EpisodeTable`, `analyses/derived.py` | Validated gap/hysteresis and elapsed-time convention. Episode columns include persistent physical pair key, first/last observed index, duration in ps, onset eligibility, censor flags and evidence receipt. |
| `WindowSupport`, `statistics/windows.py` | Intended replica keys, physical intersection, each replica's selected sample indexes and coverage reasons. `ReplicaKey` is project/system/replica and `SystemKey` is an identity scoped to the comparison. |
| `ResamplingPolicy` and `InferencePolicy`, `contracts/statistics.py` | Reproducible seed/namespace, support limits, block selection and override, max batch size/draws, supported method, window, comparison pairing and hypothesis design. `DrawBatch` in `statistics/common.py` yields original replica and frame-index arrays or integer weights. No hidden RNG policy in family kernels. |
| `SystemEstimate`, `statistics/replicate_contrasts.py` | Exact compatible scientific key, ordered system key, support, unfiltered point, and transient aligned replicate/draw values when supported. `ContrastDesign` records reference/target, scientific pairing and arithmetic/circular transform; configured by the statistics contract. |
| Publication selection and annotation | `PublicationSelection` in `contracts/reporting.py` contains exact scientific/figure keys, system ordering, display scales, format flags, optional diagnostics and named scalar compositions. Existing `contracts/sequence_annotations.py` owns explicit validated residue correspondence/interval metadata for annotation. |

### Frame and streaming boundary

[Observer and evidence lifecycle](#observer-and-evidence-lifecycle) fixes ownership of time, identity, accumulation and commit. The existing observer interface stays. A per-frame `FrameContribution` carries single-sample reduced data and validity. `EvidenceBatch` begins only after accumulation at flush.

`PhysicalWindow` is finite inclusive bounds in ps with pinned selection boundary policy. `GridCoverage` contains interval/cadence/ordinal-index metadata rather than all samples in memory. `FrameRange` clips original ordinals for projected evidence reads. `SamplePair` denotes an explicitly validated synchronous correspondence where required. Independent replicas use compatible physical intervals with replica-local sampled grids. `CanonicalDrawKey` uses sorted immutable system IDs, exact estimator/axis/window/coverage, design and base seed, independent of display order. A circular contrast record additionally carries period, center, signed support offsets and wrap status. See [bounded inference and contrast rules](#bounded-inference-and-exact-reversal).

A `FrameContribution` is the frame-local logical role value/status view owned by `contracts/outputs.py`. It carries the already assigned sample ordinal, not a new independent time axis. `GridCoverage` contains compact manifest-backed interval/cadence and coverage references. `PairingReceipt` records validated paired unit IDs and optional per-unit synchronous ordinal maps, with maps read only as needed. Reader windows use inclusive physical-time bounds in ps; `FrameRange` is a half-open slice of replica-local sample ordinals. A `GroupKey` is an immutable tuple of scientific axis IDs, never a formatted label. An `EvidenceRole` is an exact registered component key such as area, eligible count or paired difference.

### Final stress-test clarifications

- Topology preflight resolves named atom memberships to ordered integer indices before building the canonical identity table. `build_identity_table` accepts those memberships and the topology, then binds site, residue and molecule identifiers. Only after that step is a `ResolvedSelection` assembled. The identity table does not require already bound selections.
- Primitive `leaflet_apl` and `nearest_distance` return `(values, status_codes)` arrays aligned to the caller's known axes. Status codes come from the evidence contract. The caller attaches frame and request identity once when constructing a contribution. No helper guesses a frame ordinal or reconstructs eligibility from NaN.
- The scientific hash covers logical units, definitions, identity/provenance, support and observations. A separate generation/layout receipt covers paths, encodings, parts and digests. A lossless re-encode with verified logical equality updates layout receipts without changing scientific or canonical draw keys; a report may still refresh a changed source receipt. Stage a re-encode separately, prove parity and switch atomically. A lossy or unsupported re-encode cannot claim unchanged scientific identity.
- `StatisticsInventory` is a projected metadata view from the completed statistics manifest, not an all-record table. It carries available scientific keys, target/system/axis index refs, units, window and support summaries. Iteration yields exact records for one figure plan and budget. `PreparedFigure` references ordered panel slices or bounded scratch, so full pair matrices need not be loaded together. Original values and masks remain exportable through the streaming saved-record path.

The builder's `atom_selections` values are validated atom-index arrays only. Static bonded identities and the explicit `species_anchors` array map are inputs to binding, so a selected topology does not need pre-built molecular group objects. Reject ambiguous bonded identity. The reviewed return type of `leaflet_apl` is a float and status pair, both length two in supplied leaflet order. The reviewed nearest-distance vectors have one element per target identity and explicit empty-partner/no-support status. These are ordinary arrays, so no further wrapper layer is needed.

## Function interfaces and algorithms

Signatures are proposals. Use `numpy.typing.NDArray` for arrays and keyword-only scientific policy. Types named in [DATA_CONTRACTS.md](#logical-data-contracts) are logical schema contracts. `FrameView` is the borrowed frame index/time, finite positions `float[atom,3]` in Å, full triclinic box, role and immutable topology identity. It expires after the observer update. `ResolvedSelection` contains canonical ordered atom indices and precomputed site/residue/molecule maps from the validated request. An `EvidenceBatch` has time-first dimensions as specified by its role. Per-frame kernels return transient hits or reduced frame contributions. Observer accumulation produces validated time-first evidence batches at flush. The pipeline owns file writes. Helpers may allocate within a configured frame/chunk budget. Invalid incompatible shape, units, axis, scope, identity or selection raises before mutation where known. Scientifically absent or unsupported observations return explicit status.

### Shared contracts and runtime integration (#349)

```python
# contracts/measurements.py
def estimator_definition(estimator_id: str) -> EstimatorDefinition: ...
# config/runs.py
def measurement_requests(cfg: dict) -> tuple[MeasurementRequest, ...]: ...
# config/validation.py
def validate_measurement_requests(requests: tuple[MeasurementRequest, ...]) -> None: ...
# core/molecules.py
def build_identity_table(universe: Universe, atom_selections: Mapping[str, NDArray[np.int64]],
                         *, species_anchors: Mapping[str, NDArray[np.int64]]) -> IdentityTable: ...
# contracts/outputs.py
def validate_evidence_batch(batch: EvidenceBatch, definition: EstimatorDefinition) -> None: ...
# registry.py
def analysis_output_plan(cfg: dict, repout: Path) -> tuple[FusedOutput, ...]: ...
# pipeline/persisted_inputs.py
def validate_saved_evidence(manifest: EvidenceManifest, request: MeasurementRequest, root: Path) -> None: ...
# pipeline/observers.py
def build_observers(requests: tuple[MeasurementRequest, ...], topology: IdentityTable,
                    repout: Path, *, pending: frozenset[MeasurementKey]) -> tuple[Observer, ...]: ...
# pipeline/streaming.py
def commit_evidence_part(repout: Path, part: int, batches: tuple[EvidenceBatch, ...],
                         *, checkpoint: Mapping[str, object]) -> None: ...
```

- Definition lookup is exact, rejects unknown IDs and exposes declarative capabilities only. Expand existing named runs first, reject duplicate/contradictory keys and incompatible grouping, canonicalize criterion units, and expand only required dependencies. Use one internal presence request for each exact matching pair/criterion with consumers requiring screening. It has no independent publication eligibility. Validate before registry planning or writes. A change of plotting selector must produce byte-identical measurement and inference requests.
- `build_identity_table` reuses bonded `lipid_ownership` and chain-aware topology indices. Group selections by exact topology and interpretation; resolve dynamic populations per sampled frame. Required ambiguous topology ownership fails. Oracle: residue label 3 on two chains, two sugar residues in one bonded lipid and one separate lipid. Expect two residue identities and two molecule owners.
- `analysis_output_plan` remains a read-only derived view with stable run receipts. Existing `required_artifacts` derives companions from exact request and required evidence roles. `validate_evidence_batch` checks aligned shapes, row/frame indexes, distinct sparse coordinates, type/range, mask logic, finite observed values, and units. `validate_saved_evidence` verifies request/manifest compatibility, dependencies, hashes and completion. Reject scientific mismatch instead of filling it from current config. Oracles cover repeated run names, disabled runs, invalid absent/sparse zeros, corrupt manifests and changed hashes.
- Observer is a small direct update/flush/prune/finalize lifecycle. Construct explicitly from validated requests and bound identities; one producer per key. Scientific family is ownership metadata, never dynamic import or scheduling policy. Coordinate role and compatible work determine scheduling. No legacy fallback or family-level construction wrappers. Its effective compatibility key is coordinate phase/grid, selected identities, criterion, exclusions, eligible population and geometry. Reuse searches only where subsequent reductions preserve eligibility and identity. Borrow one source stream and run source observers before fitting; fitted observers receive the aligned snapshot. MSD checks validated source alignment without fitted coordinates. Specialized DSSP/SASA or FFT may keep existing scheduling/result ownership.
- Commit validates blocks and writes staged parts with atomic primitives. Commit the inventory/checkpoint only after every part digest is valid. Failure must not mutate the completed generation. On resume reject a corrupt committed part, prune only demonstrably uncommitted artifacts, restore accumulator state, and resume the pending run set. Reuse suitable checkpoint primitives and numerical lifecycle logic, not legacy entry points or file naming contracts. Primary execution and pending-only replay share the same transaction boundary. Reference: crash after first staged part, then replay with an already complete sibling. Bytes and digest of the sibling stay fixed.

### Contact observations (#350) and H-bond chemistry (#351)

```python
# analyses/contacts/pairs.py
def contact_pairs(frame: FrameView, left: ResolvedSelection, right: ResolvedSelection,
                  *, criterion: ContactCriterion) -> PairHits: ...
def reduce_pairs(hits: PairHits, request: MeasurementRequest,
                 eligibility: EligibleAxes) -> FrameContribution: ...
# analyses/contacts/coordination.py
def reduce_coordination(hits: PairHits, request: MeasurementRequest,
                        eligibility: EligibleAxes) -> FrameContribution: ...
# analyses/contacts/enrichment.py
def reduce_composition(local: NDArray[np.int64], reference: NDArray[np.int64],
                       eligibility: EligibleAxes) -> FrameContribution: ...
# analyses/contacts/bridges.py
def bridge_presence(left: PairHits, right: PairHits, eligibility: EligibleAxes,
                    request: MeasurementRequest) -> FrameContribution: ...
# analyses/hydrogen_bonds.py
def hydrogen_bond_triplets(frame: FrameView, selection: ChemicalSelection,
                           *, criterion: HBondCriterion) -> TripletHits: ...
def reduce_hydrogen_bonds(hits: TripletHits, eligibility: EligibleAxes,
                          request: MeasurementRequest) -> FrameContribution: ...
```

`PairHits` and `TripletHits` are bounded transient int64 index arrays, with respectively two and three columns and optional Å/degree qualification fields. The inputs carry immutable identity maps, explicit exclusions, atom roles and per-frame coverage. They are transient, except for pending bridge or episode state and explicitly required saved diagnostic evidence. Compare periodic distances in Å under the configured cutoff inclusivity. Reuse capped searches and exact class reduction from `contact_matrix` where equivalent. Use minimum image and explicit de-duplication for symmetric input. Salt bridges are a geometric predicate between declared oppositely charged sites with inorganic ions excluded. Do not infer charge from species labels alone. HBA uses declared chemical roles, validated D–H bonds, distances and angle thresholds; preserve triplet multiplicity and reject invalid chemistry.

- By request, reduce to distinct atom pairs, physical pairs, unique partner entities, or binary pair presence. Never derive atom multiplicity from physical count. For OR count/occupancy equality of one pair, represent count/occupancy consistently and avoid duplicate independent products. Directed neighbors use incidences and eligible reference size. Identical sets contribute two incidences per physical pair; disjoint sets one from the selected reference side. Reject ambiguous partial overlaps. Preserve counts and matching possible-pair/availability denominators where a ratio or reference share is needed.
- Connected fraction uses distinct connected partners divided by the eligible partner population. Occlusion uses touched target sites divided by eligible selected sites. Coordination uses distinct solvent partners within target/union, with site denominator when requested. Counts and combined unions must be computed before losing raw identity. Composition uses local mole fraction over specified matched reference mole fraction. Preserve matched counts and exposures to recompute the required order.
- For bridges intersect exact qualifying partner owner IDs across the two selected targets in the same valid frame. Chemistry-qualified bridge and geometric shared partner may have different input criteria. A missing frame separates support. H-bond identity collapse calls the existing shared physical-pair grouping conventions with qualified inputs. Triplet counts and triplets per reference retain triplet semantics. For bidirectional same-type normalization validate exactly the approved incidence factor.
- Consumer is the fused pipeline and downstream #355 episode extraction. Tests: two atom contacts on one molecule pair give atom count 2, physical count 1 and occupancy 1. Same-type three eligible molecules and two qualifying pairs give four incidences over three. Two targets share water W in one frame and have distinct partners in the next, yielding bridge presence [1,0]. One D–H–A triplet duplicate is removed, two distinct hydrogens remain two triplets but one physical connection. Validate orthogonal and triclinic PBC, known salt pair, no events vs unknown frames and lipid residue/molecule distinction.

### Vector geometry and molecular structure (#352)

```python
# analyses/geometry.py
def geometry_observation(frame: FrameView, selection: ResolvedSelection,
                         request: MeasurementRequest) -> FrameContribution: ...
def nearest_distance(frame: FrameView, target: ResolvedSelection,
                     partner: ResolvedSelection, *, budget_bytes: int) -> tuple[NDArray[np.float64], NDArray[np.uint8]]: ...
# analyses/structure/alignment.py
def rmsd_observation(frame: FrameView, selection: ResolvedSelection,
                     reference_A: NDArray[np.float64]) -> FrameContribution: ...
# analyses/structure/gyration.py
def gyration_observation(frame: FrameView, selection: ResolvedSelection,
                         weights: NDArray[np.float64], request: MeasurementRequest) -> FrameContribution: ...
# analyses/structure/dssp.py
def dssp_observation(frame: FrameView, amino_atoms: ResolvedSelection,
                     assignment: DSSPAssignment) -> FrameContribution: ...
# analyses/structure/sasa.py
def sasa_observation(frame: FrameView, state: SASARunState) -> FrameContribution: ...
def sasa_burial(isolated: EvidenceBatch, environment: EvidenceBatch) -> EvidenceBatch: ...
# analyses/structure/rmsf.py
def residue_rmsf(coords: NDArray[np.floating], residue_index: NDArray[np.int64],
                 *, weights: NDArray[np.int64] | None = None) -> NDArray[np.float64]: ...
```

- Vector geometry accepts validated mode and resolved axes/endpoint selections. Compute atom, mass COM or equal-site COG after declared reconstruction. Apply minimum-image relative displacement before projection. Endpoint distance is norm, signed axial projection is dot product with a unit axis, planar projection is its orthogonal norm. Span is max−min along the declared axis in a coherent periodic image. Orientation clamps normalized dot product and applies axial absolute or directed signed convention; convert to degrees or retain cosine. Signed crossing uses ordered axes, `sign((u × v) · d)` and unsigned angle under pinned conventions. Degenerate eigenvectors, coincident endpoints and near-zero handedness follow explicit scientific validity policy rather than fabricated reliable sign. Torsion uses ordered periodic sites and configured bins. `nearest_distance` uses existing exact hybrid search with completeness proof or bounded exhaustive fallback. Return minimum per target identity in Å with validity metadata in caller. Never truncate by a contact cutoff. Tests: signed crossing reverses with the defined ordered geometry, COM/COG differs on unequal masses, orthogonal projection and wrap boundary, empty partner and true nearest beyond initial radius.
- Structure uses fitted coordinates only for aligned contracts. Per-frame RMSD uses matched reference and measurement atom correspondence. Rg and anisotropy use the weighted gyration tensor after validated periodic reconstruction, with explicit equal or mass weights. Save time-resolved values; zero tensor anisotropy is undefined. Retain full DSSP assignments per residue/frame and apply configured recoding during reduction. Reuse existing calculators and FreeSASA radius/probe behavior. For protein/applicable sugars sum eligible atom areas per residue with exact membership; for bonded lipids sum selected atom areas within each physical lipid then mean per type with eligible counts. Return nm² and separate group identity. `sasa_burial` joins one-to-one on scientific target and physical sample plus compatible settings, subtracts matched isolated−environment, and rejects incompatible grids. Missing membership becomes missing. If lipid cohort varies, retain enough joint information to verify paired molecule identity before the type reduction.
- `residue_rmsf` reads aligned `[frame,site,xyz]`; validated moments representation may replace storage after parity. For each draw, compute weighted first and second moments and trace variance. Take each site's square root before the approved residue reduction (Cα is one site for conventional protein). Do not use sample variance or a draw of already reduced RMSF. Reuse existing `statistics.profiles._prepare_profile` weighted-moment arithmetic without adding another engine. Test a one-site trajectory [0,2,0,2] Å with RMSF 1 Å and a draw of the first coordinate four times with RMSF 0; test sugar/chain identities, exact SASA join and incompatible radii/coverage.

### Membrane and distributions (#353)

```python
# analyses/membrane.py
def membrane_observation(frame: FrameView, anchors: ResolvedSelection,
                         request: MeasurementRequest) -> FrameContribution: ...
# analyses/distributions/density.py
def density_histogram(frame: FrameView, selection: ResolvedSelection,
                      request: MeasurementRequest) -> FrameContribution: ...
# analyses/distributions/rdf.py
def rdf_histogram(frame: FrameView, target: ResolvedSelection, partner: ResolvedSelection,
                  request: MeasurementRequest) -> FrameContribution: ...
```

Membrane observations use verified one-per-lipid anchors and explicit leaflet/eligible cohort. APL records projected area and counts per leaflet with area in Å². Thickness uses compatible leaflet anchors and validated periodic separation in Å. Local fitted normals retain valid-neighbor support and yield degrees relative to the configured normal. Signed distances retain the requested surface/normal with orientation. Lipid order uses eligible bonded C–H vectors and the configured director, evaluates `-(3 cos²θ−1)/2` with the approved sign, and weights sites equally within molecule, then molecules equally within type/leaflet. Validate sparse/degenerate normal fit, planar bilayer with known separation, known leaflet count, perpendicular/parallel bonds and differing site counts. No local APL, thickness or curvature work.

Density returns ordered framewise bin counts/weights plus physical areas or volumes and valid mask. Declare bin edges, units, coordinate reference and population before accumulation. Compute number or mass density per physical exposure; 2D projection uses area and 3D absolute density uses volume, not dimensionless `g_bulk`. RDF stores radial counts, shell bounds and configured reference exposure. Normalize with exactly the approved matching reference and shell volume, preserving bulk/aqueous distinction and missing support. Use chunked histograms rather than frame×atom×bin arrays. Test uniform lattice/box analytical bins, unequal volumes, shell 0–r volume, absent entity support and explicit out-of-grid behavior. Pipeline calls the kernels; statistics reads validated histogram roles and recomputes the specified quotient under paired draws.

### Displacement (#354)

```python
# analyses/displacement.py
def displacement_evidence(source: EvidenceBatch, request: MeasurementRequest,
                          *, budget_bytes: int) -> EvidenceBatch: ...
def fit_diffusion(lag_ps: NDArray[np.float64], msd_A2: NDArray[np.float64],
                  counts: NDArray[np.int64], *, fit_window_ps: tuple[float, float]) -> tuple[float | None, str]: ...
```

Accept source positions or validated compatible unwrapped/cohort evidence only. Incremental minimum image with checked box and sampling, explicitly documented domain of applicability. Store single-origin framewise mean squared lateral displacement with time/valid support. Use the existing efficient FFT mean for regular multi-origin grids, with origin count and matching convention per lag. For uncertainty, keep validated ordered origin contributions or positional evidence sufficient to derive them. Resample supported original origins or within valid source blocks only as validated, never construct origins across block joins. Process cohorts and origins in batches under budget. Fit supported common positive lags per replica in the configured interval, then mean supported replica coefficients descriptively. Use `D = 2.5 × slope` in nm²/ns for slope in Å²/ps. Report invalid lag/fit support with reason. Oracle: regular unit translation traced through a periodic face, exact squared displacement per lag, slope fixture of 4 Å²/ps → 10 nm²/ns, irregular sampling and fit-window failure.

### Derived scientific reducers (#355)

```python
# analyses/derived.py
def extract_episodes(events: EvidenceBatch, grid: FrameGrid, *,
                     gap_policy: GapPolicy) -> EpisodeTable: ...
def survival_curve(episodes: EpisodeTable,
                   duration_ps: NDArray[np.float64]) -> EvidenceBatch: ...
def restricted_mean(curve: EvidenceBatch, horizon_ps: float) -> float | None: ...
def state_conditioned_mean(states: NDArray[np.int64], values: NDArray[np.float64],
                           valid: NDArray[np.bool_], state: int) -> tuple[float | None, float | None]: ...
def paired_correlation(x: NDArray[np.float64], y: NDArray[np.float64],
                       valid: NDArray[np.bool_], *, method: Literal["pearson", "spearman"]) -> float | None: ...
```

Episodes use persistent physical target/partner identity, sampled valid support and the approved duration convention. Separate onset, duration, observed/span/gap and censor semantics. Unknown coverage breaks observation support and cannot be imputed as a detected event or no event. Keep onset-defined eligibility. KM sorts time, applies tied failures against pre-time risk, then removes censored subjects. Return supported step knots with risk/censor counts. Aggregate supported replica curves over one fixed common duration grid/horizon and membership. Integrate the step curve as a finite sum over intervals, no extrapolation. Replica-cluster bootstrap resamples curves/replicas, never episodes. Example: 2 at risk and one event at 2 ps with one censor at 4 ps gives survival 1 until 2, then 0.5 supported through 4, RMST 3 ps. Test left censor, ties, invalid gaps and no supported common horizon.

Conditional means and occupancy are distinct outputs with joint valid support. Recompute mean for requested state within each paired temporal draw and report supported populations. Correlation validates aligned linear series and rejects constant or incompatible wrapped inputs. Pearson uses covariance normalized by variances, Spearman re-ranks each sampled pair including tie ranks, and outputs per replica coefficients. Aggregate equal coefficients arithmetically for supported replica sets. Pair only same sampled time/identity in a draw. Example: labels [0,1,1], values [1,2,4], state 1 mean 3 and occupancy 2/3. Monotone inverse ranks give −1. Test missing state, ties, zero variance and randomized order. No shared-state fit, exhaustive pair discovery or block-mean substitute.

### Inference (#356)

```python
# statistics/windows.py
def supported_window(coverage: Mapping[ReplicaKey, GridCoverage],
                     requested_ps: tuple[float, float] | None, *,
                     pairing: PairingReceipt | None = None) -> WindowSupport: ...
# core/evidence_io.py
def iter_evidence(manifest: EvidenceManifest, root: Path, *, replica: ReplicaKey,
                  key: MeasurementKey, window: PhysicalWindow, groups: tuple[GroupKey, ...],
                  roles: tuple[EvidenceRole, ...], frames: FrameRange | None = None,
                  budget_bytes: int) -> Iterator[EvidenceBatch]: ...
# statistics/common.py
def draw_batches(support: WindowSupport, policy: ResamplingPolicy, *,
                 identity: CanonicalDrawKey, batch_draws: int) -> Iterator[DrawBatch]: ...
# statistics/selection.py
def occupancy_union(occupancy: Mapping[SystemKey, float | None], *,
                    threshold: float = 0.20) -> ScreenState: ...
# statistics/dispatch.py
def infer_measurement(request: MeasurementRequest, saved: Mapping[ReplicaKey, EvidenceManifest],
                      root: Path, policy: InferencePolicy, *, budget_bytes: int) -> Iterator[StatisticalRecord]: ...
# statistics/replicate_contrasts.py
def canonical_contrast(low: SystemEstimate, high: SystemEstimate,
                       draws: CanonicalDrawPlan, *, design: ContrastDesign) -> StatisticalRecord: ...
def ordered_contrast(canonical: StatisticalRecord, *, reference: SystemKey,
                     target: SystemKey) -> StatisticalRecord: ...
```

See [Bounded inference and contrast symmetry](#bounded-inference-and-exact-reversal) for read projection, draw scheduling, memory bounds, reversal transforms, supported temporal windows and numerical tests. One-replica, one-group-tile cursor ownership replaces a project-wide evidence mapping. Derived reducers that require random access use a budgeted temporary scratch representation. Project publication streams finished records.


### Reporting (#357)

```python
# config/reporting.py
def publication_plan(cfg: dict) -> dict[str, object]: ...
# reporting/prepare.py
def plan_figures(inventory: StatisticsInventory, selection: PublicationSelection) -> Iterator[FigurePlan]: ...
def prepare_figure(plan: FigurePlan, records: Iterable[StatisticalRecord],
                   annotation: AnnotationMetadata | None, *, budget_bytes: int) -> PreparedFigure: ...
# reporting/saved_products.py
def iter_statistical_records(manifest: StatisticsManifest, plan: FigurePlan, *,
                             budget_bytes: int) -> Iterator[StatisticalRecord]: ...
# reporting/render.py
def render_figure(data: PreparedFigure, *, formats: tuple[str, ...],
                  destination: Path) -> tuple[Path, ...]: ...
# reporting/production.py
def publish_project(cfg: dict, root: Path) -> None: ...
```

Define and validate plans from completed canonical records and exact selection. Key order and display labels are deterministic. Plan unavailable and screened records explicitly. Prepare sorted shared axes, masks, preserved direct contrasts, physical slices and prepared annotations. Reject ambiguous grid/identity mappings rather than infer them. Logical arrays preserve each selected record's point, CI and support. No inference, raw trajectory or scientific setting changes. Share Matplotlib primitives across family handlers and use existing transaction/book helpers. Publication stage validates all outputs and digests before atomic commit; no partial generation. Independent fixture tests verify paired input equality for combined and separate compositions, CI endpoint zero, reverse palette mapping, open missing-CI points, fully ordered directional atlas, identical stored exports, chain gap splitting, survival steps, explicit slice coordinates and plotting settings invariant under evidence/inference hashes.

### Dispatch and reusable numerical boundaries

The factory chooses a small adapter from the validated estimator ID, coordinate phase and input kind. Fused observers call the selected method. Dispatch does no numerical reduction itself. A derived reducer is invoked by the saved-evidence statistics path, rather than registered as a frame detector. The following retained references are pinned baseline declarations; moving them is allowed without rewriting equivalent numerical behavior.

| Dispatch | Kernel route, retained sources and dependencies | Reference cases |
|---|---|---|
| Contacts | Physical/atom pair/count/occupancy/neighbor/pair enrichment → `contacts/pairs.py` with `mechanisms.geometry._contacts` search and `observables.lipid_contacts.contact_matrix` where compatible. Unique neighbors/sites/partners → `coordination.py` with `observables.solvation.unique_target_solvent_pairs`. Matched composition → `enrichment.py` with `observables.lipid_enrichment.shell_fold`. Shared partner → `bridges.py` with `observables.solvation_postprocess.bridge_pair_occupancy` scientific behavior. All accept numeric indices and explicit eligibility from core/contracts. | Duplicate atom hits, physical-pair count vs multiplicity, disjoint waters, matched denominator, case with inactive species |
| H-bonds | `hydrogen_bond_triplets` owns bounded chemistry detection; baseline `FusedExtensions._setup_protein_hba`, `_setup_lipid_hba`, plus validated `interactions.lipid_hydrogen_bonds.tabulate_events` role filtering. `reduce_hydrogen_bonds` forwards qualified, deduplicated atom pairs with owner IDs to shared pair/coordination reducers for approved physical outputs. Count triplets here. Analyses H-bonds may import contacts; contacts cannot import H-bonds. | Two distinct triplets to one physical pair yield triplet count 2 and presence 1. Valid empty frame vs unverified donor chemistry |
| Geometry | `geometry_observation` routes grouped exact nearest to `nearest_distance`, using `observables.residue_membrane_distance._minimum_by_residue_hybrid`. Endpoints/orientation/torsions/axes use `mechanisms.geometry._vector`, `_angle`, `_backbone_axis` and the `calc_dihedrals` kernel used in `mechanisms.motif_environment.measure`. No episode or reporting dependencies. | Minimum outside candidate cutoff, known wrapped separation, cross-product sign, degeneracy and circular bins |
| Structure | Separate seven approved estimator IDs into alignment/RMSF, gyration/tensor, DSSP assignment and SASA/burial typed routes. RMSD reuses `observables.rmsd.compute_rmsd`. RMSF retains `observables.rmsf.Welford`, `statistics.profiles._rmsf_profile` semantics and weighted moments from its `_prepare_profile`. Gyration reuses `observables.radius_of_gyration.compute_rg` for its supported policy. DSSP reuses backend computation in `observables.dssp._run_dssp` without its IO. SASA reuses `sasa_instances`, numeric evaluation inside `sasa_residue_rows`, and exact one-to-one matched-area subtraction within `write_sasa_burial`. FreeSASA imports stay local to its submodule; neither RMSF nor assignments require it. | Weighted and unweighted tensor, full state assignments, analytic sphere, exact paired burial and nonlinear per-draw residue RMSF |
| Membrane | `membrane_observation` selects leaflet geometry, scalar thickness/APL, signed normal distance, eligible bond order. Reuse `observables.bilayer_normal.fit_local_normals`, validated numerical quantities inside `observables.membrane.membrane_metrics`, and site preparation from `observables.membrane_order.order_setup`. Numerical functions depend on core anchors/geometry and contracts; MSD route stays separate. | Flat and tilted membrane, Å² area per supported leaflet, per-molecule order weighting, missing anchor reference |
| Distributions | Cartesian 1D/2D/3D → `density.py` reuses binning from `DensityProfileAccumulator.update` and projection from `mechanisms.molecular_distributions.measure`. Radial → `rdf.py` reuses `observables.solvation_common.rdf_from_counts` and compatible `observables.solvation.aqueous_slab_density`. Shared grid/exposure contracts do not merge volumetric density with normalized radial reference. | Known bins and physical exposures, equal cell volume vs varying volumes, expected shell volume and bulk/aqueous difference |
| Displacement | Factory routes fixed-origin frame work to `displacement_evidence` using numerics from `observables.msd.msd_metrics`. Existing specialized tasks own multi-origin data access; the pure lag algorithm reuses `observables.multi_origin_msd.multi_origin_msd`, and fitting reuses `fit_multi_origin_curve`. No fitted source accepted. | Direct lag agreement, periodic minimum-image crossing, physical slope unit check and unavailable dependence evidence |
| Derived | Route episode sources through `extract_episodes` with `core.residence.sampled_episode_durations`; `survival_curve` reuses compatible risk-set equations in `observables.solvation_postprocess.kaplan_meier`. Then exact step integral for RMST. Route state and correlation matching to separate typed kernels using existing logic in `mechanisms.state_outcomes.SDC4StateOutcomes.add` and `statistics.residue_correlations.correlate_replica` where compatible. No fitted-state model or plotting imports. | Onset/censor/tied risk, absent conditional state, ranks/ties, matched blocks, differing replica support |

Proposed modified lower-level functions below expose only reused numerical responsibilities that need new shapes. Existing unchanged algorithms keep their signatures when inputs already match.

```python
# analyses/geometry.py
def signed_crossing(u: NDArray[np.float64], v: NDArray[np.float64],
                    separation: NDArray[np.float64]) -> float | None: ...
def projected_displacement(displacement: NDArray[np.float64],
                           axis: NDArray[np.float64], *, planar: bool) -> float | None: ...
# analyses/membrane.py
def projected_area(box: NDArray[np.float64], axis: int) -> float: ...
def leaflet_apl(area_A2: float, eligible_counts: NDArray[np.int64]) -> tuple[NDArray[np.float64], NDArray[np.uint8]]: ...
def grouped_ch_order(vectors: NDArray[np.float64], unit_normal: NDArray[np.float64],
                     molecule_ids: NDArray[np.int64],
                     leaflet_types: NDArray[np.int64]) -> FrameContribution: ...
# analyses/structure/gyration.py
def weighted_tensor(positions: NDArray[np.float64],
                    weights: NDArray[np.float64]) -> NDArray[np.float64]: ...
# analyses/structure/sasa.py
def group_surface_areas(areas_A2: NDArray[np.float64], group_ids: NDArray[np.int64],
                        expected_members: NDArray[np.int64]) -> FrameContribution: ...
# analyses/distributions/density.py
def weighted_cartesian_bins(positions: NDArray[np.float64], edges: tuple[NDArray[np.float64], ...],
                            weights: NDArray[np.float64] | None) -> NDArray[np.float64]: ...
# analyses/distributions/rdf.py
def radial_exposure(edges_A: NDArray[np.float64], reference_density_A3: float,
                    eligible_target_count: int) -> NDArray[np.float64]: ...
```

The geometry vectors have length 3 and Å separation; normalize axes and apply sign from the triple product. A degenerate triple product with an undefined sign is missing under the configured tolerance. APL processes two leaflets with no cross-leaflet pooling; zero eligible count marks invalid denominator. Bond arrays are `[bond,3]` with aligned bonded molecule IDs and one approved type/leaflet key per molecule. Weighted tensor uses finite coordinates and positive total weight and returns a symmetric `[3,3]` tensor in Å². Surface area grouping uses expected membership to reject partial residues, converts Å² to nm² once; lipid caller first gathers one area per bonded molecule, then computes type mean with exact counts. Cartesian positions are `[site,dimension]`; edges define result bin lengths and histogram boundaries. RDF exposure multiplies shell volume in Å³ by eligible target count and compatible number density in Å⁻³. Zero exposure invalidates that bin; it never induces observed zero density. Verify analytic projected cell area and sphere, weighted tensor trace, and explicit shell-edge volumes using existing scientific fixture boundaries described above.

## Observer and evidence lifecycle

Implement one clean observer construction and `update / flush / prune_from / finalize` lifecycle and one pipeline-owned part transaction. No legacy observer families or adapter hierarchy. No parallel observer framework, no persistent event-object hierarchy and no lifecycle-specific class required for each estimator. `FrameView`, `FrameContribution` and `EvidenceBatch` describe the data that crosses existing boundaries. The first two may be typed views or records backed by existing arrays. Only `EvidenceBatch` plus coverage/manifest is a persisted scientific shape.

| Stage | Shape and ownership | Lifetime and validity |
|---|---|---|
| Source frame view | Pipeline borrows `positions[atom,3]` Å, `box[3,3]` Å, int64 source index, int64 sample ordinal, float64 time in ps, immutable replica/topology keys and coordinate role. Fitted views refer to same grid row and explicit fit reference. | Valid only for update; observers may not retain borrowed buffers past the next frame. Source observers run before fitted mutation. MSD uses validated physical coordinates. |
| Transient detector hits | `PairHits.indices[n,2]` or `TripletHits.indices[n,3]`, integers into declared atom axes, optional `distance[n]`/angle fields. Shared only within a compatible immutable frame context. | Valid empty shape if detector succeeded with no hits. Failed detection carries missing state. Pair/triplet IDs are reduced before leaving the frame, except for explicitly authorized history or ongoing keyed episodes. |
| Frame scientific contribution | Exact run/group/role key, one sample ordinal, scientific payload `[*group,*intrinsic]`, or sparse coordinate rows with matching values. Includes eligible masks, denominator roles and observation-state codes. SASA alone has one residue axis; pairwise occupancy can use a sparse true-presence vector with attested coverage. | No independent time-axis arrays and no filesystem writes. Event zero, absent population, invalid denominator and missing observation remain distinct. Type/count overflow and invalid support are checked before append. |
| Observer accumulator | Observer owns bounded arrays of frame contributions, categorical/physical axis refs, and only minimal cross-frame reducer/checkpoint state. Supports membership as separate immutable metadata or approved dynamic eligibility per frame. | Update copies or reduces values before borrow ends. `flush(part)` hands off one time-first batch per role, with frame ordinals and coverage. Budget cap can trigger an earlier flush; no all-trajectory buffer. Stateful episode extraction checkpoints unresolved runs and last valid observations. |
| Committed scientific evidence | Pipeline writer validates `EvidenceBatch` keyed by replica/request/role. Dense `[frame,*group,*intrinsic]`, sparse unique `[n,1+number_of_axes]` int64 coordinates with `values[n]`; shared timeline lookup. Frame grid owned once by replica and phase, axis identities owned by validated topology/run table. | Writer stages typed parts and records schema/digests. Commit all referenced parts and checkpoint metadata as one recoverable boundary only after validation. Finalize reconciles expected ordinal coverage, status and role digests, then publishes complete manifest. |
| Saved readers | `iter_evidence` accepts explicit replica, key, group, window, roles and bounded stripe. No runtime trajectory. | Readers see only committed generation receipts. Missing committed part is error; scientific missingness remains data and cannot be healed by a missing-file interpretation. |

The historical observer code is a reference only. Accumulate bounded frame contributions; flush typed batches without filesystem writes in scientific observers. Validate actual replica, topology/binding, role, sampled ordinal/time coverage and required key completeness before committing; reconcile across parts before publishing a complete manifest. Reuse accepted #359 encoding/decoder and suitable core checkpoint primitives. Use one recovery inventory, preserve committed siblings, and resume only unfinished keys. A completed cache hit opens no trajectory. No permanent codec default is chosen here; explicit staging encoding is allowed. Demonstrate source and fitted phases, positive evidence commit and canonical missing-only replay with small synthetic observers before #360.

The exact Parquet/NPY/NPZ choice, chunk shapes and replay cost remain benchmark decisions. Missing sparse values can represent measured zero only for an explicitly attested, eligible, successfully processed identity and frame. An unobserved identity stays unobserved even when the sparse array has no entries.

## Bounded inference and exact reversal

### Inputs and ownership

The current saved readers project parts or columns in selected paths, but `statistics/windows.py::matched_grid` reads every replica grid and demands identical trimmed timestamps. Existing `common._hierarchical` and `_hierarchical_difference` stack arrays and the paired implementation draws within-replica indexes separately. These are baseline behavior, not the proposed data-access boundary.

`core/evidence_io.py::iter_evidence` is the projected reader used by statistics and opt-in diagnostics. It consumes one validated manifest snapshot and exact replica, measurement key, physical interval, group slice, evidence roles and optional ordinal frame range. It yields immutable read leases over bounded column/row batches. Decoder buffers count against the same budget as in-flight batches; consumers finish or explicitly copy before advancing. Cache indexes/receipts, not all values. The caller chooses group tiles and frame stripes, checks projected allocation and can narrow either before opening data. An unsupported projection fails with a capability reason rather than silently loading a whole project. `infer_measurement` consumes manifest receipts, not a mapping of in-memory evidence arrays. Publish numerical records incrementally to staging. Statistic code receives validated products and never opens a trajectory.

### Time alignment and resampling

- **Independent replicas.** Intersect manifest-backed physical coverage intervals for the intended replica cohort and requested interval. Use each replica's actual included sample ordinals and validated cadence to construct temporal blocks. Endpoints, time units and sample compatibility must be valid for the estimator. For example, [0,2,4,…,100] ps and [1,3,5,…,99] ps intersect over [1,99] ps. Their independent retained timestamps differ and neither sequence is interpolated. Record the actual selected samples and duration/coverage separately. Apply approved irregular-spacing, gap and minimum-support rules; matching endpoints alone does not establish usable block support.
- **Synchronous inputs within a replica.** SASA reference and environment, state/outcome, and paired observable inputs require one-to-one frame/identity alignment, valid exact correspondence and jointly resampled roles. Where physical comparisons require a common grid, such as matched MSD lags or spatial axes, validate that grid explicitly. This is distinct from trimming independent replica time windows.
- **Genuine paired conditions.** An explicit validated one-to-one independent-unit map is required. Jointly draw matched units. If the estimator has physically synchronous paired observations, verify the frame pairing and reuse temporal draw indices. If pairing is at the replica level only, temporal draws use their own sample grids conditional on that pair, then compute the direct difference for the selected pair. Matching names alone provide neither kind of pairing. Reject incompatible temporal pairing rather than invent a map.

Use a canonical unordered system-pair key sorted by immutable identities, plus definition, ordered scientific axes, time/coverage fingerprint, method, pairing identity and declared seed. A canonical draw coordinate is `(draw ordinal, occurrence, system slot, replica ID, temporal role)`. Order controls display only. For synchronous roles share the same temporal index. Counter-coordinate or deterministically seekable RNG preserves batch, worker and direction invariance. Reuse validated contiguous start/weight arithmetic but do not seed with the requested direction or batch number.

Calculate one canonical direct distribution `d = aggregate(high) − aggregate(low)`. For linear reversal, emit point `−d_point` and swapped negated bounds `[-upper, -lower]` from the same completed record. The underlying reverse draw, if needed, is `−d[j]` on the same draw ordinal. Reuse p/q only when the corresponding hypothesis is invariant, such as the identical two-sided family and adjusted test. A directional alternative must be relabeled/recomputed from the same valid test distribution. Support and screening do not change with orientation.

For circular contrasts, wrap each direct draw into the declared period and lift residuals into a continuous interval around the canonical point. Project the resulting arc back using center, ordered offsets and wrap flag. Reverse by symmetry: center `wrap(-center)`, offsets `[-upper_offset,-lower_offset]`. Recompute display wrap metadata. A half-period point is its own modular inverse. A result whose distribution cannot establish a unique supported arc gets a point when defined and explicit unsupported uncertainty. Exchanging endpoints on the wrapped display axis is insufficient.

### Representative pairwise workload

Use 2 conditions × 6 replicas × 20,000 frames × 100,000 pair identities. Dense `uint8` presence alone is 24 billion bytes (22.35 GiB). All temporal draws for all groups would exceed that. Screening precedes temporal drawing:

1. For each ordered group tile, stream one replica and a frame stripe at a time. Reduce observed event and eligible counts per group in integer accumulators. For wholly covered zero, sparse omissions contribute zero presence with valid eligibility. Keep missing versus absent coverage separately. Emit per-replica and equal-replica unrounded system occupancy, points and ordered contrasts to staged rows for **every** identity. Use exact rational comparison where the estimator supplies integer denominators; never threshold formatted values. If any compatible system qualifies at ≥0.20, retain the pair inference route for all supported sides including measured zero. Otherwise record confirmed screened status only when the needed support is known. No bootstrap for screened identities.
2. For surviving tiles, cap working memory per worker. A reference schedule uses 256 groups, 20,000 frame ordinals per replica, 32 draw weights per batch, 10,000 total draws and a provisional 128 MiB worker budget. One dense presence/eligibility slab is 9.77 MiB, one `uint32[32,20000]` weights bank 2.44 MiB, and one `float64[32,256]` numerator or denominator 64 KiB. Decode each replica into that single bounded slab or narrower stripes. Reduce the same role-mask weighted numerator and denominator over each draw; do not create a draw × frame × group cube. For stripes, retain only accumulating sums while traversing each draw's original ordinal runs. Nonlinear kernels reserve role-specific sufficient stats or fall back to a narrower tile or bounded spooling when that statistic needs matched inputs. Full residue/episode arrays are not stacked across replicas.
3. Use deterministic local scratch or repeated projected scans. One option is to spill a capped tile of per-replica temporal contributions by draw ordinal, at most 12 × 10,000 × 256 × 8 = 245,760,000 bytes for this tile, with a hard scratch quota. Read one draw batch / one replica contribution at a time and accumulate the chosen cluster replicates. Resolve system and canonical direct contrast output distributions one at a time. A `float64[10000,256]` tile is 19.53 MiB. Reserve budget for decoder, masks, index work and quantile scratch, then shrink if total would exceed cap. Scratch is disposable and bounded independently of RAM. Extents with insufficient memory or scratch fail preflight for that tile with an explicit reason.
4. Compute exact requested empirical percentiles per group from all valid draws, with the specified linear interpolation of neighboring order statistics. Use in-memory partition in one budgeted output tile or an exact external sorted-run merge if even narrower tiles cannot fit policy. Keep finite draw counts and require configured support. Do not average tile percentiles or use approximate sketches to silently change endpoints. Stage emitted records and release corresponding scratch. Reverse output uses the canonical record transformation. Publish after manifest/receipt recheck.

Apply the same scheduling idea to spatial coordinates, paired sufficient statistics and replica survival curves, with estimator-specific reduction inside draws. For nonlinear RMSF use sampled first and second moments before residue aggregation. For MSD retain allowed ordered contributions without artificial joins. For conditional/rank statistics retain valid exact pairings; when a reducer cannot fit its smallest valid tile with bounded scratch, record unsupported inference. Layout/codec, row-group choice, temporary spill behavior and effective budgets require #349/#356 benchmark acceptance. No storage format or measured throughput is implied.

### Independent acceptance cases

Reverse compatible comparisons must share a draw key and give exact sign/bound symmetry regardless of worker count, tile and batch width. Test independent off-phase regular grids over a common interval, unsupported gaps, same-replica mismatched joins, validated replica pairing with independent cadences and synchronous frame pairing. For circular contrasts test points near ±180°, a wrapped interval and half-period equivalence. For pairwise memory test a fixture with legitimate zero, absent population, a value immediately below 0.20 and an exactly qualifying system. Compare streamed points and each exact endpoint against untiled draws on a small fixture, then measure RSS/bytes/call counts on a larger fixture. Budget ownership is a downstream acceptance gate.

## Reporting architecture

Use the existing catalog and production transaction. Replace the main numerical and rendering dispatch with one derived plan keyed by canonical shape and exact record identities. Display configuration is supplied only to figure planning and preparation. It cannot change the measurement fingerprint, inference request, point support or evidence retention.

| Family | Layout and order | Shared scale and uncertainty |
|---|---|---|
| Scalar | One estimator and selection or a named, ordered cohort of related scalar members. Combine compact absolute small multiples with ordered contrast forest blocks. Separate mode renders one composition per member. Compatible unassigned members fall back to separate. | Separate axes for incompatible units. Identical/reversed ordered contrasts keep source values. Position intervals at exact estimates and bounds. |
| Categorical | Ordered metadata categories and system panels at matched scale. Use point/interval comparisons for overlapping groups. Composition only when categories are exhaustive and mutually exclusive by contract. | Reference one for absolute enrichment, zero for contrasts. Missing categories remain unavailable. |
| Spatial/sequential | Separate coordinated chains for residue profiles. Break curve and band at missing position, sequence gap or chain boundary. DSSP profiles use configured state recoding of full assignments upstream. Descriptive state annotation regions contain at least four contiguous residues. Intrinsic lag and episode duration remain baseline axes. For 2D use matched maps. For 3D select configured physical slice coordinates on each orthogonal axis. | Shared grid/extent/aspect and pointwise bands or supported intervals. Kaplan–Meier is a step plot. A slice selects saved coordinates and inherits cell uncertainty. Integrated projections require a separately computed saved statistic. |
| Pairwise | Complete aligned matrices per condition and ordered contrast. Retain directional axes for directional targets and mirror values only where the definition is undirected and equivalence established. Optional ordered, sparse two-group/two-system connections preserve intra/intergroup layout. | Absolute occupancy 0–100%, correlation −1…1. Shared magnitudes and contrast zero-centered diverging scale. Distinct measured zero, screened, missing and unsupported CI. Support markers/companion panels never replace continuous effect sizes. |

The exact approved SDC4 palette is `#006971` teal, `#AA4B26` rust, `#9EAFB6` gray and `#FAF9F7` midpoint. A supported contrast point and interval use the positive or negative ordered condition color only if its entire interval strictly excludes zero. An endpoint of zero is inclusive and uses gray. Missing CI has an open gray point with no segment. For reversed ordering swap the direction-to-condition mapping along with the record's sign. Heatmaps and connectivity keep quantitative encodings and separate uncertainty markers. For connectivity, line width uses the larger of the two supported absolute nonnegative estimates. Within-group short arcs above, long arcs below the sequence track and intergroup paths between the tracks. The default occupancy direction-neutral threshold is an absolute difference of at most ten percentage points. Other estimators require native-unit rules. Never add unmeasured pairs.

Named composition configuration validates exact member keys, rejects ambiguous repeats and incompatible windows/axes, and changes only layout. Separate ordered panels keep provenance. Reuse existing `labels`, `prototype_draw`, `statistical_tables` and sequence annotation primitives where their numeric and visual behavior satisfies the target. Annotate domain, attachment and motif features using validated residue correspondence. Renderers receive no trajectory, reducer or saved raw path.

### Planning, exports and recovery

1. Read the complete statistics manifest and verify source receipts. Resolve every requested applicable record group, including explicit unavailable reasons and screened identities. Derive canonical IDs from scientific key, ordered comparison, family and named composition. Use deterministic escaped stems plus identity digest to prevent collisions.
2. Prepare ordered axes and align only exact identities. Materialize presentation views within a bounded panel budget. Preserve scientific masks and direct numerical row pointers. Render related matrices before pagination.
3. Write PDF/SVG/PNG in the requested formats and one consolidated scientific table inventory. Exact numerical exports copy canonical records and support fields, with labeled display-unit conversions used only on plots.
4. Stage figures, files and manifest under the catalog transaction. Compare matching receipts before reusing outputs. Verify digests and input generation again before commit. Failure, changed input or conflict keeps the prior committed generation recoverable. Readers reject incomplete attempts as current.

Opt-in scalar histories select exact estimator, named run, group and saved replica time keys. Selected higher-dimensional views require explicit identities plus sufficient existing evidence. Keep these products in a separate diagnostic selection. Fit histories, replica plots, QC and native site detail are diagnostic by default. Single-origin MSD is never a baseline; multi-origin MSD lag and survival duration remain baseline. No trajectory access even for optional renderer paths in this design.

Protein RMSD, glycan Rg, membrane thickness and small molecule vector orientation use the same scalar plan with different quantities and axes labels. Protein or sugar SASA shares the residue profile layout with optional chain panels. A bonded lipid-type SASA request uses categorical composition with population coverage. Arbitrarily many compatible systems use canonical planned comparisons, with statistical support determined upstream by replica inputs. No species or protein-specific plotting function is required. Use the approved §2, #320–#322 accepted compositions and available Aim 1 examples as visual-review references at #357. This design does not establish rendered figure parity.

### Final reporting owners

`saved_products.py` absorbs the bounded saved-product session and source-digest primitives from `prototype_data.py`. `prepare.py` owns exact plans and axes/identity joins. `render.py` owns family primitives and the palette, reusing compatible parts of `prototype_draw.py`. `temporal_review.py` owns explicitly selected saved diagnostic histories. `statistical_tables.py` and `table_reports.py` own exact table and book layout. `catalog.py` and `production.py` retain the receipt-safe transaction. Extract only useful rendering primitives; implement one catalogue directly, with no legacy renderer dispatch.

### Adversarial review refinements

Keep `prepare.py` and `render.py` as separate cohesive modules with family-local functions. The preparation boundary owns exact joins, support masks, axis order and full-composition limits; the drawing boundary consumes prepared slices and owns no normalization or CI calculation. Both reuse the same four-family grammar. Split into family files only if a future independent dependency, complex algorithm or test boundary warrants it. A named composition of already supported records changes display YAML, not a dispatch table.

Plan from manifest inventory metadata, then project values per exact plan. For a large atlas, make a deterministic bounded pass over the selected records for shared axes and scale, then render ordered tiles from the same immutable receipt and scale. Streams may be reopened or spooled under the publication budget; no whole-project materialization. Do not derive missing numeric results in `prepare.py`. In particular, old `prototype_data.py::contrast` is not a reusable inference owner. Reuse the verified saved-product reading/session code, labels and compatible drawing primitives. The latest and only publication transaction is `production.publish_project → catalog.publish_catalog`; diagnostics attach to that transaction through explicit selection and already available saved inputs.

## Estimator pathways

Proposed identifiers are review keys until #349 accepts the contract. Every request passes through the validated named-run configuration, exact evidence contract, saved-only inference and publication selection. Measurement and saved evidence may use different resolution. All applicable contrasts are direct ordered B minus A using compatible independent or genuinely paired units, with circular differences when required. Screened pairs keep unfiltered points. Support gates apply to every interval. Physical layout is provisional.

### Contacts

#### 16 Composition enrichment

`composition_enrichment` → `analyses/contacts/enrichment.py::reduce_composition` (#350).
**Selection and observation.** Molecular type, region, optional leaflet. Type × region × leaflet as applicable. Units Fold. Local mole fraction / explicitly matched local or global reference mole fraction.
**Evidence.** `matched_composition_counts`. Matched local counts, reference availability and support.
**Inference.** Local mole fraction divided by matched reference mole fraction. Joint moving blocks of the paired numerators, denominators or exposures. Recompute the specified ratio/weighting. Equal-replica aggregation of supported estimates under the estimator-specific rule. Direct compatible ordered contrasts and pointwise uncertainty when supported.
**Publication.** Type comparison. Optional Population and exposure history. Approved shape: Categorical.
**Validation.** Validate reference population and coverage. Reuse [`observables/lipid_enrichment.py:shell_fold`](https://github.com/MarionQL/MDscope/blob/3ae46b28322f420200ebf3546be07ba1a8fb24b1/src/mdscope/observables/lipid_enrichment.py#L39).

#### 17 Contact count

`contact_count` → `analyses/contacts/pairs.py::reduce_pairs` (#350).
**Selection and observation.** Residue × residue, residue × lipid type or lipid type × lipid type; other compatible entity axes explicitly configured. Approved physical entity pair/group × frame. Units Pairs. Mean distinct eligible physical entity pairs per frame; binary individual-pair mean equals occupancy.
**Evidence.** `physical_pair_count`. Distinct grouped pair count and eligible pair/time coverage.
**Inference.** Mean distinct pairs with supported zeros. Ordered moving blocks and equal independent replicas. Equal-replica aggregation of supported estimates under the estimator-specific rule. Direct compatible ordered contrasts and pointwise uncertainty when supported.
**Publication.** Pair atlas. Optional Selected pair-count history. Approved shape: Pairwise.
**Validation.** Validate configurable cutoff, identity and exclusions. Reuse [`observables/lipid_contacts.py:contact_matrix`](https://github.com/MarionQL/MDscope/blob/3ae46b28322f420200ebf3546be07ba1a8fb24b1/src/mdscope/observables/lipid_contacts.py#L24).

#### 18 Atom-pair contact count

`atom_pair_contact_count` → `analyses/contacts/pairs.py::reduce_pairs` (#350).
**Selection and observation.** Residue × residue, residue × lipid type or lipid type × lipid type; compatible axes configurable. Approved identity pair × frame. Units Atom pairs. Mean count of distinct qualifying atom pairs grouped by requested identity pair; not physical entity-pair count.
**Evidence.** `atom_pair_count`. Distinct atom-pair multiplicity at target grouping; eligible grid.
**Inference.** Mean distinct qualifying atom pairs. Ordered moving blocks and equal independent replicas. Equal-replica aggregation of supported estimates under the estimator-specific rule. Direct compatible ordered contrasts and pointwise uncertainty when supported.
**Publication.** Pair atlas. Optional Selected atom-contact diagnostics. Approved shape: Pairwise.
**Validation.** Validate distinct atom pair counting, exclusions and lipid-type population interpretation. Reuse [`mechanisms/geometry.py:_contacts`](https://github.com/MarionQL/MDscope/blob/3ae46b28322f420200ebf3546be07ba1a8fb24b1/src/mdscope/mechanisms/geometry.py#L151).

#### 19 Contact neighbors per entity

`contact_neighbors_per_entity` → `analyses/contacts/pairs.py::reduce_pairs` (#350).
**Selection and observation.** Reference entity type × partner type (directional). Directed reference type × partner type. Units Entities/entity. Mean per-frame contacting neighbors per eligible reference entity; C_AB / N_A for disjoint types, 2*C_AA / N_A for identical types.
**Evidence.** `incidence_population`. Distinct pair incidences and eligible reference population.
**Inference.** Frame C_AB/N_A or 2C_AA/N_A. Joint moving blocks of the paired numerators, denominators or exposures. Recompute the specified ratio/weighting. Equal-replica aggregation of supported estimates under the estimator-specific rule. Direct compatible ordered contrasts and pointwise uncertainty when supported.
**Publication.** Directional pair atlas. Optional Denominator and neighbor history. Approved shape: Categorical or pairwise.
**Validation.** Validate disjoint or identical populations; reject ambiguous overlaps. Reuse [`observables/lipid_contacts.py:contact_matrix`](https://github.com/MarionQL/MDscope/blob/3ae46b28322f420200ebf3546be07ba1a8fb24b1/src/mdscope/observables/lipid_contacts.py#L24).

#### 20 Contact-pair enrichment

`contact_pair_enrichment` → `analyses/contacts/pairs.py::reduce_pairs` (#350).
**Selection and observation.** Entity type × entity type, optional leaflet. Entity type pair × optional leaflet. Units Fold. Observed contact share / possible-pair share.
**Evidence.** `observed_possible_pairs`. Observed/possible counts and matching total populations.
**Inference.** Recompute observed share divided by possible share. Joint moving blocks of the paired numerators, denominators or exposures. Recompute the specified ratio/weighting. Equal-replica aggregation of supported estimates under the estimator-specific rule. Direct compatible ordered contrasts and pointwise uncertainty when supported.
**Publication.** Pair enrichment atlas. Optional Pair/exposure history. Approved shape: Pairwise.
**Validation.** Validate eligible pair population and zero/undefined denominators. Reuse [`observables/lipid_contacts.py:contact_matrix`](https://github.com/MarionQL/MDscope/blob/3ae46b28322f420200ebf3546be07ba1a8fb24b1/src/mdscope/observables/lipid_contacts.py#L24).

#### 21 Contact occupancy

`contact_occupancy` → `analyses/contacts/pairs.py::reduce_pairs` (#350).
**Selection and observation.** Residue × residue, residue × molecular type or molecular type × molecular type; no coarser pair axes. Approved residue or molecular-type pair. Units Fraction. Fraction of eligible sampled frames with any qualifying contact; individual-pair binary mean equals occupancy.
**Evidence.** `eligible_presence`. Frame qualifying presence and eligible pair/time coverage.
**Inference.** Mean binary presence; screen after aggregation. Ordered moving blocks and equal independent replicas. Equal-replica aggregation of supported estimates under the estimator-specific rule. Direct compatible ordered contrasts and pointwise uncertainty when supported.
**Publication.** Occupancy atlas. Optional Selected event and occupancy histories. Approved shape: Pairwise.
**Validation.** Validate configurable cutoff, entity identity and exclusions. Reuse [`mechanisms/geometry.py:_contacts`](https://github.com/MarionQL/MDscope/blob/3ae46b28322f420200ebf3546be07ba1a8fb24b1/src/mdscope/mechanisms/geometry.py#L151).

#### 27 Connected partner fraction

`connected_partner_fraction` → `analyses/contacts/coordination.py::reduce_coordination` (#350).
**Selection and observation.** Selection, residue or molecular type; approved residue/type pair when pairwise. Target/union × eligible partner group. Units Fraction. Mean per-frame fraction of eligible partners connected by selected contact criterion.
**Evidence.** `connected_population`. Unique connected partner counts and corresponding eligible counts.
**Inference.** Mean per-frame fraction with eligibility. Joint moving blocks of the paired numerators, denominators or exposures. Recompute the specified ratio/weighting. Equal-replica aggregation of supported estimates under the estimator-specific rule. Direct compatible ordered contrasts and pointwise uncertainty when supported.
**Publication.** Profile or pair atlas. Optional Selected partner fraction history. Approved shape: Scalar, categorical, spatial or sequential or pairwise.
**Validation.** Validate partner denominator and union vs population mean. Reuse [`mechanisms/geometry.py:_contacts`](https://github.com/MarionQL/MDscope/blob/3ae46b28322f420200ebf3546be07ba1a8fb24b1/src/mdscope/mechanisms/geometry.py#L151).

#### 28 Residue occlusion

`residue_occlusion` → `analyses/contacts/coordination.py::reduce_coordination` (#350).
**Selection and observation.** Residue × partner category or residue. Residue × partner group or union. Units Fraction. Mean unique contacted target atoms / eligible selected target atoms.
**Evidence.** `touched_eligible_sites`. Distinct contacted sites, eligible site denominator and residue/time coverage.
**Inference.** Mean per-frame contacted-site fraction. Joint moving blocks of the paired numerators, denominators or exposures. Recompute the specified ratio/weighting. Equal-replica aggregation of supported estimates under the estimator-specific rule. Direct compatible ordered contrasts and pointwise uncertainty when supported.
**Publication.** Residue profile or pair atlas. Optional Selected residue histories. Approved shape: Pairwise or spatial or sequential.
**Validation.** Validate atom eligibility, exclusions and union. Reuse [`mechanisms/residue_occlusion.py:temporal_residue_occlusion_profiles`](https://github.com/MarionQL/MDscope/blob/3ae46b28322f420200ebf3546be07ba1a8fb24b1/src/mdscope/mechanisms/residue_occlusion.py#L109).

#### 29 Coordination count

`coordination_count` → `analyses/contacts/coordination.py::reduce_coordination` (#350).
**Selection and observation.** Individual target or selected union × partner type; residue × molecular type. Target residue/sugar or explicit union × partner species. Units Entities. Mean distinct contacting partner entities within specified cutoff per target or union.
**Evidence.** `unique_partner_count`. Frame distinct partners at declared grouping and support.
**Inference.** Mean qualifying unique counts without summing shared partners. Ordered moving blocks and equal independent replicas. Equal-replica aggregation of supported estimates under the estimator-specific rule. Direct compatible ordered contrasts and pointwise uncertainty when supported.
**Publication.** Residue/type profile. Optional Selected coordination histories. Approved shape: Scalar, categorical, spatial or sequential or pairwise.
**Validation.** Validate selected site chemistry, entity identity and target union. Reuse [`observables/solvation.py:unique_target_solvent_pairs`](https://github.com/MarionQL/MDscope/blob/3ae46b28322f420200ebf3546be07ba1a8fb24b1/src/mdscope/observables/solvation.py#L212).

#### 30 Normalized coordination count

`normalized_coordination_count` → `analyses/contacts/coordination.py::reduce_coordination` (#350).
**Selection and observation.** Target group, type or residue/sugar position × coordinating species. Target grouping × coordinating species. Units Entities/site. Mean per-frame unique partner count / eligible selected target-site count.
**Evidence.** `partner_site_count`. Matched unique partner and eligible site counts.
**Inference.** Mean of frame ratios; absent site support missing. Joint moving blocks of the paired numerators, denominators or exposures. Recompute the specified ratio/weighting. Equal-replica aggregation of supported estimates under the estimator-specific rule. Direct compatible ordered contrasts and pointwise uncertainty when supported.
**Publication.** Residue/type profile. Optional Site count and coordination history. Approved shape: Scalar, categorical or spatial or sequential.
**Validation.** Validate site denominator and weighting. Reuse [`observables/solvation.py:unique_target_solvent_pairs`](https://github.com/MarionQL/MDscope/blob/3ae46b28322f420200ebf3546be07ba1a8fb24b1/src/mdscope/observables/solvation.py#L212).

#### 31 Coordination occupancy

`coordination_occupancy` → `analyses/contacts/coordination.py::reduce_coordination` (#350).
**Selection and observation.** Target group, type or residue/sugar position × coordinating species. Target × species, explicit average for populations. Units Fraction. Fraction of eligible frames with any partner per target; explicit mean of target occupancies for population grouping.
**Evidence.** `eligible_presence`. Frame presence/count and target-resolved coverage.
**Inference.** Mean binary presence per target, then specified population weighting. Ordered moving blocks and equal independent replicas. Equal-replica aggregation of supported estimates under the estimator-specific rule. Direct compatible ordered contrasts and pointwise uncertainty when supported.
**Publication.** Occupancy profile. Optional Selected presence history. Approved shape: Scalar, categorical or spatial or sequential.
**Validation.** Validate target vs population support. Reuse [`observables/solvation.py:unique_target_solvent_pairs`](https://github.com/MarionQL/MDscope/blob/3ae46b28322f420200ebf3546be07ba1a8fb24b1/src/mdscope/observables/solvation.py#L212).

#### 32 Shared-entity bridge occupancy

`shared_entity_bridge_occupancy` → `analyses/contacts/bridges.py::bridge_presence` (#350).
**Selection and observation.** Target pair; bridging species as grouping. Target pair × identical bridge partner species. Units Fraction. Fraction of eligible frames with same partner entity contacting both targets; optional chemical qualification.
**Evidence.** `eligible_shared_presence`. Frame same-partner presence with chemistry, eligibility and coverage.
**Inference.** Mean valid shared-partner presence. Ordered moving blocks and equal independent replicas. Equal-replica aggregation of supported estimates under the estimator-specific rule. Direct compatible ordered contrasts and pointwise uncertainty when supported.
**Publication.** Bridge atlas. Optional Selected bridge histories. Approved shape: Pairwise.
**Validation.** Validate bridge chemistry and event identity. Reuse [`observables/solvation_postprocess.py:bridge_pair_occupancy`](https://github.com/MarionQL/MDscope/blob/3ae46b28322f420200ebf3546be07ba1a8fb24b1/src/mdscope/observables/solvation_postprocess.py#L360).

### Hydrogen Bonds

#### 22 Hydrogen-bond occupancy

`hydrogen_bond_occupancy` → `analyses/hydrogen_bonds.py::reduce_hydrogen_bonds` (#351).
**Selection and observation.** Residue × residue, residue × molecular type or molecular type × molecular type; no coarser pair axes. Approved residue/type pair after triplet collapse. Units Fraction. Fraction of eligible frames with any qualifying H-bond.
**Evidence.** `eligible_presence`. Frame grouped OR and supported zero coverage.
**Inference.** Mean physical-pair presence. Ordered moving blocks and equal independent replicas. Equal-replica aggregation of supported estimates under the estimator-specific rule. Direct compatible ordered contrasts and pointwise uncertainty when supported.
**Publication.** Occupancy atlas. Optional Selected event histories. Approved shape: Pairwise.
**Validation.** Validate chemical roles, cutoff and exclusions. Reuse [`interactions/lipid_hydrogen_bonds.py:tabulate_events`](https://github.com/MarionQL/MDscope/blob/3ae46b28322f420200ebf3546be07ba1a8fb24b1/src/mdscope/interactions/lipid_hydrogen_bonds.py#L32).

#### 23 Hydrogen-bond count

`hydrogen_bond_count` → `analyses/hydrogen_bonds.py::reduce_hydrogen_bonds` (#351).
**Selection and observation.** Residue or molecular-type participation profile, or pair of such identities. Selected target/participation group or pair. Units Bonds. Mean distinct qualifying triplets per frame for requested grouping; count each triplet once within a group or pair.
**Evidence.** `triplet_count`. Distinct frame triplet counts and complete eligibility.
**Inference.** Mean qualifying triplets with validated roles. Ordered moving blocks and equal independent replicas. Equal-replica aggregation of supported estimates under the estimator-specific rule. Direct compatible ordered contrasts and pointwise uncertainty when supported.
**Publication.** Count profile or pair atlas. Optional Selected triplet history. Approved shape: Scalar, categorical, spatial or sequential or pairwise.
**Validation.** Validate distinct triplet identity, chemical roles and exclusions. Reuse [`statistics/hbond_profiles.py:hbond_profiles`](https://github.com/MarionQL/MDscope/blob/3ae46b28322f420200ebf3546be07ba1a8fb24b1/src/mdscope/statistics/hbond_profiles.py#L21).

#### 24 Unique H-bonded partner count

`unique_hbonded_partner_count` → `analyses/hydrogen_bonds.py::reduce_hydrogen_bonds` (#351).
**Selection and observation.** Selection union, residue, molecular type or approved residue/type pair. Target or explicit union × partner type. Units Entities. Mean unique H-bonded partner entities per target or union; explicit per-entity mean for population grouping.
**Evidence.** `unique_partner_count`. Ordered unique partner count, owner mapping and valid support.
**Inference.** Union unique partners or declared equal-entity mean. Joint moving blocks of the paired numerators, denominators or exposures. Recompute the specified ratio/weighting. Equal-replica aggregation of supported estimates under the estimator-specific rule. Direct compatible ordered contrasts and pointwise uncertainty when supported.
**Publication.** Participation profile or pair atlas. Optional Partner history. Approved shape: Scalar, categorical, spatial or sequential or pairwise.
**Validation.** Validate distinct partner identities and explicit union vs population mean. Reuse [`interactions/lipid_hydrogen_bonds.py:tabulate_events`](https://github.com/MarionQL/MDscope/blob/3ae46b28322f420200ebf3546be07ba1a8fb24b1/src/mdscope/interactions/lipid_hydrogen_bonds.py#L32).

#### 25 H-bonds per reference entity

`hbonds_per_reference_entity` → `analyses/hydrogen_bonds.py::reduce_hydrogen_bonds` (#351).
**Selection and observation.** Reference population with selected partner group or type × type (directional). Directional reference-group × partner group. Units Bonds/entity. Mean per-frame H_AB / N_A for disjoint types; 2*H_AA / N_A for identical intermolecular types.
**Evidence.** `triplet_population`. Triplet multiplicity, distinct group identity and paired eligible reference counts.
**Inference.** Recompute bonds per eligible reference with self convention. Joint moving blocks of the paired numerators, denominators or exposures. Recompute the specified ratio/weighting. Equal-replica aggregation of supported estimates under the estimator-specific rule. Direct compatible ordered contrasts and pointwise uncertainty when supported.
**Publication.** Directional pair atlas. Optional Denominator and count history. Approved shape: Scalar, categorical or pairwise.
**Validation.** Validate eligible reference denominator and disjoint/identical populations. Reuse [`interactions/lipid_hydrogen_bonds.py:tabulate_events`](https://github.com/MarionQL/MDscope/blob/3ae46b28322f420200ebf3546be07ba1a8fb24b1/src/mdscope/interactions/lipid_hydrogen_bonds.py#L32).

#### 26 H-bonded neighbors per entity

`hbonded_neighbors_per_entity` → `analyses/hydrogen_bonds.py::reduce_hydrogen_bonds` (#351).
**Selection and observation.** Reference population with selected partner group or type × type (directional). Directional reference entity type × partner type. Units Entities/entity. Mean number of distinct H-bonded neighbors per reference entity.
**Evidence.** `incidence_population`. Deduplicated connected incidences and eligible reference population.
**Inference.** Mean unique neighbors per reference; exclude triplet multiplicity. Joint moving blocks of the paired numerators, denominators or exposures. Recompute the specified ratio/weighting. Equal-replica aggregation of supported estimates under the estimator-specific rule. Direct compatible ordered contrasts and pointwise uncertainty when supported.
**Publication.** Directional pair atlas. Optional Selected incidence history. Approved shape: Scalar, categorical or pairwise.
**Validation.** Validate shared geometric neighbor reducer and eligibility. Reuse [`observables/lipid_contacts.py:contact_matrix`](https://github.com/MarionQL/MDscope/blob/3ae46b28322f420200ebf3546be07ba1a8fb24b1/src/mdscope/observables/lipid_contacts.py#L24).

### Geometry

#### 02 Orientation relative to reference

`orientation_relative_to_reference` → `analyses/geometry.py::geometry_observation` (#352).
**Selection and observation.** Selected vector/axis and reference vector/normal. Ordered selection vector × reference. Units ° or dimensionless. Mean angle to reference (default); explicit axial or directed convention; cosine selectable.
**Evidence.** `vector_reduce`. Frame angle or cosine, convention and validity.
**Inference.** Mean configured axial/directed angle or cosine. Ordered moving blocks and equal independent replicas. Equal-replica aggregation of supported estimates under the estimator-specific rule. Direct compatible ordered contrasts and pointwise uncertainty when supported.
**Publication.** Selection scalar. Optional Vector-angle history. Approved shape: Scalar.
**Validation.** Validate axis construction and angular reduction. Reuse [`mechanisms/geometry.py:_angle`](https://github.com/MarionQL/MDscope/blob/3ae46b28322f420200ebf3546be07ba1a8fb24b1/src/mdscope/mechanisms/geometry.py#L107), [`mechanisms/geometry.py:_vector`](https://github.com/MarionQL/MDscope/blob/3ae46b28322f420200ebf3546be07ba1a8fb24b1/src/mdscope/mechanisms/geometry.py#L97).

#### 03 Signed axis crossing angle

`signed_axis_crossing_angle` → `analyses/geometry.py::geometry_observation` (#352).
**Selection and observation.** Ordered pair of compatible molecular axes. Ordered axis pair. Units °. Mean signed crossing angle using ordered axes and documented handedness.
**Evidence.** `circular_angle`. Frame signed angle, degeneracy mask and fixed order.
**Inference.** Circular mean/contrast on supported draws. Moving blocks and circular means/differences with appropriate support. Equal-replica aggregation of supported estimates under the estimator-specific rule. Direct compatible ordered contrasts and pointwise uncertainty when supported.
**Publication.** Axis-pair scalar. Optional Crossing/handedness history. Approved shape: Scalar.
**Validation.** Validate separation, sign and circular statistics. Reuse [`mechanisms/geometry.py:_backbone_axis`](https://github.com/MarionQL/MDscope/blob/3ae46b28322f420200ebf3546be07ba1a8fb24b1/src/mdscope/mechanisms/geometry.py#L174).

#### 14 Minimum-distance proximity

`minimum_distance_proximity` → `analyses/geometry.py::nearest_distance` (#352).
**Selection and observation.** Target entity/group × partner type or group. Target residue/entity × eligible partner grouping. Units Å. Mean nearest eligible partner distance per target entity, then aggregate.
**Evidence.** `complete_minimum`. Frame exact minima with partner category and coverage.
**Inference.** Target nearest distance then requested mean. Ordered moving blocks and equal independent replicas. Equal-replica aggregation of supported estimates under the estimator-specific rule. Direct compatible ordered contrasts and pointwise uncertainty when supported.
**Publication.** Residue or category profile. Optional Selected time-by-target matrix. Approved shape: Scalar, categorical or spatial or sequential.
**Validation.** Validate entity/site distance definition and complete nearest-neighbor search. Reuse [`observables/residue_membrane_distance.py:_minimum_by_residue_hybrid`](https://github.com/MarionQL/MDscope/blob/3ae46b28322f420200ebf3546be07ba1a8fb24b1/src/mdscope/observables/residue_membrane_distance.py#L57).

#### 39 Endpoint distance

`endpoint_distance` → `analyses/geometry.py::geometry_observation` (#352).
**Selection and observation.** Defined endpoint pair. Explicit ordered endpoint pair. Units Å. Mean distance between explicit atom, COM or COG endpoints.
**Evidence.** `vector_reduce`. Frame minimum-image distance and endpoint validity.
**Inference.** Mean endpoint distance. Ordered moving blocks and equal independent replicas. Equal-replica aggregation of supported estimates under the estimator-specific rule. Direct compatible ordered contrasts and pointwise uncertainty when supported.
**Publication.** Selection scalar. Optional Distance history. Approved shape: Scalar.
**Validation.** Validate endpoint construction and periodic image. Reuse [`mechanisms/geometry.py:_vector`](https://github.com/MarionQL/MDscope/blob/3ae46b28322f420200ebf3546be07ba1a8fb24b1/src/mdscope/mechanisms/geometry.py#L97).

#### 40 Projected endpoint displacement

`projected_endpoint_displacement` → `analyses/geometry.py::geometry_observation` (#352).
**Selection and observation.** Endpoint pair, projection axis or plane. Endpoint pair × projection component. Units Å. Mean signed axial projection or planar displacement magnitude.
**Evidence.** `vector_reduce`. Frame signed projection or planar magnitude and reference.
**Inference.** Mean configured projection component. Ordered moving blocks and equal independent replicas. Equal-replica aggregation of supported estimates under the estimator-specific rule. Direct compatible ordered contrasts and pointwise uncertainty when supported.
**Publication.** Selection/component scalar. Optional Projection history. Approved shape: Scalar.
**Validation.** Validate projection reference and periodic image. Reuse [`mechanisms/geometry.py:_vector`](https://github.com/MarionQL/MDscope/blob/3ae46b28322f420200ebf3546be07ba1a8fb24b1/src/mdscope/mechanisms/geometry.py#L97).

#### 41 Spatial span

`spatial_span` → `analyses/geometry.py::geometry_observation` (#352).
**Selection and observation.** Selection, axis. Periodic-consistent selection × axis. Units Å. Mean maximum minus minimum coordinate along selected axis after periodic reconstruction.
**Evidence.** `vector_reduce`. Frame span with reconstruction identity.
**Inference.** Mean maximum-minus-minimum along axis. Ordered moving blocks and equal independent replicas. Equal-replica aggregation of supported estimates under the estimator-specific rule. Direct compatible ordered contrasts and pointwise uncertainty when supported.
**Publication.** Selection scalar. Optional Span history. Approved shape: Scalar.
**Validation.** Validate periodic image and axis. Reuse [`mechanisms/geometry.py:_vector`](https://github.com/MarionQL/MDscope/blob/3ae46b28322f420200ebf3546be07ba1a8fb24b1/src/mdscope/mechanisms/geometry.py#L97).

#### 42 Relative position

`relative_position` → `analyses/geometry.py::geometry_observation` (#352).
**Selection and observation.** Selection pair, component. Ordered selection centers × reference component. Units Å. Mean relative displacement component in explicit reference frame.
**Evidence.** `vector_reduce`. Frame signed components with axes and periodic identity.
**Inference.** Mean reference-relative displacement. Ordered moving blocks and equal independent replicas. Equal-replica aggregation of supported estimates under the estimator-specific rule. Direct compatible ordered contrasts and pointwise uncertainty when supported.
**Publication.** Component scalar. Optional Position history. Approved shape: Scalar.
**Validation.** Validate reference selection and periodic image. Reuse [`mechanisms/geometry.py:_vector`](https://github.com/MarionQL/MDscope/blob/3ae46b28322f420200ebf3546be07ba1a8fb24b1/src/mdscope/mechanisms/geometry.py#L97).

#### 44 Dihedral angle

`dihedral_angle` → `analyses/geometry.py::geometry_observation` (#352).
**Selection and observation.** Defined torsion. Defined ordered torsion. Units °. Circular mean angle when meaningful; circular uncertainty.
**Evidence.** `circular_angle`. Frame angle with valid ordered sites and periodic convention.
**Inference.** Circular mean and directly circularized contrast. Moving blocks and circular means/differences with appropriate support. Equal-replica aggregation of supported estimates under the estimator-specific rule. Direct compatible ordered contrasts and pointwise uncertainty when supported.
**Publication.** Torsion scalar. Optional Torsion history or explicit Ramachandran diagnostic. Approved shape: Scalar.
**Validation.** Validate torsion identity, multimodality and circular inference. Reuse [`mechanisms/motif_environment.py:measure`](https://github.com/MarionQL/MDscope/blob/3ae46b28322f420200ebf3546be07ba1a8fb24b1/src/mdscope/mechanisms/motif_environment.py#L16).

#### 45 Conformational categories

`conformational_categories` → `analyses/geometry.py::geometry_observation` (#352).
**Selection and observation.** Residue or selection, state. Residue/selection × configured category. Units Fraction. Fraction of eligible frames in each configured documented state bin.
**Evidence.** `eligible_state`. Frame torsions or exact state codes/validity.
**Inference.** Apply bins and average eligible state indicators. Ordered moving blocks and equal independent replicas. Equal-replica aggregation of supported estimates under the estimator-specific rule. Direct compatible ordered contrasts and pointwise uncertainty when supported.
**Publication.** Category points. Optional Selected state/angle history. Approved shape: Categorical.
**Validation.** Validate state boundaries and coverage. Reuse [`mechanisms/geometry.py:_proline_rama_region`](https://github.com/MarionQL/MDscope/blob/3ae46b28322f420200ebf3546be07ba1a8fb24b1/src/mdscope/mechanisms/geometry.py#L114).

### Structure

#### 33 Radius of gyration

`radius_of_gyration` → `analyses/structure/gyration.py::gyration_observation` (#352).
**Selection and observation.** Selection. Selected molecule/group × weight policy. Units Å. Mean Rg; mass-weighted default, equal-site weighting selectable.
**Evidence.** `weighted_tensor_reduction`. Frame Rg and reconstruction/weight provenance.
**Inference.** Mean compatible frame Rg. Ordered moving blocks and equal independent replicas. Equal-replica aggregation of supported estimates under the estimator-specific rule. Direct compatible ordered contrasts and pointwise uncertainty when supported.
**Publication.** Selection scalar. Optional Rg history. Approved shape: Scalar.
**Validation.** Validate weighting, center and periodic reconstruction. Reuse [`observables/radius_of_gyration.py:compute_rg`](https://github.com/MarionQL/MDscope/blob/3ae46b28322f420200ebf3546be07ba1a8fb24b1/src/mdscope/observables/radius_of_gyration.py#L5).

#### 34 RMSD

`rmsd` → `analyses/structure/alignment.py::rmsd_observation` (#352).
**Selection and observation.** Selection. Measurement selection × fit/reference. Units Å. Mean RMSD using explicit fit selection, reference and measurement selection.
**Evidence.** `aligned_rmsd`. Frame RMSD with fit and measurement correspondence.
**Inference.** Mean frame RMSD. Ordered moving blocks and equal independent replicas. Equal-replica aggregation of supported estimates under the estimator-specific rule. Direct compatible ordered contrasts and pointwise uncertainty when supported.
**Publication.** Selection scalar. Optional RMSD history. Approved shape: Scalar.
**Validation.** Validate alignment and atom correspondence. Reuse [`observables/rmsd.py:compute_rmsd`](https://github.com/MarionQL/MDscope/blob/3ae46b28322f420200ebf3546be07ba1a8fb24b1/src/mdscope/observables/rmsd.py#L8).

#### 35 RMSF

`rmsf` → `analyses/structure/rmsf.py::residue_rmsf` (#352).
**Selection and observation.** Chain, residue. Protein or applicable sugar residue × chain/selection. Units Å. Residue-level RMS fluctuation with explicit fit/reference; Cα for conventional protein backbone.
**Evidence.** `aligned_positional_evidence`. Aligned positions or validated additive moments over allowed block draws, exact site membership and counts.
**Inference.** Rebuild moments, compute site RMSF, then approved residue reduction. Resample aligned positions or sampler-equivalent moments before recomputing site variance and residue RMSF. Equal-replica aggregation of supported estimates under the estimator-specific rule. Direct compatible ordered contrasts and pointwise uncertainty when supported.
**Publication.** Residue profile. Optional Explicit position/displacement history if retained, not rolling RMSF by default. Approved shape: Spatial or sequential.
**Validation.** Validate residue reduction and correlated-frame uncertainty. Reuse [`statistics/profiles.py:_rmsf_profile`](https://github.com/MarionQL/MDscope/blob/3ae46b28322f420200ebf3546be07ba1a8fb24b1/src/mdscope/statistics/profiles.py#L45), [`observables/rmsf.py:temporal_rmsf_readiness`](https://github.com/MarionQL/MDscope/blob/3ae46b28322f420200ebf3546be07ba1a8fb24b1/src/mdscope/observables/rmsf.py#L38).

#### 36 DSSP

`dssp` → `analyses/structure/dssp.py::dssp_observation` (#352).
**Selection and observation.** Chain, residue, state. Residue × assignment state. Units Fraction. Fraction of frames per assigned secondary structure state; configurable grouping of full states.
**Evidence.** `residue_state`. Framewise full assignment codes, identity and verified frame grid.
**Inference.** Recode selected states then compute occupancy. Ordered moving blocks and equal independent replicas. Equal-replica aggregation of supported estimates under the estimator-specific rule. Direct compatible ordered contrasts and pointwise uncertainty when supported.
**Publication.** Residue-state profiles. Optional State histories for selected residues. Approved shape: Spatial or sequential.
**Validation.** Validate state mapping and complete coverage. Reuse [`observables/dssp.py:_run_dssp`](https://github.com/MarionQL/MDscope/blob/3ae46b28322f420200ebf3546be07ba1a8fb24b1/src/mdscope/observables/dssp.py#L14).

#### 37 SASA

`sasa` → `analyses/structure/sasa.py::sasa_observation` (#352).
**Selection and observation.** Individual protein/sugar residue or bonded lipid type (configurable compatible grouping). Protein/applicable sugar residue; approved lipid-type branch. Units nm². Mean solvent-accessible area with documented radii and configurable probe.
**Evidence.** `residue_or_lipid_area`. Matched frame identity and area; bonded lipid population and target coverage if applicable.
**Inference.** Mean frame residue area; lipid branch sums sites within each lipid then averages eligible molecules. Ordered moving blocks and equal independent replicas. Equal-replica aggregation of supported estimates under the estimator-specific rule. Direct compatible ordered contrasts and pointwise uncertainty when supported.
**Publication.** Residue profile or lipid type points. Optional Selected SASA histories. Approved shape: Categorical or spatial or sequential.
**Validation.** Validate target identity, radii/probe, matched reference where relevant and per-lipid weighting. Reuse [`observables/sasa.py:sasa_residue_rows`](https://github.com/MarionQL/MDscope/blob/3ae46b28322f420200ebf3546be07ba1a8fb24b1/src/mdscope/observables/sasa.py#L221).

#### 38 SASA burial

`sasa_burial` → `analyses/structure/sasa.py::sasa_burial` (#352).
**Selection and observation.** Individual protein/sugar residue or bonded lipid type (configurable compatible grouping). Matched protein/applicable sugar residue; approved lipid-type branch. Units nm². Mean matched isolated minus environment SASA.
**Evidence.** `matched_areas`. Framewise matched isolated and environment areas or verified paired differences with identity provenance.
**Inference.** Subtract matched same-frame areas, then mean; apply approved lipid weighting where configured. Joint moving blocks of the paired numerators, denominators or exposures. Recompute the specified ratio/weighting. Equal-replica aggregation of supported estimates under the estimator-specific rule. Direct compatible ordered contrasts and pointwise uncertainty when supported.
**Publication.** Residue profile or lipid type points. Optional Selected paired SASA/burial histories. Approved shape: Categorical or spatial or sequential.
**Validation.** Validate target identity, radii/probe, matched reference where relevant and per-lipid weighting. Reuse [`observables/sasa.py:write_sasa_burial`](https://github.com/MarionQL/MDscope/blob/3ae46b28322f420200ebf3546be07ba1a8fb24b1/src/mdscope/observables/sasa.py#L182).

#### 43 Shape anisotropy

`shape_anisotropy` → `analyses/structure/gyration.py::gyration_observation` (#352).
**Selection and observation.** Selection. Selection × tensor weight policy. Units Dimensionless. Mean relative shape anisotropy using same weighting conventions as Rg.
**Evidence.** `weighted_tensor_reduction`. Frame anisotropy with degeneracy mask and weight/periodic identity.
**Inference.** Mean finite shape anisotropy from matched tensor weights. Ordered moving blocks and equal independent replicas. Equal-replica aggregation of supported estimates under the estimator-specific rule. Direct compatible ordered contrasts and pointwise uncertainty when supported.
**Publication.** Selection scalar. Optional Anisotropy history. Approved shape: Scalar.
**Validation.** Validate gyration tensor and degeneracy. Reuse [`mechanisms/geometry.py:_vector`](https://github.com/MarionQL/MDscope/blob/3ae46b28322f420200ebf3546be07ba1a8fb24b1/src/mdscope/mechanisms/geometry.py#L97).

### Membrane

#### 01 Bilayer normal

`bilayer_normal` → `analyses/membrane.py::membrane_observation` (#353).
**Selection and observation.** Region. Surface region × leaflet, comparable anchors. Units °. Mean local angular deviation from global normal; comparable one-per-lipid anchors.
**Evidence.** `angle_and_support`. Frame mean angle and valid/eligible anchor counts.
**Inference.** Mean valid anchor angle per region. Ordered moving blocks and equal independent replicas. Equal-replica aggregation of supported estimates under the estimator-specific rule. Direct compatible ordered contrasts and pointwise uncertainty when supported.
**Publication.** Region scalar. Optional Angle/coverage history. Approved shape: Scalar.
**Validation.** Verify anchor chemistry, fit support and reference orientation. Reuse [`observables/bilayer_normal.py:fit_local_normals`](https://github.com/MarionQL/MDscope/blob/3ae46b28322f420200ebf3546be07ba1a8fb24b1/src/mdscope/observables/bilayer_normal.py#L20).

#### 04 Thickness

`thickness` → `analyses/membrane.py::membrane_observation` (#353).
**Selection and observation.** Whole compatible bilayer. Bilayer × anchor selection. Units Å. Mean upper–lower leaflet separation using comparable anchors.
**Evidence.** `separation`. Frame separation and leaflet anchor support.
**Inference.** Mean compatible whole-bilayer thickness. Ordered moving blocks and equal independent replicas. Equal-replica aggregation of supported estimates under the estimator-specific rule. Direct compatible ordered contrasts and pointwise uncertainty when supported.
**Publication.** Bilayer scalar. Optional Thickness history. Approved shape: Scalar.
**Validation.** Validate anchor chemistry and leaflet coverage; local thickness deferred. Reuse [`observables/membrane.py:membrane_metrics`](https://github.com/MarionQL/MDscope/blob/3ae46b28322f420200ebf3546be07ba1a8fb24b1/src/mdscope/observables/membrane.py#L77).

#### 05 Area per lipid

`area_per_lipid` → `analyses/membrane.py::membrane_observation` (#353).
**Selection and observation.** Whole leaflet. Leaflet × eligible lipid population. Units Å². Projected area / eligible lipid population per leaflet.
**Evidence.** `projected_area_count`. Projected area and per-frame eligible counts.
**Inference.** Compute area/count then average eligible frames. Joint moving blocks of the paired numerators, denominators or exposures. Recompute the specified ratio/weighting. Equal-replica aggregation of supported estimates under the estimator-specific rule. Direct compatible ordered contrasts and pointwise uncertainty when supported.
**Publication.** Leaflet comparison. Optional Area/count history. Approved shape: Scalar.
**Validation.** Validate population assignment; local APL deferred. Reuse [`observables/membrane.py:membrane_metrics`](https://github.com/MarionQL/MDscope/blob/3ae46b28322f420200ebf3546be07ba1a8fb24b1/src/mdscope/observables/membrane.py#L77).

#### 06 Lipid order

`lipid_order` → `analyses/membrane.py::membrane_observation` (#353).
**Selection and observation.** Lipid type, leaflet. Bonded lipid type × leaflet. Units Dimensionless. Mean signed −S_CH; equal sites within molecule, then equal molecules within type.
**Evidence.** `signed_order_counts`. Equal-site per-lipid reduction followed by type/leaflet frame mean and sufficient counts.
**Inference.** Recompute approved weights without pooling sites across molecules. Joint moving blocks of the paired numerators, denominators or exposures. Recompute the specified ratio/weighting. Equal-replica aggregation of supported estimates under the estimator-specific rule. Direct compatible ordered contrasts and pointwise uncertainty when supported.
**Publication.** Type/leaflet points. Optional Explicit tail/site profile. Approved shape: Categorical.
**Validation.** Verify tail mapping, bond identity and cohort assignment. Reuse [`mechanisms/geometry.py:_order_by_residue`](https://github.com/MarionQL/MDscope/blob/3ae46b28322f420200ebf3546be07ba1a8fb24b1/src/mdscope/mechanisms/geometry.py#L215).

#### 15 Signed surface distance

`signed_surface_distance` → `analyses/membrane.py::membrane_observation` (#353).
**Selection and observation.** Selection or residue × reference surface. Selected site/residue × reference surface. Units Å. Mean signed distance to configured reference surface with consistently oriented normal.
**Evidence.** `signed_surface_distance`. Frame signed normal projection, fit validity and surface provenance.
**Inference.** Mean signed distance with fixed orientation. Ordered moving blocks and equal independent replicas. Equal-replica aggregation of supported estimates under the estimator-specific rule. Direct compatible ordered contrasts and pointwise uncertainty when supported.
**Publication.** Residue or selection profile. Optional Selected site/surface history. Approved shape: Scalar or spatial or sequential.
**Validation.** Validate surface model and sign. Reuse [`mechanisms/geometry.py:_vector`](https://github.com/MarionQL/MDscope/blob/3ae46b28322f420200ebf3546be07ba1a8fb24b1/src/mdscope/mechanisms/geometry.py#L97).

### Distributions

#### 10 1D density

`density_1d` → `analyses/distributions/density.py::density_histogram` (#353).
**Selection and observation.** Position, selected species or group, optional leaflet. Bin × selected species/group and reference. Units nm⁻³ or mass/nm³. Mean number density per bin (default) or mass density with explicit weighting.
**Evidence.** `bin_count_exposure`. Weighted bin counts, physical bin volumes and valid coverage.
**Inference.** Frame weighted count/volume then binwise average. Joint moving blocks of the paired numerators, denominators or exposures. Recompute the specified ratio/weighting. Equal-replica aggregation of supported estimates under the estimator-specific rule. Direct compatible ordered contrasts and pointwise uncertainty when supported.
**Publication.** Position profile. Optional Selected frame profile history. Approved shape: Spatial or sequential.
**Validation.** Validate reference, bin volume and mass units. Reuse [`observables/density_1d.py:DensityProfileAccumulator.update`](https://github.com/MarionQL/MDscope/blob/3ae46b28322f420200ebf3546be07ba1a8fb24b1/src/mdscope/observables/density_1d.py#L157).

#### 11 2D density

`density_2d` → `analyses/distributions/density.py::density_histogram` (#353).
**Selection and observation.** XY bin, selected species or group, optional leaflet. XY bin × bonded type/group × leaflet. Units nm⁻² or mass/nm². Mean projected number density (default) or mass density per area.
**Evidence.** `bin_count_exposure`. Ordered per-frame weighted counts, bin area and frame convention.
**Inference.** Frame counts per projected area, then aggregate. Joint moving blocks of the paired numerators, denominators or exposures. Recompute the specified ratio/weighting. Equal-replica aggregation of supported estimates under the estimator-specific rule. Direct compatible ordered contrasts and pointwise uncertainty when supported.
**Publication.** Spatial map. Optional Selected map histories. Approved shape: Spatial or sequential.
**Validation.** Validate projection frame, area normalization and mass units. Reuse [`mechanisms/geometry.py:_vector`](https://github.com/MarionQL/MDscope/blob/3ae46b28322f420200ebf3546be07ba1a8fb24b1/src/mdscope/mechanisms/geometry.py#L97).

#### 12 3D density

`density_3d` → `analyses/distributions/density.py::density_histogram` (#353).
**Selection and observation.** XYZ grid, selected species or group. XYZ bin × species/group. Units nm⁻³ or mass/nm³. Mean number density (default) or mass density per volume.
**Evidence.** `bin_count_exposure`. Ordered weighted bin counts with voxel exposure, valid-domain mask and reference.
**Inference.** Frame count per physical volume, then aggregate. Joint moving blocks of the paired numerators, denominators or exposures. Recompute the specified ratio/weighting. Equal-replica aggregation of supported estimates under the estimator-specific rule. Direct compatible ordered contrasts and pointwise uncertainty when supported.
**Publication.** Fixed slice maps. Optional Explicit grid history. Approved shape: Spatial or sequential.
**Validation.** Validate local reference frame, grid support and volume normalization. Reuse [`observables/solvation.py:unique_target_solvent_pairs`](https://github.com/MarionQL/MDscope/blob/3ae46b28322f420200ebf3546be07ba1a8fb24b1/src/mdscope/observables/solvation.py#L212).

#### 13 RDF

`rdf` → `analyses/distributions/rdf.py::rdf_histogram` (#353).
**Selection and observation.** Radial bin, selected partner species. Radial bin × eligible partner species. Units Dimensionless. Radial pair density normalized by explicitly configured reference number density.
**Evidence.** `radial_count_exposure`. Ordered shell counts, exposure and eligible populations with normalization provenance.
**Inference.** Recompute source-compatible radial normalization per draw. Joint moving blocks of the paired numerators, denominators or exposures. Recompute the specified ratio/weighting. Equal-replica aggregation of supported estimates under the estimator-specific rule. Direct compatible ordered contrasts and pointwise uncertainty when supported.
**Publication.** Radial profile. Optional Reference/exposure and shell diagnostics. Approved shape: Spatial or sequential.
**Validation.** Validate reference region, shell accessibility, histogram weighting and bootstrap. Reuse [`observables/solvation.py:aqueous_slab_density`](https://github.com/MarionQL/MDscope/blob/3ae46b28322f420200ebf3546be07ba1a8fb24b1/src/mdscope/observables/solvation.py#L39).

### Displacement

#### 07 Diffusion coefficient

`diffusion_coefficient` → `analyses/displacement.py::fit_diffusion` (#354).
**Selection and observation.** Leaflet, optional species. Replica × leaflet and compatible species. Units nm²/ns. Per-replica lateral MSD slope over configured fit interval, then system aggregation.
**Evidence.** `lag_fit_support`. Lag mean, counts, fit interval, slope and support.
**Inference.** Per-replica slope divided by four with unit conversion, then equal-replica mean. Descriptive only. No bootstrap interval. Equal-supported-replica descriptive coefficient and compatible ordered point contrast.
**Publication.** Descriptive system diffusion. Optional Scaling and fit residuals. Approved shape: Scalar or categorical.
**Validation.** Validate fit window, lag support and aggregation. Reuse [`observables/multi_origin_msd.py:fit_multi_origin_curve`](https://github.com/MarionQL/MDscope/blob/3ae46b28322f420200ebf3546be07ba1a8fb24b1/src/mdscope/observables/multi_origin_msd.py#L116).

#### 08 Single-origin MSD

`single_origin_msd` → `analyses/displacement.py::displacement_evidence` (#354).
**Selection and observation.** Elapsed trajectory time, leaflet. Replica × leaflet × elapsed time. Units Å². Mean squared lateral displacement from fixed initial origin; trajectory diagnostic.
**Evidence.** `origin_history`. First-origin frame MSD, valid cohort and time grid.
**Inference.** Mean squared lateral displacement from initial origin. Descriptive only. No bootstrap interval. Diagnostic retained per replica at its elapsed-time points. No baseline contrast.
**Publication.** None. Optional History when selected. Approved shape: Spatial or sequential.
**Validation.** Validate origin and time grid; optional diagnostic uncertainty deferred. Reuse [`observables/msd.py:msd_metrics`](https://github.com/MarionQL/MDscope/blob/3ae46b28322f420200ebf3546be07ba1a8fb24b1/src/mdscope/observables/msd.py#L62).

#### 09 Multi-origin MSD

`multi_origin_msd` → `analyses/displacement.py::displacement_evidence` (#354).
**Selection and observation.** Lag, leaflet. Replica × leaflet × lag. Units Å². Mean squared lateral displacement over valid origins within each replica.
**Evidence.** `ordered_origin_lags`. Origin-ordered lag contributions and valid-origin counts or sufficient unwrapped evidence.
**Inference.** Compatible lag sums/counts per draw, then replica aggregate. Dependence-preserving origin/displacement resampling. No displacement across artificial joins. Equal-replica aggregation of supported estimates under the estimator-specific rule. Direct compatible ordered contrasts and pointwise uncertainty when supported.
**Publication.** Lag profile. Optional Origin support and selected histories. Approved shape: Spatial or sequential.
**Validation.** Validate correlated-origin bootstrap, species grouping and lag coverage. Reuse [`observables/multi_origin_msd.py:multi_origin_msd`](https://github.com/MarionQL/MDscope/blob/3ae46b28322f420200ebf3546be07ba1a8fb24b1/src/mdscope/observables/multi_origin_msd.py#L13).

### Derived

#### 46 Restricted mean episode duration

`restricted_mean_episode_duration` → `analyses/derived.py::restricted_mean` (#355).
**Selection and observation.** Target × partner grouping at approved pair axes where pairwise; contact, H-bond, salt-bridge or coordination event. Target × partner grouping and common horizon. Units ps. Integral of replica-averaged Kaplan–Meier survival to common supported horizon τ.
**Evidence.** `replica_risk_curve`. Censor-aware episode evidence or complete replica risk sets and shared supported horizon.
**Inference.** Integrate equal-replica KM through approved common horizon. Resample independent replica curves on the common supported horizon. No episode bootstrap. Equal-replica aggregation of supported estimates under the estimator-specific rule. Direct compatible ordered contrasts and pointwise uncertainty when supported.
**Publication.** Scalar or appropriate target×partner composition. Optional Episode/censor diagnostics. Approved shape: Scalar, categorical, spatial or sequential, or pairwise.
**Validation.** Validate horizon, sampled duration convention, censoring and support. Reuse [`observables/solvation_postprocess.py:kaplan_meier`](https://github.com/MarionQL/MDscope/blob/3ae46b28322f420200ebf3546be07ba1a8fb24b1/src/mdscope/observables/solvation_postprocess.py#L51), [`core/residence.py:sampled_episode_durations`](https://github.com/MarionQL/MDscope/blob/3ae46b28322f420200ebf3546be07ba1a8fb24b1/src/mdscope/core/residence.py#L6).

#### 47 Event survival function

`event_survival_function` → `analyses/derived.py::survival_curve` (#355).
**Selection and observation.** Episode duration, target and partner grouping. Target × partner grouping × episode duration. Units Fraction. Equal-replica mean of supported Kaplan–Meier survival curves on common duration grid.
**Evidence.** `replica_risk_curve`. Censor-aware episode evidence or sufficient replica risk sets and shared support.
**Inference.** Equal-replica onset-defined KM on common duration grid. Resample independent replica curves on the common supported horizon. No episode bootstrap. Equal-replica aggregation of supported estimates under the estimator-specific rule. Direct compatible ordered contrasts and pointwise uncertainty when supported.
**Publication.** Survival profile. Optional Episode/censor diagnostics. Approved shape: Spatial or sequential.
**Validation.** Validate risk sets, tied events, support and dependence. Reuse [`observables/solvation_postprocess.py:kaplan_meier`](https://github.com/MarionQL/MDscope/blob/3ae46b28322f420200ebf3546be07ba1a8fb24b1/src/mdscope/observables/solvation_postprocess.py#L51), [`core/residence.py:sampled_episode_durations`](https://github.com/MarionQL/MDscope/blob/3ae46b28322f420200ebf3546be07ba1a8fb24b1/src/mdscope/core/residence.py#L6).

#### 48 State-conditioned mean

`state_conditioned_mean` → `analyses/derived.py::state_conditioned_mean` (#355).
**Selection and observation.** State × observable. Explicit state × observable selection. Units Underlying units. Equal-replica mean of supported within-replica conditional means; report state occupancy separately.
**Evidence.** `paired_state_outcome`. Matched ordered state/outcome observations and separate support.
**Inference.** Compute conditional mean per replica from paired draws, then equal replica weighting. Paired moving temporal blocks. Recompute the matched statistic before aggregating replicas. Equal-replica aggregation of supported estimates under the estimator-specific rule. Direct compatible ordered contrasts and pointwise uncertainty when supported.
**Publication.** Observable-compatible state comparison. Optional Selected paired state and observable histories. Approved shape: Resolved from underlying observable and state grouping.
**Validation.** Validate explicit state definitions, effective support and missingness; shared-state model fitting deferred. Reuse [`mechanisms/state_outcomes.py:SDC4StateOutcomes.add`](https://github.com/MarionQL/MDscope/blob/3ae46b28322f420200ebf3546be07ba1a8fb24b1/src/mdscope/mechanisms/state_outcomes.py#L24).

#### 49 Correlations

`correlations` → `analyses/derived.py::paired_correlation` (#355).
**Selection and observation.** Observable × observable. Explicit observable pair. Units Dimensionless. Equal-replica mean of within-replica Pearson (default) or Spearman coefficients.
**Evidence.** `paired_observables`. Aligned paired series and joint valid sampling support.
**Inference.** Recompute Pearson or rank-based Spearman by replica and average coefficients. Paired moving temporal blocks. Recompute the matched statistic before aggregating replicas. Equal-replica aggregation of supported estimates under the estimator-specific rule. Direct compatible ordered contrasts and pointwise uncertainty when supported.
**Publication.** Pair atlas. Optional Selected paired histories and scatter. Approved shape: Pairwise.
**Validation.** Validate joint dependence, stationarity and constant/periodic inputs. Reuse [`statistics/residue_correlations.py:correlate_replica`](https://github.com/MarionQL/MDscope/blob/3ae46b28322f420200ebf3546be07ba1a8fb24b1/src/mdscope/statistics/residue_correlations.py#L97).
