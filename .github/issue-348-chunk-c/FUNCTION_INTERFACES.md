# Function interfaces and algorithms

Signatures are proposals. Use `numpy.typing.NDArray` for arrays and keyword-only scientific policy. Types named in [DATA_CONTRACTS.md](DATA_CONTRACTS.md) are logical schema contracts. `FrameView` is the borrowed frame index/time, finite positions `float[atom,3]` in Å, full triclinic box, role and immutable topology identity. It expires after the observer update. `ResolvedSelection` contains canonical ordered atom indices and precomputed site/residue/molecule maps from the validated request. An `EvidenceBatch` has time-first dimensions as specified by its role. Producers return sufficient role-specific observations plus coverage and validity. The pipeline owns file writes. Helpers may allocate within a configured frame/chunk budget. Invalid incompatible shape, units, axis, scope, identity or selection raises before mutation where known. Scientifically absent or unsupported observations return explicit status.

## Shared contracts and runtime integration (#349)

```python
# contracts/measurements.py
def estimator_definition(estimator_id: str) -> EstimatorDefinition: ...
# config/runs.py
def measurement_requests(cfg: dict) -> tuple[MeasurementRequest, ...]: ...
# config/validation.py
def validate_measurement_requests(requests: tuple[MeasurementRequest, ...]) -> None: ...
# core/molecules.py
def build_identity_table(universe: Universe, selections: tuple[ResolvedSelection, ...]) -> IdentityTable: ...
# contracts/outputs.py
def validate_evidence_batch(batch: EvidenceBatch, definition: EstimatorDefinition) -> None: ...
# registry.py
def analysis_output_plan(cfg: dict, repout: Path) -> tuple[FusedOutput, ...]: ...
# pipeline/persisted_inputs.py
def validate_saved_evidence(manifest: EvidenceManifest, request: MeasurementRequest, root: Path) -> None: ...
# pipeline/fused_all.py
def build_observers(requests: tuple[MeasurementRequest, ...], topology: IdentityTable,
                    repout: Path, *, pending: frozenset[MeasurementKey]) -> tuple[Observer, ...]: ...
# pipeline/streaming.py
def commit_evidence_part(repout: Path, part: int, batches: tuple[EvidenceBatch, ...],
                         *, checkpoint: Mapping[str, object]) -> None: ...
```

- Definition lookup is exact, rejects unknown IDs and exposes declarative capabilities only. Expand existing named runs first, reject duplicate/contradictory keys and incompatible grouping, canonicalize criterion units, and expand only required dependencies. Use one internal presence request for each exact matching pair/criterion with consumers requiring screening. It has no independent publication eligibility. Validate before registry planning or writes. A change of plotting selector must produce byte-identical measurement and inference requests.
- `build_identity_table` reuses bonded `lipid_ownership` and chain-aware topology indices. Group selections by exact topology and interpretation; resolve dynamic populations per sampled frame. Required ambiguous topology ownership fails. Oracle: residue label 3 on two chains, two sugar residues in one bonded lipid and one separate lipid. Expect two residue identities and two molecule owners.
- `analysis_output_plan` remains a read-only derived view with stable run receipts. Existing `required_artifacts` derives companions from exact request and required evidence roles. `validate_evidence_batch` checks aligned shapes, row/frame indexes, distinct sparse coordinates, type/range, mask logic, finite observed values, and units. `validate_saved_evidence` verifies request/manifest compatibility, dependencies, hashes and completion. Reject scientific mismatch instead of filling it from current config. Oracles cover repeated run names, disabled runs, invalid absent/sparse zeros, corrupt manifests and changed hashes.
- Observer is the existing update/flush/prune/finalize lifecycle generalized at the factory. Its effective compatibility key is coordinate phase/grid, selected identities, criterion, exclusions, eligible population and geometry. Reuse searches only where subsequent reductions preserve eligibility and identity. Borrow one source stream and run source observers before fitting; fitted observers receive the aligned snapshot. MSD checks validated source alignment without fitted coordinates. Specialized DSSP/SASA or FFT may keep existing scheduling/result ownership.
- Commit validates blocks and writes staged parts with atomic primitives. Commit the inventory/checkpoint only after every part digest is valid. Failure must not mutate the completed generation. On resume reject a corrupt committed part, prune only demonstrably uncommitted artifacts, restore accumulator state, and resume the pending run set. Reuse `validate_artifact_inventory`, `prune_artifact_orphans`, `run_streaming_pass` and `run_fused_only` lifecycle logic. Reference: crash after first staged part, then replay with an already complete sibling. Bytes and digest of the sibling stay fixed.

## Contact observations (#350) and H-bond chemistry (#351)

```python
# analyses/contacts.py
def contact_pairs(frame: FrameView, left: ResolvedSelection, right: ResolvedSelection,
                  *, criterion: ContactCriterion) -> PairHits: ...
def reduce_contacts(hits: PairHits, request: MeasurementRequest,
                    eligibility: EligibleAxes) -> EvidenceBatch: ...
def bridge_presence(left: PairHits, right: PairHits, eligibility: EligibleAxes,
                    request: MeasurementRequest) -> EvidenceBatch: ...
# analyses/hydrogen_bonds.py
def hydrogen_bond_triplets(frame: FrameView, selection: ChemicalSelection,
                           *, criterion: HBondCriterion) -> TripletHits: ...
def reduce_hydrogen_bonds(hits: TripletHits, eligibility: EligibleAxes,
                          request: MeasurementRequest) -> EvidenceBatch: ...
```

`PairHits` and `TripletHits` are bounded transient int64 index arrays, with respectively two and three columns and optional Å/degree qualification fields. The inputs carry immutable identity maps, explicit exclusions, atom roles and per-frame coverage. They are transient, except for pending bridge or episode state and explicitly required saved diagnostic evidence. Compare periodic distances in Å under the configured cutoff inclusivity. Reuse capped searches and exact class reduction from `contact_matrix` where equivalent. Use minimum image and explicit de-duplication for symmetric input. Salt bridges are a geometric predicate between declared oppositely charged sites with inorganic ions excluded. Do not infer charge from species labels alone. HBA uses declared chemical roles, validated D–H bonds, distances and angle thresholds; preserve triplet multiplicity and reject invalid chemistry.

- By request, reduce to distinct atom pairs, physical pairs, unique partner entities, or binary pair presence. Never derive atom multiplicity from physical count. For OR count/occupancy equality of one pair, represent count/occupancy consistently and avoid duplicate independent products. Directed neighbors use incidences and eligible reference size. Identical sets contribute two incidences per physical pair; disjoint sets one from the selected reference side. Reject ambiguous partial overlaps. Preserve counts and matching possible-pair/availability denominators where a ratio or reference share is needed.
- Connected fraction uses distinct connected partners divided by the eligible partner population. Occlusion uses touched target sites divided by eligible selected sites. Coordination uses distinct solvent partners within target/union, with site denominator when requested. Counts and combined unions must be computed before losing raw identity. Composition uses local mole fraction over specified matched reference mole fraction. Preserve matched counts and exposures to recompute the required order.
- For bridges intersect exact qualifying partner owner IDs across the two selected targets in the same valid frame. Chemistry-qualified bridge and geometric shared partner may have different input criteria. A missing frame separates support. H-bond identity collapse calls the existing shared physical-pair grouping conventions with qualified inputs. Triplet counts and triplets per reference retain triplet semantics. For bidirectional same-type normalization validate exactly the approved incidence factor.
- Consumer is the fused pipeline and downstream #355 episode extraction. Tests: two atom contacts on one molecule pair give atom count 2, physical count 1 and occupancy 1. Same-type three eligible molecules and two qualifying pairs give four incidences over three. Two targets share water W in one frame and have distinct partners in the next, yielding bridge presence [1,0]. One D–H–A triplet duplicate is removed, two distinct hydrogens remain two triplets but one physical connection. Validate orthogonal and triclinic PBC, known salt pair, no events vs unknown frames and lipid residue/molecule distinction.

## Vector geometry and molecular structure (#352)

```python
# analyses/geometry.py
def geometry_observation(frame: FrameView, selection: ResolvedSelection,
                         request: MeasurementRequest) -> EvidenceBatch: ...
def nearest_distance(frame: FrameView, target: ResolvedSelection,
                     partner: ResolvedSelection, *, budget_bytes: int) -> NDArray[np.float64]: ...
# analyses/structure.py
def structure_observation(frame: FrameView, selection: ResolvedSelection,
                          request: MeasurementRequest) -> EvidenceBatch: ...
def residue_rmsf(coords: NDArray[np.floating], residue_index: NDArray[np.int64],
                 *, weights: NDArray[np.int64] | None = None) -> NDArray[np.float64]: ...
def sasa_burial(isolated: EvidenceBatch, environment: EvidenceBatch) -> EvidenceBatch: ...
```

- Vector geometry accepts validated mode and resolved axes/endpoint selections. Compute atom, mass COM or equal-site COG after declared reconstruction. Apply minimum-image relative displacement before projection. Endpoint distance is norm, signed axial projection is dot product with a unit axis, planar projection is its orthogonal norm. Span is max−min along the declared axis in a coherent periodic image. Orientation clamps normalized dot product and applies axial absolute or directed signed convention; convert to degrees or retain cosine. Signed crossing uses ordered axes, `sign((u × v) · d)` and unsigned angle under pinned conventions. Degenerate eigenvectors, coincident endpoints and near-zero handedness follow explicit scientific validity policy rather than fabricated reliable sign. Torsion uses ordered periodic sites and configured bins. `nearest_distance` uses existing exact hybrid search with completeness proof or bounded exhaustive fallback. Return minimum per target identity in Å with validity metadata in caller. Never truncate by a contact cutoff. Tests: signed crossing reverses with the defined ordered geometry, COM/COG differs on unequal masses, orthogonal projection and wrap boundary, empty partner and true nearest beyond initial radius.
- Structure uses fitted coordinates only for aligned contracts. Per-frame RMSD uses matched reference and measurement atom correspondence. Rg and anisotropy use the weighted gyration tensor after validated periodic reconstruction, with explicit equal or mass weights. Save time-resolved values; zero tensor anisotropy is undefined. Retain full DSSP assignments per residue/frame and apply configured recoding during reduction. Reuse existing calculators and FreeSASA radius/probe behavior. For protein/applicable sugars sum eligible atom areas per residue with exact membership; for bonded lipids sum selected atom areas within each physical lipid then mean per type with eligible counts. Return nm² and separate group identity. `sasa_burial` joins one-to-one on scientific target and physical sample plus compatible settings, subtracts matched isolated−environment, and rejects incompatible grids. Missing membership becomes missing. If lipid cohort varies, retain enough joint information to verify paired molecule identity before the type reduction.
- `residue_rmsf` reads aligned `[frame,site,xyz]`; validated moments representation may replace storage after parity. For each draw, compute weighted first and second moments and trace variance. Take each site's square root before the approved residue reduction (Cα is one site for conventional protein). Do not use sample variance or a draw of already reduced RMSF. Reuse existing `statistics.profiles._prepare_profile` weighted-moment arithmetic without adding another engine. Test a one-site trajectory [0,2,0,2] Å with RMSF 1 Å and a draw of the first coordinate four times with RMSF 0; test sugar/chain identities, exact SASA join and incompatible radii/coverage.

## Membrane and distributions (#353)

```python
# analyses/membrane.py
def membrane_observation(frame: FrameView, anchors: ResolvedSelection,
                         request: MeasurementRequest) -> EvidenceBatch: ...
# analyses/distributions.py
def density_histogram(frame: FrameView, selection: ResolvedSelection,
                      request: MeasurementRequest) -> EvidenceBatch: ...
def rdf_histogram(frame: FrameView, target: ResolvedSelection, partner: ResolvedSelection,
                  request: MeasurementRequest) -> EvidenceBatch: ...
```

Membrane observations use verified one-per-lipid anchors and explicit leaflet/eligible cohort. APL records projected area and counts per leaflet with area in Å². Thickness uses compatible leaflet anchors and validated periodic separation in Å. Local fitted normals retain valid-neighbor support and yield degrees relative to the configured normal. Signed distances retain the requested surface/normal with orientation. Lipid order uses eligible bonded C–H vectors and the configured director, evaluates `-(3 cos²θ−1)/2` with the approved sign, and weights sites equally within molecule, then molecules equally within type/leaflet. Validate sparse/degenerate normal fit, planar bilayer with known separation, known leaflet count, perpendicular/parallel bonds and differing site counts. No local APL, thickness or curvature work.

Density returns ordered framewise bin counts/weights plus physical areas or volumes and valid mask. Declare bin edges, units, coordinate reference and population before accumulation. Compute number or mass density per physical exposure; 2D projection uses area and 3D absolute density uses volume, not dimensionless `g_bulk`. RDF stores radial counts, shell bounds and configured reference exposure. Normalize with exactly the approved matching reference and shell volume, preserving bulk/aqueous distinction and missing support. Use chunked histograms rather than frame×atom×bin arrays. Test uniform lattice/box analytical bins, unequal volumes, shell 0–r volume, absent entity support and explicit out-of-grid behavior. Pipeline calls the kernels; statistics reads validated histogram roles and recomputes the specified quotient under paired draws.

## Displacement (#354)

```python
# analyses/displacement.py
def displacement_evidence(source: EvidenceBatch, request: MeasurementRequest,
                          *, budget_bytes: int) -> EvidenceBatch: ...
def fit_diffusion(lag_ps: NDArray[np.float64], msd_A2: NDArray[np.float64],
                  counts: NDArray[np.int64], *, fit_window_ps: tuple[float, float]) -> tuple[float | None, str]: ...
```

Accept source positions or validated compatible unwrapped/cohort evidence only. Incremental minimum image with checked box and sampling, explicitly documented domain of applicability. Store single-origin framewise mean squared lateral displacement with time/valid support. Use the existing efficient FFT mean for regular multi-origin grids, with origin count and matching convention per lag. For uncertainty, keep validated ordered origin contributions or positional evidence sufficient to derive them. Resample supported original origins or within valid source blocks only as validated, never construct origins across block joins. Process cohorts and origins in batches under budget. Fit supported common positive lags per replica in the configured interval, then mean supported replica coefficients descriptively. Use `D = 2.5 × slope` in nm²/ns for slope in Å²/ps. Report invalid lag/fit support with reason. Oracle: regular unit translation traced through a periodic face, exact squared displacement per lag, slope fixture of 4 Å²/ps → 10 nm²/ns, irregular sampling and fit-window failure.

## Derived scientific reducers (#355)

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

## Inference (#356)

```python
# statistics/windows.py
def supported_window(grids: Mapping[ReplicaKey, FrameGrid],
                     requested_ps: tuple[float, float] | None) -> WindowSupport: ...
# statistics/common.py
def draw_batches(support: WindowSupport, policy: ResamplingPolicy, *,
                 identity: MeasurementKey, batch_draws: int) -> Iterator[DrawBatch]: ...
# statistics/selection.py
def occupancy_union(occupancy: Mapping[SystemKey, float | None], *,
                    threshold: float = 0.20) -> ScreenState: ...
# statistics/dispatch.py
def infer_measurement(request: MeasurementRequest, evidence: Mapping[ReplicaKey, EvidenceBatch],
                      policy: InferencePolicy) -> tuple[StatisticalRecord, ...]: ...
# statistics/replicate_contrasts.py
def ordered_contrast(reference: SystemEstimate, target: SystemEstimate, *,
                     design: ContrastDesign) -> StatisticalRecord: ...
```

`WindowSupport` records intended replicas, actual finite physical time intersection and sampling coverage. Explicit irregular/gapped/partial outcomes must not invent regular samples. `DrawBatch` carries deterministic replica-index and ordered compatible temporal index draws, not reconstructed observations. Existing selected RNG, block index/weight and hierarchical primitives remain reusable. Bound batches by memory including tensor columns and working percentile samples. Preserve deterministic RNG order independent of batching and reuse indices only for exactly compatible support/sampling. Compute nonlinear weight rules inside draw, circular point and ordered direct circular contrasts with validity, and independent groups separately or scientific pairs jointly. Replica-only survival, descriptive diffusion, and diagnostics select their defined policies. Seed includes exact scientific key, window, sorted replica identities and contrast direction. CI is pointwise 95% with default 2,000 draws. Validate approximately 2g block heuristic and provisional 20 effective observations/~10 non-overlapping blocks, with explicit override/method/coverage. System CI requires at least two supported independent replicas, and warn below five.

```text
validate saved manifests, request, population and complete coverage
choose common supported physical-time window over intended replica cohort
reduce each replica on all eligible observations in that window
aggregate equal-replica unfiltered points and compute compatible ordered point contrasts
if applicable pair identity: get exact same-criterion occupancy and screen by unrounded union
emit all replica/system/contrast points, including supported screened estimates
for eligible identities with supported policy:
    compute dependence/support, then allocate deterministic bounded draw batches
    resample compatible replica units and temporal roles jointly as required
    recompute the whole replica estimator and aggregate the replicate draw
    compute direct contrast per draw and compatible percentile interval
    if explicitly requested and exchangeable: replica-level permutation and declared family adjustment
finish canonical records with independent point, CI, test and screening states and receipts
```

Exactly 0.20 anywhere supported qualifies, measured zero in another system stays zero. If no known qualifier and any occupancy unavailable, record unresolved rather than confirmed screened. Screening does not modify point estimates, observations or denominator. Predeclared hypothesis families include applicable untested members according to valid procedure; no BH claim over screened survivors. Independent 3+3 exact two-sided has 20 assignments and minimum p=0.10 absent other ties. Test threshold ±ulp and missing, reverse/paired contrasts, unequal frame counts with equal replicas, linear/nonlinear parity, rotated circular boundary, and deterministic batch/worker parity.

## Reporting (#357)

```python
# config/reporting.py
def publication_plan(cfg: dict) -> dict[str, object]: ...
# reporting/prepare.py
def plan_figures(records: Sequence[StatisticalRecord], selection: PublicationSelection) -> tuple[FigurePlan, ...]: ...
def prepare_figure(plan: FigurePlan, records: Sequence[StatisticalRecord],
                   annotation: AnnotationMetadata | None) -> PreparedFigure: ...
# reporting/render.py
def render_figure(data: PreparedFigure, *, formats: tuple[str, ...],
                  destination: Path) -> tuple[Path, ...]: ...
# reporting/production.py
def publish_project(cfg: dict, root: Path) -> None: ...
```

Define and validate plans from completed canonical records and exact selection. Key order and display labels are deterministic. Plan unavailable and screened records explicitly. Prepare sorted shared axes, masks, preserved direct contrasts, physical slices and prepared annotations. Reject ambiguous grid/identity mappings rather than infer them. Logical arrays preserve each selected record's point, CI and support. No inference, raw trajectory or scientific setting changes. Share Matplotlib primitives across family handlers and use existing transaction/book helpers. Publication stage validates all outputs and digests before atomic commit; no partial generation. Independent fixture tests verify paired input equality for combined and separate compositions, CI endpoint zero, reverse palette mapping, open missing-CI points, fully ordered directional atlas, identical stored exports, chain gap splitting, survival steps, explicit slice coordinates and plotting settings invariant under evidence/inference hashes.
