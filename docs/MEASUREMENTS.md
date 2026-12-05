# Scientific measurements

This document defines the **approved target scientific measurement, inference,
storage and reporting contracts** and records remaining validation and cutover decisions. The inventory is a design specification, not a registry of
implemented products. The temporary implementation crosswalk at the end preserves
current measurement identities until reconciliation. No runtime changes,
migration or trajectory recalculation are authorized by this document alone.

## 1. General scientific contract

- Define analyses by physical estimators, not biological selections. Domains,
  motifs, glycans, protomers, lipids, ligands, waters and ions are configurable
  selections. Validate mathematical and chemical prerequisites; never silently
  expand a selection or substitute another estimator.
- Separate measurement engines (observations), estimators (reductions) and
  reporting products (presentation). Shared engines are ownership boundaries,
  not mandatory modules, classes or trajectory passes. Reuse compatible searches
  and reductions, not scientifically different estimands.
- Use topology identities (residue index plus chain context, not repeating
  residue numbers); use bonded whole molecules before grouping molecular types.
  Multi-residue glycolipids need one physical owner and one appropriate anchor.
- Distinguish measured zero, absent population, missing observation and invalid
  denominator. Absent optional targets remain missing; invalid required
  selections fail. Preserve complete frame and identity coverage.
- Record effective selections, chemical roles, units, cutoffs, weighting,
  coordinate reference, population and denominator. Coordinates/cutoffs are Å,
  time ps unless stated, SASA nm², MSD Å² and diffusion nm²/ns.
- Geometric proximity, contacts, occlusion, enrichment and clustering are not
  binding affinity, free energy, causality or validated metastability.

### Coordinate provenance and periodic geometry

| Role | Use |
|---|---|
| Source coordinates (as loaded, before fitting) | Membrane, contacts, solvation and physical geometry |
| Optional MSD source | Diffusion only; topology/order, frames and times must match |
| Fitted coordinates | Alignment-defined structural metrics; never diffusion |

Use the current periodic box and validated minimum-image geometry. Pre-rotated
or recentered trajectories can bias physical observables. Incremental
minimum-image steps assume unaliased intersample motion and do not guarantee
whole-molecule unwrapping. Preserve mass-weighted COM versus COG, pointwise
versus all-pairs distance, fixed versus dynamic populations, projection/PBC
limits, atom chemistry and precision. Do not deduplicate superficially similar
helpers without independent numerical and topology validation.

## 2. Reporting contract and visual grammar

### Eligibility and resolution

Every enabled, scientifically supported estimator receives a canonical
system-aggregated baseline composition for each compatible requested
grouping, subject to section 5 interaction screening. Reporting tiers
classify products, not estimators. Enabling a detector does not enable all
its reductions. Keep distinct estimands separate; do not duplicate equivalent
products. Use the approved residue (including sugar residue), lipid-type,
molecular-type or selection resolution from the inventory and section 4.
Additional grouping dimensions (chain, leaflet, species, component, state)
multiply numerical estimates, not necessarily files.

Baseline figures show absolute system estimates and compatible contrasts,
with pointwise 95% CIs where supported. Valid descriptive estimates remain
visible without invented intervals; identify unavailable estimates and
uncertainty separately. Diffusion is descriptive. No trajectory-time
histories or individual replicas, atoms, bonds, carbon sites, molecules
or episodes in baseline figures. These are supplementary on explicit
request only. Single-origin MSD is a history diagnostic; origin-averaged
lag and aggregate episode-duration/survival are intrinsic axes and eligible.
Supporting computations and diagnostics need no independent baseline.
Report every screened, unsupported or unavailable requested product and
reason in the publication manifest; do not silently omit it.

### Canonical shapes and rendering

Resolve shape from scientific identity axes and intrinsic coordinates,
not number of systems or replicas. The four families are:

| Shape | Default rendering | CI resolution | Optional compatible variant |
|---|---|---|---|
| Scalar | System point-and-interval estimates; contrast forest panel | Per selection/component | Consolidated forest across compatible selections |
| Categorical | Horizontal grouped points and intervals | Per category | Composition display only for mutually exclusive exhaustive fractions |
| Spatial or sequential | Ordered profiles with pointwise CI bands; spatial maps for multidimensional grids | Per bin/position | Step/marker profiles, DSSP state overview, orthogonal density slices |
| Pairwise | Consolidated heatmap atlas | Per eligible pair | Two-group ordered connectivity/arc plot |

Use original scientific units and common axes/scales for comparable
panels. Show absolute estimates and directly calculated contrasts together
where practical; use a companion composition when needed for legibility.
No default scalar bars, smoothing, missing-value interpolation or
independent-frame distributions. Separate incompatible units. Do not
calculate contrasts or confidence intervals in rendering; consume section 5
records. Pointwise intervals are not simultaneous or adjusted significance.

**Scalar and categorical.** Use points for system estimates and supported
intervals; contrast reference zero, absolute enrichment reference one.
Use configured biological category order with stable deterministic fallback.
Missing species are unavailable, never zero. Facet compatible leaflets,
regions and components. Stacked composition is not appropriate for
overlapping contact occupancies or other nonexhaustive fractions.

**Ordered profiles.** Preserve physical distance, sequence, lag or
episode-duration axes. Use discrete markers/steps when appropriate;
Kaplan–Meier is a step function. Break lines and CI bands at missing
positions and chain boundaries. Show separate coordinated chain panels.
DSSP retains full state assignments in evidence and configurable state
grouping in quantitative occupancy/contrast profiles. Optional dominant
state tracks are descriptive; contiguous annotated secondary-structure
regions require at least four residues and do not change occupancy.
Use validated topology correspondence for cross-system residue comparisons.

**Spatial maps.** 1D density uses profiles; 2D density uses matched
system/contrast maps; 3D density uses orthogonal slices at explicitly
defined physical coordinates, with supported uncertainty information.
Integrated projections are optional distinct reductions with their own
units and upstream inference, never renderer-side integration of CIs.
Use matched grids, common extents/scales and equal spatial aspect ratio
where units match. Defer interactive 3D and isosurfaces initially.

**Pairwise atlas.** Use identical ordered identity axes across absolute
and contrast panels, shared absolute magnitude scale and a diverging
contrast scale centered at zero. Occupancy uses 0–100%; correlation
uses −1 to +1 for absolute coefficients. Absolute enrichment has reference
one. Preserve symmetric undirected and asymmetric directional estimands;
do not force symmetry for convenience. Distinguish measured zero,
screened identity, missing data and missing uncertainty. Use contrast
CI-reference-exclusion markers or companion uncertainty panels and retain
numerical bounds for every supported cell; marker legend must say pointwise,
not adjusted significance. Do not encode unavailable intervals as inclusion
of zero. For eligible interaction identities use the same section 5 union
screen for all compared systems and contrasts.

**Two-group connectivity (optional pairwise variant).** Require exactly
two meaningfully ordered molecular groups and two compared systems,
sufficiently sparse compatible nonnegative pair estimates and a declared
sequence-separation boundary. Within each group, use local arcs above and
long-range arcs below its sequence track; between-group connections join
parallel tracks. Render only supported requested pair products; do not
invent within-group measurements for an intergroup-only request. Width
encodes the larger absolute system estimate using a shared scale; color
encodes ordered contrast direction, with neutral occupancy differences
at absolute difference ≤10 percentage points by default (configurable).
Other estimators require a threshold in their own units. This neutral
threshold is descriptive, not an inferential decision. Encode CI support
separately if shown. Reuse the same numerical pair records and occupancy
eligibility as the heatmap; prefer the heatmap for dense or unordered
pairs, or unsupported connectivity conditions. No new scientific estimator.

### Visual identity, composition and publication

Use one centralized publication style: white background, consistent
sans-serif typography, explicit quantities/units, restrained grid lines,
panel letters A/B/C, shared legends and compatible limits. Define system
colors through validated configuration with stable semantic roles. The
approved SDC4 palette is:

| Role | Hex |
|---|---|
| With glycolipids (teal) | `#006971` |
| Without glycolipids (rust) | `#AA4B26` |
| Neutral contrast / unavailable uncertainty (gray) | `#9EAFB6` |
| Diverging heatmap midpoint (off-white) | `#FAF9F7` |

Absolute points, intervals and profile bands retain their configured
condition colors regardless of marginal CI overlap. For contrast
point-and-interval plots, use the entire supported contrast interval:
teal if strictly above zero for with-minus-without, rust if strictly
below zero, gray if the interval includes or touches zero. Reverse the
direction-to-condition mapping when the contrast order reverses. Color
both the point and its interval consistently. Unavailable uncertainty
uses a gray open marker without an interval, not a filled gray point.
Invalid interval bounds are rejected. Generalize to configured
condition colors for other systems, with neutral gray for reference
inclusion. These encodings indicate pointwise interval support, not
adjusted significance.

Absolute heatmaps use a shared magnitude palette rather than different
system hues. Contrast heatmaps preserve quantitative effect magnitude
using a diverging palette (rust/off-white/teal for the SDC4 comparison),
with separate CI-support encodings. Connectivity colors retain their
declared descriptive direction and neutral-threshold semantics; encode
CI support independently. Do not flatten quantitative maps into
significance categories. Screened cells, missing estimates and unsupported
uncertainty must be distinguishable. Use accessible legends and labels.
Centralize palette constants and contrast color selection in reusable
reporting primitives; no ad hoc substitute orange or teal values.

Optional sequence overlays use validated metadata: separate chain tracks,
light TM/domain shading, dotted glycan attachment markers, restrained
motif brackets/shading, topology-ordered sugar labels and leaflet facets.
One reusable annotation implementation serves profiles, DSSP and pairwise
views; annotation presence never changes numerical evidence.

Consolidate one coherent estimator/grouping question into one composition
where legible: systems together, separate coordinated chains, leaflet
facets, common category/sequence axes, absolute and contrast panels.
Scalar composition is configurable: combine related enabled scalar metrics
into a named scientific summary (recommended for membrane, protein and
glycan properties), or keep estimator-specific compositions separate.
Use exact estimator/run/group identities and explicit ordering; grouping
is presentation metadata, not a new measurement or inference setting.
In combined mode, show compact vertical system point-and-interval
small multiples with direct condition labels and metric-specific absolute
axes, plus a consolidated contrast forest block. Group contrast rows by
compatible units and meaning, with separate labeled numerical axes for
incompatible units; align zero references where practical. Never place
unlike units on one shared quantitative axis or silently standardize effects.
Single-scalar separate mode uses compact vertical absolute and contrast
panels; multi-category separate mode uses horizontal grouped points and
forest rows. Limit tick density, avoid redundant legends/headings, and
move methodological prose to captions or metadata. Keep all requested
eligible numerical products; collapse equivalent visual duplicates only
when equivalence is established, with an explicit presentation record.
Selection of combined/separate layouts must not alter inference, evidence,
eligibility, scientific definitions or numerical exports. Validate named
composition membership, prevent accidental duplicate assignments, and
retain a deterministic separate fallback for unassigned eligible metrics.
Apply the same generic mechanism across molecular classes; no hardcoded
membrane, protein or glycan renderer. Keep incompatible profile/matrix
shapes separate by default. Descriptive diffusion and MSD retain their
own appropriate compositions unless explicitly requested otherwise. Increase figure dimensions before pagination;
keep complete related matrices together rather than arbitrary matrix
blocks. Paginate only when legibility requires it, with consistent axes,
scales and ordering. Do not create a file per species, leaflet, residue,
system or replica by default.

Use deterministic composition identities, filenames, panel ordering and
publication manifests. Export vector PDF/SVG and configurable PNG.
Provide one consolidated statistical table collection with exact estimator,
group, units, system estimates/CIs, ordered contrast/CIs, replica support
and evidence status; canonical numerical records remain Parquet, CSV
and publication tables are optional exports. Avoid individual statistical
table figures/PDFs per analysis. Preserve complete unfiltered saved evidence
even when the presentation is screened.

### Reporting implementation and acceptance

Keep a small general-purpose layer: canonical statistics → figure planning
(shape/grouping/eligibility) → data preparation (order, validated joins,
scales, annotations) → shared rendering primitives → export/publication.
Reuse existing contract/catalog owners; do not create a competing registry
or one bespoke renderer per biological selection. Rendering cannot open
trajectories, rerun inference, invent CIs, change estimands, average
existing CI bounds or silently omit eligible results. Derived projections
and other scientific reductions must be requested and calculated upstream.
Supplementary products reuse saved evidence or report minimal additional
requirements (section 6). Automatic pattern discovery is deferred for
this reporting scope; retain existing evidence until cutover.

Require deterministic numerical and visual reference tests: identical and
reversed contrasts, missing species and missing CIs, exact 20% screening
boundary and union, symmetric/directional matrices, chain/gap handling,
circular contrasts, common scales, optional annotations, disabled outputs,
consolidation before pagination, combined/separate scalar layout parity,
independent unit axes, configurable membership/order, compact scalar tick
legibility, exact palette values, positive/negative/zero-touching contrast
intervals, unavailable-CI open markers and reversed-direction color parity,
exact numerical exports, and supported
versus unavailable figure plans. Test connectivity local/long-range tracks,
neutral threshold and widths against pair records; verify density slice
coordinates and step-function survival. Review rendered synthetic reference
images for scientific readability; production acceptance is separate.

## 3. Measurement inventory

One row per distinct estimator or derived product. Engine labels denote
shared observation provenance. Shape and grouping determine canonical
presentation, not an estimator-specific reporting tier. Approval denotes
scientific design, not implementation correctness. Uncertainty follows
section 5 and presentation follows section 2. Open decisions are validation
requirements, not additional approved estimators.

| Measurement engine | Scientific estimator | Required observations | Shape | Primary axes/grouping | Estimator definition | Units | Uncertainty | Approval status | Validation requirement |
|---|---|---|---|---|---|---|---|---|---|
| Membrane surface geometry | Bilayer normal | Same-leaflet anchor coordinates, local fitted normals, global axis | Scalar | Region | Mean local angular deviation from global normal; comparable one-per-lipid anchors | ° | Per region | Approved definition; validation pending | Verify anchor chemistry, fit support and reference orientation |
| Distance and vector geometry | Orientation relative to reference | Defined molecular axis/vector and reference vector or surface normal | Scalar | Selected vector/axis and reference vector/normal | Mean angle to reference (default); explicit axial or directed convention; cosine selectable | ° or dimensionless | Per selection and reference | Approved definition; validation pending | Validate axis construction and angular reduction |
| Distance and vector geometry | Signed axis crossing angle | Ordered axes, minimum-image separation and handedness convention | Scalar | Ordered pair of compatible molecular axes | Mean signed crossing angle using ordered axes and documented handedness | ° | Per axis pair | Approved definition; validation pending | Validate separation, sign and circular statistics |
| Membrane surface geometry | Thickness | Comparable upper/lower leaflet anchors | Scalar | Whole compatible bilayer | Mean upper–lower leaflet separation using comparable anchors | Å | Per selection | Approved definition; validation pending | Validate anchor chemistry and leaflet coverage; local thickness deferred |
| Membrane area | Area per lipid | Projected area, eligible lipid counts and leaflet assignments | Scalar | Whole leaflet | Projected area / eligible lipid population per leaflet | Å² | Per leaflet | Approved definition; validation pending | Validate population assignment; local APL deferred |
| Bond orientation | Lipid order | Bonded C–H vectors, reference normal, site/species/leaflet identities | Categorical | Lipid type, leaflet | Mean signed −S_CH; equal sites within molecule, then equal molecules within type | Dimensionless | Per type × leaflet | Approved definition; validation pending | Verify tail mapping, bond identity and cohort assignment |
| Displacement | Diffusion coefficient | Lateral MSD curve, lag grid and fit interval | Scalar or categorical | Leaflet, optional species | Per-replica lateral MSD slope over configured fit interval, then system aggregation | nm²/ns | None (descriptive) | Approved definition; validation pending | Validate fit window, lag support and aggregation |
| Displacement | Single-origin MSD | Unwrapped displacement from initial origin, time grid and cohorts | Spatial or sequential | Elapsed trajectory time, leaflet | Mean squared lateral displacement from fixed initial origin; trajectory diagnostic | Å² | Supplementary diagnostic; no baseline CI | Approved diagnostic disposition; validation pending | Validate origin and time grid; optional diagnostic uncertainty deferred |
| Displacement | Multi-origin MSD | Unwrapped trajectories, lag grid, origin coverage and cohorts | Spatial or sequential | Lag, leaflet | Mean squared lateral displacement over valid origins within each replica | Å² | Per lag × leaflet | Approved definition; validation pending | Validate correlated-origin bootstrap, species grouping and lag coverage |
| Spatial distributions | 1D density | Selected entity positions, bin counts, frame-specific bin volumes | Spatial or sequential | Position, selected species or group, optional leaflet | Mean number density per bin (default) or mass density with explicit weighting | nm⁻³ or mass/nm³ | Per bin × category | Approved definition; validation pending | Validate reference, bin volume and mass units |
| Spatial distributions | 2D density | Projected positions, XY bin counts, frame-specific bin areas | Spatial or sequential | XY bin, selected species or group, optional leaflet | Mean projected number density (default) or mass density per area | nm⁻² or mass/nm² | Per XY bin × category × leaflet where applicable | Approved definition; validation pending | Validate projection frame, area normalization and mass units |
| Spatial distributions | 3D density | Selected entity positions, XYZ bin counts and bin volumes | Spatial or sequential | XYZ grid, selected species or group | Mean number density (default) or mass density per volume | nm⁻³ or mass/nm³ | Per XYZ bin × category | Approved variant; validation pending | Validate local reference frame, grid support and volume normalization |
| Spatial distributions | RDF | Radial pair histogram, shell volumes, eligible populations and reference density | Spatial or sequential | Radial bin, selected partner species | Radial pair density normalized by explicitly configured reference number density | Dimensionless | Pointwise per bin × species | Approved definition; validation pending | Validate reference region, shell accessibility, histogram weighting and bootstrap |
| Distance and vector geometry | Minimum-distance proximity | Untruncated or provably complete minimum distances, entity/type identities and chosen reducer | Scalar, categorical or spatial or sequential | Target entity/group × partner type or group | Mean nearest eligible partner distance per target entity, then aggregate | Å | Per target × partner category or residue | Approved definition; validation pending | Validate entity/site distance definition and complete nearest-neighbor search |
| Membrane surface geometry | Signed surface distance | Target positions, defined reference surface and sign convention | Scalar or spatial or sequential | Selection or residue × reference surface | Mean signed distance to configured reference surface with consistently oriented normal | Å | Per selection or residue | Approved definition; validation pending | Validate surface model and sign |
| Geometric contacts / region membership | Composition enrichment | Local species counts and matched reference availability; spatial membership where not contact-defined | Categorical | Molecular type, region, optional leaflet | Local mole fraction / explicitly matched local or global reference mole fraction | Fold | Per type × region × leaflet where applicable | Approved definition; validation pending | Validate reference population and coverage |
| Geometric contacts | Contact count | Distinct eligible physical entity pairs per frame, complete frame support | Pairwise | Residue × residue, residue × lipid type or lipid type × lipid type; other compatible entity axes explicitly configured | Mean distinct eligible physical entity pairs per frame; binary individual-pair mean equals occupancy | Pairs | Per eligible pair | Approved definition; validation pending | Validate configurable cutoff, identity and exclusions |
| Geometric contacts | Atom-pair contact count | Distinct eligible atom pairs per frame with residue and bonded molecule ownership | Pairwise | Residue × residue, residue × lipid type or lipid type × lipid type; compatible axes configurable | Mean count of distinct qualifying atom pairs grouped by requested identity pair; not physical entity-pair count | Atom pairs | Per eligible identity pair | Approved definition; validation pending | Validate distinct atom pair counting, exclusions and lipid-type population interpretation |
| Geometric contacts | Contact neighbors per entity | Distinct physical pair counts or directed incidences and eligible per-frame reference population sizes | Categorical or pairwise | Reference entity type × partner type (directional) | Mean per-frame contacting neighbors per eligible reference entity; C_AB / N_A for disjoint types, 2*C_AA / N_A for identical types | Entities/entity | Per category or directional pair | Approved definition; validation pending | Validate disjoint or identical populations; reject ambiguous overlaps |
| Geometric contacts | Contact-pair enrichment | Observed pair counts, possible-pair counts and matched populations | Pairwise | Entity type × entity type, optional leaflet | Observed contact share / possible-pair share | Fold | Per pair | Approved definition; validation pending | Validate eligible pair population and zero/undefined denominators |
| Geometric contacts | Contact occupancy | Binary physical-pair presence and complete eligible-pair/frame coverage | Pairwise | Residue × residue, residue × molecular type or molecular type × molecular type; no coarser pair axes | Fraction of eligible sampled frames with any qualifying contact; individual-pair binary mean equals occupancy | Fraction | Per selected pair | Approved definition; validation pending | Validate configurable cutoff, entity identity and exclusions |
| Hydrogen-bond detection | Hydrogen-bond occupancy | Qualifying triplets, binary entity-pair presence and eligible frame coverage | Pairwise | Residue × residue, residue × molecular type or molecular type × molecular type; no coarser pair axes | Fraction of eligible frames with any qualifying H-bond | Fraction | Per selected pair | Approved definition; validation pending | Validate chemical roles, cutoff and exclusions |
| Hydrogen-bond detection | Hydrogen-bond count | Distinct simultaneous donor–H–acceptor triplets and complete eligible frame coverage | Scalar, categorical, spatial or sequential or pairwise | Residue or molecular-type participation profile, or pair of such identities | Mean distinct qualifying triplets per frame for requested grouping; count each triplet once within a group or pair | Bonds | Per selection, residue, type or pair | Approved definition; validation pending | Validate distinct triplet identity, chemical roles and exclusions |
| Hydrogen-bond detection | Unique H-bonded partner count | Distinct partner entity identities with at least one qualifying triplet per target/frame | Scalar, categorical, spatial or sequential or pairwise | Selection union, residue, molecular type or approved residue/type pair | Mean unique H-bonded partner entities per target or union; explicit per-entity mean for population grouping | Entities | Per target/group or pair | Approved definition; validation pending | Validate distinct partner identities and explicit union vs population mean |
| Hydrogen-bond detection | H-bonds per reference entity | Distinct triplet counts and eligible per-frame reference population size | Scalar, categorical or pairwise | Reference population with selected partner group or type × type (directional) | Mean per-frame H_AB / N_A for disjoint types; 2*H_AA / N_A for identical intermolecular types | Bonds/entity | Per reference group or directional pair | Approved definition; validation pending | Validate eligible reference denominator and disjoint/identical populations |
| Hydrogen-bond detection | H-bonded neighbors per entity | Distinct connected physical entity pairs and eligible reference population counts | Scalar, categorical or pairwise | Reference population with selected partner group or type × type (directional) | Mean number of distinct H-bonded neighbors per reference entity | Entities/entity | Per reference group or directional pair | Approved definition; validation pending | Validate shared geometric neighbor reducer and eligibility |
| Geometric contacts / hydrogen-bond detection | Connected partner fraction | Unique connected partner count and eligible partner population | Scalar, categorical, spatial or sequential or pairwise | Selection, residue or molecular type; approved residue/type pair when pairwise | Mean per-frame fraction of eligible partners connected by selected contact criterion | Fraction | Per target/group or pair | Approved definition; validation pending | Validate partner denominator and union vs population mean |
| Geometric contacts | Residue occlusion | Unique contacted target-site identities, partner groups, eligible site counts and exclusions | Pairwise or spatial or sequential | Residue × partner category or residue | Mean unique contacted target atoms / eligible selected target atoms | Fraction | Per residue × partner or residue | Approved definition; validation pending | Validate atom eligibility, exclusions and union |
| Geometric contacts | Coordination count | Unique partner entity identities per target or union and frame coverage | Scalar, categorical, spatial or sequential or pairwise | Individual target or selected union × partner type; residue × molecular type | Mean distinct contacting partner entities within specified cutoff per target or union | Entities | Per target × species | Approved definition; validation pending | Validate selected site chemistry, entity identity and target union |
| Geometric contacts | Normalized coordination count | Unique partner counts and eligible target-site counts | Scalar, categorical or spatial or sequential | Target group, type or residue/sugar position × coordinating species | Mean per-frame unique partner count / eligible selected target-site count | Entities/site | Per target × species | Approved definition; validation pending | Validate site denominator and weighting |
| Geometric contacts | Coordination occupancy | Presence of at least one qualifying partner per target and complete frame coverage | Scalar, categorical or spatial or sequential | Target group, type or residue/sugar position × coordinating species | Fraction of eligible frames with any partner per target; explicit mean of target occupancies for population grouping | Fraction | Per target × species | Approved definition; validation pending | Validate target vs population support |
| Geometric contacts | Shared-entity bridge occupancy | Same partner identity across both targets in same frame; chemical qualification if requested | Pairwise | Target pair; bridging species as grouping | Fraction of eligible frames with same partner entity contacting both targets; optional chemical qualification | Fraction | Per target pair × species | Approved definition; validation pending | Validate bridge chemistry and event identity |
| Gyration tensor | Radius of gyration | Periodic-consistent coordinates, center and weights | Scalar | Selection | Mean Rg; mass-weighted default, equal-site weighting selectable | Å | Per selection | Approved definition; validation pending | Validate weighting, center and periodic reconstruction |
| Structural alignment | RMSD | Reference and fitted coordinates, fit and measurement identities | Scalar | Selection | Mean RMSD using explicit fit selection, reference and measurement selection | Å | Per selection | Approved definition; validation pending | Validate alignment and atom correspondence |
| Structural alignment | RMSF | Fitted coordinate moments by eligible residue/site and time coverage | Spatial or sequential | Chain, residue | Residue-level RMS fluctuation with explicit fit/reference; Cα for conventional protein backbone | Å | Per residue | Approved definition; validation pending | Validate residue reduction and correlated-frame uncertainty |
| Secondary structure assignment | DSSP | Per-frame residue state assignments and complete residue/frame coverage | Spatial or sequential | Chain, residue, state | Fraction of frames per assigned secondary structure state; configurable grouping of full states | Fraction | Per residue × state | Approved definition; validation pending | Validate state mapping and complete coverage |
| Surface accessibility | SASA | Per-frame accessible surface by selected residue/group, radii and probe | Categorical or spatial or sequential | Individual protein/sugar residue or bonded lipid type (configurable compatible grouping) | Mean solvent-accessible area with documented radii and configurable probe | nm² | Per residue or lipid type | Approved definition; validation pending | Validate target identity, radii/probe, matched reference where relevant and per-lipid weighting |
| Surface accessibility | SASA burial | Matched isolated and environment SASA at same target and frame | Categorical or spatial or sequential | Individual protein/sugar residue or bonded lipid type (configurable compatible grouping) | Mean matched isolated minus environment SASA | nm² | Per residue or lipid type | Approved definition; validation pending | Validate target identity, radii/probe, matched reference where relevant and per-lipid weighting |
| Distance and vector geometry | Endpoint distance | Defined endpoint coordinates and periodic image | Scalar | Defined endpoint pair | Mean distance between explicit atom, COM or COG endpoints | Å | Per pair | Approved definition; validation pending | Validate endpoint construction and periodic image |
| Distance and vector geometry | Projected endpoint displacement | Endpoint displacement and projection axis/plane | Scalar | Endpoint pair, projection axis or plane | Mean signed axial projection or planar displacement magnitude | Å | Per pair × projection component | Approved definition; validation pending | Validate projection reference and periodic image |
| Distance and vector geometry | Spatial span | Periodic-consistent selected coordinates and axis | Scalar | Selection, axis | Mean maximum minus minimum coordinate along selected axis after periodic reconstruction | Å | Per selection × axis | Approved definition; validation pending | Validate periodic image and axis |
| Distance and vector geometry | Relative position | Selected positions/centers, reference frame and periodic displacement | Scalar | Selection pair, component | Mean relative displacement component in explicit reference frame | Å | Per pair × component | Approved definition; validation pending | Validate reference selection and periodic image |
| Gyration tensor | Shape anisotropy | Gyration tensor eigenvalues and weights | Scalar | Selection | Mean relative shape anisotropy using same weighting conventions as Rg | Dimensionless | Per selection | Approved definition; validation pending | Validate gyration tensor and degeneracy |
| Torsion geometry | Dihedral angle | Ordered torsion sites and per-frame periodic angles | Scalar | Defined torsion | Circular mean angle when meaningful; circular uncertainty | ° | Per torsion | Approved definition; validation pending | Validate torsion identity, multimodality and circular inference |
| Torsion geometry | Conformational categories | Per-frame torsions and specified state bins | Categorical | Residue or selection, state | Fraction of eligible frames in each configured documented state bin | Fraction | Per target × state | Approved definition; validation pending | Validate state boundaries and coverage |
| Geometric contacts / hydrogen-bond detection | Restricted mean episode duration | Persistent event identities, sampled times, censoring and common supported horizon | Scalar, categorical, spatial or sequential, or pairwise | Target × partner grouping at approved pair axes where pairwise; contact, H-bond, salt-bridge or coordination event | Integral of replica-averaged Kaplan–Meier survival to common supported horizon τ | ps | Replica-cluster bootstrap per reported group | Approved definition; validation pending | Validate horizon, sampled duration convention, censoring and support |
| Geometric contacts / hydrogen-bond detection | Event survival function | Onset-defined episode durations, censoring and replica identities | Spatial or sequential | Episode duration, target and partner grouping | Equal-replica mean of supported Kaplan–Meier survival curves on common duration grid | Fraction | Pointwise replica-cluster bootstrap | Approved definition; validation pending | Validate risk sets, tied events, support and dependence |
| Derived statistics | State-conditioned mean | Matched framewise state labels and observable values; state/observable support | Resolved from underlying observable and state grouping | State × observable | Equal-replica mean of supported within-replica conditional means; report state occupancy separately | Underlying units | Paired state–observable replica-aware block bootstrap | Approved definition; validation pending | Validate explicit state definitions, effective support and missingness; shared-state model fitting deferred |
| Derived statistics | Correlations | Matched within-replica observable series, support and temporal dependence | Pairwise | Observable × observable | Equal-replica mean of within-replica Pearson (default) or Spearman coefficients | Dimensionless | Paired replica-aware block bootstrap per observable pair | Approved definition; validation pending | Validate joint dependence, stationarity and constant/periodic inputs |

## 4. Special estimator contracts

### Contacts, coordination and occlusion

Geometric contact detection shares compatible periodic searches, identity
mapping, cutoffs and exclusions across occupancy, counts, neighbors,
coordination, contact-derived enrichment, occlusion, bridging and residence.
Hydrogen bonds require chemical criteria; salt bridges are an optional
chemically restricted criterion of the geometric contact engine. Spatial composition enrichment additionally
requires region membership. Different selections alone do not create new
analyses; incompatible criteria require distinct observations.

For geometric contacts, hydrogen bonds and salt bridges, atom/site/bond
identities are internal detection identities. Observations must support
aggregation to approved residue (including sugar residue) or bonded
molecular-type reporting identities before baseline statistical analysis. Retain the per-frame grouped reductions and eligible denominators
needed for temporal and replica inference. Individual atom/bond/molecule
histories are optional supplementary products, not baseline axes. Compute
the requested reduction before bootstrapping; do not sum individual bond
occupancies or confidence intervals to obtain grouped occupancy or uncertainty.

Interaction-pair products retain protein residue and individual sugar-residue
identities, and lipid-type identities (whole bonded lipids mapped to type).
Default pairs: residue × residue, residue × lipid type, lipid type × lipid
type. Other compatible molecular types (e.g. solvent species) can be
configured. Grouping/identity mapping is configurable within these limits;
named domains, chains, glycan chains and selections restrict the included
population or facet the product, not replace pair axes with coarser
domain/whole-selection/pooled-lipid totals. Chain context must remain distinct.
Single-target coordination unions and explicit nonpair scalar estimators
are not prohibited by this pair-axis rule. Individual physical molecule or atom-pair identities remain supplementary only.

Atom-pair contact count is distinct from physical entity-pair count: count
each eligible unordered atom pair once per frame (or explicitly directed
incidence where appropriate), then group by the configured residue/type
pair before temporal and replica inference. Do not deduplicate atom pairs
to physical entity pairs for this estimator. Lipid-type totals depend on
population size; do not silently substitute normalized counts. Sugar
residues are treated like protein residues for pair grouping.

For physical entity-pair reductions (not atom-pair count), collapse atom
contacts to distinct eligible physical entity pairs per frame. Individual-pair
binary count equals occupancy, so do not emit both. Population
any-contact occupancy may saturate. Recommended reductions are occupancy
for residue pairs, unique partner coordination for residue × type, and
pair count plus directional neighbors for type × type. Other explicitly selected valid estimators retain canonical figures subject
to section 5 eligibility. Occlusion is the fraction of eligible
target sites touched, with union fractions counting each site once; partner
fractions can overlap. It is not SASA burial. Current protein occlusion
excludes same-chain neighbors within ±2 sequence positions; preserve explicit
exclusions rather than assuming this is universal.

For disjoint populations A/B, let C_AB be distinct unordered contacting
pairs and N_A eligible reference entities. Neighbors per A = C_AB/N_A.
For identical populations, exclude self-pairs, count each unordered pair
once and use 2*C_AA/N_A. Raw counts are symmetric for undirected events;
neighbor counts are directional. Initially support disjoint or identical populations; reject ambiguous
nonidentical overlaps until explicit directed incidence rules are validated. Normalize per frame
before temporal and replica aggregation; do not substitute a ratio of means.
Retain counts and population denominators. Neighbor counts still depend on
partner availability.

Coordination counts unique partner entities per target or composite union.
Water hydration and ions are instances of this estimator. A partner touching
several sites counts once; per-residue sums cannot reconstruct whole-target
unions. For population grouping distinguish equal-target means from union
counts. One water oxygen per molecule is a valid representative; polar N/O,
sugar oxygen and whole-heavy-atom target selections are distinct. Record
site counts and chemistry; zero eligible sites are unavailable. Historical
membrane hydration uses topology residues, not automatically bonded lipids.
Use chemistry-justified cutoffs consistently across conditions. Site-normalized
counts and any-partner occupancy are distinct optional estimators, not
supplementary-only products.

### Hydrogen bonds

Count distinct donor–hydrogen–acceptor topology triplets per frame; multiple
bonds can connect one entity pair. Pair occupancy collapses triplets to
binary presence; unique H-bonded partners collapse to physical entity
identities. Selection-wide bond totals count each triplet once; per-residue
participation counts each incident triplet once for that residue (a bond
between two reported residues contributes to both). Do not sum such
participation profiles to recover a selection-wide total. For a grouped
population, distinguish union counts from population-normalized means.
Keep chain and bonded molecule identities distinct before aggregation.
Grouping determines the output shape; no separate analysis or automatic
additional plot is required for each grouping. Use bonded whole molecules for intermolecular lipid exclusions.
Validate protonation, donor/acceptor roles and topology connectivity. Current
defaults: donor–acceptor ≤3.0 Å, D–H–A angle ≥150°, donor–H pairing cutoff
1.2 Å where applicable (exact boundary behavior must be validated).

Recommended estimators are occupancy for residue pairs, bond count and
unique H-bonded partner count for residue × type, and bond count and bonds
per reference entity for type × type. These are recommendations, not
reporting-tier restrictions; each explicitly enabled compatible reduction
receives its canonical figure subject to section 5 eligibility. Count both
chemical directions once per distinct triplet.
For disjoint A/B, bonds per A = H_AB/N_A; for identical populations use
2*H_AA/N_A for intermolecular bonds. Apply the same per-frame normalization,
eligibility and missingness as contacts. Reference direction is distinct
from donor/acceptor direction. Counts can exceed one; they are not occupancy.

### Salt bridges as a geometric contact criterion

Salt bridges are not an independent estimator. Restrict geometric contact
detection to validated oppositely charged molecular groups and a configured
distance cutoff. Use explicit charge-group membership, protonation,
topology identities and exclusions. For physical-pair reductions collapse multiple qualifying atom pairs
to one connected physical residue/entity pair per frame; retain distinct atom
pairs for an explicitly requested atom-pair count. Reuse existing
contact occupancy, distinct pair count, unique partner coordination,
population-normalized neighbors and episode estimators; apply the same
per-frame reductions, denominators, missingness and grouping rules.
A group-pair count is not an atom-pair count. Recommended reductions are
occupancy for residue pairs, unique partners for residue × type, and pair
counts plus directional normalized neighbors for type × type.

Initial salt-bridge compatibility is restricted to molecular charged
groups; mobile inorganic ions are excluded from the salt-bridge criterion.
Ion coordination and shared-ion bridging remain distinct existing
solvation measurements, not salt bridges. Do not add new inorganic-ion
salt-bridge support at this stage. An interaction can satisfy both
hydrogen-bond and salt-bridge criteria. Exact charge-group eligibility,
protonation, atom selection and cutoff validation remain open.

### Enrichment, cohorts and local availability

| Metric | Definition |
|---|---|
| Possible unordered pairs | N_A*N_B for disjoint types; N_A*(N_A−1)/2 for identical types |
| Contact-pair enrichment | Observed contact share / possible-pair share; complete graph gives 1 |
| Matched local contact fraction | C_s/A_s, where C_s contacts are a subset of A_s available anchors |
| Matched local composition fold | (C_s/ΣC)/(A_s/ΣA) |

Use the same molecular anchor population for numerator and denominator.
Available noncontacting species give zero contact fraction; absent species
or undefined reference give NaN. No contacts in any species makes composition
fold undefined. Whole-leaflet and legacy unmatched local folds have different
denominators; never substitute them for matched local folds. Historical corrected
fields are `mean_matched_local_contact_fraction` and
`mean_matched_local_enrichment`. Molecular cohorts are an aggregation operation, not an independent estimator.
Pool eligible numerators and denominators before ratios; match chemical
moieties across cohorts. A missing
glycan headgroup cannot be treated as equivalent to ceramide. Enrichment is
neither affinity nor a steric-size correction.

### RDF, density and bridges

RDF is a radial pair histogram normalized by shell volume and reference
number density, not a unique-partner count. Record the density reference and
use comparable definitions across conditions. Historical `g_bulk` uses
full-cell density. Optional `g_aqueous_reference` excludes a membrane slab:
V_ref = V_cell*(1−2h/L), for half-width h and axis length L in supported
orthorhombic geometry. Neither corrects inaccessible shell volume; half-shell
access can yield g(r)=0.5 at the correct reference density. Accessible-shell
correction needs independent validation. First-minimum candidates and shell
stability are diagnostics, not automatically selected coordination cutoffs.
RDF per-bin bootstrap remains unimplemented/unvalidated in the documented
legacy workflow.

Density supports 1D, 2D and 3D grids, with number weighting by default and
explicitly selectable mass weighting and units. Record projection, bin
volume/area and reference frame. Membrane-relative density follows translation by circular
phosphate-leaflet midpoint, not tilt or undulation. Local maps may use an
ordered domain-pair XY reference; projected density is not volume density.

A geometric bridge requires the same partner identity at both targets in
the same frame. The existing chemical water-bridge criterion requires two
different water H atoms donating to distinct acceptors; it does not cover
all bridge orientations. Complete configured pair traces include measured
zeros; unknown/untracked pairs fail. Temporal-shift bridge controls are deferred. Historical spatial
ion translations can violate steric accessibility. Reference percentiles
are not CIs or p-values. Steric potassium audits test geometric sensitivity,
not insertion energy or cooperativity.

### Sampled episodes and survival

Use a persistent physical target–partner event identity and extract episodes
independently within each replica. Default to uninterrupted sampled contact
(zero gap tolerance); optionally allow interruptions specified in physical
time units or distance hysteresis with explicit entry/exit cutoffs.
Record the exact gap boundary convention; unknown observations or missing
trajectory intervals must not be treated as observed breaks or bridged.
Gap-tolerant episodes are not unrestricted intermittent autocorrelation.
Sampled histories cannot establish continuous physical lifetimes.

Default observed span for contact frames i through j is t[j]−t[i], including
permitted gaps; a one-frame episode has zero observed span, not proven zero
physical lifetime. Optional interval-imputed duration adds the next sample
interval (legacy terminal median interval convention must be labeled and
validated; unavailable with only one sample). Legacy lipid duration uses
imputation and solvation duration uses observed span. Record sampling
resolution and convention; compare only compatible sampling/definitions.
Occupancy uses sampled frames, not elapsed-time weighting on irregular grids.

Exclude episodes already ongoing at the start or following unknown coverage
when onset is unobserved. Retain onset-observed episodes still ongoing at
the end of valid coverage as right-censored at the last confirmed duration.
A gap of unknown coverage is not a confirmed dissociation. Preserve episode
identity, start/end observations, duration, censoring, sampling interval,
criterion, molecular grouping and replica. Validate ties, zero-duration
episodes, irregular grids and boundary handling.

Use Kaplan–Meier per supported replica: S(t) = product over event times
u ≤ t of (1 − d_u/n_u), with d_u completed episodes and n_u at risk immediately
before u; ties retain censored episodes at risk for events at the same time.
Average supported replica curves equally on a common supported duration grid,
not by pooling episodes. Record risk sets, contributing replicas, censoring
counts and duration coverage. Do not extrapolate unsupported tails or change
replica composition silently along the curve.

The default scalar duration summary is restricted mean sampled episode
duration (RMST), integral of S(t) from 0 to τ, in ps. Use a recorded common
restriction horizon τ supported by all included replicas and compared
systems; do not extrapolate. Integrate the step function exactly. Optional
median survival duration is unavailable if S never reaches 0.5. Completed-
episode arithmetic mean and maximum observed duration are diagnostics;
parametric dissociation-time fits are deferred, not mandatory.

Resample independent replica clusters for pointwise survival and RMST CIs
and contrasts when supported; do not bootstrap individual episodes as
independent. Any future within-replica resampling must preserve recurrent
event dependence and not manufacture episode boundaries. With few replicas,
report support and limited inference rather than treating more bootstrap
draws as more independent observations.

Methodological references: [Luzar & Chandler (1996)](https://doi.org/10.1038/379055a0)
on hydrogen-bond kinetics; [Song et al., PyLipID (2022)](https://doi.org/10.1021/acs.jctc.1c00708)
on contact hysteresis and lipid kinetics; [Royston & Parmar (2013)](https://doi.org/10.1186/1471-2288-13-152)
on RMST. KM/RMST applied to sampled MD episodes with equal replica weighting
is the approved design choice, not a claim of validated physical off-rates.

### Membrane geometry and order

Use one anchor per physical lipid and comparable headgroup heights. Initial
scope includes global thickness (upper minus lower leaflet anchor height)
and whole-leaflet APL (projected periodic area / eligible lipid count).
Local thickness, curvature and local APL are deferred; do not generalize,
enable or implement these now. Local normals remain supported for approved
normal/orientation estimators; require sufficient well-conditioned anchors.
Circular leaflet geometry requires normal perpendicular to lateral vectors;
in-plane shear may be supported, normal shear fails. Existing local
height/footprint maps require orthorhombic boxes and planar assumptions.
Footprint accessible area is projected disk-union grid quadrature, not
molecular free area. Leaflet population counts may be necessary internal
denominators; standalone population/count and leaflet-change products are
not current reconciliation priorities.

Fixed initial APL/MSD cohorts, fixed lipid-order leaflets and dynamic leaflet
assignments are distinct. Signed −S_CH uses bonded C–H vectors and a defined
normal; equal-site within lipid then equal-lipid means differ from site-weighted
profiles. Baseline groups by lipid type and leaflet, not carbon position.
Default weighting is equal sites within each molecule followed by equal
molecules within each type. Record the tail mapping and weighting. Packing and order do not alone
establish fluidity or mechanical moduli.

### Displacement and structural geometry

Lateral MSD uses incremental minimum-image displacements; check drift,
aliasing, finite size, wrapping and lag support. Single-origin and
multi-origin estimates are distinct; multi-origin FFT averages overlapping
origins with regular sampling and fewer origins at long lag. From MSD=4Dt,
D (nm²/ns)=2.5 × slope (Å²/ps). Fit each replica over an explicit configured interval before system
aggregation; current multi-origin
fits require at least four positive lag points. High R² does not establish
asymptotic diffusion; diffusion coefficients remain descriptive.

Preserve explicit fitting versus measurement selections and reference for
RMSD/RMSF. Conventional protein backbone RMSF uses Cα; other compatible
residue reductions must be specified. Current domain
orientation uses terminal 10% CA centers (minimum four CA); TM orientation
uses sequence-oriented PCA axes. Current local TM tilt is acute (0–90°),
using upward-oriented normals from both reference leaflets, each requiring
five well-conditioned local anchors. Signed crossing uses ordered axes and
minimum-image separation; degeneracy is missing. These are implemented variants; generic orientation defaults to degrees,
with explicit axial/directed convention and optional cosine. Endpoint
choices include selected atoms, COM and COG.

Glycan geometry uses an attachment-to-distal endpoint minimum-image vector,
normal/lateral projections, attachment-relative coordinates and equal-heavy-
atom gyration tensor in the attachment image. Mass weighting is the generic Rg and anisotropy default; equal-site
weighting is an explicit alternative, not interchangeable.
Zero orientation vector or collapsed anisotropy is undefined. Preserve
endpoint, axis, sign and periodic-image conventions. Dihedral means require
circular treatment; operational Ramachandran bins are not DSSP.

SASA uses probe-inflated geometric surface, explicit element radii, compatible
frames and compact periodic targets; burial is matched isolated minus
environment SASA. Baseline SASA and burial are configurable by individual
protein residue, sugar residue or bonded lipid type. For lipid types sum
selected atom surfaces within each eligible physical lipid, then use the
mean per lipid of that type; record eligible populations and matched
isolated/environment identities. Do not silently pool species or report
whole-selection totals as the baseline. Incomplete target membership is
missing, not partial SASA.
Reuse exact frame/identity joins rather than recomputing when sufficient.

### Derived statistics

**State-conditioned mean.** Default to explicitly configured, physically
interpretable states (thresholds, intervals, interaction presence or
conformational categories). Use common state definitions across systems and
replicas. For each replica and state, average the observable over jointly
valid frames assigned to that state. Report state occupancy separately as
state-assigned frames / valid state-label frames; preserve jointly valid
outcome counts and missingness. State absence makes its conditional mean
unavailable, not zero. Aggregate supported replica conditional means equally
and disclose replica membership; do not pool raw frames. A conditional mean
and state occupancy describe different quantities.

Use paired temporal-block resampling of labels and outcomes, with replica-aware
aggregation and recomputation of conditional means, occupancy and contrasts.
Apply section 5 provisional support safeguards to conditional CI eligibility,
using the supporting replica population and effective independent observations
of the conditional estimator. Validate effective support estimation for
conditional ratios and require both systems to qualify for inferential contrasts. Below support thresholds report descriptive values
with explicit insufficient-support status; no universal occupancy cutoff.
Unknown effective support does not qualify for a CI.

Shared-state model fitting and clustering are deferred for this scope.
Explicit configured state definitions remain supported. Historical shared
clustering uses common features and scaling, replica-balanced fit,
deterministic seed and recorded model. Distinguish inference conditional
on the fixed fitted state model from uncertainty of model fitting. Geometric
clusters are not validated metastable states or causal coupling; temporal gaps
affect transition support. No new mandatory kinetic modeling dependency.

**Correlation.** Compute Pearson (default) or Spearman (optional) on matched
valid observations within each replica, then take the equal-replica arithmetic
mean of coefficients. This estimates mean within-replica association, not
correlation of pooled frames or Fisher-z aggregation. Constant variables have
undefined correlation; ordinary correlation of wrapped torsions is unsupported
without an appropriate circular estimator. Use reasonably stationary windows;
shared drift can confound association. Require explicitly selected compatible
observable pairs; no automatic exhaustive correlations. Kendall, mutual
information, partial, circular and lagged correlation are deferred.

Resample matched observable pairs together in temporal blocks, recompute
coefficients and aggregate replicas for pointwise 95% CIs and contrasts.
Choose block support based on joint dependence relevant to the statistic;
do not use independent-frame significance tests. Record paired coverage,
effective support and contributing replicas. Correlation is not causation.

Inference safeguards and block-support rules are centralized in section 5.

Methodological references: [Grossfield et al., uncertainty and sampling
best practices](https://doi.org/10.33011/livecoms.1.1.5067);
[Knapp et al., importance of replicas](https://pubmed.ncbi.nlm.nih.gov/30354113/);
[effective sample size for molecular simulations](https://pmc.ncbi.nlm.nih.gov/articles/PMC3017371/).
The conditional support thresholds and equal-replica estimands are approved
MDscope design choices requiring validation, not universal literature rules.

## 5. Global statistical contract (approved design; validation pending)

### Estimand, aggregation and coverage

The independent experimental unit is a simulation replica, not a frame,
molecule, contact event, origin, residue or spatial bin. Calculate the
scientifically specified estimator within each replica, then average replica
estimates with equal weights. Do not pool raw frames or give longer
trajectories or more populated molecular groups greater replica weight.
Estimator-specific conventions (circular quantities, RMST, conditional
means, correlations and nonlinear reductions) take precedence over generic
arithmetic reduction where required.

Use a configured analysis start and common physical-time window across
compared systems by default; determine the common supported intersection
of the intended replica windows, never equalize by frame count alone.
Record exact window, actual times, sampling intervals and coverage.
Validate compatible sampling and use a common grid where required.
Never interpolate missing observations or join discontinuous sequences
without an explicitly validated estimator. Optional full-window estimates
are separately identified, not substitutes for matched contrasts.

Preserve measured zero, absent population, missing observation, invalid
denominator and insufficient uncertainty as distinct statuses. An eligible
pair with no event is zero only when complete eligibility and observation
coverage attest it. Absent species or selections, zero denominators and
undefined correlations remain missing. Required invalid selections fail
preflight. Partial supported descriptive summaries identify contributing
and expected replicas; no complete-population CI if a required replica
is missing or invalid. Conditional states may explicitly be absent in
some replicas: disclose the conditional supporting population and require
comparable definitions/support for contrasts.

### Interaction eligibility and unfiltered aggregation

The default minimum interaction occupancy is 0.20 (inclusive).
Apply the threshold to the unrounded system-level occupancy, computed
from complete unfiltered replica observations with equal replica weighting
over the comparison window. For a comparison retain a compatible identity
if occupancy reaches the threshold in ANY compared system; use the union
of qualifying identities for all compared systems and their contrasts.
For a standalone system apply its own occupancy. Do not treat unavailable
occupancy as zero or fabricate eligibility; distinguish unresolved support
from a confirmed below-threshold interaction.

Retain unfiltered point contrasts wherever compatible, even for screened
identities; screening skips their uncertainty/test calculations, not point
arithmetic. Use this deterministic screening stage before allocating expensive
bootstrap, permutation or contrast-inference work. For occupancy-screened
interaction products, skip inference and visualization of below-threshold
identities; retain their unfiltered point estimates, replica observations,
coverage and explicit screened-out status. Do not remove events, alter
denominators, truncate counts, or change any underlying aggregate because
of the threshold. A qualifying identity in one system retains its valid
zero or low occupancy in another. Apply screening to the same configured
interaction identity and criterion, not to a different molecular pair or
to unrelated estimators. Other interaction-pair estimators use the
same matched occupancy eligibility (counts, pair enrichment, episode/survival
products) when defined for the same pair and criterion. Collect the minimum
binary presence evidence as an internal prerequisite when such screening is
applicable, without automatically enabling an occupancy figure. If occupancy
cannot be defined compatibly or coverage is unresolved, record the reason;
do not infer occupancy from another estimator's magnitude.
Nonpair coordination/solvation, structural quantities, density, RDF and
other unrelated products are not screened by a contact-occupancy threshold.

The occupancy screen is data-dependent and is not a hypothesis test or
proof of scientific irrelevance. Predeclare hypothesis families independently
of observed occupancy/effect; do not apply BH only to screened survivors
and claim confirmatory FDR control over the original family. When optional
confirmatory tests are requested, use a prespecified valid procedure over
the full hypothesis family or conservatively account for untested hypotheses
(e.g. p=1 placeholders for adjustment only, never fabricate measured p-values);
otherwise report screened inference as exploratory and omit adjusted claims.
Pointwise CIs computed after screening are not selection-adjusted intervals.

### Uncertainty and temporal dependence

Default to pointwise 95% percentile hierarchical bootstrap with 2,000
initial draws; optional 10,000 draws for endpoint precision, deterministic
identity-specific seeds, bounded batches, and no retained draw arrays by
default. Reuse existing validated inference code and compatible shared
resampling indices, not a second engine. Adaptive draw counts are optional
after numerical validation. More draws reduce Monte Carlo error, not scientific sampling uncertainty.
With three replicas an ordinary replica bootstrap has 27 ordered resamples
and ten distinct count combinations.

For supported estimators, resample independent replica identities and
contiguous moving temporal blocks within each selected replica occurrence,
recompute the complete replica estimator, then combine replica estimates
and calculate percentile bounds. Maintain paired observations and
numerators/denominators, joint state assignments and comparable axes.
Do not average or subtract existing CI endpoints. Preserve the estimator's
original weighting, identities and time conventions.

Use automatic autocorrelation-informed block length with a starting
heuristic of approximately twice statistical inefficiency g (in frames),
where g = 1 + 2 sum of retained autocorrelations and effective sample
size is approximately N/g. Retain manual override and record the exact
truncation rule, block size and effective support. For nonlinear or paired
statistics use dependence diagnostics relevant to the statistic, not just
one arbitrary input. Validate smaller/larger block sensitivity. Initial
provisional support safeguards: at least 20 estimated effective observations
and approximately 10 nonoverlapping blocks for applicable temporal
inference. Unreliable dependence estimates, unsupported gaps/irregular
sampling or inadequate blocks preclude temporal CIs; do not cap a long
correlation time solely to manufacture support. These are configurable
engineering minima subject to validation, not universal coverage guarantees.

| Estimator class | Evidence and resampling requirement |
|---|---|
| Framewise scalar, occupancy, counts, SASA and coordination | Framewise values or equivalent validated block evidence at approved grouping |
| Enrichment and normalized reductions | Joint matched counts and denominators; recompute ratios in the specified order |
| DSSP and spatial/RDF profiles | Joint state/bin observations, histogram counts and frame-specific reference exposures as appropriate |
| RMSF | Aligned coordinate moments or sufficient aligned-coordinate evidence; recompute nonlinear fluctuation estimator |
| Multi-origin MSD | Dependence-preserving origin/displacement contributions; no artificial displacement across resampled coordinate-block joins |
| Conditional means and correlations | Paired temporal blocks of state/outcome or matched observable observations |
| Event survival and RMST | Replica-cluster bootstrap of supported KM curves, common duration support and horizon; no independent episode bootstrap |
| Diffusion coefficient | Descriptive per-replica fit and equal-replica aggregate; no CI in current scope |
| Circular quantities | Valid circular reduction and uncertainty; undefined result for unsupported angular summaries |

At least two fully supported independent replicas are required for a
system-level bootstrap CI; fewer than five carry a small-replica warning.
One replica may support within-replica temporal uncertainty, labeled as
such, not a population-level CI. Distinguish replica SD, temporal
uncertainty, replica-only intervals and combined hierarchical intervals.
Do not imply that a small-replica bootstrap is definitive or guarantees
nominal coverage. For conditional state support retain the more specific
rules in section 4. All intervals are pointwise unless a separately
validated simultaneous method is explicitly supported.

### Contrasts, optional hypothesis tests and evidence

Default contrast is system B minus A in original scientific units,
with ordered identity and direct bootstrap of the contrast; use circular
differences for periodic quantities. Occupancy differences are fractions
or percentage points, not relative percent change. Optional relative
contrasts require valid nonzero reference denominators. Independent
simulation designs are the default; paired inference requires a documented
scientific pairing and matched labels, not matching names alone.
Resample independent groups separately or genuine paired units jointly.

Absolute estimates and compatible differences are the primary numerical
products. Permutation tests are opt-in, operate on independent replica
estimates and require an appropriate exchangeability/null design. Prefer
exact enumeration where practical; otherwise deterministic Monte Carlo
with valid finite-sampling p-value correction. A 3+3 independent
two-sided absolute mean-difference permutation has 20 assignments and
minimum p=0.10 (without additional ties). Independent-frame tests are
unsupported. Optional BH FDR uses prespecified eligible hypothesis
families with defensible dependence assumptions; do not claim arbitrary
dependence control. Defer additional correction methods. Save null p/q
fields when unsupported/not requested; never derive significance from CI.

Keep evidence categories distinct: pointwise reference excluded/included,
insufficient uncertainty, descriptive only, and valid adjusted statistical
finding. Contrast reference is normally zero; absolute enrichment reference
is one. CI exclusion is not simultaneous, selection-adjusted or
multiple-testing-adjusted significance. Do not rank heterogeneous scientific
effects by raw numerical magnitude across units.

### Canonical statistical records

Extend the existing contracts/statistics.py and saved evidence
infrastructure, not a parallel registry or inference engine. Use a common
logical record contract across scalar, categorical, spatial/sequential and
pairwise products; physical storage may remain efficient typed tables.

| Record field group | Required content |
|---|---|
| Scientific identity | Exact estimator, named run, molecular grouping and intrinsic coordinates, units and criterion/normalization definition |
| Population | System, expected/contributing replica IDs, eligible molecular denominator and coverage |
| Point estimates | Unfiltered replica and system estimates, ordered compatible contrasts, replica SD |
| Uncertainty | Nullable lower/upper bounds, CI level and method, temporal/replica/hierarchical provenance |
| Sampling | Analysis window, sample grid, block length/method, effective support, draw count and deterministic seed |
| Testing | Nullable measured p/q, hypothesis family, design and adjustment method; screening status separate |
| Validity | Estimate/CI/test support and missingness reasons, occupancy eligibility and low-replica flags |
| Provenance | Source identities, settings, numerical definition and saved-data dependency receipts |

Compute scientific reductions in analyses, inference in statistics, and
consume completed saved numerical records in reporting. No trajectory
access in statistics/reporting, no inference inside plotting. Reuse saved
products when provenance and sufficient evidence agree. Minimum retained observations are specified in section 6; physical schema
and layout remain subject to validation and cutover.

Methodological foundations: [Grossfield et al., uncertainty and sampling
best practices](https://doi.org/10.33011/livecoms.1.1.5067),
[Knapp et al., importance of replicas](https://pubmed.ncbi.nlm.nih.gov/30354113/).
The block heuristic, minimum support, draw count and screening policy are
MDscope design choices requiring independent reference and coverage tests.

## 6. Minimum saved scientific evidence and storage

### Retention contract

Default to grouped **framewise observations**, reduced during trajectory
analysis to the approved scientific identities and resolution. Preserve
sufficient evidence to reconstruct requested replica estimates, matched
windows, approved statistical inference and figures without opening the
trajectory again. Do not promise arbitrary retrospective selection,
cutoff or estimator changes when the necessary observations were not saved.
Fixed nonoverlapping block means alone are not generally sufficient for
moving-block resampling, dependence estimation or new matched correlations.
Use more compact sufficient statistics only after independent equivalence
tests for the supported resampling/window operations.

Save a shared per-replica frame/time grid, topology/identity mappings,
selection and criterion definitions, units, coordinate source, eligible
populations, observation coverage and missingness. Separate static metadata
from repeated numerical rows where useful. Distinct analysis instances
must retain their identities. Record product schema and provenance,
including exact evidence dependencies and completion status.

| Measurement family | Minimum retained numerical evidence |
|---|---|
| Global thickness, normal, signed surface distance | Framewise reduced distances/angles; valid-anchor support where relevant |
| APL | Framewise projected area and eligible lipid counts per leaflet |
| Lipid order | Framewise requested type/leaflet order and eligible site/molecule counts; preserve sufficient weights for the chosen reduction |
| 1D/2D/3D density | Framewise bin counts or weighted sums, compatible bin coordinates and physical bin volumes/areas |
| RDF | Framewise radial histogram counts, shell definitions, reference exposures and eligible populations needed for the exact normalization |
| Contact/H-bond occupancy | Framewise binary grouped pair presence and eligibility/coverage; derive from retained counts when exactly equivalent |
| Physical entity-pair, atom-pair and H-bond triplet counts | Distinct requested framewise grouped counts; never substitute one count for another |
| Neighbors, partner fractions, coordination, occlusion | Framewise unique partner or contacted-site counts, relevant eligible population/site denominators, union reductions where requested |
| Enrichment | Matched observed counts, possible pairs or availability counts and reference exposures; preserve denominator distinctions |
| Bridge occupancy | Framewise same-partner presence at approved target-pair grouping; chemistry and coverage |
| RMSD, Rg, anisotropy, molecular geometry and torsions | Framewise reduced values and validity at requested identities |
| RMSF | Aligned coordinates or demonstrably sufficient positional moments for the approved resampling; final RMSF alone is insufficient |
| DSSP and conformational categories | Framewise residue assignments/state codes and valid coverage |
| SASA and burial | Framewise residue/type area, lipid population weighting evidence and matched isolated/environment areas as applicable |
| Single-origin MSD | Diagnostic time axis and framewise MSD |
| Multi-origin MSD | Lag sums/counts and sufficient dependence-preserving origin contributions or coordinate evidence; final lag means alone are insufficient for temporal inference |
| Diffusion coefficient | Per-replica MSD curve, fit interval, coefficient and fit support/diagnostics |
| Episode duration and survival | Persistent event identities, episode bounds/durations, censoring and sampling/coverage; shared episode records for KM and RMST |
| State-conditioned means and correlations | Reuse existing exactly matched framewise states/observables; no duplicate input series |

Persistent physical partner identities are necessary during bridge and
episode extraction. Retain them or valid episode records according to
requested estimators and supported future reuse. Do not claim that changing
gap rules or distance hysteresis is possible from finalized episodes alone.
For sparse storage, retain nonzero grouped observations plus authoritative
eligibility and frame coverage; reconstruct omitted zeros only when
attested. No missing species, failed frame or unknown pair becomes zero.
The 20% occupancy screen occurs after unfiltered aggregation; it must not
delete underlying observations or aggregate estimates.

### Physical storage and lifecycle

Use existing PyArrow/Parquet and NumPy infrastructure first. Parquet is the
primary candidate for typed framewise tables, sparse observations, identity
tables and statistical records. ZSTD level 3 is the initial compression
candidate, not a measured winner. Benchmark compression and layout before
finalizing physical defaults. Use selective column reads, bounded-memory
writes and suitable row groups (initial candidate 32–128 MiB uncompressed).
Dictionary encode suitable low-cardinality categories. Avoid one file
per frame/residue/pair or repeated metadata strings where coded identities
suffice. Dense arrays may use NPY memory mapping or chunked NPZ where
benchmarks justify it. Keep existing atomic checkpoint and publication
semantics. YAML stores resolved configuration; JSON stores manifests and
provenance. CSV is optional export, not a duplicate primary store.
No new HDF5/Zarr/database dependency unless a measured bottleneck and
clear net benefit justify it.

Use safe integer widths for indices and counts, compact categorical codes
and booleans where appropriate. Physical time, accumulated sums/moments,
final estimates and CI bounds use float64; float32 observations are an
optimization only after estimator-specific error and threshold validation.
Reject overflow, lossy identity conversion and unintended precision loss.

Separate essential scientific evidence/identity/coverage from regenerable
replica summaries, statistics and figures, restart state and disposable
scratch. An aligned-coordinate cache needed for inference is essential
evidence regardless of its path name. Remove temporary atomic search data,
full distance matrices and intermediate histories only after verified
publication and recovery safety; never discard evidence needed by enabled
estimators. Do not save bootstrap draws, duplicate CSV tables or individual
atomic histories by default. Create outputs only for requested products;
optional supplementary data must be explicitly requested.

Candidate physical hierarchy: resolved_config.yaml, run_metadata.json and
identity metadata at the appropriate project/replica scope; each replica
contains observations grouped by enabled analysis family and named run,
regenerable summaries, execution checkpoint/cache and a manifest;
project_summary contains statistical products, figures and publication
manifest. Final physical paths and schema migration remain subject to
registry/recovery reconciliation. Generate publication figures as requested
PDF/SVG/PNG products, not as primary numerical evidence.

### Deterministic storage benchmark acceptance

Use representative grouped framewise scalar, residue, sparse pair,
density/RDF and dense-array evidence with small deterministic fixtures
and representative production-scale workloads. Compare Parquet/Snappy
baseline, Parquet/ZSTD levels 1, 3 and 6, appropriate row-group/layout
choices, NPY memory mapping and chunked NPZ for dense arrays. Evaluate
HDF5/Zarr only if existing options show a material dense-array bottleneck.
Compare equivalent numerical contents and reader operations, not different
scientific estimands or unvalidated precision. Include full writes,
selected-column/identity reads, matched-window reads, actual statistical
processing, peak memory, total bytes and file counts. Record environment,
filesystem, versions, fixture size, seed, repetitions and cache conditions;
distinguish cold/warm reads and report variability. Run local deterministic
checks and representative ARC shared-filesystem measurements before choosing
production defaults; do not infer HPC throughput from local SSD results.

| Benchmark criterion | Weight |
|---|---:|
| Statistical read and processing performance | 30% |
| Peak memory consumption | 25% |
| Storage footprint | 20% |
| Write performance | 15% |
| Maintainability and dependency burden | 10% |

Numerical integrity, scientific support, reproducibility, atomic publication
and restart/recovery are mandatory acceptance gates regardless of score.
Use the existing deterministic performance-audit workflow where practical;
do not create a parallel benchmarking framework. Record baseline, results,
tradeoffs and selected format/layout per workload. No benchmark has been
executed by this specification, and compression/layout choices remain
provisional until measured.

## 7. Remaining scientific decisions and validation

Standalone surface height is excluded from the target measurement inventory.
Height coordinates may still be necessary internally for global thickness,
reference-surface distances and other approved estimators. Existing height
outputs remain in the implementation crosswalk for explicit cutover reconciliation.

- Validate approved RMST/Kaplan–Meier episode definitions, common horizon,
  censoring, sampling and replica support against independent reference cases.
- Scope exclusions: local thickness, curvature, local APL, bridge temporal-shift
  controls and shared-state fitting are deferred. Leaflet population counts
  and changes are low-priority reporting products; preserve needed denominators.
  Historical implementations stay until explicit cutover.
- Validate conditional state support, effective sample size and paired block
  inference; validate Pearson/Spearman, temporal dependence and replica aggregation.
- Validate approved definitions, chemistry, cutoffs, supported surface
  estimators, coordinate references, weighting, population eligibility,
  density/RDF normalization and supported selection combinations.
- Reconcile all registered products and shared reducers with the inventory;
  verify numerical equivalence before changing YAML or existing outputs.
- Validate the approved global statistical contract, including screened
  inference, unfiltered aggregation, block support and optional test validity.
- Validate minimum saved-data sufficiency, execute storage benchmarks and
  finalize physical schema/layout, reuse and recovery rules.
- Validate the approved reporting grammar against deterministic numerical
  and visual references and representative production results.

## 8. Implementation reconciliation and target ownership

Source audit: [main d455356](https://github.com/MarionQL/MDscope/tree/d4553560491a7d4b3573735b0bf68c9b675ca163).
This is static source evidence, not executed numerical or production acceptance.
The registry and output contracts describe existing artifacts; the measurement
inventory defines target estimands. Do not infer parity from module names.

| Target family / estimators | Existing source owners (under src/mdscope) | Reconciliation |
|---|---|---|
| Normal, global thickness, signed surface distance | observables/bilayer_normal.py, membrane.py; mechanisms/local_membrane.py, geometry.py, helix_geometry.py | Retain compatible surface kernels; generalize anchors and references; local thickness and curvature deferred |
| APL and order | observables/membrane.py, membrane_order.py; mechanisms/local_membrane.py; pipeline/fused_membrane.py | Preserve fused execution; unify cohort and weighting contracts; local APL deferred |
| MSD and diffusion | observables/msd.py, multi_origin_msd.py, multi_origin_pipeline.py; statistics/diffusion.py | Preserve efficient origin algorithms; diagnostic single-origin history; validate fit and lag inference |
| 1D/2D/3D density | observables/density_1d.py, solvation.py; mechanisms/molecular_distributions.py | Shared binning/normalization where compatible; retain dimensional and reference distinctions |
| RDF | observables/solvation.py, solvation_common.py; statistics/solvation.py | Existing histogram normalization; generalize pair selection; per-bin temporal CI gap |
| Proximity | observables/residue_membrane_distance.py; interactions/ligand_contacts.py; mechanisms/geometry.py | Generalize exact minimum reduction; distinguish cutoff-limited contacts from untruncated distance |
| Contact occupancy/count/neighbors, atom-pair count, enrichment | observables/lipid_contacts.py, lipid_enrichment.py; interactions/ligand_contacts.py; mechanisms/protomer_contacts.py, molecular_contacts.py, geometry.py | Shared physical-pair and distinct atom-pair reductions; preserve residue/type pair axes; validate eligibility and matched reference |
| Salt-bridge criterion | interactions/salt_bridges.py | Existing protein ASP/GLU and LYS/ARG charged sites, default 4 Å; already collapses atom contacts to residue pairs; generalize validated chemistry, exclude inorganic ions |
| Occlusion, coordination, normalized coordination, coordination occupancy, bridge occupancy | mechanisms/residue_occlusion.py, glycan_conformation.py, motif_environment.py; observables/hydration.py, solvation.py, solvation_postprocess.py | Consolidate compatible contact observations and unique-site/partner reductions; retain chemical and event distinctions |
| H-bond occupancy/count/unique partners/bonds per reference/neighbors; connected partner fraction | interactions/hydrogen_bonds.py, lipid_hydrogen_bonds.py; statistics/hbond_profiles.py, interactions.py | Both detectors use MDAnalysis HBA; consolidate compatible detection and physical identity reductions; verify each population denominator, generalize connected fraction |
| RMSD/RMSF | observables/rmsd.py, rmsf.py; pipeline/streaming.py; registry.py | Existing aligned-coordinate evidence; RMSF persisted atom summaries alone cannot supply temporal inference; validate residue reduction |
| Rg, anisotropy | observables/radius_of_gyration.py; mechanisms/glycan_conformation.py | Existing mass-weighted Rg and equal-site glycan tensor; unify explicit weights without changing estimands |
| DSSP, SASA, burial | observables/dssp.py, sasa.py; registry.py | Retain kernels and matched reference joins; verify state/radii/identity coverage and residue/type SASA aggregation |
| Orientation, crossing, endpoint distance/projection, span, relative position | mechanisms/geometry.py, helix_geometry.py, glycan_conformation.py, motif_environment.py | Extract generic vector/axis/endpoint operations; preserve sign, periodic image and degeneracy |
| Dihedral and conformational categories | mechanisms/motif_environment.py, geometry.py | Generalize torsion definitions and state bins; validate circular inference |
| RMST and survival | core/residence.py; observables/solvation_postprocess.py, solvation.py; mechanisms/motif_residence.py | Existing span/imputation, frame-gap reducer and KM risk sets; add physical-time gap support, unknown-coverage handling, common-horizon RMST and replica inference |
| State-conditioned mean | mechanisms/state_outcomes.py; statistics/shared_states.py, time_series.py | Existing conditional outcomes; generic paired blocks, effective support and state occupancy need validation/extension; shared-state fitting deferred |
| Correlations | statistics/residue_correlations.py, coupling.py | Existing raw within-replica Pearson/Spearman is descriptive; coupling correlates block means (different estimand); implement approved explicit-pair aggregation and paired inference |

### Target analysis organization (approved design; implementation pending)

Organize by physical measurement family, not biological selection. Use one
`analyses/` namespace with the following logical family boundaries; choose
a module or package according to actual cohesion and size, not a mandatory
folder or class per estimator.

| Family under analyses/ | Canonical scientific ownership | Key reuse boundary |
|---|---|---|
| contacts | Geometric detection, salt-bridge criterion, pair occupancy/counts, atom-pair counts, partner counts/fractions, coordination, occlusion, bridges and enrichment | Shared physical-entity reductions also accept chemically qualified H-bond events |
| hydrogen_bonds | Donor/H/acceptor detection, distinct triplet counts and triplet counts per reference entity | Use contacts reductions for H-bond occupancy, unique partners, normalized neighbors and connected fraction; preserve distinct triplet multiplicity |
| membrane | Global thickness/APL, bilayer normals, signed surface distance, lipid order | Shared anchor/leaflet and coordinate primitives; local normals retained; local thickness, curvature and local APL deferred |
| distributions | 1D/2D/3D density and RDF | Share compatible binning/exposure logic; RDF shell/reference normalization remains distinct |
| displacement | Single-/multi-origin MSD and diffusion fit | Preserve efficient origin algorithms and specialized execution; single-origin diagnostic only |
| structure | Alignment-defined RMSD/RMSF, gyration tensor/Rg/anisotropy, DSSP, SASA/burial | Separate focused kernels for alignment, gyration, secondary structure and accessibility; no shared algorithm imposed on unlike observables |
| geometry | Orientation, crossing, nearest distance, endpoint distance/projection, span, relative position, dihedral and configured conformational categories | Shared PBC/vector/axis primitives; exact nearest search is not a truncated contact query |
| derived | Episode extraction/reduction, KM/RMST, explicit state-conditioned means and correlations | Saved observations only for offline reductions; incremental episode extraction allowed during execution when needed; shared-state fitting deferred |

The inventory's measurement-engine column describes observation provenance,
not necessarily the canonical reduction owner. For example, H-bond
occupancy originates from H-bond detection but uses the physical-pair
presence reducer owned by contacts. Avoid duplicate estimator implementations
or new independent configuration choices for equivalent aliases. The
49 inventory rows map to these eight logical families; no second executable
inventory is introduced.

#### Responsibility boundaries

| Existing layer | Target responsibility |
|---|---|
| contracts/ | Canonical estimator/product identities, schema, units, supported grouping and evidence requirements; dependency-light declarations, no kernels |
| config/ | Resolve named measurement runs, selections, criteria, options and validate compatibility against contract owners |
| core/ | Topology identity, coordinate/PBC, alignment primitives, chemical-site helpers, persistence and recovery primitives; no biological measurement orchestration |
| analyses/ | Scientific observation kernels and reductions; no CLI, reporting or project orchestration |
| pipeline/ | Own trajectory readers, fused execution, specialized tasks, dependency scheduling, chunk publication, replay and recovery |
| statistics/ | Saved-data system aggregation, temporal/replica inference, uncertainty, contrasts, support and statistical manifests |
| reporting/ | Saved-data presentation only; no trajectory access, estimator recomputation or invented statistics |
| systems/ | Optional system-specific selection recipes and explicitly scoped validation; no competing generic measurement ownership |
| registry.py / planning.py | Derived views of existing canonical contracts, configuration and readiness; no duplicate registry |

Dependency direction: contracts and core/config are lower layers; generic
analysis kernels consume those primitives and must not depend on systems,
statistics, reporting or pipeline. The pipeline schedules analyses and
offline saved-data work; statistics invokes pure scientific reducers where
needed and never reads trajectories. Reporting consumes validated saved
statistics and numerical contracts. Keep declarations import-light. Avoid
cross-family circular imports: shared physical-pair reducers accept
criterion-qualified observations, not detector-specific classes.

#### Observation sharing and execution

Plan requested estimators from validated named runs and compatible selection
identities. Reuse only equivalent observation definitions (coordinate source,
sampling grid, selections, identity mapping, cutoff, exclusions and chemistry).
A superset search may be reused only when exact filtering reproduces each
requested observation and memory/runtime benefit is established. Do not
materialize universal atom-pair histories; reduce framewise or in bounded
chunks and preserve sufficient evidence for requested statistics. H-bond
triplets, physical entity pairs and atom pairs are distinct identities.
Composition/region membership, radial exposure, and exact nearest distances
require their own necessary observations; contact presence cannot reconstruct
them. Keep the current fused stream, missing-product replay, specialized
tasks and atomic checkpoints. No one-pass-per-estimator requirement.

Named selections and system recipes specify scientific questions, not new
numerical engines. Retire overlapping observables/, interactions/ and
mechanisms/ ownership incrementally only when equivalent functionality and
public configuration/persisted contracts are reconciled. No internal module
aliases as a permanent architecture. Preserve current outputs until explicit
cutover and do not silently change estimands. No directory-only rewrite.

Section 9 preserves exact legacy products and dispositions. Its historical
estimands and implementation names are not normative target requirements.
Deferred products do not expand this implementation scope; retain essential
population denominators and historical evidence until cutover. Reconcile
matched local contact fractions, projected accessible area and other distinct
products before removal; do not assume they are equivalent to existing rows.

Acceptance sequence: pin source and generated architecture/config inventories;
establish independent numerical and evidence baselines; consolidate contact
and H-bond reductions first; generalize geometry, structure, membrane and
distributions; implement approved derived estimators; reconcile configuration,
persisted IDs, scheduling and recovery; run independent parity, restart,
memory and production acceptance before removing superseded owners. Update
architecture, import-layer tests and generated dependency map during actual
implementation, not in this documentation-only phase.

## 9. Temporary implementation crosswalk

Historical crosswalk only: current implemented identities are not approved
target products. This crosswalk retains existing mechanism ownership and
scientific distinctions until reconciliation. Sections 1–6 govern target
behavior; historical entries never override scope exclusions or grouping rules. Historical `sdc4_` labels are saved-product identities,
not biological requirements. Existing selection definitions do not activate
analyses; retired `analyses.sdc4_mechanisms` remains rejected. Preserve existing
scientific product IDs and compatibility until an explicit cutover.

| Selectable analysis | Original measurement(s) | Inputs / estimator | Units and missingness |
|---|---|---|---|
| `helix_geometry` | `ectodomain_c_height_A`, `tilt_deg` | Selected domain center relative to comparable leaflet anchors; terminal 10% CA centers define orientation | Å, degrees; <4 CA is an error |
| | `ectodomain_c_membrane_contact_state`, `lipid_contact_atom_fraction`, `lipid_contact_residue_count` | Capped domain-selection/lipid-heavy-atom query; state, distinct contacting target atoms / selected atoms, distinct lipid topology residues | Bernoulli, fraction, residues; selected CA remain CA, not silently expanded |
| | `tm_crossing_angle_deg`, `tm_crossing_handedness` | Sequence-oriented PCA axes, ordered helix pair and minimum-image separation | degrees, sign; degenerate PCA → NaN |
| | `tm_c_tilt_global_deg`, `tilt_local_deg`, `local_normal_deviation_deg` | PCA axis versus fixed z or two fitted local leaflet normals | degrees; sparse/degenerate local normals → NaN |
| `protein_interface` | `tm_interface_residue_pairs`; `gxxxg_c_to_other_tm_residue_pairs`; `gxxxg_interface_atom_contacts`, `interface_residue_pairs` | Reduce the existing complete interprotomer contact table by selected domains and configured helix motif | residue pairs or atom pairs, explicitly distinct; absent optional motif → NaN |
| | Interprotomer pair/residue frames and summaries | Existing `InterprotomerContacts`: observed residue pairs, minimum distance, atom-pair count; complete target residue rows with contacting atom fraction, partner count and any-contact state | Å, counts, fractions; occupancy denominator is every sampled frame |
| `glycan_conformation` | `hs_g_orientation_cos`, `extension_A`, `vertical_extension_A`, `lateral_extension_A` | Attachment-to-distal-terminus minimum-image vector; distal end chosen against attachment | cosine, Å; zero vector orientation → NaN |
| | `radius_of_gyration_A`, `shape_anisotropy`, `vertical_span_A` | Equal-heavy-atom centered gyration tensor in the attachment image, eigenvalues and z range | Å, dimensionless; collapsed anisotropy → NaN; this is not mass-weighted protein Rg |
| | `attachment_relative_tm_x/y/z_A` | Glycan attachment displacement from configured TM-pair midpoint | Å |
| | `lipid_contact_atom_pairs`, `lipid_contact_lipids`, `attachment_lipid_contact_pairs`, `membrane_contact_state` | Glycan/lipid and attachment/lipid capped queries | atom pairs, **residues** for historical `lipid_contact_lipids`, Bernoulli |
| | New `lipid_contact_residue_count`, `lipid_contact_molecules` | Explicit residue count and bonded molecular-owner count | residues versus molecules; never inferred from one another |
| | `hydration_water_count`, `hydration_water_per_heavy_atom`, `ion_*_count` | Unique selected water oxygens / glycan heavy atoms; unique selected monatomic ions | entities, entities/heavy atom; not oxygen-site hydration or RDF |
| | `hs_conditioned_solvation.parquet` | Within-replica mean hydration and ion count conditioned on measured membrane-contact state | descriptive means and contributing frames; no independent-frame significance test |
| `residue_environment` | Protein, glycan, lipid and union occluded fractions | Existing `ResidueOcclusion`; unique contacted target heavy atoms / residue heavy atoms; same-polymer near neighbors excluded | fractions; full residue/time grid includes measured zeros |
| | Polar-atom water coordination and support | Unique waters near residue N/O sites; selected polar/heavy atom counts and both cutoffs persisted | water entities, site counts, Å; zero sites is explicit support, not fabricated hydration |
| `motif_environment` | `motif_m_steric_occlusion_fraction`; protein/glycan/lipid occluded atom fractions; protein-neighbor residues | Capped queries on mapped motif heavy atoms, union of touched target atoms, same-polymer neighbor exclusion | fractions, residue counts; geometric occlusion, not SASA or affinity |
| | `glycan_contacts`, `lipid_contacts`; `hs_contact_residues`, `hs_contact_chains`, `hs_g_contact_state`, `hs_any_contact_state` | Atom-pair counts, distinct glycan residues/chains and per-chain/union Bernoulli traces | pairs, residues, chains, states kept distinct |
| | `hydration_water_count` | Unique selected water oxygens near motif heavy atoms | entities; distinct from polar-site residue hydration |
| | `proline_*_phi_deg`, `psi_deg`, `rama_region` | Configured role and sequence positions, existing periodic dihedral kernel and operational Ramachandran bins | degrees/category; missing backbone → NaN / `missing`; not DSSP |
| | `leaflet_relative_height_A`, `axis_normal_cos`, `to_*_min_distance_A`, `to_HS_min_distance_A` | Motif center relative to selected leaflet, end-to-end CA orientation, same-chain reference motif/glycan minimum distances | Å, cosine; no inferred PROA/PROB identity |
| | Motif SASA; acidic oxygen isolated/environment/buried SASA; sidechain-carbon SASA | Exact residue/time or atom/time joins to existing saved SASA runs; isolated minus environment burial | nm²; incomplete residue membership → NaN; no second FreeSASA calculation |
| `local_membrane` | `local_L_n_lipids`, `height_A`, `curvature_Ainv`, `local_thickness_A` | Comparable anchors in a TM-centered xy disk; leaflet mean heights; conditioned quadratic height fit; upper minus lower | molecules, Å, Å⁻¹; insufficient coverage/rank → NaN |
| | `local_minus_SCH`, `bulk_minus_SCH`; `order_s_L_near/far_n_lipids`, `near/far_minus_SCH`, `near_minus_far_SCH` | Existing membrane-order tail/site mapping; bonded C–H vectors; equal-site means within each lipid then equal-lipid means in each cohort | −S_CH, molecule counts; missing cohorts → NaN; distinct from a site-weighted profile |
| | Residue surface-site height, nearest lipid distance/atom/molecule/species | Local leaflet plane at selected CA plus exact small residue/lipid distance matrix, bonded ownership | Å and explicit topology identities; identities remain outside scalar inference |
| `molecular_contacts` | Region/species/leaflet/moiety specificity, residue contact rows | Shared motif query or region capped query reduced to bonded molecules; molecule's anchor defines leaflet and availability | contacted/available molecules, Å; absent species remain absent; inapplicable moieties omitted |
| | Whole-leaflet, legacy unmatched local, corrected matched local fractions/enrichments | Matched local numerator and denominator use the same anchor population; composition share divided by availability share | fractions/folds; zero denominator or undefined composition → NaN |
| | Accessible area and local number density | Existing leaflet-specific projected protein exclusion grid in region disk | nm², molecules/nm²; operational projected area, not affinity/free area |
| | Motif/region events; continuous and intermittent residence | Existing sampled contact-episode reducer, explicit all-frame denominator, censor flags; intermittent gap=1 sampled frame | ps, frame occupancy, observed/imputed durations remain separate |
| | Molecular cohort comparisons | Configured species cohorts; pool numerator/denominator before ratios, then equal-replica descriptive condition summaries | molecule counts and fractions; no invented CI/p/q |
| `molecular_distributions` | `lipid_leaflet_changes`; counts, density, bulk density, enrichment maps | Molecular anchors in the ordered TM-pair xy frame (or explicit fixed map direction); histogram and leaflet full-area reference | counts, lipids/nm², folds; absent bulk → NaN; no accessible-area correction |
| Existing `hydration` | Former SDC4 sugar hydration | Shared `selections.glycans.sdc4_hs`, existing oxygen-site/unique-water kernel and compartment aggregates | entities/site; same estimator, generic compartment/profile namespace |

Additional current owners requiring reconciliation:

| Existing owner/product | Target family or unresolved distinction |
|---|---|
| Membrane APL, thickness, bilayer normal, order | Membrane geometry/area/bond orientation; fixed vs dynamic populations |
| Lipid footprint, lipid contacts, lipid H-bonds | Composition, geometric and chemical interactions; accessible area, class pooling and directional neighbors |
| Single-/multi-origin MSD | Displacement; distinct fit diagnostics and origin support |
| Hydration, solvation | Coordination, RDF, occupancy, shell diagnostics, optional local 3D density and SASA exposure joins |
| Solvation bridge/steric potassium audit | Shared-entity bridging, chemical bridges, shift/spatial controls and sensitivity |
| Shared states and residue response | Derived statistics; distinguish descriptive and inferential products |
| Legacy local maps, leaflet changes, proximity/contact fraction | Spatial distributions and geometric contacts; inventory gaps to reconcile |

Do not infer full implementation parity from this crosswalk. Historical output
paths, configuration examples, release topology counts, audits and reporting
behavior are preserved in the [pre-consolidation revision](https://github.com/MarionQL/MDscope/blob/5637b4945895382229d31ad85e4e54d1119fa289/docs/MEASUREMENTS.md).
Current reference configuration: [SDC4 YAML](https://github.com/MarionQL/MDscope/blob/3d98d426f6a51fb5f762f79f36e4a3a71dc6f699/synd4_full_mechanisms.yaml).
See [Usage](https://github.com/MarionQL/MDscope/blob/3d98d426f6a51fb5f762f79f36e4a3a71dc6f699/docs/USAGE.md), [Statistics](https://github.com/MarionQL/MDscope/blob/3d98d426f6a51fb5f762f79f36e4a3a71dc6f699/docs/STATISTICS.md), [Architecture](https://github.com/MarionQL/MDscope/blob/3d98d426f6a51fb5f762f79f36e4a3a71dc6f699/docs/ARCHITECTURE.md)
and [Validation](https://github.com/MarionQL/MDscope/blob/3d98d426f6a51fb5f762f79f36e4a3a71dc6f699/docs/VALIDATION.md) for existing contracts; none are modified by
this consolidation. Update cross-document anchors and relocate still-needed
implementation-specific material only after scientific reconciliation.
