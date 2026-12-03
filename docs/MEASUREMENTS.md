# Scientific measurements

This document defines the **target scientific reporting contract** and records
remaining decisions. The inventory is a design specification, not a registry of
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

## 2. Reporting contract

Every explicitly enabled, scientifically supported estimator receives a
canonical system-aggregated baseline figure for each requested compatible
grouping at residue or coarser molecular resolution. Reporting tiers classify
**products**, never estimators. Estimator selection and presentation are
independent; enabling one estimator does not enable all reductions of its
engine. Do not duplicate mathematically equivalent products.

| Dimension | Baseline rule |
|---|---|
| Aggregation | System-level estimates and between-system contrasts across independent replicas |
| Uncertainty | Replica-aware pointwise bootstrapped 95% CI where supported; diffusion coefficient descriptive |
| Molecular resolution | Residue (including sugar residue), molecular type, selection or coarser |
| Time | Aggregate over analysis window; no raw trajectory time series or residue/pair × time plots |
| Intrinsic axes | Residue sequence, radial distance, spatial position, origin-averaged MSD lag and event-duration coordinates are eligible |
| Supplementary | Explicit request only: replica figures, individual atoms/bonds/carbon sites/molecules, trajectory histories, individual event histories and diagnostics |
| Display filter | Occupancy ≥0.2; never filter saved evidence, counts or unrelated estimators |

Resolve the shape from the requested scientific identity axes and estimator
coordinates, not from the number of systems or replicas. Use four canonical
figure families:

| Shape | Axes | Baseline figure | CI resolution |
|---|---|---|---|
| Scalar | Selected target/component | Point-and-interval plot by system | Per selection/component |
| Categorical | One unordered category | Categorical point-and-interval plot | Per category |
| Spatial or sequential | Ordered residue, position, grid, radial or lag/duration coordinate | Profile with pointwise CI band; spatial heatmap for multidimensional grids | Per bin/position |
| Pairwise | Two interacting identity axes | Heatmap | Per eligible pair |

All CI resolutions are per system and selection combination; additional
grouping dimensions (chain, leaflet, species, component) multiply estimates.
DSSP state is a category on a residue profile. A spatial XY grid is not a
pairwise identity matrix. Preserve numerical estimates and intervals for
heatmaps; companion uncertainty or contrast panels may convey uncertainty
without overcrowding cells. Comparable panels use compatible scales.
Pointwise CI exclusion is not multiple-testing-adjusted significance.

A selected estimator must have sufficient observations and a scientifically
valid aggregate. Do not fabricate CIs, substitute a different estimator,
or silently omit an unsupported result: report unavailable products and reasons.
When a requested resolution exists only at atom/individual-molecule level
or as a trajectory history, it is supplementary; do not invent a coarser
estimator to manufacture a baseline figure. Single-origin MSD history from
one fixed origin remains a trajectory-time product, not an origin-averaged
lag profile. An explicitly enabled aggregate episode-duration statistic or
survival curve is eligible for baseline at compatible group resolution;
individual episode histories are supplementary. Diagnostics and supporting
computations are not independent scientific estimators and need not produce
baseline figures.

Collect only observations required by enabled estimators. Preserve sufficient
framewise/blockwise and replica numerical evidence for aggregation and
uncertainty; full atom-pair histories need not be retained by default.
Supplementary products reuse saved data when sufficient; otherwise disclose
missing observations and identify minimal additional computation.

## 3. Measurement inventory

One row per distinct estimator or derived product. Engine labels denote
candidate shared owners. Shape and grouping determine canonical presentation,
not an estimator-specific reporting tier. Approval status records scientific
definition decisions, not implementation correctness. Unresolved definitions
must be finalized before use. Every uncertainty entry is subject to section 2.

| Measurement engine | Scientific estimator | Required observations | Shape | Primary axes/grouping | Estimator definition | Units | Uncertainty | Approval status | Open decision |
|---|---|---|---|---|---|---|---|---|---|
| Membrane surface geometry | Bilayer normal | Same-leaflet anchor coordinates, local fitted normals, global axis | Scalar | Region | Mean local angular deviation from global normal | ° | Per region | Approved | Anchor population and reference |
| Distance and vector geometry | Orientation relative to reference | Defined molecular axis/vector and reference vector or surface normal | Scalar | Selected vector/axis and reference vector/normal | Mean angle or orientation cosine (choice pending) | ° or dimensionless | Per selection and reference | Proposed | Vector construction, axial vs directed convention |
| Distance and vector geometry | Signed axis crossing angle | Ordered axes, minimum-image separation and handedness convention | Scalar | Ordered pair of compatible molecular axes | Mean signed crossing angle | ° | Per axis pair | Proposed | Handedness, separation and circular statistics |
| Membrane surface geometry | Thickness | Comparable upper/lower anchors and region membership | Scalar | Compatible bilayer or local region | Mean upper–lower leaflet separation | Å | Per selection | Approved (global); local details pending | Anchor population, local coverage and region definition |
| Membrane surface geometry | Curvature | Local anchor coordinates, fitted surface and fit support | Scalar | Region, leaflet | Mean local fitted curvature | Å⁻¹ | Per region × leaflet | Proposed | Curvature convention and fit |
| Membrane area | Area per lipid | Projected area, eligible lipid counts and leaflet assignments | Scalar | Leaflet | Mean projected area per lipid | Å² | Per leaflet | Approved | Cohort and local area |
| Bond orientation | Lipid order | Bonded C–H vectors, reference normal, site/species/leaflet identities | Categorical | Lipid type, leaflet | Mean signed −S_CH | Dimensionless | Per type × leaflet | Approved | Site and molecule weighting |
| Displacement | Diffusion coefficient | Lateral MSD curve, lag grid and fit interval | Scalar or categorical | Leaflet, optional species | Slope-derived lateral diffusion coefficient | nm²/ns | None (descriptive) | Approved | Fit interval and aggregation |
| Displacement | Single-origin MSD | Unwrapped displacement from initial origin, time grid and cohorts | Sequential | Lag, leaflet | Mean squared lateral displacement from initial origin | Å² | Per lag × leaflet (pending method) | Proposed | Origin and uncertainty |
| Displacement | Multi-origin MSD | Unwrapped trajectories, lag grid, origin coverage and cohorts | Sequential | Lag, leaflet | Mean squared lateral displacement across origins | Å² | Per lag × leaflet | Approved | Correlated-origin uncertainty and species grouping |
| Spatial distributions | 1D density | Selected entity positions, bin counts, frame-specific bin volumes | Spatial | Position, selected species or group, optional leaflet | Mean number density per spatial bin | nm⁻³ | Per bin × category | Proposed | Number vs mass density and reference |
| Spatial distributions | 2D density | Projected positions, XY bin counts, frame-specific bin areas | Spatial | XY bin, selected species or group, optional leaflet | Mean projected number density | nm⁻² | Per XY bin × category × leaflet where applicable | Proposed | Reference frame and area normalization |
| Spatial distributions | RDF | Radial pair histogram, shell volumes, eligible populations and reference density | Spatial | Radial bin, selected partner species | Radial pair density normalized by explicitly identified reference number density | Dimensionless | Pointwise per bin × species | Proposed (baseline RDF definition agreed; normalization pending) | Reference density, accessible shell volume, histogram weighting and bootstrap validation |
| Distance and vector geometry | Minimum-distance proximity | Untruncated or provably complete minimum distances, entity/type identities and chosen reducer | Scalar, categorical or sequential | Reference target × partner group/type, optionally residue | Mean minimum distance under explicitly selected reducer | Å | Per target × partner category or residue | Proposed | Nearest entity vs mean per-entity minimum |
| Membrane surface geometry | Signed surface distance | Target positions, defined reference surface and sign convention | Scalar or sequential | Selection or residue × reference surface | Mean signed distance to defined reference surface | Å | Per selection or residue | Proposed | Surface and reference plane |
| Geometric contacts / region membership | Composition enrichment | Local species counts and matched reference availability; spatial membership where not contact-defined | Categorical | Molecular type, region, optional leaflet | Local mole fraction / reference mole fraction | Fold | Per type × region × leaflet where applicable | Proposed | Reference population and retention |
| Geometric contacts | Contact count | Distinct eligible physical entity pairs per frame, complete frame support | Scalar, categorical, sequential or pairwise | Selection, residue, molecular type or pair of groups | Mean distinct eligible contacting physical entity pairs per frame; individual-pair binary counts equal occupancy | Pairs | Per selection, residue, type or pair | Approved (reporting-level); implementation details pending | Identity, cutoff and exclusion rules |
| Geometric contacts | Contact neighbors per entity | Distinct physical pair counts or directed incidences and eligible per-frame reference population sizes | Categorical or pairwise | Reference entity type × partner type (directional) | Mean per-frame contacting neighbors per eligible reference entity; C_AB / N_A for disjoint types, 2*C_AA / N_A for identical types | Entities/entity | Per category or directional pair | Approved (reporting-level); implementation details pending | Overlapping populations and eligibility |
| Geometric contacts | Contact-pair enrichment | Observed pair counts, possible-pair counts and matched populations | Pairwise | Entity type × entity type, optional leaflet | Observed pair share / possible-pair share | Fold | Per pair | Pending | Reference population and normalization |
| Geometric contacts | Contact occupancy | Binary physical-pair presence and complete eligible-pair/frame coverage | Scalar or pairwise | Specific entity pair or selected group pair; residue or coarser for baseline | Fraction of eligible sampled frames with any qualifying contact; individual-pair binary mean equals occupancy | Fraction | Per selected pair | Approved (reporting-level); implementation details pending | Cutoff, identity and exclusions |
| Hydrogen-bond detection | Hydrogen-bond occupancy | Qualifying triplets, binary entity-pair presence and eligible frame coverage | Scalar or pairwise | Specific entity pair or selected group pair; residue or coarser for baseline | Fraction of eligible frames with any qualifying H-bond | Fraction | Per selected pair | Approved (reporting-level); chemistry details pending | Chemical roles, exclusions and cutoff validation |
| Hydrogen-bond detection | Hydrogen-bond count | Distinct simultaneous donor–H–acceptor triplets and complete eligible frame coverage | Scalar, categorical, sequential or pairwise | Selection, residue, molecular type or pair of groups | Mean distinct qualifying triplets per frame for requested grouping; count each triplet once within a group or pair | Bonds | Per selection, residue, type or pair | Approved (reporting-level); chemistry details pending | Role, identity and exclusion validation |
| Hydrogen-bond detection | Unique H-bonded partner count | Distinct partner entity identities with at least one qualifying triplet per target/frame | Scalar, categorical, sequential or pairwise | Selection union, residue, molecular type or target × partner group | Mean unique H-bonded partner entities per target or union; explicit per-entity mean for population grouping | Entities | Per target/group or pair | Approved (reporting-level); chemistry details pending | Target union and partner identity |
| Hydrogen-bond detection | H-bonds per reference entity | Distinct triplet counts and eligible per-frame reference population size | Scalar, categorical or pairwise | Reference population with selected partner group or type × type (directional) | Mean per-frame H_AB / N_A for disjoint types; 2*H_AA / N_A for identical intermolecular types | Bonds/entity | Per reference group or directional pair | Approved (reporting-level); chemistry details pending | Overlapping populations and chemical eligibility |
| Hydrogen-bond detection | H-bonded neighbors per entity | Distinct connected physical entity pairs and eligible reference population counts | Scalar, categorical or pairwise | Reference population with selected partner group or type × type (directional) | Mean number of distinct H-bonded neighbors per reference entity | Entities/entity | Per reference group or directional pair | Proposed | Eligibility and overlapping populations |
| Hydrogen-bond detection | H-bonded partner fraction | Unique H-bonded partner count and eligible partner population | Scalar, categorical, sequential or pairwise | Selection, residue or grouped target × eligible partner population | Mean per-frame fraction of eligible partners connected by any H-bond | Fraction | Per target/group or pair | Proposed | Eligible partner denominator |
| Geometric contacts | Residue occlusion | Unique contacted target-site identities, partner groups, eligible site counts and exclusions | Pairwise or sequential | Residue × partner category or residue | Mean fraction of selected residue atoms contacting partners | Fraction | Per residue × partner or residue | Proposed | Exclusions and union |
| Geometric contacts | Coordination count | Unique partner entity identities per target or union and frame coverage | Scalar, categorical, sequential or pairwise | Individual target or selected union × partner type; residue × molecular type | Mean distinct contacting partner entities within specified cutoff per target or union | Entities | Per target × species | Approved (reporting-level); implementation details pending | Site chemistry, entity identity and unique unions |
| Geometric contacts | Normalized coordination count | Unique partner counts and eligible target-site counts | Scalar, categorical or sequential | Target group, type or residue/sugar position × coordinating species | Mean unique partner count divided by selected target-site count | Entities/site | Per target × species | Proposed | Site denominator and weighting |
| Geometric contacts | Coordination occupancy | Presence of at least one qualifying partner per target and complete frame coverage | Scalar, categorical or sequential | Target group, type or residue/sugar position × coordinating species | Fraction of frames with at least one coordinating entity | Fraction | Per target × species | Proposed | Target-level vs population-average occupancy; derived from shared contact events |
| Geometric contacts | Shared-entity bridge occupancy | Same partner identity across both targets in same frame; chemical qualification if requested | Pairwise | Target pair × bridging species | Fraction of frames with same partner entity coordinating both targets | Fraction | Per target pair × species | Pending | Geometric vs chemically qualified bridge; event definition |
| Gyration tensor | Radius of gyration | Periodic-consistent coordinates, center and weights | Scalar | Selection | Mean radius of gyration | Å | Per selection | Proposed | Mass vs equal-site weighting |
| Structural alignment | RMSD | Reference and fitted coordinates, fit and measurement identities | Scalar | Selection | Mean RMSD to reference | Å | Per selection | Proposed | Fit and measurement selections |
| Structural alignment | RMSF | Fitted coordinate moments by eligible residue/site and time coverage | Sequential | Chain, residue | Residue-level RMS fluctuation | Å | Per residue | Proposed | Alignment and residue estimator |
| Secondary structure assignment | DSSP | Per-frame residue state assignments and complete residue/frame coverage | Sequential | Chain, residue, state | Fraction of frames in each secondary structure state | Fraction | Per residue × state | Proposed | State grouping |
| Surface accessibility | SASA | Per-frame accessible surface by selected residue/group, radii and probe | Scalar or sequential | Group or residue | Mean solvent-accessible surface area | nm² | Per group or residue | Proposed | Probe and reference |
| Surface accessibility | SASA burial | Matched isolated and environment SASA at same target and frame | Scalar or sequential | Group or residue | Mean isolated minus environment SASA | nm² | Per group or residue | Proposed | Matched targets and normalization |
| Distance and vector geometry | Endpoint distance | Defined endpoint coordinates and periodic image | Scalar | Defined endpoint pair | Mean endpoint distance | Å | Per pair | Proposed | Endpoint and periodic image |
| Distance and vector geometry | Projected endpoint displacement | Endpoint displacement and projection axis/plane | Scalar | Endpoint pair, projection axis or plane | Mean signed axial projection or in-plane magnitude, separately identified | Å | Per pair × projection component | Proposed | Signed versus absolute projection and reference plane |
| Distance and vector geometry | Spatial span | Periodic-consistent selected coordinates and axis | Scalar | Selection, axis | Mean coordinate range along selected axis | Å | Per selection × axis | Proposed | Periodic image |
| Distance and vector geometry | Relative position | Selected positions/centers, reference frame and periodic displacement | Scalar | Selection pair, component | Mean relative displacement component | Å | Per pair × component | Proposed | Reference frame |
| Gyration tensor | Shape anisotropy | Gyration tensor eigenvalues and weights | Scalar | Selection | Mean relative shape anisotropy | Dimensionless | Per selection | Proposed | Gyration tensor weighting |
| Torsion geometry | Dihedral angle | Ordered torsion sites and per-frame periodic angles | Scalar | Defined torsion | Circular mean angle (when defined) | ° | Per torsion | Proposed | Circular uncertainty and multimodality |
| Torsion geometry | Conformational categories | Per-frame torsions and specified state bins | Categorical | Residue or selection, state | Fraction of frames in each defined state | Fraction | Per target × state | Proposed | State bins |
| Derived aggregation | Molecular cohorts | Matched populations, numerator/denominator and underlying estimator observations | Inherits | Configured species groups | Pool eligible numerators and denominators before ratios | Underlying units | Underlying resolution | Proposed | Chemical comparability; aggregation operation, not independent estimator |
| Geometric contacts / hydrogen-bond detection | Contact/coordination episode duration | Persistent event identities, ordered sampled times, gaps and censoring support | Scalar, categorical or pairwise | Target × partner identity/type; contact, H-bond, salt-bridge or coordination event | Summary of sampled qualifying episode durations (estimator pending) | ps | Method pending | Pending | Duration summary, censoring, intermittent gaps and event identity |
| Geometric contacts / hydrogen-bond detection | Event survival function | Time-ordered episode identities and censoring support | Sequential | Episode duration, target and partner grouping | Probability of sampled event episode survival at each duration | Fraction | Method pending | Pending | Censoring, gap convention and replica-aware uncertainty |
| Derived statistics | State-conditioned outcomes | Matched framewise state labels and observable values with support | Inherits | State × observable | Pending; conditional mean candidate | Underlying units | Pending | Pending | State definition, conditional support and aggregation |
| Derived statistics | Correlations | Matched observable series, sample support and temporal dependence | Pairwise | Observable × observable | Pending; correlation coefficient candidate | Dimensionless | Pending | Pending | Method, temporal dependence and uncertainty |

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
aggregation to residue (including sugar residue), bonded molecular type,
named selection or coarser reporting identities before baseline statistical
analysis. Retain the per-frame grouped reductions and eligible denominators
needed for temporal and replica inference. Individual atom/bond/molecule
histories are optional supplementary products, not baseline axes. Compute
the requested reduction before bootstrapping; do not sum individual bond
occupancies or confidence intervals to obtain grouped occupancy or uncertainty.

Collapse atom contacts to distinct eligible physical entity pairs per frame.
Individual-pair binary count equals occupancy, so do not emit both. Population
any-contact occupancy may saturate. Recommended reductions are occupancy
for residue pairs, unique partner coordination for residue × type, and
pair count plus directional neighbors for type × type. Other explicitly
selected valid estimators retain canonical figures. Occlusion is the fraction of eligible
target sites touched, with union fractions counting each site once; partner
fractions can overlap. It is not SASA burial. Current protein occlusion
excludes same-chain neighbors within ±2 sequence positions; preserve explicit
exclusions rather than assuming this is universal.

For disjoint populations A/B, let C_AB be distinct unordered contacting
pairs and N_A eligible reference entities. Neighbors per A = C_AB/N_A.
For identical populations, exclude self-pairs, count each unordered pair
once and use 2*C_AA/N_A. Raw counts are symmetric for undirected events;
neighbor counts are directional. Overlapping nonidentical selections require
explicit directed incidence/exclusion rules or rejection. Normalize per frame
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
receives its canonical figure. Count both chemical directions once per distinct triplet.
For disjoint A/B, bonds per A = H_AB/N_A; for identical populations use
2*H_AA/N_A for intermolecular bonds. Apply the same per-frame normalization,
eligibility and missingness as contacts. Reference direction is distinct
from donor/acceptor direction. Counts can exceed one; they are not occupancy.
### Salt bridges as a geometric contact criterion

Salt bridges are not an independent estimator. Restrict geometric contact
detection to validated oppositely charged molecular groups and a configured
distance cutoff. Use explicit charge-group membership, protonation,
topology identities and exclusions. Collapse multiple qualifying atom pairs
to one connected physical residue/entity pair per frame. Reuse existing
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
`mean_matched_local_enrichment`. Cohorts pool eligible numerators and
denominators before ratios; match chemical moieties across cohorts. A missing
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

Density requires explicit count/mass, projection, bin volume/area and
reference frame. Membrane-relative density follows translation by circular
phosphate-leaflet midpoint, not tilt or undulation. Local maps may use an
ordered domain-pair XY reference; projected density is not volume density.

A geometric bridge requires the same partner identity at both targets in
the same frame. The existing chemical water-bridge criterion requires two
different water H atoms donating to distinct acceptors; it does not cover
all bridge orientations. Complete configured pair traces include measured
zeros; unknown/untracked pairs fail. Temporal shift controls break alignment,
not crowding (unavailable for irregular or fewer than four frames); spatial
ion translations can violate steric accessibility. Reference percentiles
are not CIs or p-values. Steric potassium audits test geometric sensitivity,
not insertion energy or cooperativity.

### Sampled episodes and survival

For contact frames i through j, observed span = t[j]−t[i]; interval-imputed
duration adds the next observation interval (median interval at trajectory
end; unavailable with only one observation). Legacy lipid duration uses
imputation, solvation duration uses observed span. Preserve explicit duration
convention. Occupancy and episode contact fractions use total sampled frames,
not elapsed-time weighting on irregular grids. Intermittent gaps permit a
configured number of absent frames, whose elapsed time enters the span.
Preserve boundary censoring; Kaplan–Meier excludes left-censored origins and
retains right-censored at-risk episodes, handling ties. Sampled histories
cannot establish continuous physical lifetimes.

### Membrane geometry and order

Use one anchor per physical lipid and comparable headgroup heights. APL
uses projected periodic area per eligible lipid; a local subset cannot
inherit full box area. Thickness is upper minus lower leaflet anchor height;
local normals fit same-leaflet anchors. Local curvature is a conditioned
quadratic small-slope proxy, not a mechanical modulus. Insufficient/rank-
deficient anchor coverage is missing. Circular leaflet geometry requires
normal perpendicular to lateral vectors; in-plane shear may be supported,
normal shear fails. Existing local height/footprint maps require orthorhombic
boxes and planar assumptions. Footprint accessible area is projected disk-union
grid quadrature, not molecular free area.

Fixed initial APL/MSD cohorts, fixed lipid-order leaflets and dynamic leaflet
assignments are distinct. Signed −S_CH uses bonded C–H vectors and a defined
normal; equal-site within lipid then equal-lipid means differ from site-weighted
profiles. Baseline groups by lipid type and leaflet, not carbon position.
Record the tail mapping and weighting. Packing and order do not alone
establish fluidity or mechanical moduli.

### Displacement and structural geometry

Lateral MSD uses incremental minimum-image displacements; check drift,
aliasing, finite size, wrapping and lag support. Single-origin and
multi-origin estimates are distinct; multi-origin FFT averages overlapping
origins with regular sampling and fewer origins at long lag. From MSD=4Dt,
D (nm²/ns)=2.5 × slope (Å²/ps). Document the fit interval; current multi-origin
fits require at least four positive lag points. High R² does not establish
asymptotic diffusion; diffusion coefficients remain descriptive.

Preserve fitting versus measurement selections for RMSD/RMSF. Current domain
orientation uses terminal 10% CA centers (minimum four CA); TM orientation
uses sequence-oriented PCA axes. Current local TM tilt is acute (0–90°),
using upward-oriented normals from both reference leaflets, each requiring
five well-conditioned local anchors. Signed crossing uses ordered axes and
minimum-image separation; degeneracy is missing. These are implemented
variants, not yet approved generic defaults.

Glycan geometry uses an attachment-to-distal endpoint minimum-image vector,
normal/lateral projections, attachment-relative coordinates and equal-heavy-
atom gyration tensor in the attachment image. Mass-weighted Rg is distinct.
Zero orientation vector or collapsed anisotropy is undefined. Preserve
endpoint, axis, sign and periodic-image conventions. Dihedral means require
circular treatment; operational Ramachandran bins are not DSSP.

SASA uses probe-inflated geometric surface, explicit element radii, compatible
frames and compact periodic targets; burial is matched isolated minus
environment SASA. Incomplete target membership is missing, not partial SASA.
Reuse exact frame/identity joins rather than recomputing when sufficient.

### Derived statistics

State-conditioned means retain contributing frames and missing-feature support.
The current shared-state model uses replica-balanced standardized k-means;
geometric clusters are not established metastable states or causal coupling.
Temporal gaps affect transition support. Frame counts are not independent
replicas. No invented inference for descriptive maps or conditioned means.

## 5. Open scientific decisions and validation

Standalone surface height is excluded from the target measurement inventory.
Height coordinates may still be necessary internally for thickness, curvature,
reference-surface distances and other approved estimators. Existing height
outputs remain in the implementation crosswalk for explicit cutover reconciliation.

- Reconcile all registered measurements against the inventory; preserve
  distinct existing products not yet represented (see crosswalk).
- Resolve generic geometry definitions, salt-bridge chemical eligibility and cutoff, proximity reducer, density dimensionality/weights,
  local area/anchor/leaflet policies, order weights and diffusion fit interval.
- Finalize uncertainty, aggregation, missingness, contrasts, multiple-testing
  interpretation, RDF normalization and block-bootstrap evidence.
- Validate canonical figure grammar, consolidation, minimum saved-data requirements,
  compatible selections and deterministic acceptance tests.
- Verify numerical equivalence and implementation ownership before changing
  YAML or replacing existing products.

## 6. Temporary implementation crosswalk

Current implemented identities are not the approved future catalog. This
crosswalk retains existing mechanism ownership and exact scientific distinctions
until reconciliation. Historical `sdc4_` labels are saved-product identities,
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
Current reference configuration: [SDC4 YAML](../synd4_full_mechanisms.yaml).
See [Usage](USAGE.md), [Statistics](STATISTICS.md), [Architecture](ARCHITECTURE.md)
and [Validation](VALIDATION.md) for existing contracts; none are modified by
this consolidation. Update cross-document anchors and relocate still-needed
implementation-specific material only after scientific reconciliation.
