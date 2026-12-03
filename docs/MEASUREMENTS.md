# Scientific measurements

## Proposed scientific reporting contract (design in progress)

This section records the agreed target policy for the next reporting redesign.
The remaining sections describe existing implementations; this proposal does not
claim that current code implements the target policy. Do not change estimators,
saved-data identities or defaults until their scientific contracts are approved.

### Agreed reporting policy

- Measurements are defined by scientific estimands, not by biological systems.
  Domains, motifs, glycans, protomers, ligands and lipid species are configurable
  selections. Every analysis accepts user-defined selections wherever its
  mathematical and chemical prerequisites are satisfied; validate incompatible
  selections explicitly rather than restricting analyses to preset biological
  targets or silently changing selections. Generalize shared kernels only when
  their estimands agree. Analyses that differ only in molecular selections
  must be one analysis; distinct physical estimands, event criteria and
  normalization semantics remain explicit.
- Baseline figures report aggregated system estimates and applicable pointwise
  bootstrapped 95% confidence intervals and between-system contrasts. Independent
  simulation replicas are the replication units; retain replica numerical data.
- Replica-level figures, atom-level resolution, individual lipid-molecule
  figures and interaction lifetimes are explicitly requested supplementary
  products, not automatic baseline figures. Atom-level computation may still
  be necessary for valid residue/molecule-level measurements.
- Baseline interactions are residue-pair or chemically meaningful molecular-type
  pair measurements. For multi-residue lipids use physical bonded molecule
  identity before grouping into species. A 0.2 occupancy threshold filters
  displayed occupancy results, not saved evidence or unrelated count metrics.
- Baseline membrane order is grouped by lipid type and leaflet, not carbon site.
  Diffusion coefficients are descriptive without baseline CIs; MSD profiles
  retain lag-specific uncertainty where estimable.
- Mean minimum protein-to-lipid distance by lipid type is a desired proximity
  product instead of hard-coded distance bands. Proximity is not enrichment;
  the exact distance reducer and disposition of existing enrichment are pending.

### Global baseline eligibility

These restrictions take precedence over every estimator-specific tier:

- Baseline figures and reported estimates are aggregated at the system level
  across eligible independent replicas, with between-system contrasts and
  applicable uncertainty. Per-replica figures are never baseline; retain
  replica-level numerical evidence for inference and reproducibility.
- Residue (including sugar residue) is the finest baseline molecular
  resolution. Molecular types, domains, selections and coarser populations
  are permitted. Individual atoms, bonds, carbon sites and individual
  lipid/solvent molecule identities are supplementary reporting axes,
  even if they are required internally for calculation.
- Baseline estimates aggregate over the specified analysis window. Raw
  trajectory-time series, residue-by-time heatmaps, time-dependent pairwise
  matrices and individual event histories are supplementary, regardless of
  whether they are aggregated over replicas. Time-aggregated residue profiles
  and pairwise matrices remain eligible.
- Intrinsic estimator coordinates (e.g., MSD lag, RDF radial distance,
  density position, residue sequence) are not raw trajectory time and can
  remain baseline axes. A single-origin displacement history must not be
  relabeled as an origin-averaged lag estimator to bypass this restriction.
  Residence and survival products remain supplementary.
- Baseline eligibility requires all of: global resolution/aggregation
  restrictions, an approved baseline reporting tier, a compatible grouping
  and sufficient saved observations. Missing uncertainty must be identified,
  never fabricated. An enabled estimator does not automatically authorize
  every possible figure or resolution.
- Calculation, retention and presentation are separate decisions. Framewise
  residue or molecular observations and replica-specific evidence may be
  necessary for block bootstrapping without being displayed in baseline
  figures. Do not discard evidence needed for approved estimators merely
  because its native resolution is supplementary.

### Canonical output shapes

| Shape | Scientific axes | Uncertainty |
|---|---|---|
| Scalar | Single value per selected target | One interval per selection and measurement component |
| Categorical profile | One unordered category axis | One interval per category per selection |
| Spatial or sequential profile | Ordered position, residue, sugar, radial or lag coordinate (including multidimensional spatial grids) | Pointwise interval per selection |
| Pairwise matrix | Two interacting identity axes | One interval per eligible pair per selection combination |

System, replica, chain, leaflet and named selection can be grouping dimensions
rather than additional output shapes. DSSP state is a category attached to
a residue profile. Plot geometry does not determine output shape.
No analysis has a fixed number of intervals: selection and grouping axes
multiply the output shape. The agreed descriptive diffusion-coefficient
exception and insufficient-support cases do not acquire fabricated intervals.

### Measurement ownership and reporting tiers

Separate three responsibilities: a **measurement engine** collects physical
observations, a **scientific estimator** reduces those observations to a
defined quantity, and a **reporting product** presents the estimator at its
requested resolution and tier. The engine names in the table are intended
shared computational ownership boundaries, not mandatory Python files,
classes, registries or new trajectory passes.

Geometric contact detection is the common owner for contact occupancy, pair
counts, neighbors, coordination, contact-derived enrichment, occlusion,
shared-entity bridges and contact residence. Compatible consumers reuse
the same periodic distance search, target/partner identity mapping, cutoff
evaluation and frame grid. Chemical hydrogen-bond detection requires its
own donor/hydrogen/acceptor criteria; charged-group contacts may reuse the
geometric search with validated charged selections. Their occupancy and
episode reducers can be shared. Composition enrichment defined by a spatial
region also requires region membership and reference availability, not just
contact events. Incompatible cutoffs, atom selections, exclusions, identity
definitions or coordinate references must remain explicit; share a search
only when its observations are sufficient for each estimator.

Reporting tiers do not prescribe trajectory execution. Enable baseline
products for requested compatible analyses, collect only observations needed
by enabled estimators, and generate supplementary products from saved data
when sufficient. Baseline reporting is system-level at residue or coarser
resolution; replicate numerical evidence is retained. Atom-level figures,
individual molecule figures, replicate figures and event lifetimes are
opt-in. No default retention of full atom-pair histories is required:
reduce internally to sufficient framewise or blockwise evidence and discard
unneeded intermediates. Preserve complete frame/identity coverage,
availability, measured zeros, missingness, provenance and temporal support.

In particular, contact occupancy needs pair presence and a complete eligible
frame denominator; coordination needs unique partner identities (or their
sufficient per-frame reductions); enrichment needs population availability;
occlusion needs distinct touched target sites and a valid site denominator;
residence needs persistent event identity and ordered times with censoring.
An aggregate count cannot recover residence, and a residue-pair presence
table cannot recover occlusion. A later supplementary request that lacks
sufficient saved observations must report that limitation and specify the
minimal additional calculation rather than silently substitute an estimator
or rerun unrelated analyses.

Contact-family baseline eligibility depends on the resolution of the
reported identities, not on the molecular species or a separate detector.
For each sampled frame, collapse qualifying atom contacts to distinct
eligible physical entity pairs before aggregation. A specific residue or
molecule pair contributes binary presence (0 or 1), regardless of the
number of qualifying atom pairs. Its mean binary count equals its
occupancy; do not generate a redundant count figure.

- Individual residue pairs: contact occupancy is baseline.
- Individual molecule pairs: occupancy is the appropriate estimator, but
  individual-molecule figures remain supplementary under the global
  resolution policy.
- Individual residue × molecular type: mean distinct contacting partner
  count (coordination) is baseline.
- Molecular type × molecular type: mean distinct contacting physical
  entity-pair count and population-normalized neighbors per entity are
  both baseline. Any-contact occupancy of the entire population pair is
  supplementary; it can saturate even when association changes.
- Residue × partner category: mean contacted fraction of target sites
  (occlusion) is baseline.

For disjoint populations A and B in a frame, let C_AB be the number of
distinct undirected contacting physical entity pairs and N_A the eligible
reference population size. The directional neighbor count is C_AB / N_A.
For an identical population, count each unordered non-self pair once in
C_AA and use 2*C_AA / N_A for neighbors per entity. A→B and B→A may
differ; do not mirror directional neighbor values. For overlapping but
nonidentical selections, explicitly define eligible directed incidences
and exclusions or reject unsupported combinations. Calculate normalized
counts per frame before temporal and replica aggregation; do not silently
replace a mean of ratios with a ratio of means. A populated eligible pair
with no contacts contributes zero; unavailable populations or undefined
denominators remain missing, not zero. Retain eligible population counts
and pair counts for reproducibility. These definitions are not
abundance-corrected affinity estimates; neighbors per entity can still
depend on partner abundance.

The 0.2 occupancy display threshold applies only to occupancy fractions,
not raw counts or neighbors per entity. All eligible baseline estimators
retain selection-dependent, replica-aware uncertainty where supported.
Contact-pair enrichment, composition enrichment, site-normalized
coordination, coordination occupancy, shared-entity bridging and episode
duration remain supplementary. Salt-bridge residue-pair occupancy remains
baseline; its population-level reductions remain unresolved. No estimator
is scientifically approved merely by assigning a tier.

### Hydrogen-bond reductions and reporting

Use one chemically qualified hydrogen-bond detector for compatible selections.
Identify distinct events by donor, hydrogen and acceptor topology identities
within each frame; retain role direction internally. Preserve explicit
chemical roles, topology connectivity, geometric thresholds and exclusions.
For intermolecular lipid measurements, use bonded whole-molecule identity,
not residue or species labels as molecule IDs. Current defaults are 3.0 Å
donor–acceptor distance, 150° donor–H–acceptor angle and 1.2 Å donor–H
pairing cutoff where applicable; exact selection chemistry and eligibility
require validation.

An individual residue pair can form multiple simultaneous hydrogen bonds.
Its bond count is not equivalent to binary occupancy. Distinguish distinct
bond triplets from distinct physical entity pairs connected by any qualifying
bond. Baseline priorities are residue × residue occupancy, residue × molecular
type mean bond count and unique H-bonded partner count, and molecular type ×
molecular type mean bond count and bonds per reference entity. Population-wide
any-bond occupancy, atom-resolved events, H-bonded neighbors per entity,
partner fractions, donor/acceptor directional breakdowns and lifetimes are
supplementary. The baseline species-pair bond count combines both chemical
directions without double-counting events. Population normalization is
directional with respect to the reference population, not donor/acceptor role.

For disjoint populations, per-frame bonds per reference entity are H_AB / N_A,
where H_AB counts distinct qualifying triplets between the populations in
either chemical direction. For identical populations use 2*H_AA / N_A for
intermolecular bonds, each counted once in H_AA. Apply the geometric-contact
population eligibility, missingness and per-frame normalization rules.
Overlapping nonidentical populations require explicit incidence definitions
or rejection. Counts and normalized counts can exceed one and are not
occupancies; neither removes all effects of partner availability.

### Generalized solvation and RDF

Water hydration and each ion species are partner selections for the same
coordination engine. Baseline coordination is the mean number of distinct
partner entities within a specified chemically justified cutoff per target,
using union counts for composite targets and explicit per-entity means for
population groupings. A solvent molecule contacting several selected sites
counts once per target; residue counts cannot be summed to reconstruct a
whole-selection union. Site-normalized coordination, coordination occupancy,
bridges, episode duration and survival remain supplementary. Minimum-distance
proximity remains pending. Geometric shared-entity bridging does not establish
a chemically qualified hydrogen-bond bridge.

RDF is a distinct baseline radial profile with pointwise replica-aware
bootstrapped uncertainty where supported. Compatible coordination and RDF
calculations may reuse periodic distance searches, but RDF pair histograms
are not unique-partner coordination counts. Reference density must be
configurable, explicitly identified and comparable across conditions.
Full-cell and aqueous-region normalization are distinct reference choices;
neither automatically corrects inaccessible radial shell volume. An
accessible-shell correction requires a separately validated estimator.
Keep chemically justified cutoffs consistent across compared systems;
candidate RDF minima and shell stability are diagnostics rather than
automatic cutoff selection. Reference density, histogram weighting, shell
accessibility and bootstrap implementation remain to be validated.

### Candidate measurement classification

One row per distinct scientific measurement or explicitly identified derived
product. All axes and uncertainty entries are **per configured compatible
selection or selection combination**, per system; additional grouping axes
multiply the results. CI means a pointwise bootstrapped 95% confidence interval
where supported. Approval status describes the scientific estimator only; proposed and pending
rows are not implementation authority. Reporting tier is independent: baseline
means automatic reporting for an enabled compatible estimator; supplementary
means explicit request; pending means no default has been approved; inherited
means the underlying estimator determines the tier. A baseline designation does
not approve an unresolved scientific formula or enable every engine by default. This is a design inventory, not a second
registry of implemented products.

| Measurement engine | Scientific estimator | Required observations | Shape | Primary axes/grouping | Estimator definition | Units | Uncertainty | Reporting tier | Approval status | Open decision |
|---|---|---|---|---|---|---|---|---|---|---|
| Membrane surface geometry | Bilayer normal | Same-leaflet anchor coordinates, local fitted normals, global axis | Scalar | Region | Mean local angular deviation from global normal | ° | Per region | Baseline | Approved | Anchor population and reference |
| Distance and vector geometry | Orientation relative to reference | Defined molecular axis/vector and reference vector or surface normal | Scalar | Selected vector/axis and reference vector/normal | Mean angle or orientation cosine (choice pending) | ° or dimensionless | Per selection and reference | Pending | Proposed | Vector construction, axial vs directed convention |
| Distance and vector geometry | Signed axis crossing angle | Ordered axes, minimum-image separation and handedness convention | Scalar | Ordered pair of compatible molecular axes | Mean signed crossing angle | ° | Per axis pair | Pending | Proposed | Handedness, separation and circular statistics |
| Membrane surface geometry | Thickness | Comparable upper/lower anchors and region membership | Scalar | Compatible bilayer or local region | Mean upper–lower leaflet separation | Å | Per selection | Baseline | Approved (global); local details pending | Anchor population, local coverage and region definition |
| Membrane surface geometry | Surface height | Local leaflet anchors and reference plane | Scalar | Region, leaflet | Mean height relative to reference plane | Å | Per region × leaflet | Pending | Proposed | Reference plane |
| Membrane surface geometry | Curvature | Local anchor coordinates, fitted surface and fit support | Scalar | Region, leaflet | Mean local fitted curvature | Å⁻¹ | Per region × leaflet | Pending | Proposed | Curvature convention and fit |
| Membrane area | Area per lipid | Projected area, eligible lipid counts and leaflet assignments | Scalar | Leaflet | Mean projected area per lipid | Å² | Per leaflet | Baseline | Approved | Cohort and local area |
| Bond orientation | Lipid order | Bonded C–H vectors, reference normal, site/species/leaflet identities | Categorical | Lipid type, leaflet | Mean signed −S_CH | Dimensionless | Per type × leaflet | Baseline | Approved | Site and molecule weighting |
| Displacement | Diffusion coefficient | Lateral MSD curve, lag grid and fit interval | Scalar or categorical | Leaflet, optional species | Slope-derived lateral diffusion coefficient | nm²/ns | None (descriptive) | Baseline | Approved | Fit interval and aggregation |
| Displacement | Single-origin MSD | Unwrapped displacement from initial origin, time grid and cohorts | Sequential | Lag, leaflet | Mean squared lateral displacement from initial origin | Å² | Per lag × leaflet (pending method) | Pending | Proposed | Origin and uncertainty |
| Displacement | Multi-origin MSD | Unwrapped trajectories, lag grid, origin coverage and cohorts | Sequential | Lag, leaflet | Mean squared lateral displacement across origins | Å² | Per lag × leaflet | Baseline | Approved | Correlated-origin uncertainty and species grouping |
| Spatial distributions | 1D density | Selected entity positions, bin counts, frame-specific bin volumes | Spatial | Position, selected species or group, optional leaflet | Mean number density per spatial bin | nm⁻³ | Per bin × category | Pending | Proposed | Number vs mass density and reference |
| Spatial distributions | 2D density | Projected positions, XY bin counts, frame-specific bin areas | Spatial | XY bin, selected species or group, optional leaflet | Mean projected number density | nm⁻² | Per XY bin × category × leaflet where applicable | Pending | Proposed | Reference frame and area normalization |
| Spatial distributions | RDF | Radial pair histogram, shell volumes, eligible populations and reference density | Spatial | Radial bin, selected partner species | Radial pair density normalized by explicitly identified reference number density | Dimensionless | Pointwise per bin × species | Baseline | Proposed (tier approved) | Reference density, accessible shell volume, histogram weighting and bootstrap validation |
| Distance and vector geometry | Minimum-distance proximity | Untruncated or provably complete minimum distances, entity/type identities and chosen reducer | Scalar, categorical or sequential | Reference target × partner group/type, optionally residue | Mean minimum distance under explicitly selected reducer | Å | Per target × partner category or residue | Pending | Proposed | Nearest entity vs mean per-entity minimum; solvent baseline eligibility pending |
| Membrane surface geometry | Signed surface distance | Target positions, defined reference surface and sign convention | Scalar or sequential | Selection or residue × reference surface | Mean signed distance to defined reference surface | Å | Per selection or residue | Pending | Proposed | Surface and reference plane |
| Geometric contacts / region membership | Composition enrichment | Local species counts and matched reference availability; spatial membership where not contact-defined | Categorical | Molecular type, region, optional leaflet | Local mole fraction / reference mole fraction | Fold | Per type × region × leaflet where applicable | Supplementary | Proposed | Reference population and retention |
| Geometric contacts | Contact count | Distinct eligible physical entity pairs per frame, complete frame support | Scalar, categorical or pairwise | Compatible groups; molecular type × molecular type at baseline | Mean distinct eligible contacting physical entity pairs per frame; individual-pair binary counts equal occupancy | Pairs | Per reported group or pair | Baseline for type × type; otherwise supplementary where nonredundant | Approved (reporting-level); implementation details pending | Identity, cutoff and exclusion rules |
| Geometric contacts | Contact neighbors per entity | Distinct physical pair counts or directed incidences and eligible per-frame reference population sizes | Categorical or pairwise | Reference entity type × partner type (directional) | Mean per-frame contacting neighbors per eligible reference entity; C_AB / N_A for disjoint types, 2*C_AA / N_A for identical types | Entities/entity | Per category or directional pair | Baseline for population pairs | Approved (reporting-level); implementation details pending | Overlapping populations and eligibility |
| Geometric contacts | Contact-pair enrichment | Observed pair counts, possible-pair counts and matched populations | Pairwise | Entity type × entity type, optional leaflet | Observed pair share / possible-pair share | Fold | Per pair | Supplementary | Pending | Reference population and normalization |
| Geometric contacts | Contact occupancy | Binary physical-pair presence and complete eligible-pair/frame coverage | Pairwise | Individual residue/entity pair or grouped population pair | Fraction of eligible sampled frames with any qualifying contact; individual-pair binary mean equals occupancy | Fraction | Per pair | Baseline for residue pairs; individual molecule figures and population-pair occupancy supplementary | Approved (reporting-level); implementation details pending | Cutoff, identity and exclusions |
| Hydrogen-bond detection | Hydrogen-bond occupancy | Qualifying triplets, binary entity-pair presence and eligible frame coverage | Pairwise | Residue × residue or population pair | Fraction of eligible frames with any qualifying H-bond | Fraction | Per pair | Baseline for residue pairs; population-pair and individual molecule occupancy supplementary | Approved (reporting-level); chemistry details pending | Chemical roles, exclusions and cutoff validation |
| Charged-group contacts | Salt bridges | Validated charged-site selections, qualifying distance events and residue-pair coverage | Pairwise | Residue × residue | Fraction of frames with any qualifying salt bridge | Fraction | Per pair | Baseline | Proposed | Charged groups and cutoff |
| Hydrogen-bond detection | Hydrogen-bond count | Distinct simultaneous donor–H–acceptor triplets and complete eligible frame coverage | Pairwise | Residue × residue, residue × molecular type or molecular type × molecular type | Mean distinct qualifying triplets per frame, both chemical directions counted once per triplet | Bonds | Per pair | Baseline for residue × type and type × type; residue-pair count supplementary | Approved (reporting-level); chemistry details pending | Role, identity and exclusion validation |
| Hydrogen-bond detection | Unique H-bonded partner count | Distinct partner entity identities with at least one qualifying triplet per target/frame | Scalar, categorical or pairwise | Individual target × molecular type | Mean unique H-bonded partner entities per target | Entities | Per target × type | Baseline for residue × type | Approved (reporting-level); chemistry details pending | Target union and partner identity |
| Hydrogen-bond detection | H-bonds per reference entity | Distinct triplet counts and eligible per-frame reference population size | Pairwise | Reference type × partner type (directional) | Mean per-frame H_AB / N_A for disjoint types; 2*H_AA / N_A for identical intermolecular types | Bonds/entity | Per directional pair | Baseline for type × type | Approved (reporting-level); chemistry details pending | Overlapping populations and chemical eligibility |
| Hydrogen-bond detection | H-bonded neighbors per entity | Distinct connected physical entity pairs and eligible reference population counts | Pairwise | Reference type × partner type (directional) | Mean number of distinct H-bonded neighbors per reference entity | Entities/entity | Per directional pair | Supplementary | Proposed | Eligibility and overlapping populations |
| Hydrogen-bond detection | H-bonded partner fraction | Unique H-bonded partner count and eligible partner population | Categorical or pairwise | Target × partner population | Mean per-frame fraction of eligible partners connected by any H-bond | Fraction | Per target × type | Supplementary | Proposed | Eligible partner denominator |
| Geometric contacts | Residue occlusion | Unique contacted target-site identities, partner groups, eligible site counts and exclusions | Pairwise or sequential | Residue × partner category or residue | Mean fraction of selected residue atoms contacting partners | Fraction | Per residue × partner or residue | Baseline | Proposed | Exclusions and union |
| Geometric contacts | Coordination count | Unique partner entity identities per target or union and frame coverage | Scalar, categorical, sequential or pairwise | Individual target or selected union × partner type; residue × molecular type | Mean distinct contacting partner entities within specified cutoff per target or union | Entities | Per target × species | Baseline | Approved (reporting-level); implementation details pending | Site chemistry, entity identity and unique unions |
| Geometric contacts | Normalized coordination count | Unique partner counts and eligible target-site counts | Scalar, categorical or sequential | Target group, type or residue/sugar position × coordinating species | Mean unique partner count divided by selected target-site count | Entities/site | Per target × species | Supplementary | Proposed | Site denominator and weighting |
| Geometric contacts | Coordination occupancy | Presence of at least one qualifying partner per target and complete frame coverage | Scalar, categorical or sequential | Target group, type or residue/sugar position × coordinating species | Fraction of frames with at least one coordinating entity | Fraction | Per target × species | Supplementary | Proposed | Target-level vs population-average occupancy; derived from shared contact events |
| Geometric contacts | Shared-entity bridge occupancy | Same partner identity across both targets in same frame; chemical qualification if requested | Pairwise | Target pair × bridging species | Fraction of frames with same partner entity coordinating both targets | Fraction | Per target pair × species | Supplementary | Pending | Geometric vs chemically qualified bridge; event definition |
| Gyration tensor | Radius of gyration | Periodic-consistent coordinates, center and weights | Scalar | Selection | Mean radius of gyration | Å | Per selection | Pending | Proposed | Mass vs equal-site weighting |
| Structural alignment | RMSD | Reference and fitted coordinates, fit and measurement identities | Scalar | Selection | Mean RMSD to reference | Å | Per selection | Pending | Proposed | Fit and measurement selections |
| Structural alignment | RMSF | Fitted coordinate moments by eligible residue/site and time coverage | Sequential | Chain, residue | Residue-level RMS fluctuation | Å | Per residue | Pending | Proposed | Alignment and residue estimator |
| Secondary structure assignment | DSSP | Per-frame residue state assignments and complete residue/frame coverage | Sequential | Chain, residue, state | Fraction of frames in each secondary structure state | Fraction | Per residue × state | Pending | Proposed | State grouping |
| Surface accessibility | SASA | Per-frame accessible surface by selected residue/group, radii and probe | Scalar or sequential | Group or residue | Mean solvent-accessible surface area | nm² | Per group or residue | Pending | Proposed | Probe and reference |
| Surface accessibility | SASA burial | Matched isolated and environment SASA at same target and frame | Scalar or sequential | Group or residue | Mean isolated minus environment SASA | nm² | Per group or residue | Pending | Proposed | Matched targets and normalization |
| Distance and vector geometry | Endpoint distance | Defined endpoint coordinates and periodic image | Scalar | Defined endpoint pair | Mean endpoint distance | Å | Per pair | Pending | Proposed | Endpoint and periodic image |
| Distance and vector geometry | Projected endpoint displacement | Endpoint displacement and projection axis/plane | Scalar | Endpoint pair, projection axis or plane | Mean signed axial projection or in-plane magnitude, separately identified | Å | Per pair × projection component | Pending | Proposed | Signed versus absolute projection and reference plane |
| Distance and vector geometry | Spatial span | Periodic-consistent selected coordinates and axis | Scalar | Selection, axis | Mean coordinate range along selected axis | Å | Per selection × axis | Pending | Proposed | Periodic image |
| Distance and vector geometry | Relative position | Selected positions/centers, reference frame and periodic displacement | Scalar | Selection pair, component | Mean relative displacement component | Å | Per pair × component | Pending | Proposed | Reference frame |
| Gyration tensor | Shape anisotropy | Gyration tensor eigenvalues and weights | Scalar | Selection | Mean relative shape anisotropy | Dimensionless | Per selection | Pending | Proposed | Gyration tensor weighting |
| Torsion geometry | Dihedral angle | Ordered torsion sites and per-frame periodic angles | Scalar | Defined torsion | Circular mean angle (when defined) | ° | Per torsion | Pending | Proposed | Circular uncertainty and multimodality |
| Torsion geometry | Conformational categories | Per-frame torsions and specified state bins | Categorical | Residue or selection, state | Fraction of frames in each defined state | Fraction | Per target × state | Pending | Proposed | State bins |
| Derived aggregation | Molecular cohorts | Matched populations, numerator/denominator and underlying estimator observations | Inherits | Configured species groups | Pool eligible numerators and denominators before ratios | Underlying units | Underlying resolution | Inherits | Proposed | Chemical comparability; aggregation operation, not independent estimator |
| Geometric contacts / hydrogen-bond detection / charged-group contacts | Contact/coordination episode duration | Persistent event identities, ordered sampled times, gaps and censoring support | Scalar, categorical or pairwise | Target × partner identity/type; contact, H-bond, salt-bridge or coordination event | Duration of sampled qualifying event episodes | ps | Method pending | Supplementary | Pending | Censoring, intermittent gaps, survival and event identity |
| Geometric contacts / hydrogen-bond detection / charged-group contacts | Event survival function | Time-ordered episode identities and censoring support | Sequential | Episode duration, target and partner grouping | Probability of sampled event episode survival at each duration | Fraction | Method pending | Supplementary | Pending | Censoring, gap convention and replica-aware uncertainty |
| Derived statistics | State-conditioned outcomes | Matched framewise state labels and observable values with support | Inherits | State × observable | Pending; conditional mean candidate | Underlying units | Pending | Pending | Pending | Baseline status and support |
| Derived statistics | Correlations | Matched observable series, sample support and temporal dependence | Pairwise | Observable × observable | Pending; correlation coefficient candidate | Dimensionless | Pending | Pending | Pending | Method, temporal dependence and baseline status |

Selection labels never define separate analyses: protein, glycan, ligand,
lipid, water and ion variants use compatible common estimators. Contact
occupancy, pair count, neighbor count and contact-pair enrichment are
different estimands, not different molecular-selection analyses. Preserve
bonded molecule identities, complete eligible pair populations, direction,
and distinct normalizations. Hydrogen-bond count and occupancy differ in
the treatment of simultaneous events. Salt bridges and hydrogen bonds
remain distinct chemical event criteria, even when sharing event reduction.

Coordination count differs from pair count because it counts unique partner
entities per target or union, not every target-partner pair. Water-specific
hydration is coordination with water selected. Preserve distinct unique-entity
union counts, per-target means and site-normalized counts; do not sum
overlapping target counts to obtain a union. RDF is a distinct radial
distribution estimator, not automatically a coordination-shell estimator.
Existing shell candidate/stability diagnostics, local 3D density and
SASA-linked exposure products require later inventory reconciliation.
Residence and lifetime share the generic sampled-event episode estimator.

Density dimensionality, single- versus multi-origin MSD, and signed axis
crossing versus reference orientation are retained as distinct scientific
products because their estimators or units differ, even where implementation
can share a kernel. Projection components share an estimator family but
retain distinct identities and sign conventions.

Shared execution, measurement context, geometry utilities, interaction-table
reducers, solvation postprocessing and multi-origin orchestration are not
independent scientific measurements. Molecular cohorts are aggregation
operations, not independent trajectory estimators.

Approved membrane estimands are included above rather than duplicated.
Exact local-area definitions, anchor populations, lipid-order weights,
diffusion fit intervals and default species groupings remain to be specified.
A lipid subset cannot automatically inherit full projected box area as its
local area. Reject unsupported selection/estimator combinations with a reason.

### General geometry rather than glycan-specific categories

The current glycan conformation owner measures attachment-to-distal-terminus
distance, normal/lateral extension, orientation cosine, equal-heavy-atom
radius of gyration, shape anisotropy, vertical span and attachment-relative
XYZ position. These are candidates for generic geometry measurements on
compatible selections; hydration, ion coordination and contacts belong to
their respective families. Preserve endpoint, periodic-image, reference-frame
and weighting definitions. Mass-weighted radius of gyration is distinct from
equal-heavy-atom gyration. Exact decomposition remains pending review.

### Decision tracker

- [x] Four output shapes and configurable biological selections.
- [x] Baseline resolution and supplementary atom, replica and lifetime figures.
- [x] Approve proposed measurement shapes (generic geometry decomposition pending).
- [x] Selection-dependent CI cardinality and compatible arbitrary selections.
- [x] Approve membrane baseline estimands.
- [x] Separate engine, estimator and reporting product responsibilities.
- [x] Approve contact-family reporting priorities and observation-retention policy.
- [x] Approve resolution-dependent contact reporting, including population-normalized directional neighbor counts.
- [x] Approve global baseline resolution, system aggregation and trajectory-time restrictions.
- [x] Approve resolution-dependent hydrogen-bond reporting and normalized bond counts.
- [x] Approve generalized coordination and RDF baseline priorities; detailed RDF normalization and uncertainty remain open.
- [x] Assign candidate shared engine owners and required observations to each inventory row.
- [ ] Resolve remaining reporting tiers and verify engine ownership against implementation.
- [ ] Verify measurement classification against all registered analyses.
- [ ] Approve estimators, units, normalization and supported selection combinations.
- [ ] Specify aggregation, uncertainty, missingness and contrasts.
- [ ] Approve figure grammar, consolidation and saved-data requirements.
- [ ] Reconcile YAML, implementation and acceptance tests.

After approval, place detailed statistical rules in [Statistics](STATISTICS.md),
reporting architecture in [Architecture](ARCHITECTURE.md), user options in
[Usage](USAGE.md), and acceptance criteria in [Validation](VALIDATION.md).
No trajectory recalculation or runtime changes are authorized by this design
note alone.

## Scientific analyses

**Start with [the full SDC4 YAML](../synd4_full_mechanisms.yaml)** for real selections and [Configuration](USAGE.md#configuration) for syntax. This page defines **what measurements mean**, where their data live, and what they **cannot** establish.

### Choose an observable

| Question | Analysis | Main interpretation |
|---|---|---|
| Is protein conformation changing? | RMSD, RMSF, Rg, DSSP, SASA | Fit-defined structure, flexibility, secondary structure and accessible surface |
| Does the bilayer change? | Membrane APL/thickness, lipid order, leaflet normals, density | Packing/geometry proxies, **not** automatic fluidity or mechanical moduli |
| Are lipids recruited near SDC4? | Lipid enrichment, contact matrices, lipid H bonds | Composition, proximity, molecular contact and H-bond geometry |
| Does lipid mobility change? | Single-/multi-origin MSD | Descriptive lateral diffusion **slope**, fit-window dependent |
| Do waters/ions reorganize? | Solvation, RDF, hydration profiles | Geometric coordination and sampled persistence |
| Do HS/protein regions move differently? | SDC4 mechanisms, matched profiles, shared states | Distances, tilt, occlusion, contacts, conformational grouping |
| Are two conditions different? | Statistics, coupling and coverage | Replica-aware contrasts with explicit missing-data status |

**Units:** coordinates/contact cutoffs in Å; SASA in nm²; MSD in Å²; diffusion in nm²/ns. Frame time is in ps unless identified otherwise. Three independent simulations per condition constrain inference even with thousands of frames.

### Membrane and lipid observables

| Measurement | Definition | Important assumption |
|---|---|---|
| APL, thickness | Projected periodic area/lipid; separation of selected leaflet anchors | Approximately planar membrane, comparable anchor chemistry |
| Lipid `-S_CH` | Bonded C–H orientational order by configured tail/site, species and initial leaflet | Requires bonded all-atom hydrogens; fixed initial leaflet assignment; [tail naming](USAGE.md#lipid-tail-naming-for--s_ch) |
| Local bilayer normal | Plane fit to neighboring **same-leaflet** anchors; deviation from global axis (degrees) | Measures local tilt/undulation, **not** elastic modulus |
| Leaflet composition enrichment | Local species mole fraction / same-leaflet reference fraction | Defined populations; unavailable species must stay absent |
| Protein footprint enrichment | Lipid anchors in bands outside projected protein-disk union; species counts per accessible area | Geometric disk/slab/grid model, **not** binding affinity |
| Direct lipid proximity | Fraction of intact lipid molecules within 3D contact cutoff | Full bonded molecules required for multi-residue glycolipids |
| Lipid–lipid hydrogen bonds | MDAnalysis donor/acceptor geometry; bonded same-molecule contacts excluded | Donor/protonation chemistry and complete connectivity |
| Lipid contact matrices | Unique bonded molecule pairs in each leaflet | Random-mixing normalization, not size-corrected affinity |

#### Geometry and chemistry

- Choose **one anchor per physical lipid**. Ceramide-based GM1a/BGAL may span multiple topology residues; do not count every sugar as a lipid.
- Normals, enrichment and lipid contacts use circular leaflet geometry and allow **in-plane** periodic shear; shear through the configured normal fails.
- SDC4 local maps/footprint enrichment require **orthorhombic** boxes. Initial APL/MSD cohorts, fixed lipid-order leaflets and dynamically reassigned leaflets are different populations.
- Empty/undefined denominators → NaN. A present species with measured zero contacts → zero contact fraction; composition enrichment can still be undefined.
- Global membrane-relative density centers each frame on the midpoint of circular phosphate-leaflet means. It follows **translation**, not tilt or undulation.

The two **audited release TPRs** use glycolipid **chain IDs**, not `resname GM1a`. Example anchors:

```yaml
species_selections:
  POPC: "resname POPC and name P"
  CHL1: "resname CHL1 and name O3"
  GM1a: "chainID GM1a and resname CER160 and name NF"
  BGAL: "chainID BGAL and resname CER160 and name NF"
  CER160: "chainID CER160 and resname CER160 and name NF"
allow_absent_species: true
```

| Release topology | GM1a | BGAL | Free CER160 |
|---|---:|---:|---:|
| Glycolipid-containing | 24 | 58 | 0 |
| No glycolipid headgroups | 0 | 0 | 82 |

These counts and identifiers are **release-specific**. Revalidate rebuilt TPRs; `resname BGAL` alone also matches some HS sugars. For bonded lipid H bonds, select complete molecules (phospholipids/cholesterol **or** glycosphingolipid chain IDs). Incomplete bond topology invalidates molecule-level exclusions.

#### Lipid neighbors and enrichment

For species A/B on an instantaneous leaflet, the unique undirected pair count `C_AB` excludes self-pairs; AB and BA table rows represent the same contacts.

- Mean neighbors per molecule: `C_AB / N_A` (A≠B), `2C_AA / N_A` (A=B).
- Possible pairs: `N_A N_B` (A≠B) or `N_A(N_A−1)/2` (A=B).
- Random-mixing enrichment = observed contact share / possible-pair share. A complete graph gives **1**; this is **not** an affinity or steric-size correction.
- Absent population/reference → NaN; an available pair with zero contacts gives zero when the leaflet has other contacts.
- Output: `extensions/lipid_contacts/{matrix,timeseries}.parquet` and `selection_audit.json`. Heatmaps average **replicas equally** and mask absent species. With completed lipid-contact statistics, species/class matrices and leaflet-separated difference heatmaps use hierarchical block-bootstrap pointwise intervals; a CI excluding zero is exploratory, **not** FDR-significant evidence. Without completed contact statistics, legacy species-only figures remain descriptive.

For matched local lipid specificity, use the same molecular-anchor population
for availability and contact numerators. The formulas, undefined-denominator
rules and legacy distinction are defined in the
[scientific contracts](#local-lipid-composition-and-residence).

Other lipid outputs: `extensions/bilayer_normal/`, `extensions/lipid_footprint/`, `interactions/lipid_hydrogen_bonds/`. Framewise ratios enter ordinary replicate-aware statistics. Check grid resolution, slab width, disk radius and anchor chemistry before interpreting small differences.

#### Lipid hydrogen-bond heatmap

- Rows are unordered lipid species pairs; columns are independent replicas.
- Values are sums of individual bond occupancies, equivalent to mean simultaneous atom-level H-bonds per sampled frame. They may exceed one and are not abundance-normalized.
- All saved bonds contribute, regardless of the generic individual-bond plot occupancy threshold.
- Zero denotes no observed pair bonds when both species participate in other saved bonds in that replica. Gray denotes an unobserved species or unavailable data; occupancy tables alone do not prove species absence.
- The existing figure ID and filename are retained. Individual bond occupancies and lifetimes remain available in the replica tables.

#### Lipid-contact classes and statistics


- Input: per-frame unique undirected bonded-molecule pairs by species/leaflet in `extensions/lipid_contacts/matrix.parquet`. Multiple atom contacts count once; these are geometric contacts, not lipid H bonds.
- `analyses.lipid_contacts.classes` assigns each species exactly once; missing/duplicate assignments fail statistics validation. The full SDC4 YAML owns the maintained class mapping.
- Offline statistics count unordered pairs once before class aggregation, then mirror AB/BA cells for display. Same-class possible pairs are `N*(N-1)/2`; cross-class pairs are `N_A*N_B`.
- `neighbors_per_molecule` stays directional; pair counts do not. Absent populations are unavailable; populated noncontacting pairs are zero.
- Supported metrics: `pair_count_undirected`, `neighbors_per_molecule`, `enrichment` (formulas above).
- Hierarchical bootstrap resamples correlated frames and replicas; conditions are independent unless configured paired. Block length is the maximum ACF-derived length across complete metrics within replica/leaflet/grouping.
- Mean and pointwise intervals cover each leaflet × pair × metric, including system-2-minus-system-1 contrasts. Class grouping changes reporting identity, not cutoffs or affinity.

| Product | Location / identity |
|---|---|
| Replica/system statistics and contrasts | `project_summary/statistics/lipid_contacts/{replicate_statistics,system_statistics,system_comparisons}.parquet`; `level` distinguishes species/classes |
| Contrast coverage | Shared statistics coverage audit |
| Heatmaps | Canonical analysis/tier destinations from `mdscope plan`; one per leaflet/metric |

Difference-map dots mark pointwise CI exclusion, **not FDR significance**. Comparable panels share color scales.

### Syndecan-4 (SDC4) mechanisms

The eight independent mechanism analyses join the **shared source-coordinate pass**. `analyses.shared_states` fits **one** model across saved replicas during offline finalization. Its default `sdc4` preset selects the SDC4 geometry model; `preset: null` selects explicit generic saved scalar features without SDC4 (see [configuration](USAGE.md#shared-motifs-and-saved-feature-states)). Validate topology selections before running.

The [measurement inventory](#measurement-inventory-and-ownership)
defines the independently selectable estimators, units and missingness.
Use residue-wide measurements for discovery and predefined motifs for focused
hypotheses. Geometric contacts, occlusion, coordination and clustered states
do not by themselves establish affinity, causal coupling or metastability.

**Release topology:** each protomer has three **covalently attached** HS chains. Attachments: PROA **S39/S61/S63**, PROB **S309/S331/S333**. HS sugars share protein chain IDs, so `hs_auto` follows the **bonded glycan components**, requiring one protein attachment per chain. Rebuilt topologies need re-auditing. The audited six-replica release reports **GGIVG in both protomers**, at topology residue indices PROA 152–156 and PROB 422–426. These are zero-based topology indices, not YAML `resid` selections. A missing required motif indicates a topology/selection mismatch and should fail validation, not be treated as a missing biological motif.

- Local thickness/curvature use `surface_anchor_species` of comparable lipid headgroup heights. Quadratic curvature is a small-slope proxy in Å⁻¹.
- Protein occlusion excludes same-chain neighbors within ±2 sequence positions; partner fractions can overlap, and union fractions count each target atom once.
- State training balances input frames **per replica**. Missing-feature frames and temporal gaps change support and transitions; block-bootstrap of frames is not condition-level inference.
- Outputs: each independent analysis owns `extensions/<analysis>/timeseries.parquet`, its audit and registered companions; hydration owns `extensions/hydration/`. Project states: `project_summary/shared_states/`.
- A complete reference configuration is [`synd4_full_mechanisms.yaml`](../synd4_full_mechanisms.yaml). **Do not copy old-residue examples blindly.**

**Lipid-region reporting CSVs**

- Plotting reads saved `extensions/molecular_contacts/lipid_region_specificity.parquet`; it does not rewrite replica science products.
- Display summaries go to `project_summary/reporting_exports/sdc4/<condition>/<replicate>/lipid_region_replicate_summary.csv`.
- Legacy columns, per-replica means, non-missing counts and legacy/matched-local normalizations are retained. Historical replica CSVs remain untouched.

- If current `any`-moiety data disappear for a replica/region, stale display CSVs move to `.archives/project_summary/reporting_exports/`.

#### Whole-protomer contacts and individual TM tilt

With `analyses.protein_interface.enabled: true`, the configured protein
selection is partitioned by the **two TM chain identities**; the full protein
sequences, not only the GGIVG motif or TM spans, are compared. The source-frame
observer writes `interprotomer_pair_frames.parquet` (sparse, observed residue
pairs with unique heavy-atom contact counts and minimum distances) and
`interprotomer_residue_frames.parquet` (every selected protein residue in
every sampled frame, including measured zeros). Two summary tables report pair
occupancy and per-residue partner counts/fractions. Identical residue numbers
on different chains remain distinct through topology indices and chain labels.
An unobserved residue pair is absent from the sparse event table but contributes
zero to the complete per-residue frame table. All distances are geometric,
not binding energies. The three interface residue profiles enter the existing
exploratory residue-response analysis. When complete interprotomer contacts are enabled,
TM-interface and GGIVG scalars are filtered from these *same residue-pair
events*; the observer does not repeat atom-distance searches for each motif.
With the complete observer disabled, a single TM–TM search retains the
legacy scalars.

**Domain-first interpretation:** inspect all-residue profiles and complete
PROA–PROB pair maps before annotating predefined sequences such as GGIVG,
NxIP or the acidic patch. Full-protein residue occlusion distinguishes the
protein, HS and lipid partner classes; full-protein SASA/DSSP and hydration
provide complementary measurements. Motif summaries and acidic-patch bridge
targets remain available as explicitly hypothesis-driven views; they are not
a substitute for residue-wide partner *identity* or full-ectodomain
lipid-residence measurements, which are not yet implemented.

With `tm_local_tilt: true`, each fitted TM axis is compared separately to the
locally fitted normals of **both** phosphate-reference leaflets around its TM
center (averaged after upward orientation). The emitted
`sdc4_tm_{A,B}_tilt_local_deg` and `tilt_global_deg` are acute inclinations
(0–90 degrees). The preexisting crossing angle between axes is unchanged.
Local normals become unavailable if either leaflet lacks five well-conditioned
anchor positions within `local_radius_A`. This is a local plane approximation,
not a general curved-membrane normal.

When `molecular_contacts.cohorts` and `cohort_moieties` name explicitly selected
chemical moieties, the saved
`ceramide_scaffold_pooled.parquet` combines GM1a and BGAL **molecule counts**
before calculating contact fractions; CER160 remains a separate cohort.
The same ceramide scaffold moiety is compared in both cohorts; glycan-only
contacts are not made comparable to an absent CER160 sugar population.
Zero availability produces undefined fractions, not fabricated zero contacts.
The per-frame cohort measurements are summarized in
`project_summary/statistics/ceramide_scaffold/replicate_means.parquet`;
`condition_comparisons.parquet` reports equally weighted replica means
and a system-2-minus-system-1 descriptive contrast when each system has
one unambiguous chemically distinct cohort with complete replica coverage.
There is no bootstrap or condition-level significance claim; sparse local
availability remains explicit. The per-replica raw fractions remain available.

#### Protein residue water and HS sugar hydration

| Analysis | Measurement | Output |
|---|---|---|
| `residue_environment`, with `residue_water_cutoff_A` | Unique water oxygens near protein N/O; partner-conditioned means | `extensions/residue_environment/residue_occlusion.parquet` |
| `hydration`, with shared `glycans` definitions | Unique waters near sugar oxygens, numbered outward from covalent attachment | `extensions/hydration/counts.parquet` and target metadata |

- One water can count for multiple sugars; per-sugar sums are not chain totals.
- HS profiles: `hydration_water_by_position__<compartment>__<chain>` by chain/position; `hydration_water_by_sugar_type__<compartment>__<chain>` by type mean per frame, with documented positions.
- No polar atoms means unavailable coordination. Conditional CIs preserve missing frames and require multiple supported temporal blocks.
- The fused hydration observer adds no trajectory pass. Reuse checks cutoff/frame-grid compatibility; change cutoffs with fresh output or controlled regeneration.

### Hydration of protein residues, HS sugars and membrane sites

`analyses.hydration` shares the existing fused frame loop and unique-water
counting kernel. It does **not** fit coordinates or reread the trajectory.
The configured water selection must contain exactly one oxygen per water
molecule; each selected target is measured against that water population.

```yaml
analyses:
  hydration:
    enabled: true
    water_oxygen_selection: "resname TIP3 and name OH2"
    cutoff_A: 3.5
    protein_selection: "protein"   # entire protein, not only the ectodomain
    membrane_selection: "resname POPC POPE POPS DOPC PSM and name O*"
```

`membrane_selection` selects the **hydration sites**, not merely the lipid
species. Prefer an explicitly audited chemistry-specific selection; avoid
comparing different oxygen/site populations as if they were identical.
`glycans` lists [shared glycan definitions](USAGE.md#shared-glycan-definitions)
measured per sugar, chain and definition with `cutoff_A`.
`include_protein` and `include_membrane` independently control those target
populations. A glycan-only run sets both to false. The water population and
cutoff are owned by `hydration`; the retired monolithic setting is unsupported.

| Output | Scope |
|---|---|
| `extensions/hydration/counts.parquet` | Water counts by frame, compartment, protein residue, HS sugar or selected membrane residue |
| `extensions/hydration/aggregate_counts.parquet` | Unique water unions by glycan chain, chain sugar type, whole named glycan definition, whole protein, whole membrane and membrane residue name |
| `extensions/hydration/target_metadata.parquet` | Topology residue index, glycan chain and attachment-relative position, residue chemistry, site count and cutoff |
| `extensions/hydration/glycan_attachments.parquet` | Per glycan chain: protein chain/residue/atom, topology indices and sugar sequence (required when `hydration.glycans` is set) |

A water shared by two sugars contributes one count to **each** sugar, but
only one to their HS-chain union. Thus aggregate counts cannot be computed
by summing per-residue counts. Membrane targets are topology residues;
a multi-residue glycolipid is **not** automatically a single lipid molecule
in this table. For direct molecule-level lipid contacts, use the bonded
lipid-specific analyses. Raw coordination counts scale with the number
and chemistry of selected sites; compare matched selections and use
`n_sites` from metadata for site-normalized analyses. Times are ps,
cutoffs Å, and all measurements use source coordinates with PBC.

### Single- and multi-origin diffusion

#### Single-origin membrane MSD

`analyses.membrane.msd.enabled: true` uses the shared frame pass. The lateral 2D Einstein relation is `MSD = 4Dt`, so:

`D (nm²/ns) = 2.5 × slope (Å²/ps)`.

Per-replicate fits and R² are descriptive, not formal independent-replica uncertainty; output: `summary/diffusion_coefficients.parquet` and `project_summary/diffusion/`.

#### Optional multi-origin MSD

```yaml
analyses:
  membrane:
    msd:
      enabled: true
      multi_origin: true
      multi_origin_max_lag_frames: 1000  # null = all sampled lags
      multi_origin_particle_batch: 64
      multi_origin_fit_diagnostics: true
```

- **Separate pass:** reconstruct lipid-center displacements by incremental minimum image (optionally remove common drift); stage float64 coordinates in an on-disk memmap.
- Approximate temporary disk bytes: `24 × sampled_frames × selected_lipids`; lipid batches bound FFT memory. Temporary coordinates are deleted after success/error.
- Average all overlapping origins; lag is in **sampled frames** and lag zero is excluded from fitting. Require regular sampling, ≥4 positive lag points and a documented fit window.
- Outputs: `summary/multi_origin_msd.parquet`, `summary/multi_origin_diffusion.parquet`; project `diffusion/multi_origin_{replicates,systems}.parquet`.
- Fit diagnostics read **saved** curves. Earlier/later overlapping windows report D, R², log–log slope and origin support: ≥10 origins or 10% of sampled frames (whichever larger). Heuristic flags: D spread >25% or exponent >0.20 from 1.
- Neither a high R² nor a screen pass establishes asymptotic diffusion. Interframe PBC aliasing, correlated origins, finite size, drift, wrapping and long-lag support remain checks.

### Solvation: water and ions

`analyses.solvation` shares the fused **raw-frame** pass. One sparse periodic search per solvent class/frame provides target counts and RDF histograms. Targets and ion species must be nonoverlapping selections; choose `group_by: residue`, `fragment` or bond-derived `hs_chain` appropriately.

```yaml
analyses:
  solvation:
    enabled: true
    preset: standard
    water_selection: "resname TIP3 and name OH2"
    ion_selections: {K: "resname POT", Cl: "resname CLA"}
    targets:
      protein:
        acidic:
          selection: "protein and ((resname ASP and name OD1 OD2) or (resname GLU and name OE1 OE2))"
          group_by: residue
    search_radius_A: 8.0
    rdf_bin_width_A: 0.2
    shell_cutoffs_A: {water: 3.5, ions: 4.0}
```

**This is an illustrative selector**; audit the actual CHARMM/TPR names, protonation, water hydrogens, HS sulfate oxygens and K/Cl chemistry.

| Preset / option | Adds | Cost / meaning |
|---|---|---|
| `standard` | Unique target-solvent counts, RDF, species timeseries | No solvent-identity event tables |
| `detailed` | Identity events and candidate geometric bridges | High cardinality for all water |
| `kinetics` | Identity tracking and censored sampled-frame episodes/survival | **Not** continuous physical residence |
| `options.track_target_classes` | Restrict expensive identities to selected classes | Counts and RDF still include all target classes |
| `options.water_hbond_bridges: true` | Two different water H each donate to a distinct acceptor (angle ≥150°, O···A ≤3.5 Å defaults) | Conservative subset; excludes target-donor→water bridges |
| `grid_frames` | Three ordered noncollinear atoms per selected site for moving-frame 3D water density | Maps depend on local coordinate frame and sampled sphere |

#### RDF normalization, exposure and sampling

- **Historical `rdf.parquet:g_bulk`:** solvent count / full instantaneous periodic-cell volume. It is **not** corrected for protein, lipid or glycan excluded volume.
- Optional `analyses.solvation.aqueous_reference` uses an orthorhombic membrane-centered **excluded slab** and writes `g_aqueous_reference` separately. For box length `L`, half-width `h`: accessible reference *geometric* volume `V × (1 − 2h/L)`. It does **not** correct the inaccessible part of individual radial shells.
- Half-shell accessibility can yield `g(r)=0.5` even at the correct aqueous density. Density normalization alone does not prove hydration preference.
- Cutoffs are **specified**, not automatically inferred. `shell_candidates.parquet` suggests first minima; `shell_stability.parquet` checks sampled chunks (four resolvable chunks and ≤0.5 Å spread for stable candidates). Use the **same justified chemical-site cutoff** across conditions.
- `hydration_sasa.parquet` joins saved per-residue SASA at exact times; missing constituent residues → NaN, not partial SASA. This is contextual exposure, not a correction to RDF.
- Contact episodes and Kaplan–Meier survival represent **sampled observations**; left-censored episodes excluded, right-censored at risk. Frame/episode counts are **not independent replicas**.

#### Saved solvation products

Under `extensions/solvation/`:

| File(s) | Contents |
|---|---|
| `counts.parquet`, `species_timeseries.parquet`, `target_summary.parquet` | Unique per-target counts; per-class mean and hydrated fraction (≥1 solvent); descriptive per-target summary |
| `rdf.parquet`, `shell_candidates.parquet`, `shell_stability.parquet` | Normalized RDF, candidate cutoff and chunk stability |
| `target_residues.parquet`, `target_atoms.parquet`, `metadata.json` | Topology/atom/selection identity and audit |
| Optional `events`, `bridges`, `episodes`, `survival` | Identity and sampled-contact histories |
| Optional `hydration_sasa`, `aqueous_reference`, `water_density_3d` | Exposure join, reference density, local 3D map |

Species class averages weight **each configured target equally per frame**; a single water can contribute to more than one target. Ion species `ions/K` and `ions/Cl` stay separate. Legacy `ion_selection` aggregates ions; use **either** that or `ion_selections`.

Existing temporal/replica bootstrap processes `species_timeseries` (`mean_n_solvent`, `hydrated_fraction`). RDF project mean/SD per bin is descriptive; shell-averaged replica contrasts require full support. No new trajectory pass is needed for statistical reuse of these outputs.

### Bridge evidence and potassium-specific audit

A geometric bridge requires **the same solvent entity** near both configured targets in the *same frame*. It does **not** imply a chemically qualified bridge or cooperativity.

```yaml
options:
  bridges: true
  bridge_target_pairs:
    - ["protein/carboxylate/7", "hs/sulfate/200"]
  bridge_spatial_ion: ions/K
```

Use actual `target_id` strings from `target_residues.parquet`; example IDs are placeholders. Both targets must exist and be tracked.

| Output / control | Interpretation |
|---|---|
| `bridge_pair_summary.parquet` | Every configured eligible pair/species, **including observed zeros** over all sampled frames |
| `bridge_pair_timeseries.parquet` | Same-entity count and presence per frame; valid input to replicate statistics |
| `bridge_pair_shift_reference.parquet` | Up to 100 nonzero shared circular time shifts, preserving each entity and occupancy |
| `bridge_pair_control_summary.parquet` | Observed−shift mean, reference percentiles and availability |
| `bridge_spatial_reference.parquet` | Eight fixed in-plane ion translations/frame preserving ion heights and relative arrangement |
| `bridge_residence*.parquet` | Continuous/intermittent sampled same-entity episodes and censoring |

- **Unknown** pair → error, not zero. Time-shift null unavailable for irregular or fewer than four observations.
- Shift percentiles are **not** confidence intervals, p-values or independent trials. The time reference breaks alignment, not crowding; spatial translations may place ions inside solute volume.
- Episode finalization streams frame-ordered contact identities and keeps active episode state; some survival/bridge/SASA joins still have non-bounded-memory stages.
- Molecular null tests and distinct K contact-vs-solvent-separated shell boundaries need independent chemistry and spatial evidence.

#### Potassium bridge release audit

`analyses.potassium_bridge_audit` performs a **separate** per-replica pass, saving results under `extensions/potassium_bridge_audit/`. Run a release topology/trajectory check directly with:

```bash
python scripts/audit_potassium_bridges.py \
  --tpr examples/data/carb-sdc4-step7_production.tpr \
  --xtc examples/data/carb-sdc4-rep1_test.xtc \
  --stride 10 --output potassium-audit-carb-rep1
```

- `chemical_sites.parquet`: bond/charge-audited acidic patch and attached HS carboxylate/sulfate/sulfamate oxygens; unbonded +1 POT identity.
- `rdf.parquet` and `rdf_peak_candidates.parquet`: 0.1 Å oxygen–K radial bins, full-cell reference, first/second peak and intervening minimum candidates.
- `bridge_frames.parquet`, `bridge_summary.parquet`: same-K occupancy by patch, HS chain/class; contact cutoffs **3, 3.5, 4, 5 Å** and steric blocker-distance thresholds **none/1.8/2.1/2.4 Å**.
- Shared-water evidence requires one water within **3.5 Å** of K and donating an H bond to the target oxygen (≤3.5 Å donor–acceptor; ≥150°).
- Compare eligible-ion populations and observed-versus-shifted reference under identical steric rules. This is geometric sensitivity, **not** insertion energy or chemical binding free energy.
- Release files have only one trajectory per condition; use independent production replicas for condition inference.

### Independent domain, glycan and environment measurements

See [independent measurement inventory](#independent-molecular-mechanism-measurements) for estimators, units and owners, and [migration](VALIDATION.md#migration-and-numerical-reuse) for reuse constraints.

## Independent molecular mechanism measurements

`selections.mechanisms` contains reusable topology definitions. The eight
`analyses` switches below select numerical products independently. Definitions
never activate measurements. Maintained SDC4 YAMLs supply the biological
sequences, attachment chemistry, membrane anchors and interpretation roles.
The old `analyses.sdc4_mechanisms` configuration is retired and rejected, including
disabled entries. There is no YAML adapter, duplicate aggregate publisher or
monolithic completion API. Read-only saved-product readers can still consume
unchanged historical numerical files; these readers do not enable execution.

### Measurement inventory and ownership

Every original scalar namespace is retained so saved statistical selectors and
scientific figures keep their identities. The historical `sdc4_` prefix is an
output identity, not a protein requirement. In this inventory `c` is a configured
protein domain, `g` a covalently identified or explicit glycan, `m` a sequence
motif, `s` a lipid species, and `L` a leaflet. Positions/cutoffs are Å, time ps;
all measurements use unfitted source coordinates and periodic geometry.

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

Canonical outputs are `extensions/<analysis>/timeseries.parquet` and that
owner's registered companions. The detailed contact owner legitimately has a
frame-grid-only scalar primary. Audit JSON records effective selections and a
scientific identity specific to the owner. Historical companion filenames and
scalar labels are retained where existing saved-data consumers use them.

### Consolidation and execution

Compatible owners share one topology context and source-frame pass; distinct overrides get separate contexts within that pass. Existing contact, occlusion, membrane-order, glycan, sequence, SASA, episode and inference kernels are reused. `core.molecules` owns bonded lipid identity; `core.chemical_sites` owns terminal anionic-oxygen chemistry.

Do not substitute heavy-atom glycan hydration for sugar-oxygen hydration, CA contacts for whole-residue contacts, equal-lipid order for site-weighted profiles, or geometric occlusion for SASA. Map bins and descriptive conditioned means have no invented inference.

Per-owner fingerprints exclude unrelated options; missing owners replay selectively, preserving completed siblings. Incompatible trajectory/topology/structural settings retain the project guard. See [recovery](ARCHITECTURE.md#replica-execution-and-recovery).

## Scientific and numerical contracts

These are regression invariants, **not** proof of sampling convergence or biological mechanism. Inspect [Scientific audit](VALIDATION.md#scientific-audit) for unresolved limitations.

### Coordinate provenance and periodic geometry

| Role | Source | Allowed use |
|---|---|---|
| `source` | Primary XTC, **before** fitting | Membrane, contacts, solvation, local lipid/HS geometry |
| `msd_source` | Optional independent `msd_trajectory` | MSD only; topology/order, frames and time stamps must match primary |
| `fitted` | Derived protein-aligned NumPy arrays | Structural RMSD and other fit-defined metrics; **never diffusion** |

- `source` means **as loaded**, not necessarily unprocessed. Pre-rotated/recentered XTC can bias membrane observables even when MDscope itself never rotates the frames.
- Minimum-image incremental lipid steps assume intersample motion is unaliased; this is **not** guaranteed whole-molecule unwrapping.
- `pipeline/streaming.py` evaluates physical observers before protein fitting; `core/trajectory_sources.py` synchronizes optional MSD input.
- Coordinate positions/cutoffs use **Å**; MDAnalysis box dimensions are three lengths and three angles.

#### Similar helpers with different scientific meanings

| Contract | Preserve |
|---|---|
| `core.geometry.minimum_image_displacements` | Shared triclinic displacement kernel, validated box and shape; caller dtype policy matters |
| `core.lipid_geometry.lateral_distance` | **All-pairs** N×M lateral matrix, orthorhombic only |
| `mechanistic_common.planar_distances` / `core.lipid_geometry.lateral_distances` | Point-to-anchor lateral distances; different projection/shape and PBC policies |
| `AnchorTracker.positions` | Molecule-owner, PBC-aware center; not the same as simple arithmetic COG |
| `observables.msd._residue_centers` | Mass-weighted COM, with missing-mass COG fallback |
| `core.lipid_geometry.classify_leaflets` / `core.leaflet_partition.median_leaflet_mask` | Periodic circular grouping vs fixed median cohorts |
| Heavy-atom policies | Element-aware/name-based hydrogen inference differ for incomplete topologies |
| Motif matching | Chain identity and overlapping/nonoverlapping regex matches are separate contracts |
| Sparse contact wrappers | Selection-local atom-pair indices, optional exclusions, count vs pair output, precision |

**Do not deduplicate** pointwise vs pairwise, mass-weighted vs equal-weight, dynamic vs fixed leaflets, or different missing/invalid policies solely because functions look similar. Validate geometry against independent MDAnalysis/direct-sum references and actual TPRs.

### Measurements and estimands

| Measurement | Definition | Essential limitation |
|---|---|---|
| Single-origin lateral MSD | Mean squared displacement from integrated minimum-image steps (Å²) | Drift, unwrap aliasing and fit-window sensitivity |
| Multi-origin MSD | FFT average over available origins; separate on-disk second pass | Origins/lag bins are correlated; fewer origins at long lag |
| Diffusion | `D (nm²/ns) = 2.5 × lateral MSD slope (Å²/ps)` from `MSD = 4Dt` | Descriptive slope; high R² does **not** prove diffusion |
| Contacts | MDAnalysis capped search; indices local to selected AtomGroups, collapsed by **topology resindex**, not repeating `resid` | PBC requires current box; chemistry and selection are external inputs |
| H bonds | Donor–acceptor cutoff and D–H···A angle; lipid bond graph excludes same molecule | Charge/protonation and acceptor guess need validation |
| SASA | Probe-inflated geometric surface, nm²; environment burial = isolated minus occluded | Element radii, whole target, compatible frames and compact periodic target |
| Lipid order | `-S_CH` from bonded C–H vectors, by tail/site/leaflet | Initial cohort vs dynamic leaflet semantics |
| Local bilayer geometry | Projected lipid-anchor heights/tilt/quadratic small-slope curvature | Planar approximation; mixed headgroup heights are not interchangeable |
| Solvation counts | Distinct solvent entities near selected atoms; per target | Different polar atom numbers/site sizes confound raw counts |
| Solvation RDF | Pair density relative to **full-cell** selected solvent density | Excluded protein/HS/bilayer volume biases `g(r)`; no intrinsic binding interpretation |
| Shared states | Replica-balanced standardized k-means of geometric features | Geometric clusters, **not** validated metastable or causal states |

#### Membrane geometry and populations

- Circular leaflet observers require the configured normal perpendicular to lateral cell vectors; **in-plane shear** may be supported, normal-direction shear fails.
- SDC4 height maps, projected footprint enrichment and certain local maps require **orthorhombic** boxes (and their configured axis limits). Curved/overhanging bilayers need another surface model.
- Initial median APL/MSD cohorts, initial order leaflets and dynamic enrichment/normals are **different populations**. Do not reinterpret one as another.
- One ceramide anchor per bonded GM1a/BGAL molecule; the glycan residues can share names with HS. Validate TPR chemical selections and missing species.
- PBC lipid footprint uses a leaflet-specific projected protein disk union; accessible area is grid quadrature, **not** molecular free area or affinity.

### Local lipid composition and residence

For species `s` in local region `R` and leaflet `L`:

`A_s` = available molecular anchors inside the prescribed disk; `C_s` = those **same molecules** making contact.

| Metric | Definition | Missingness |
|---|---|---|
| Matched contact fraction | `C_s / A_s` | Species absent → NaN |
| Matched composition fold | `(C_s / ΣC) / (A_s / ΣA)` | No contacts in any species → NaN |
| Original whole-leaflet fold | Contact fraction relative to whole leaflet species population | Different denominator; keep distinct |
| Legacy unmatched local fold | Historical comparison only | Do **not** substitute for corrected matched fold |

One molecule counts once even if it has multiple bonded glycan residues. A frame with no contacts has contact fraction **zero** for present species but undefined composition enrichment. Corrected summary columns: `mean_matched_local_contact_fraction`, `mean_matched_local_enrichment`. Old outputs without them remain missing, not fabricated from legacy columns. Contact folds are **not** affinity.

For a sampled contact starting at `i`, ending at `j`:
- **Observed span:** `t[j] - t[i]`.
- **Interval-imputed duration:** span + next observation interval; at trajectory end use the median interval. One-observation trajectories have unavailable imputation.
- Lipid `duration_ps` uses the **imputed** convention; solvation `duration_ps` uses **observed span**. `sampled_duration_ps`, `observed_span_ps` and `duration_convention` disambiguate.
- `occupancy_fraction`: molecule's contacting frames / total frames; `episode_contact_fraction`: episode contacting frames / total frames. Neither is time-weighted on irregular sampling.
- Intermittent gaps admit at most configured **absent frames**, whose elapsed time is part of the episode span. Left/right boundary censoring remains explicit.
- Kaplan–Meier survival excludes left-censored origins, retains right-censored at-risk observations and handles ties. Temporal undersampling means true physical lifetimes remain unresolved.

### Solvation/bridge evidence

| Evidence | Means | Does **not** mean |
|---|---|---|
| `rdf.parquet:g_bulk` | Historical full-cell normalized RDF | Solvent-excluded-volume corrected bulk RDF |
| Optional `g_aqueous_reference` | Density from a specified membrane-excluded orthorhombic slab | Shell-accessible-volume corrected RDF or measured true bulk |
| Geometric bridge | **Same solvent/ion identity** near two distinct targets in the same frame | H-bond-qualified or cooperative bridge |
| `water_hbond_bridges` | Two different H on a water each donate to a target acceptor | All possible donor–acceptor bridge orientations |
| Pair shift-reference | Up to 100 deterministic nonzero shared temporal offsets; relative occupancy | Confidence interval, p-value, spatial control or cooperativity |
| Spatial ion reference | In-plane translations retaining ion heights/relative arrangements | Sterically valid ion placement or free-energy null |

- Configured pair traces include **all** sampled frames and measured zeros. Unknown/untracked pair → error, not zero. Irregular or fewer than four frames → shift reference unavailable.
- Aqueous-region density uses `V_reference = V_cell (1 − 2h/L)` for axis length `L` and slab half-width `h`; unsupported rotations/triclinic or empty region are unavailable/fail explicitly. A hemisphere remains half-occupied even at correct reference density.
- A bridge shift breaks **time alignment**, not crowding. The steric K audit adds geometry/exclusion sensitivity but no insertion free energies.
- Radial bins, cutoff candidate minima, and sampled survival curves are not independent evidence of chemical binding.
