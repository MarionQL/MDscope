# Statistics and evidence

## Residue-response heatmap

The ordinary profile statistics phase now writes
`project_summary/statistics/profiles/residue_response_matrix.parquet` and
`residue_response_regions.parquet` when saved residue-profile contrasts exist.
These are **descriptive, data-selected regions**, not functional sequence
motifs or independently tested region-level confidence intervals.

- Per-residue contrasts retain their original units and the pointwise
  confidence bounds produced by the existing hierarchical bootstrap.
- `standardized_effect` divides each point estimate by the **median
  positive within-residue replica SD** for that profile (pooled across
  systems and positions). Undefined scales remain missing, not zero.
- Neighboring residue fingerprint vectors are joined only within the
  same chain and consecutive residue numbers, with at least two shared
  finite metrics and cosine similarity >= 0.7. Regions require at least
  three residues and two wholly observed metrics.
- The heatmap shades standardized changes (clipped to ±3 for display),
  marks pointwise CI exclusions as dots, and outlines **exploratory**
  contiguous regions. No inference is performed after selecting regions.
- Existing profile exports use residue display labels. Ambiguous duplicate
  labels fail; authoritative cross-system topology-index mappings and
  out-of-sample region validation are follow-ups in #203.

Heatmaps are saved under `project_summary/figures/profiles/residue_response/` (figure ID `profiles:residue_response:heatmap`). Settings: [configuration](#residue-response-discovery).

## Replicate statistics and identity

- `core.sequence.residue_label` uses the residue's first topology atom: nonblank `chainID`, then `segid`, then `?`, followed by `:RESNAMEresid`. Atom and residue callers share this owner. Topology indices remain separate identifiers; repeated residue numbers in PROA/PROB stay distinct.
- Released TPRs have atom chainIDs `PROA`/`PROB` and segids `seg_0_PROA`/`seg_1_PROB`. Rerun trajectory analysis into a fresh output directory after this label correction; mixed historical/new labels are rejected, never reconciled.
- Raw residue correlations join exact saved `(time_ps, topology_residue_index)` observations, validate labels across sources and reject duplicate observations. They run before bootstrap families, use no trajectories or condition inference, and report constant/insufficient series explicitly.
- Unsupported mean/median/quantile slices remain NaN without invoking an empty reduction. Measured zeros remain zero; partial descriptive support does not imply temporal uncertainty. Profile `n_replicates` counts available tables; `n_replicates_observed` counts finite points and `n_replicates_temporal_valid` counts supported temporal series at each position. Full configured-replica support is still required for CIs.

- Condition-level independent units = **simulation replicas**. Paired inference matches replica labels; irregular/missing trajectory frames are not independent resamples.
- Scalar/profile/interactions: block within replica, hierarchy across replicas, exact/Monte Carlo permutations and BH FDR when configured. RDF bins are descriptive mean/SD; shell-integrated RDF and shared-lag diffusion use **replica-level** contrasts.
- Nonfinite/gapped/irregular series retain supported descriptive points but **not** unsupported temporal CIs or ACFs. Missing required replicas/coordinates cannot be silently omitted.
- A 3+3 unpaired two-sided exact permutation has 20 assignments, minimum p = 0.10. A bootstrap percentile CI excluding zero is **not** FDR-significant evidence.
- Compare common units, labels, molecular identities, chemical references, frame windows and normalization before interpreting a difference.

## Deterministic saved-data evidence

`statistics/evidence.py` owns normalization, evidence categories and ranking;
`statistics/patterns.py` owns exploratory pattern detection. Reports and CLI inspection
consume these saved products. Neither synthesis nor rendering performs inference,
opens a trajectory, or uses a language model.

### Statistical inventory and consolidation

The exhaustive machine-readable writer catalog remains
`contracts.statistics.STATISTICS_CANDIDATES`, `CONTRAST_SOURCES` and
`STATISTICS_METRIC_CONTRACTS`. These define actual saved products, rather than
assuming every analysis provides every kind of uncertainty.

| Registered analyses | Canonical statistics | Estimator / uncertainty |
|---|---|---|
| alignment | QC only | No independent scientific hypothesis |
| rmsd, radius_of_gyration | time_series | Replica summaries; temporal blocks, hierarchical condition/contrast CIs; replica permutation, BH |
| rmsf, density_1d | profiles | Saved aligned positional estimates; positional temporal/hierarchical uncertainty; permutation/BH where enabled |
| membrane | time_series, diffusion | APL/thickness scalar statistics; common-lag diffusion per replica; equal-replica absolute and contrast percentile CIs |
| membrane_order, residue_membrane_distance, dssp, sasa | profiles and applicable time_series | Exact saved profile/scalar definitions; no averaging of residue CIs into region CIs |
| bilayer_normal | time_series QC | Validity/leaflet-change diagnostics; descriptive interpretation |
| lipid_enrichment | time_series, saved shell/leaflet products | Explicit shell, denominator, leaflet and species identities; no pooling of distinct definitions |
| lipid_hydrogen_bonds, salt_bridges, ligand_contacts, hydrogen_bonds | interactions | Occupancy, event rates, observed lifetimes; temporal/hierarchical intervals and replica tests |
| helix_geometry, glycan_conformation, motif_environment, local_membrane | time_series and applicable interactions | Existing scalar/interaction estimators, unchanged |
| protein_interface, residue_environment | time_series and profiles | Exact residue labels and scalar metrics; saved uncertainty only |
| molecular_contacts | time_series; ceramide_scaffold descriptive comparisons | Equal-replica cohort means; cohort/region discoveries carry no invented CI/p/q |
| molecular_distributions | time_series and saved spatial distributions | Scalar comparisons where saved; spatial maps remain descriptive without a saved inferential estimator |
| potassium_bridge_audit | time_series / saved audit | Audit and available scalar summaries; no new inferential estimator |
| shared_states | Saved populations and conditioned endpoints | Exploratory fitted-model observations; original intervals retained in source diagnostics, not promoted to joint/selective inference |
| solvation | time_series, solvation_rdfs, applicable interactions | Coordination/bridging and residence use existing infrastructure; RDF bins descriptive; shell-volume-weighted per-replica RDF means and percentile CIs |
| hydration | time_series and profiles | Unique-water / per-site estimates use existing temporal/hierarchical infrastructure |
| lifetimes | interactions consumers | Uses observed episode products; no independent duplicate inference family |
| coupling_screen (saved-feature option) | coupling | Block Pearson association; equal-replica condition and contrast percentile CIs, exploratory association |
| lipid_contacts (registered separately by the membrane configuration) | lipid_contacts | Molecule-unique species/class pair counts, neighbors per molecule, enrichment; temporal/hierarchical CIs |

Species-pair lipid inference is now owned solely by `lipid_contacts`, rather than
also bootstrapping the scalar view in `time_series`. Raw scalar views still serve
feature consumers. Exact duplicate time-series lipid selectors are rejected with
a migration instruction. Distinct mean/median, full/matched-window, positional,
interaction and RDF-bin/shell estimands are retained as distinct quantities.

RDF shells, common-lag diffusion and coupling share
`replicate_condition_statistics` / `replicate_mean_contrasts`; they do not each
implement another condition bootstrap. Their absolute CIs describe between-replica
variation, not unmeasured trajectory or fitted-model uncertainty. Unselected
inference retains descriptive condition means. There are no fabricated p/q values
for families without a hypothesis-test implementation.

### Products and semantics

Under `project_summary/statistics/evidence/`:

| Product | Contract |
|---|---|
| `findings.parquet` | All normalized replica, condition, contrast and explicitly descriptive observations, unfiltered |
| `families/<analysis>.parquet` | One full table per scientific analysis owner; contrast rows join each condition's estimate and saved CI |
| `ranked_findings.parquet` | Configured review view; filtering never deletes the full table |
| `patterns.parquet` | Pattern identity, scientific-family count and member evidence IDs; no aggregate confidence interval |
| `manifest.json` | Schema, completed publication, settings, source paths/content identities and interpretation |

Identities retain system/replica labels, exact observable JSON, estimator, units,
source table and producer definition. Condition contrast direction is always
system 2 minus system 1. `saved_diagnostics` preserves original source fields,
including available sampling, window, block, missingness and fit diagnostics.
Finite replica identities establish coverage; scheduled replicas alone do not.
Missing species and missing uncertainty stay missing, never zero.

`pointwise_result` distinguishes excluded/included references from missing
uncertainty. `evidence_category` additionally distinguishes a valid saved
BH-adjusted finding (`q <= alpha`) from a pointwise interval statement and a
purely descriptive observation. Absolute values are descriptive; positive RMSD
is not a finding against zero. A supported contrast requires the complete
expected finite replica population, minimum replica support, valid declared CI
level and ordered finite bounds. Paired designs require matching labels.
An adjusted test is a separate fact; its validity is not inferred from a CI.

Patterns include same-direction contiguous residue runs, complementary DSSP
redistribution, family-aware residue hotspots, interaction fingerprints,
shell/leaflet enrichment, frame-occupancy persistence, and descriptive cohort
contrasts. Discovery is exploratory. Secondary-structure redistribution requires
all three complementary states and a near-zero sum of their contrasts. Multiple
correlated definitions and alternative estimators contribute one scientific
family to hotspot eligibility. Occupancy persistence is explicitly named as
frame occupancy; it is not a kinetic lifetime. Lifetime labels require an
explicit configured lifetime threshold and a saved lifetime estimate.

Ranking uses configured categorical evidence priority, observed replica support,
and stable identity ties. It never compares raw effect magnitudes across units
or presents a metric count as a probability of scientific support.

### Numerical inputs for scientific figures

The statistics phase publishes additional descriptive products under
`project_summary/statistics/figure_inputs/`. They use saved Parquet only.
Per-family dependency receipts record contributing and missing source files,
their hashes, ordered replica populations, code, settings and output hashes.
The existing statistics publication and reuse checks apply. These products
do not launch a bootstrap or supply region-level confidence intervals.

| Aim 1 reference | Canonical source and interpretation |
|---|---|
| Bilayer normal | Existing time-series condition and contrast CIs for validity and leaflet-change diagnostics. Use each metric's saved units, estimator, run and adjustment status. |
| Density | Existing aligned `profiles/system_profiles.parquet` and `system_comparisons.parquet`, with named density run, position and units. Snapshot coordinates are a separate, explicitly extracted one-frame product. |
| DSSP | Existing three-state occupancy profiles and evidence redistribution. `figure_inputs/dssp/` adds replica and condition diversity, directional diversity contrasts and exploratory state regions. |
| Hydrogen bonds | Existing atomic interaction inference remains authoritative for its original estimand. `figure_inputs/hydrogen_bonds/` adds descriptive atom triplets, undirected residue pairs, pair chemistry, per-residue participation and alpha contacts from events and the full frame-count grid. |
| Lipid contacts | Existing species/class `lipid_contacts` system statistics and comparisons. Preserve metric, pair orientation, units and contrast identity. |
| Lipid enrichment | Existing time-series interval estimates plus `extensions/lipid_footprint/counts.parquet` and `reference.json` for species, shell edges, leaflet, population, area and denominator. Absolute fold has reference 1 and a fold contrast has reference 0. |
| Residue response | Existing profiles, standardized response matrix and evidence patterns. Family counts and topology-ordered adjacency are available where the saved DSSP axis covers both sides of a contrast. |

DSSP diversity uses entropy divided by log(3). Within-replica diversity is
the mean replica entropy. Pooled diversity computes entropy after averaging
the three occupancy fractions with equal replica weights. Replica disagreement
is pooled minus within-replica entropy. Every expected replica must provide
a complete recognized state grid at the residue. The replica summary time grid,
when present, defines the expected sampled times; an entirely missing frame
then invalidates the distribution. Without that independent grid, only saved
assignment times are attested, as recorded in the replica grid_source column. Spatial runs follow adjacent
topology indices within a chain, use the configured evidence minimum length
and describe normalized entropy at least 0.5 or dominant occupancy at least 0.9.
These runs describe sequence extent, with no kinetic interpretation. Condition
contrasts subtract system 1 from system 2 in configured order. Duplicate
residue labels or inconsistent within-condition topology axes are rejected;
cross-system joins use exact saved labels. Unmapped historical evidence
retains its standalone label-based behavior when no topology axis is available.
General cross-topology homology and region-level inference remain #203.

H-bond occupancy is the fraction of sampled frames with at least one
matching event. Mean bonds is unique atomic triplets per sampled frame.
Participation counts either endpoint once per event, including self-pairs.
Alpha contacts match N(i) to O(i−4) within one mapped chain, with all intervening
topology positions present. The H-bond producer persists its own protein residue axis and static roles
once per replica, independently of DSSP. The actual detector supplies
donor-hydrogen pairs and acceptors for topology-bonded, non-updating default
protein-to-protein searches. Distance-paired donors, dynamic selections and
custom between groups do not attest complete static roles. Verified zero-event
frames contribute to every denominator. When the saved replica summary clock
is present, the H-bond count grid must agree exactly; otherwise the coverage
table identifies the count-only grid. Absent candidates in the observed
project union receive zero only with both attested roles in that replica,
including wholly event-free replicas; never enumerate all theoretical pairs.
Other unobserved identities remain missing. Condition means and contrasts require
complete configured replica support. Historical event files without the
independent residue axis cannot supply these new derived profiles; original
atomic inference is unaffected.

Saved DSSP assignments and current H-bond event/count and identity tables can
be reused via offline statistics. Missing H-bond identity companions require
regenerating the H-bond output if these profiles are requested; do not substitute
a DSSP selection. Existing intervals and lipid measurements do not require recalculation.
An optional snapshot reads one explicitly selected frame and is never a trigger
for numerical reanalysis. Representative SDC4 products and selection eligibility
still require real-data acceptance in #325.

### Independent projects and recovery

`mdscope evidence --project /results/a --project /results/b --output /results/combined`
combines compatible completed saved statistics. It does not pool replicas or
rerun inference. Conditions, independent replica populations, per-replica topology
content identities, trajectory-source identity, actual sampling grids, base units
and inference conventions must agree. Exact duplicate facts must agree, including
units and measurement definitions. Ambiguity or unknown provenance rejects the
entire generation before publication.

New numerical executions save `numerical_provenance.json`. Trajectory identity
uses resolved path, size and modification time; it is not a content checksum and
unverified relocated copies are deliberately not accepted. Topology bytes are
hashed; trajectory bytes are not read for attestation. Historical outputs without
an attestation remain usable for single-project statistics and synthesis, but
cannot silently acquire integration provenance. Integration does not backfill it.

Statistics receipts record family-specific saved inputs, estimator code, reader
settings, independent populations and output integrity. Unchanged families are
copied into staging with their original timestamps. Missing/corrupt output or a
changed consumed source rebuilds that family. Synthesis settings do not rerun
inference. Family evidence tables with identical content retain timestamps.
Existing figure source receipts therefore become stale only when their consumed
statistical products change. Matched-window and derived cohort/correlation
products are regenerated independently; they do not invalidate unrelated families.

Publication uses the existing staging/rollback machinery. An incomplete evidence
publication is never advertised as completed statistics. Previous products are
archived, including superseded renderer-side findings; the old standalone
`statistics/findings.parquet` is no longer a consumer contract.

### Reuse

Scientifically unchanged trajectory products and existing contrast CIs remain
reusable. Run offline statistics once to create receipts, newly added absolute
condition intervals and normalized evidence. Further synthesis-only changes do
not require inference or trajectories. Duplicate time-series lipid-pair statistical
products are superseded by the dedicated molecule-based family. No numerical
trajectory estimator is changed by this milestone. These checks do not establish
production convergence or validate full-replica SDC4 conclusions.

Observable units are resolved through the shared producer registry, including atom-pair, residue, molecular and occupancy populations. `units_verified` distinguishes explicit units from unresolved producer metadata. Cross-project integration rejects unresolved observable units; it never treats two unknown unit labels as compatible.

## Plot and statistics controls

```yaml
plots:
  enabled: true
  families: {time_series: false, interactions: false, solvation: true}
  interaction_exclude_kinds: [lipid_hydrogen_bonds]
statistics:
  families:
    time_series: {enabled: true, bootstrap_draws: 1000}
    profiles: false
    interactions: {enabled: true, bootstrap: false, hypothesis_tests: false}
    solvation_rdfs: true
  interaction_min_occupancy: 0.20
  hypothesis_families:
    primary: [sdc4_motif_NxIP_PROB_1_steric_occlusion_fraction]
```

| Setting | Meaning |
|---|---|
| `families` | Per-family `enabled`, `bootstrap`, `bootstrap_draws` (≥100), `ci`, `hierarchy`, `hypothesis_tests` |
| `bootstrap: false` | Keep point estimates; intervals and uncomputed directional probabilities become NaN, draws = 0 |
| `hierarchy.enabled: false` | Retain replica intervals/description; omit system and contrast bootstrap intervals |
| `block_within_replicate: false` | Block length 1: **assumes** independent frames within each replica |
| `interaction_min_occupancy: 0.20` | Retain an interaction if occupancy ≥20% in **any** replica; keep zeros from other replicas. Raw occupancy/lifetime plots apply the same threshold across the selected replicas |
| `interaction_include_kinds` / `exclude_kinds` | Filter before Parquet loading; exclusions win |
| `hypothesis_families` | Predefine BH correction families; unlisted metrics are exploratory |
| `matched_window_ps` | `auto` or `[start, stop]`; preserve a separate full-window series |

The `salt_bridges`, `hydrogen_bonds` and `lipid_hydrogen_bonds` raw `occupancy_heatmap` and `lifetime_distribution` figures use `statistics.interaction_min_occupancy` (0 disables screening). At 0.2, an identity must reach **at least 20% in one selected replica**; unselected conditions cannot qualify it. Retained identities keep every saved lower/zero occupancy and completed/censored episode across the selected replicas. Only completed episodes enter lifetime violins, as before. Missing occupancy stays unavailable and cannot qualify an identity; lifetime plots require saved `occupancy.parquet` products when screening is enabled, without estimating occupancy from episode counts or reopening trajectories.

Each screened figure exports `interaction_occupancy_selection.csv` with maximum saved occupancy, retention and missing-data status, alongside the filtered plotting rows. Its receipt tracks occupancy inputs even for lifetime figures, so changed or missing eligibility data invalidates reuse. A valid empty selection produces an explanatory page. Raw products and statistical estimates are unchanged. Re-run **plotting only** to refresh these figures; no trajectory or statistics recalculation is required when the saved occupancy products are present. This renderer change does not alter aggregate H-bond participation/connectivity estimands.

Project-wide defaults and accepted option names are exported in the
[generated reference](USAGE.md#analysis-options-at-a-glance). Important semantics:
`ci` is strictly between zero and one; bootstrap and Monte Carlo permutation
draws must be at least 100. Automatic block length uses integrated
autocorrelation time times `block.tau_multiplier`; explicit lengths and ACF
lag caps are positive integers. Paired tests require matching replicate
labels. Permutations enumerate exactly below the configured assignment limit,
otherwise sample Monte Carlo assignments. BH correction uses declared
hypothesis families. Reproducible RNG draws require the same NumPy version,
seed and worker allocation. Family overrides retain the same contracts.

Optional `statistics.families.time_series.adaptive_hierarchy`:

```yaml
min_draws: 1000
max_draws: 8000
batch_size: 500
stable_checks: 2
relative_tolerance: 0.05
```

- It monitors **both** mean/median CI endpoints, with simultaneous rank bands. Require positive absolute or relative tolerance.
- Status and actual draws are saved; `not_converged` is not silently accepted.
- This measures Monte Carlo endpoint precision **conditional on the fixed replica bootstrap pools**; it does not create additional independent replicas.

**Statistical safeguards**

- Frames are correlated. Replicas—not frames, bins, ions or lipid molecules—are the condition-level units.
- Irregular/gapped/nonfinite traces keep finite descriptive means but lose unsupported ACF/temporal CIs; invalid replicas cannot be silently removed from comparisons.
- Profile positions align by labels; unsupported/missing positions remain unavailable, not zero.
- RDF pointwise means/SD remain descriptive, regardless of `bootstrap` settings.
- A 3+3 exact two-sided unpaired permutation test has minimum p = 0.10. CI exclusion is **not** FDR-adjusted significance.
- Statistics reuse unchanged family products after verifying their consumed inputs and output integrity. Changed products are archived. The active manifest is `running` until complete.

## Selective metric inference

Use exact **saved** metric identities. Omitting `statistics.metric_selection`
preserves legacy inference; a family set to `[]` skips its statistics without
disabling raw analyses.

```yaml
statistics:
  metric_selection:
    time_series:
      - {group: PROA, metric: rmsd_A, ci: true, hypothesis_tests: false}
      - {metric: membrane_thickness_A, inference: false}
    interactions:
      - {kind: salt_bridges, metric: occupancy}
    profiles:
      - {profile: rmsf}
    solvation_rdfs:
      - {solvent: water, target_class: protein, site_class: acidic}
    diffusion:
      - {metric: DOPC}
    coupling:
      - {mechanism: membrane_coupling}
plots:
  include: ["time_series:rmsd_A:bootstrap_table"]
```

| Family | Identity | Selectable inference |
|---|---|---|
| `time_series` | `group`, `metric` | CI, hypothesis tests |
| `interactions` | `kind`, optional `interaction`, optional `metric` | CI, hypothesis tests |
| `profiles` | `profile` | CI, hypothesis tests |
| `solvation_rdfs` | `solvent`, `target_class`, `site_class` | Shell contrast |
| `diffusion` | `metric` | Replicate contrast |
| `coupling` | `mechanism` | Replicate contrast |
| `lipid_contacts` | `level`, `leaflet`, `species_a`, `species_b`, `metric` | CI |

- Default `inference: true`; `false` keeps descriptive statistics with null CIs/p/q values. The first three families allow separate `ci`/`hypothesis_tests` switches; unsupported combinations fail.
- Requested identities must exist in saved data; example IDs are illustrative. Omitted interaction identity selects every identity of that kind; omitted metric selects all five interaction statistics. Occupancy screening still applies.
- `mdscope plan` previews candidates, identity fields, estimator eligibility, conditional files and figure patterns without XTCs. `mdscope.planning.inspect_saved_statistics(root)` reads actual saved schemas/IDs with a bounded identity limit.
- Analyses, metric inference and figures are independent controls. Replica-level uncertainty and pairing remain unchanged.
- Selective Monte Carlo streams are identity-stable; changing the hypothesis family can change BH q-values. Reruns archive previous statistics.

## Residue-response discovery

Cross-metric residue-response discovery is a separate exploratory saved-data
stage. Configure it independently of profile inference and figure selection:

```yaml
statistics:
  residue_response:
    enabled: true
    profiles: [sasa_mean__isolated, residue_occlusion__any]
    chains: [PROA, PROB]
    min_length: 4
    minimum_cosine: 0.8
```

- Omitted settings preserve the earlier behavior: enabled, all supported saved
  residue profiles/chains, minimum length 3 and cosine similarity 0.7.
- `profiles` and `chains` are exact identity lists. `null` includes all supported
  available identities; `[]` includes none. Unsupported profile families fail
  rather than acquiring a fabricated residue interpretation.
- `min_length` is an integer at least 2; `minimum_cosine` is finite in [0, 1].
  Changing these settings does not alter the underlying profile contrasts, CIs
  or physical units. Two complete metrics are still required to form a region.
- Disabling discovery or selecting no identities archives previous response
  matrices/regions and records why no current product was produced. The separate
  older single-profile `residue_regions.parquet` screen retains its own behavior.
- `residue_response_manifest.json` records effective settings, replica identities,
  source table names/row counts and completion status. Running/stale/disabled
  response products are not advertised as current heatmaps. Legacy outputs
  without this new manifest remain explicitly unverified.
- Planning and `mdscope inspect` expose effective settings and prerequisites;
  edit the same statistics fields directly in YAML.
  Your configured SDC4 motifs and predefined regions remain independent.

Regenerate from saved statistics using the saved manifest's settings, or an
explicit validated YAML override (no topology/trajectory is opened):

```bash
mdscope scan-residue-regions RESULTS/project_summary/statistics
mdscope scan-residue-regions RESULTS/project_summary/statistics --config analysis.yaml
```

These regions remain exploratory groupings of the same estimated effects.
Pointwise CI exclusions do not validate discovered region boundaries or provide
selection-adjusted region intervals.

## Raw within-replica residue correlations

```yaml
statistics:
  residue_correlations:
    enabled: true
    min_frames: 30
    pairs: null  # curated hydration/packing/helix/SASA association pairs
```

This optional saved-data stage reads exact matching `time_ps` and
`topology_residue_index` records from SDC4 residue occlusion, whole-protomer
contact, DSSP and configured isolated/environment SASA runs. No trajectory pass
or bootstrap is performed. Output:
`project_summary/statistics/residue_correlations/replicate_correlations.parquet`.

- Both raw Pearson `r` and rank-based Spearman `rho` are saved per residue,
  metric pair and **replica**, with paired-frame counts and time bounds.
- Missing series, insufficient paired frames and constant measurements are
  reported explicitly; neither frame interpolation nor zero imputation occurs.
- `pairs` can be a list of two-element supported metric names, or `[]` for
  an explicitly empty selection. `null` selects curated defaults.
- Correlations are descriptive and potentially autocorrelation-driven; they
  are **not** independent-replica tests, condition effects or causal evidence.
  Interpret individual replicate time traces before drawing conclusions.

## Deterministic scientific evidence

Statistics write unfiltered scientific-family tables, a ranked review view and
exploratory patterns from saved estimates. Rendering does not qualify findings.

```yaml
statistics:
  synthesis:
    enabled: true
    alpha: 0.05
    min_replicas: 2
    min_region_length: 3
    min_families: 2
    persistence_occupancy: 0.2
    persistence_lifetime_ps: null
    include_categories: [adjusted_finding, pointwise_excludes_reference]
    max_ranked: null
    family_rules: {}  # metric glob -> scientific family, e.g. sasa_*: accessibility
    sort_by: [category_priority, n_replicates_min, evidence_id]
```

Priority and replica counts sort descending; names and final identity ties sort
ascending. Filters affect only the review view. Original complete tables remain
available. Region discovery and multimetric scores never create formal region CIs.
Lipid pair inference selectors belong to `metric_selection.lipid_contacts`;
`time_series` selectors with `group: lipid_contacts/...` are rejected.
See [evidence contracts and inventory](#deterministic-saved-data-evidence) for
categories, source compatibility, missingness and recovery.

### Saved values in the #321 review

The bilayer-normal forest shows the saved time-series mean contrast for each
angle metric in degrees. The reported within-frame angle SD is a separate
metric from the mean angle. DSSP profiles join by exact saved residue label.
The topology axis determines chain and sequence position independently of
profile row order. The condition diversity product supplies complete replica
coverage. Saved pointwise intervals and matched evidence patterns remain
distinct from topology overlays. Lipid-contact panels show symmetric species
enrichment with a random-mixing reference of 1 and a zero-centered contrast.
The two absolute panels share limits, and the same limits apply across tiles.

Review CSVs identify the saved table and row and retain the canonical estimate
and bounds. Display fields record the requested direction separately. Reversing
a contrast negates the point and swaps and negates the interval endpoints.
A diamond identifies saved adjusted evidence. If the saved evidence product is
absent, pointwise intervals remain available and adjusted markers are omitted.
No inference or trajectory recalculation is needed for review rendering. Real
Aim 1 acceptance remains in #325.

The catalog review uses saved physical bin centers for density and reports
number and mass density separately. Density condition means with incomplete
replica coverage remain visible and marked. Its contrast bands carry the saved
pointwise definition. DSSP descriptive diversity and region displays preserve
the condition population, sequence order and saved region endpoints. Lipid
neighbors per molecule are directed from the row's reference to the column's
neighbor. Only validated symmetric enrichment and unique molecular counts
can use triangular display.

Catalog extensions preserve descriptive H-bond occupancy and multiplicity without
adding confidence intervals. Saved atomic interaction intervals use their original
interaction kind, identity and metric. RDF bands denote replica SD and exclude
incomplete replica support from the band. Spatial density and enrichment remain
separate replica maps in the saved coordinate basis. Diffusion intervals retain
the saved common-lag fit identity, and coupling intervals retain exact x/y pairs.
Shared-state populations retain the common fitted centroid table and sampling
diagnostics. The residue-response atlas exports raw effects and plots the saved
standardized effect without clipping. Pointwise support stays distinct from
adjusted evidence and exploratory region selection.

Replica maps share color limits only when the saved axis edges, rotation,
reference direction and density units agree. Missing expected replica products
are recorded as null dependencies, exported in coverage, and disclosed on the
page. Rendering a selected pair excludes other configured systems.
Potassium output includes a saved chemical-site bridge fingerprint and exports
same-ion frame counts, topology/site metadata and peak candidates. Supported
residue findings use saved pointwise and adjusted evidence with exploratory
region outlines; none imply region-level inference.


The replacement saved-data figure reader verifies derived DSSP/H-bond output receipts **and every declared upstream saved Parquet input** before admitting non-synthetic derived figures. Missing and modified upstream sources invalidate publication; no trajectory is read or reanalyzed. The receipt tracks those input identities and hashes for publication invalidation.


Optional `rmsd.temporal` and `radius_of_gyration.temporal` catalog compositions draw saved per-replica traces from `summary/timeseries.parquet` and `summary/group_timeseries.parquet`. They preserve irregular physical frame times, configured exact metric and group identities and missing frames, label the curves as descriptive rather than treating frames as independent replicas, and publish the underlying values. Missing expected replica products are explicitly recorded; the renderer never reads trajectories or performs inference.


The same saved-data temporal review also supports `membrane.temporal`, `bilayer_normal.temporal`, `dssp.temporal`, and `lipid_contacts.temporal`, reading only producer-owned numeric columns from existing summary or named extension time-series files. These optional views replace the old per-metric time-series pages without inventing time-based confidence intervals.


`membrane.single_origin_diffusion` retains the independently saved single-origin diffusion coefficients as **descriptive replica estimates** (no invented condition CI). It is distinct from the common-lag/multi-origin slope contrasts in `membrane.diffusion`; the two estimates must not be pooled or labeled as equivalent.


`quality_control.autocorrelation` renders precomputed saved ACFs from `statistics/time_series/autocorrelation.parquet`; lag grids, independent replica traces, metric/group labels and any negative ACF values are retained exactly. This is a *descriptive sampling diagnostic*, not an estimate of statistical significance or a recalculated correlation.


Each temporal composition includes saved independent-replica time traces alongside a within-replica violin summary of the same correlated frame values. The violins are descriptive and are **never** treated as independent observations or substituted for replica-aware inference; the full source time series remains in CSV exports.


Registered sequence-profile compositions combine saved condition means, signed contrasts and within-replica violin distributions of profile values across positions, retaining the original native units and every underlying source row. Positions are correlated; these descriptive distributions are not new independent-replica confidence intervals.


When canonical density replica profiles are available, `density_1d.profiles` also includes descriptive per-replica physical-bin distributions and a full raw replica CSV export. It does not bootstrap over spatial bins or conflate bins with independent replicas; missing replica products remain explicit.


`residue_membrane_distance.temporal_matrix` renders the original saved `distance_matrix_A.npy` by run and replica, with exact `time_ps.npy` and topology-indexed `residues.parquet` axes, shared condition-compatible distance scales and bounded frame/residue page slices. It exports all axis/source identities and SHA receipts without duplicating multi-million-row matrices in CSV; the authoritative numerical data remain the original NPY files. It never reads trajectories or infers uncertainty.


Optional `salt_bridges`, `hydrogen_bonds` and `lipid_hydrogen_bonds` `occupancy_heatmap` and `lifetime_distribution` compositions read saved replica `interactions/<kind>/occupancy.parquet` and `lifetimes.parquet` directly. Sparse missing interactions are marked unavailable—not imputed zero. Only episodes marked `completed` enter violin summaries; left/right censored episodes are preserved and counted in exported exact event tables. No event segmentation or inference is recomputed.


`motif_environment.ramachandran` retains saved paired φ/ψ trajectories from decomposed `extensions/motif_environment/timeseries.parquet` with exact named group, replica, condition and frame identity, rather than projecting them onto independent scalar distributions. The points are descriptive, not independent frame-based inference, and original angles/times are exported exactly.


`dssp.replica_distributions` consolidates saved H/E/C per-replica occupancy distributions across residues, admitting only saved positions with complete frame support when a current derived DSSP coverage product is available. Missing coverage is never reinterpreted as measured zero, and positions are not treated as independent inference samples.


`molecular_contacts.region_summary` preserves the five prior SDC4 regional-contact descriptive estimands as one saved-data composition: raw contact fraction, legacy unmatched local enrichment, matched local contact fraction, matched local enrichment, and moiety-resolved contact fraction. Displays group-wise independent replica frame means without new significance calculations; numerical exports include full source rows and finite-frame counts, including measured zeros.


`motif_environment.height_occlusion_joint` pairs already-saved helix-geometry ectodomain heights and motif steric-occlusion fractions only at identical replica/time keys, with chain identity parsed from saved metric names rather than fixed chain numbering. It preserves raw joint points and rejects duplicate or nonmonotonic frame identity without recomputing correlations.


`solvation.count_traces` replaces the previous `solvation:water_and_ions` trace with saved exact replica/time/solvent/site-count rows. It is distinct from shell RDF, hydration coordination and contact survival estimands; missing values are gaps and measured zeros are retained.


Legacy overview scalar contrasts with independently saved time-series estimates use `lipid_contacts.scalar_effects` and `molecular_distributions.scalar_effects`; their raw condition-replica time distributions remain in the corresponding temporal compositions. The old molecular-contact and residue-environment overview *candidates* lack a registered separate scalar estimand and are explicitly retired; native saved regional-contact and per-residue scientific products remain covered, not reinterpreted as scalar CIs.


## Replacement publication (#323; in progress)

The saved-data catalog now produces fixed-canvas **PNG, SVG, and source-vector PDF** for each selected figure page. `reports/scientific.pdf` and `reports/quality_control.pdf` are constructed by concatenating the already completed vector pages, never by scraping image previews or recomputing measurements. `catalog.json` records ordered exact figure IDs, individual source PDF SHA-256 digests and merged report digests. Reports are staged inside the single catalog transaction so a failed PDF writer leaves the last published generation unchanged. Quality-control books include `quality_control.*`, `shared_states.sampling` and `bilayer_normal.diagnostics`; all other selected compositions belong to the scientific book. Report construction and source-PDF validation do not reread trajectories, infer statistics, or modify saved products. Consolidated analysis-family statistical tables are now supported by the staged catalog; selective publication reuse and remaining non-core family coverage require #323 acceptance. CLI/YAML publication uses the same accepted contract (#324).


The #323 staged publisher additionally accepts an explicit `table_analyses` selection independent of scientific figure IDs. It invokes the existing `statistical_tables.py` collector, exact-key condition joins, native lipid-tail/leaflet matrix and readable paginated PDF renderer rather than implementing another statistical table system. Full-precision Parquet-derived rows are retained in each selected `tables/<analysis>/statistics.csv`, a per-analysis vector `statistics.pdf` includes all available rows and column continuations, and `manifest.json` records source IDs, all input SHA-256 hashes, PDF/CSV SHA-256, units, status, and page/row counts. Empty selections produce no table folders; unsupported selected owners appear as explicit `unavailable_no_selected_saved_rows` in `catalog.json`. The outer catalog transaction validates all table sources with the same generation as selected figures and commits only complete outputs. CLI/YAML publication uses the same accepted selection contract (#324).


The final scientific PDF book concatenates not only selected vector figure pages but also the completed analysis-owned full-row table PDFs. Its receipt distinguishes each `figure_id` from each `table_analysis`, lists all legacy statistical source IDs, records each source PDF digest and physical page count, and checks that the assembled book has the summed page count. This composition never interprets table images or reformats rounded values.


**Selective reuse:** the staged catalog now compares its last published selection fingerprint (all configuration, condition order, synthetic/real status and compiled renderer/dependency versions) with the new request. Each unchanged figure composition is reused only through the existing saved-family dependency/output SHA-256 validator; changed raw products invalidate just their dependent compositions. Previously complete analysis tables are reused when their source SHA-256 receipts, complete candidate-file inventory and published PDF/CSV hashes match; new statistics products trigger regeneration. A wholly unchanged catalog returns its previous directory **without republishing or archiving**. Prior PDFs corrupted on disk or unavailable rows cannot be reused. Reused source digests participate in the same final cross-composition generation validation as newly generated figures. A changed configuration conservatively invalidates every selected composition; stronger per-page styling-only invalidation is intentionally deferred to avoid ambiguous scientific/configuration dependencies.


The catalog table adapter now covers all **seven registered statistics families** with nonempty saved bootstrap/condition/comparison products. The four additional families (diffusion, coupling, solvation RDF shell statistics and lipid-pair contacts) use their canonical `CONTRAST_SOURCES` identity keys and producer filenames, retaining condition-pair support, native units, unmatched values, replica rows, and direction-specific CIs. Unverified lipid metrics remain `unspecified` rather than receiving guessed physical units. No RDF radial bins are incorrectly treated as scalar bootstrap replicates; the original per-r/bin numerical curves remain in their scientific figure exports.


In the staged replacement only, short table sections use proportional physical PDF page height instead of occupying nearly empty A3 sheets. The original legacy A3 fixed-page contract remains unchanged. Row and column pagination, font size, repeated headers and the companion full-precision CSV retain their existing semantics; an independent PDF rendering/geometry regression checks the new compact pages.


An optional `table_analyses=["evidence"]` writes the **complete, unfiltered** saved deterministic evidence and contrast-coverage ledger as one analysis-like publication. The full `evidence/findings.parquet` and `coverage/contrast_coverage.parquet` rows, including the original missingness/status/p/q/evidence categories, are exported unchanged in CSV; the paginated PDF uses the same existing report table layout and shows the relevant observable, support, interval, and adjusted-evidence columns. This is neither a recomputation nor a ranking/truncation of findings. Its source SHA-256s are checked in the same catalog generation transaction as figures and other tables; absence of both products is explicitly unavailable.


Synthetic-fixture statistical and evidence table PDF pages now carry a visible **SYNTHETIC FIXTURE · NOT MD RESULTS** label, and their manifests record `synthetic=true`; production exports explicitly record `synthetic=false`. This prevents example numerical tables from being misread as new MD findings even when pages are separated from the report book.

Time-series ACF publication stages columnar blocks of at most 65,536 rows per metric slice, flushing a combined block before it reaches twice that size. Temporary Parquet chunks are joined through the existing atomic record-batch publisher for replica and project products. The project no longer retains one Python dictionary per ACF lag across every replica. Row order, physical lag axes, identities, missingness, ACF values and bootstrap RNG calls are unchanged. Failed joins preserve the prior destination and remove temporary staging; the outer finalization transaction still owns project publication. No trajectory recalculation is required. The changed estimator-code receipt invalidates saved statistics reuse, so re-finalize from saved numerical measurements when accepting this implementation.

Evidence-pattern identities encode absent condition/descriptive contrast labels as JSON null, independent of pandas representing them as None, NaN or pd.NA. This preserves deterministic pattern IDs without allowing non-finite JSON identities or changing estimates. Affected evidence can be regenerated from saved statistics; no trajectory or measurement recalculation is required.
