# Statistics and evidence

### Plot and statistics controls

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
| `interaction_min_occupancy: 0.20` | Retain an interaction if occupancy ≥20% in **any** replica; keep zeros from other replicas |
| `interaction_include_kinds` / `exclude_kinds` | Filter before Parquet loading; exclusions win |
| `hypothesis_families` | Predefine BH correction families; unlisted metrics are exploratory |
| `matched_window_ps` | `auto` or `[start, stop]`; preserve a separate full-window series |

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

### Selective metric inference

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

### Residue-response discovery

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
- Planning exposes effective settings and prerequisites; Studio's Advanced
  statistics YAML edits the same fields and preserves import/export semantics.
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

### Raw within-replica residue correlations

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

### Deterministic scientific evidence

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
