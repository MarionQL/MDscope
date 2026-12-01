# Usage

## Synthetic quickstart

> **Synthetic fixture, not MD evidence.** These trajectories are generated
> coordinates of a 45-atom toy model with a built-in offset. They exercise the
> pipeline; they say nothing about any protein, membrane or biological system.

Runs install → two conditions × three replicas → `findings.md` in seconds,
without trajectories or the real-data release.

```bash
git clone https://github.com/MarionQL/MDscope.git && cd MDscope
python -m pip install -e '.[test]'
python tests/validation_fixture.py quickstart ../mdscope-quickstart
mdscope validate ../mdscope-quickstart/quickstart.yaml
mdscope run ../mdscope-quickstart/quickstart.yaml
python -c "import pandas as pd; print(pd.read_parquet('../mdscope-quickstart/results/project_summary/statistics/evidence/ranked_findings.parquet').drop(columns='source_table').to_string())"
```

- **A checkout is required.** The generator reuses the analytic test geometry
  (`tests/mechanisms/test_sdc4_geometry_references.py`) and is deliberately not packaged,
  so the wheel ships no test fixtures. `[test]` provides `pytest` for that import.
- Run from the checkout root. Output goes beside the checkout, in a new or
  empty directory; the YAML uses paths relative to it.
- `tests/test_synthetic_quickstart.py` executes this block (after its clone and
  install lines) in the automatic Python checks.

### Design

Both conditions share `synthetic.pdb`. Each replica has 20 frames in which
chain B is translated along x, away from chain A, by the condition offset plus
seeded jitter in [0, 0.2) Å:

| System | Offset | Expected |
|---|---|---|
| `synthetic_reference` | 0 Å | CA-chain separation ≈ 3.1 Å |
| `synthetic_displaced` | 1 Å | separation ≈ 4.1 Å |

Only alignment, RMSD, RMSF and radius of gyration run. Project name
`synthetic_quickstart_fixture` and the system names mark every output as synthetic.

### Expected outputs

| Path under `../mdscope-quickstart/` | Content |
|---|---|
| `results/project_summary/statistics/findings.md` | Coverage per family and the comparisons whose interval excludes zero |
| `results/project_summary/statistics/evidence/ranked_findings.parquet` | Those comparisons, one row per estimator |
| `results/project_summary/statistics/coverage/contrast_coverage.parquet` | Every registered comparison, including `includes_zero` and unavailable rows |
| `results/project_summary/statistics/time_series/system_comparisons.parquet` | Full time-series contrasts with permutation p/q values |
| `results/synthetic_displaced/rep1/summary/timeseries.parquet` | Per-frame `time_ps`, `rmsd_A`, `radius_of_gyration_A` for one replica |

### Interpret the Parquet tables

`evidence/ranked_findings.parquet` columns: `family`, `observable` (JSON identity, here
`metric`), `system_1`/`system_2`, `estimator` (`mean`/`median`), `pointwise_result`,
`estimate` (system 2 minus system 1, source units), `ci_low`/`ci_high`,
`ci_level`, `p_value`, `q_value`, `source_table`.

| Row | Expected | Why |
|---|---|---|
| `radius_of_gyration_A`, both estimators | `excludes_reference`, ≈ +0.058 Å | Analytic: `sqrt(var_z + (4.1/2)²) − sqrt(var_z + (3.1/2)²)`, with `var_z` the variance of the 24 CA z coordinates |
| `rmsd_A` (coverage only) | `includes_zero` | RMSD is relative to each replica's first frame, which already carries the offset |
| RMSF profiles (coverage only) | `includes_zero` | Per-atom fluctuations come from the same jitter in both conditions |
| `p_value` 0.1, `q_value` 0.2 | Floor, not weak data | Three versus three replicas allow only 20 permutation assignments; FDR then adjusts |

An interval excluding zero is a pointwise statement about these replicas. For
real projects follow the [interpretation checks](../README.md#interpret-cautiously),
the [result paths](#find-and-interpret-results) and, for numerical
verification against independent references, the
[portable validation project](VALIDATION.md#portable-numerical-project).

## Configuration

Use [`synd4_full_mechanisms.yaml`](../synd4_full_mechanisms.yaml) for the complete, maintained SDC4 configuration. The examples below show **patterns**, not validated selections for another topology.

### Config paths, output location and relocation

- Relative `project.output`, topology, trajectory and `msd_trajectory` paths resolve from the **YAML directory**, not the shell directory. Absolute paths stay unchanged.
- `mdscope validate` and `mdscope plan` show the resolved output; JSON plans expose `resolved_output_directory` without reading trajectories.
- **Existing runs:** keep the original resolved inputs and raw `project.output` string. Path-string edits can change the saved configuration hash; incompatible resume fails.
- Invoke the original YAML by absolute path when working elsewhere. A symlink retains the original resolved parent where supported.
- An absolute output path survives YAML relocation only if relative inputs still resolve correctly; edits to those strings may still invalidate the hash.
- Move a YAML with its relative directory tree only for a **new project in fresh output**. Changing `project.output` is not a saved-product migration; no automated migration is provided.

### Frames, time and coordinate cache

```yaml
trajectory: {start: null, stop: null, stride: 1, chunk_frames: 1000}
time: {dt_ps: null, origin_ps: 0.0}
cache: {aligned_coordinates: true, dtype: float32}
```

| Key | Meaning |
|---|---|
| `trajectory.start` / `stop` / `stride` | Frame-index window, Python-slice semantics (`stop` exclusive, `null` = trajectory end); `stop` must exceed `start`, `stride` ≥ 1. Choose the production window explicitly: equilibration is never trimmed automatically |
| `trajectory.chunk_frames` | Frames per committed chunk (≥ 1). Sets the restart granularity and peak memory, not the science; solvation `shell_stability` is the one diagnostic that treats chunks as time windows |
| `time.dt_ps`, `time.origin_ps` | When `dt_ps` is set, time = `origin_ps + i · dt_ps` for the *i*-th **analyzed** frame (after `stride`); otherwise the trajectory's own times are used and a trajectory without usable times fails |
| `cache.aligned_coordinates`, `cache.dtype` | Save fitted feature coordinates (`float32` by default) for RMSF and reuse. Enabling it requires the primary streaming pass |

### Analysis options at a glance

Generate the accepted option schema, defaults and maintained-YAML output plans:

`python scripts/check_config_contracts.py --output /tmp/mdscope-config-reference`

CI publishes the same `mdscope-config-reference` artifact. Plans include registered outputs, units where specified and conditional statistics/figures, not verified chemistry or convergence.

| Control | Key |
|---|---|
| Protein groups | `selections.groups` |
| Named density/distance/SASA runs | `analyses.<name>.runs` |
| Figures | `plots.enabled`, `plots.families` |
| Inference | [Statistics](STATISTICS.md#plot-and-statistics-controls) |
| Bonded glycan definitions | `selections.glycans`; see [glycans](#shared-glycan-definitions) |

### YAML contract for generalization

- New user-selectable science uses shared YAML/CLI/Studio validation: declare defaults, units, ranges and semantic constraints; distinguish omitted from empty selections and reject unsupported keys.
- Resolve presets once; expose effective selections, prerequisites and provenance. Definitions must not enable unrelated work. Preserve scientific estimands and reference models.
- Use implemented analysis-specific controls, not universal keys. The retired `analyses.sdc4_mechanisms` key fails validation.
- Verify generic and SDC4 references, maintained YAML round trips and Studio export; document migrations. Schema validation cannot certify chemistry or numerical parity.

#### Groups vs named runs

```yaml
selections:
  groups:
    chain_a: {selection: "segid PROA", alignment_selection: "segid PROA and name CA"}
analyses:
  rmsd: {enabled: true, groups: [chain_a]}
  rmsf: {enabled: true}
  density_1d:
    enabled: true
    axis: z
    bin_width_A: 1.0
    selections: {water: "resname TIP3 and name OH2"}
    runs:
      membrane_relative:
        membrane_center_selection: "resname POPC DPPC POPE POPI POPS PSM DOPC and name P"
        half_width_A: 100.0
```

- RMSD/Rg `groups` chooses a subset of shared groups; omitted means all. Global metrics stay in `summary/timeseries.parquet`.
- Density, residue–membrane distance and SASA support named `runs`. Do **not** add `runs` to RMSD/Rg.
- Membrane-relative density uses the midpoint of circular leaflet centers. Use **one comparable anchor per lipid**, a half-width divisible by the bin width and no `center_selection`. The half-width must fit within half the current normal box length. A different reference needs a new run ID.

### Lipid-tail naming for -S_CH

`analyses.membrane_order` owns the acyl-tail naming; SDC4 `local_order` uses the
same `tails`/`lipid_overrides` with its own lipid selection.

| Assumption | Kind |
|---|---|
| Tail atom names, residue names, `exclude_resnames` (`CHOL`, `CHL1`), headgroup anchor names (`P`, `O3`, `NF`) | Naming only: configure per topology |
| Explicit, bonded C–H hydrogens; tail carbons form one bonded chain numbered from the carbonyl | Scientific constraint: checked, failures are errors |
| One topology residue per lipid; fixed initial leaflets; global axis as bilayer normal | Scientific model: reported, not converted |

- **Corrected default naming (issue #272):** `sn1: ^C3(\d+)$` maps the
  CHARMM36 glycerophospholipid **sn-1** chain (C31…), and `sn2: ^C2(\d+)$`
  maps **sn-2** (C21…). The matching `tail_preset: charmm36` is optional,
  never inferred from residue names; the two maintained full SDC4 YAMLs select
  it explicitly. These mappings were checked against bonded CHARMM36 POPC
  fixtures and the SDC4 release TPRs.
- **Historical results generated before #272:** saved `lipid_order__sn1*`
  and SDC4 local-order `sn1` products measured the **C2x/sn-2** chain;
  saved `sn2` products measured **C3x/sn-1**. Their numeric order parameters
  are not corrected by renaming files. Older statistics, figures and findings
  inherit those mislabeled identities. Archive them as legacy and **rerun
  replicate analysis and statistical finalization/plotting in a new output
  directory**. Do not resume or mix files from the prior output directory:
  changing the resolved default/preset changes the configuration hash.
- The opt-in `charmm36` preset also maps CHARMM36 sphingolipids (PSM, CER*)
  using `sphingosine: ^C(\d+)S$` and `n_acyl: ^C(\d+)F$` as
  separate tail identities. Sphingoid and N-acyl carbons are never pooled
  into glycerophospholipid `sn1`/`sn2` profiles. Pooled scalar observables
  may change because they include those additional sphingolipid tails.
- Precedence: `lipid_overrides.<RESNAME>.<tail>` naming > `tails.<tail>` >
  preset tail > default. With a preset, an explicit `tails` entry replaces that
  tail; without one it merges into the default tail (existing behavior).
  `carbon_pattern` needs an integer capture group (the carbon position);
  `carbon_names` (optional matching `positions`) wins over a merged pattern.
- `mdscope validate` prints, per species and tail, mapped lipids, positions,
  C–H bonds and exclusions (no matching carbons, fewer than
  `min_carbons_per_tail`, no C–H). It fails when bonds contradict the mapping
  (bonded carbons of different tails, non-consecutive positions, split chains,
  non-carbon elements, overlapping tails), when no explicit hydrogens exist
  (united-atom), or when `leaflet_anchor_selection` misses an order lipid.
  Without topology bonds, mappings are reported as unverified.
- Multi-residue lipids (for example AMBER Lipid21 head/tail residues) are
  analyzed per residue; validate warns when one bonded molecule holds several
  order residues.

User-defined example (not a preset): Maciejewski–Rog POPC with sequential atom
numbers, names from the NMRlipids `mappingPOPCMaciejewskiRog1.yaml`; verify
them against your topology.

```yaml
analyses:
  membrane_order:
    enabled: true
    lipid_selection: "resname POPC"
    leaflet_anchor_selection: "resname POPC and name P8"
    tails:
      sn1:
        carbon_names: [C36, C38, C39, C40, C41, C42, C43, C44, C45, C46, C47, C48, C49, C50, C51, C52]
        positions: [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16]
      sn2:
        carbon_names: [C15, C17, C18, C19, C20, C21, C22, C23, C24, C25, C26, C27, C28, C29, C30, C31, C32, C33]
        positions: [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18]
```

### Shared motifs and saved-feature states

A shared definition discovers topology membership; it never enables an analysis
or assigns biological function. Consumers must explicitly support shared motif references; inline definitions
retain their own scope and numerical semantics.

```yaml
selections:
  motifs:
    acidic_patch:
      sequence: DE                       # or pattern: "D.E" (Python regex)
      selection: protein                 # residue domain; CA atoms identify sequence
      chains: null                       # all chains; [] selects none
      overlap: false
      missing: error                     # error or allow
analyses:
  solvation:
    enabled: true
    water_selection: "resname SOL and name OW"
    targets:
      motif:
        patch: {motif: acidic_patch, atom_selection: "not name H*"}
  shared_states:
    enabled: true
    preset: null                         # sdc4 is the backward-compatible default
    features: [patch_water]
    feature_sources:
      patch_water:
        source: solvation
        group: solvation/water/motif/patch
        metric: mean_n_solvent
        units: molecules
    alignment: exact
    scaling: standardize                  # median/std, the supported scaling rule
    n_states: 2
```

- Merge the fragment with project/systems settings; disable unrelated analyses. Match water names and sequences to the topology.
- Preview with `mdscope validate` or Studio preflight. `mdscope plan` exposes motif definitions, state inputs and source prerequisites.
- Hydration/bridge/lipid identities remain templates until saved readers verify them. Preflight reports ordered residue indices/numbers/names, segments and chain labels.

#### Motif identity and consumers

- Membership uses topology residue indices within contiguous selected fragments/segments. Unknown/modified residues cannot match wildcards.
- `sequence`: uppercase standard amino acids. `pattern`: consuming Python regex. Chain labels use chainID, then segid.
- Omitted chains means all; `chains: []` with `missing: allow` previews unavailable. `selections.motifs` must be a mapping; `{}` defines none.
- Solvation requires every requested motif target to match. Absence is not zero hydration. `overlap: true` permits discovery previews, but solvation rejects shared target atoms.
- Solvation counts each instance/frame, then averages instances per solvent/target-class/site-label in `species_timeseries.parquet`. Use separate chain-scoped labels for chain-specific state features.
- `local_environment.motifs` accepts regexes within `protein_selection` (nonoverlapping, zero matches allowed) or `{motif: name}` references preserving the shared definition's scope/policies.
- Local-environment defaults: `nxip: N.IP`, `gxxxg: G...G`, `hs_candidate: SG`; `{}` measures none. Without chainID/segid labels, set `{}`. Group names remain `motif_<label>_<segid>_<first resid>`.
- References preserve aggregation, RDF normalization, water identity and heavy-atom selection. Solvation saves membership in `metadata.json` and target tables.

| State source | Saved scalar identity (`group`, `metric`) |
|---|---|
| `summary` | `null` or named group; numerical column such as `rmsd_A` |
| `solvation` | `solvation/<solvent>/<target_class>/<site_class>`; `mean_n_solvent` or `hydrated_fraction` |
| `hydration` | `hydration/<compartment>/<level>/<label>`; `unique_water_count` or `unique_water_per_site` |
| `solvation_bridges` | Existing bridge-pair group identity from the saved scalar catalog; supported numerical bridge column |
| `lipid_contacts` | `lipid_contacts/<leaflet>/<species_a>/<species_b>`; `neighbors_per_molecule` or `enrichment` |

#### State fitting and outputs

- Generic mode (`preset: null`) requires nonempty features exactly matching `feature_sources` aliases; it does not enable SDC4. Each source declares product, exact group/metric and units. Units are declarations, not conversions or chemical validation.
- Readers match saved time-series statistics. Features within a replica require the **same finite, unique time grid**; no interpolation, nearest-time or row-position joins. Replica lengths/windows may differ.
- Missing values retain observation positions; fit complete vectors only. `min_complete_fraction: 0.90` rejects excessive loss. Irregular/gapped data disable temporal block intervals; transitions never bridge dropped rows.
- One median/std scaler and seeded k-means model train on equal frame counts per replica (at most `training_frames_per_replicate: 2000`). Correlated features can overweight one property despite standardization.
- Constant/all-missing features, missing products, mismatched times and insufficient distinct vectors fail. Disabled analysis fits nothing.
- SDC4 preset: omitted/null `features` uses six legacy columns; `features: []` fails.
- `project_summary/shared_states/model.json` records sources, units, preset, scaling, complete windows and training counts. Successful reruns archive old results under `project_summary/archive/shared_states*`; preparation failures preserve them.
- SDC4 conditioning products require the SDC4 preset. Clusters do not establish metastability, causation or convergence.

### Shared glycan definitions

A definition discovers covalently attached glycan chains from **topology bonds**;
like a motif, it enables nothing. `analyses.hydration` is the generic consumer.

```yaml
selections:
  glycans:
    o_glycans:
      glycan_selection: "resname BGALNA BGAL ANE5AC"   # every residue of each chain
      attachment_selection: "protein and resname THR SER and name OG1 OG"
      min_glycan_residues: 1      # default 1
      expected_chains: null       # default: no count check
analyses:
  hydration:
    enabled: true
    water_oxygen_selection: "resname TIP3 and name OH2"
    cutoff_A: 3.5
    glycans: [o_glycans]          # omitted or [] selects none
```

- Each bonded component of `glycan_selection` must bond to exactly **one**
  `attachment_selection` atom (the allowed linkage chemistry); a bond to any other
  atom outside the glycan selection, an unattached or undersized fragment, two
  attachment atoms/residues and an `expected_chains` mismatch all fail.
- Chains are labeled `<chain>_<residue letter><resid>` (`A_T12`, `PROA_S39`), using
  chainID then segid. Sugars are numbered from the attachment sugar outward along
  bonds; **branched chains fail** because they have no unique position.
- Hydration sites are each sugar's oxygen atoms (`O*` names). Each definition is a
  hydration compartment with `chain`, `sugar_type` (`<chain>:<resname>`) and
  `total` unions in `aggregate_counts.parquet`; per-sugar identities are in
  `target_metadata.parquet`, linkages in `glycan_attachments.parquet`.
- Names are letters, digits, `_`, `.` or `-`, excluding `protein` and `membrane`.
  Definitions sharing atoms, or overlapping protein/membrane targets, fail.
- Residue names and bonds come from the force field (TPR/PSF); bare PDBs cannot
  define chains. Check `mdscope validate`, which lists each chain's linkage and
  sugars, before running. The SDC4 YAMLs configure the shared `sdc4_hs` definition
  with `min_glycan_residues: 3` and `expected_chains: 6`.

### SASA environments

```yaml
analyses:
  sasa:
    enabled: true
    runs:
      isolated: {target_selection: "protein", occluder_selection: "protein", n_points: 200}
      membrane:
        target_selection: "protein"
        occluder_selection: "protein or resname POPC POPE DOPC DPPC PSM CHL1"
        reference_run: isolated
        periodic: true
        n_points: 200
```

| Contract | Rule |
|---|---|
| Target SASA | FreeSASA target atom areas with selected occluders; target must be included in occluders |
| Units and files | nm²; `profiles/sasa/<run_id>/residue_sasa.parquet`; burial in `residue_burial*.parquet` |
| Burial | Isolated minus environment SASA; fraction unavailable when isolated area is zero |
| Comparable runs | Same target identities, radii, probe, algorithm and sampling |
| Radii | Geometric element radii, **not** CHARMM Lennard-Jones radii; override `element_radii_A` when needed |
| Periodic mode | Compact **whole** target within half-box; minimum-image local occluders, **not** molecule reconstruction |
| Validation | Confirm element inference, target selection, radii, box and a native-library reference on new topologies |

Default geometric radii (Å): H 1.20; C 1.70; N 1.55; O 1.52; P/S 1.80; F 1.47; Cl 1.75; Br 1.85; I 1.98. Ambiguous atom-name inference must be resolved in the topology.

### Select individual figures

When both `plots.include` and `plots.presets` are absent, the existing family-level plot switches are unchanged. To produce **only** specific supported figures, provide exact plot IDs:

```yaml
plots:
  enabled: true
  include:
    - time_series:rmsd_A:timeseries
    - time_series:rmsd_A__group_chain_A:distribution
    - solvation:shell_rdf
  options:
    time_series:rmsd_A:timeseries:
      dpi: 300
```

- **Dynamic IDs:** `time_series:<saved_metric_or_group_stem>:<timeseries|distribution|autocorrelation|bootstrap_table|comparison_table>`; `profiles:<saved_profile_stem>:<profile|distribution|system_difference|bootstrap_table|comparison_table>`; `interactions:<kind>:<occupancy_heatmap|lifetime_distribution>`, with an additional `:<metric>:<bootstrap_table|comparison_table>` for interaction statistics tables.
- **Distance heatmaps:** `profiles:residue_membrane_distance__<run_id>:<system_id>:distance_heatmap`.
- **Named static figures:** `profiles:residue_response:heatmap`, `solvation:shell_rdf`, `solvation:water_and_ions`, `solvation:contact_survival`, `diffusion:diffusion_coefficients`, `lipid_enrichment:lipid_enrichment_heatmap`, `lipid_enrichment:lipid_area_density_heatmap`.
- **Shared-state figures:** `shared_states:state_populations`, `shared_states:state_sampling_diagnostics`.
- **SDC4 condition figures:** `sdc4:<system_id>:<figure_stem>`; supported stems include `nxip_height_occlusion_joint`, `vvhplvpl_proline_ramachandran`, `lipid_density_maps`, `lipid_enrichment_maps`, and the five `lipid_region_*` charts. PNGs are saved under `project_summary/figures/<analysis>/<tier>/`; each independent replica appears as an explicitly labelled panel or trace. The *numerical* Parquet/NPZ measurements remain per replica under their independently selected owner in `<system_id>/<replicate>/extensions/<analysis>/`. Previous per-rep diagnostic PNGs from older runs are not automatically deleted; archive them when regenerating plots. No trajectories or statistical CIs are pooled to draw these condition diagnostics.
- **Lipid-contact figures:** `lipid_contacts:<figure_stem>` for each saved `lipid_contact_matrix_*`, `lipid_contact_difference_*`, `lipid_contact_class_matrix_*` or `lipid_contact_class_difference_*` figure; valid endings are `_pair_count_undirected`, `_neighbors_per_molecule` or `_enrichment`.

Per-figure `plots.options.<plot ID>` accepts `dpi` (integer 50–600), `title` (display string), and `annotations` (list of caption strings). These controls preserve values, units and statistical estimands. Unsupported per-plot keys fail configuration validation.

- IDs match exactly; no wildcards/substrings. Invalid formats and unknown static IDs fail validation.
- Saved inputs and family prerequisites are still required; enabling a figure does not compute missing statistics.
- Data-dependent metrics/runs/species/systems are verified against existing products, not syntax alone.
- Explicit solvation IDs need no extra family opt-in. `plots.include: []` disables all figures.

#### Analysis-first tiers and presets

```yaml
plots:
  enabled: true
  presets: [primary]  # optionally add secondary and tertiary
  options:
    overview:rmsd:distributions:
      title: Protein motion across conditions
      annotations: ["Diamonds are independent replica means."]
```

- `primary`: analysis overviews, comparable profiles, signed condition differences and contact/species heatmaps. `overview:<analysis>:distributions` facets saved scalar metrics/groups without pooling replicas; `overview:<analysis>:effects` displays existing scalar contrast intervals, separated by units and contrast. Unsupported inference is never recomputed.
- `secondary`: individual traces/distributions, focused mechanism panels and statistical tables. `tertiary`: autocorrelation and state-sampling diagnostics. ESS/block summaries remain available in saved tables; absent diagnostics are not invented.
- Exact `include` overrides presets, including `include: []`. Presets filter eligible IDs deterministically and respect analysis, statistics and figure-family switches. Secondary and tertiary lists are additive only when listed together. Existing family/variant controls still apply.
- PNG destinations are `project_summary/figures/<analysis>/<tier>/<encoded-ID>.png`. `@` separates reversibly encoded ID components; named runs, groups and conditions retain their exact plot identity. Companion pages append `@page_…`; there is no top-N display cutoff. Unknown saved metrics remain explicitly `unmapped`; residue-response screens are `integrative`.
- `mdscope plotting CONFIG.yaml` expands presets against saved products. `mdscope plan CONFIG.yaml --format json` exposes configured/saved candidates and prerequisites. `figure_coverage.json` records requested/rendered/unavailable products; `preset_selection.json` records expansion and omissions. No trajectories, bootstrap or FDR run during plotting.
- Figure publication stages renderers together, validates PNGs, then publishes figures/provenance with rollback. Successfully replaced selected legacy images and obsolete pages are archived; unrelated files survive. Numerical Parquet/NPY/NPZ locations are unchanged. Source fingerprints and display options detect newly stale PNGs; historical products retain their unverified status.
- See the [figure organization guide](ARCHITECTURE.md#figure-organization-and-validation) for renderer coverage and reproducible previews.

#### Saved scalar contrast forests

Use `overview:<analysis>:effects` to display saved mean contrasts, or
`presets: [primary]` to discover eligible plots. For example:

```yaml
plots:
  enabled: true
  include: ["overview:bilayer_normal:effects", "overview:membrane:effects",
            "overview:solvation:effects", "overview:coupling_screen:effects"]
```

Direction is condition 2 minus condition 1. Diamonds identify finite intervals
excluding zero, not FDR significance. Units, estimands, confidence metadata
and coverage stay distinct; missing uncertainty is never invented.
See the [forest contract](ARCHITECTURE.md#scalar-contrast-product-audit--302)
for eligible products, facets, pagination, unavailable intervals and provenance.

#### Compact statistics-table PDFs

Set `plots.table_reports_pdf: true` to consolidate selected saved statistical
tables into a PDF and full-precision CSV per analysis. Exact table IDs and
family switches still select the source rows; `bootstrap_tables: false` omits
bootstrap/diagnostic sections without disabling comparison tables.
The default false retains individual table PNGs. See the
[table-report contract](ARCHITECTURE.md#compact-statistics-table-pdfs)
for paths, interpretation, pagination and publication/recovery.

#### Suppressing uninformative lipid-footprint traces

A lipid-footprint metric whose available sampled values are **all exactly
zero** across every configured condition and replicate produces no descriptive
time-series, distribution or autocorrelation PNG. This avoids empty-looking
flat-line figures (for example, an unobserved BGAL leaflet/region), including
after applying the trailing rolling window. A metric with any nonzero finite
observation is still plotted, and non-footprint metrics retain their zero-valued
traces. Missing values are not interpreted as zeros.

Previously generated PNGs for the suppressed metric are moved into
`<project_output>/.archives/zero_only_footprint_figures/`, not deleted.
Full-precision numerical statistics, Parquet outputs and bootstrap/comparison
table reports remain available regardless of figure suppression.

#### Time-series rolling averages

Use a trailing window measured in saved `time_ps`, not a fixed frame count:

```yaml
plots:
  enabled: true
  time_series: true
  time_series_rolling_window_ns: 100
```

- `null` (default): raw traces. Positive finite ns: mean over `(t - window, t]`, using available initial samples.
- Smooth each replica independently; exclude nonfinite values. Entirely missing windows stay missing.
- Display only: distributions, ACFs, bootstrap/CIs and saved measurements are unchanged.

### Preview the work without analyzing a trajectory

```bash
mdscope plan analysis.yaml                    # schema-only; no TPR/XTC required
mdscope plan analysis.yaml --format json      # machine-readable preview
mdscope plan analysis.yaml --check-topology   # real topology selections/counts
mdscope plan analysis.yaml --check-inputs     # require TPR and trajectory paths
```

- Plans list registered artifacts, named runs, extra passes, statistics and figure families. Paths are replica-relative; nothing runs or is created.
- Schema-only planning validates options/constraints without checking files, selections, chemistry, PBC or optional backends.
- Topology mode inspects topology and required backends, never XTC frames.
- The catalog is partial: some raw/cache outputs, exact schemas and plot IDs are unregistered. Listed families remain conditional on saved inputs; they do not guarantee results or CIs.
- Run `mdscope validate` before production.

### Validate before long runs

Unknown YAML option names, including nested analysis and statistics options, now fail with a dotted path and a suggested correction when available. This check also applies to disabled analyses. System, group, species, motif, solvation-site and named-run identifiers remain user-defined; their option fields are still validated.

```bash
mdscope validate analysis.yaml
mdscope run analysis.yaml
# Optional profiling:
pytest -q -s -m benchmark tests/benchmarks/test_performance_benchmarks.py
```

Preflight first confirms optional backends required by enabled analyses (FreeSASA for `sasa`: `python -m pip install 'mdscope[sasa]'`) and exits nonzero with that install hint before reading a topology. It then checks topology selections, group/alignment sizes, lipid-anchor ownership, SASA references, paths, run IDs, valid frame ranges and paired replica labels **before** replacing outputs. Overlapping protein groups are allowed; competing lipid species anchors are not.

- Expected YAML/options/path/backend/preflight/index errors and interrupted `init` prompts print `mdscope: error: ...` to stderr and exit 2. Unexpected faults retain tracebacks.
- `mdscope --debug <command>` or `MDSCOPE_DEBUG=1` also traces expected errors.
- `report STATISTICS_DIR` requires a complete manifest and contrast coverage.
- Use `statistics.block.*`; retired aliases, `analyses.autocorrelation` and `analyses.distribution_statistics` are unsupported.

[Scientific estimators](MEASUREMENTS.md#scientific-analyses) · [Workflow and restart](#workflows-and-saved-results) · [Scientific contracts](MEASUREMENTS.md#scientific-and-numerical-contracts)

### Existing results and readiness

- Studio and offline finalization share registered-product, time-grid, checkpoint identity/frame-count and prerequisite checks.
- Reuse requires compatible scientific settings and completed stages. Reporting labels/options or source revision alone do not invalidate data; changed sampling, source identity, selections or run settings do.
- Saved-only sources enter downstream catalogs only after **every configured replica** is verified. Reuse neither schedules trajectory work nor edits YAML; statistics records effective inputs.
- Existence cannot verify unregistered/unavailable products. Inspection can be expensive and does not certify chemistry, convergence or source content hashes.

The CLI rechecks inputs at execution, before replacing provenance or archived
results. Keep all intended source paths, condition/replica/run identities,
selections and downstream statistics/figures in the YAML:

```bash
mdscope statistics analysis.yaml --results-dir PATH
mdscope plotting analysis.yaml --results-dir PATH
```

### Independent mechanism analyses

SDC4 domain/glycan/motif/lipid definitions now live in `selections.mechanisms`;
shared covalent glycan definitions live in `selections.glycans`. Select each
measurement independently. Per-analysis options override shared definitions:

```yaml
selections:
  mechanisms: {}
analyses:
  helix_geometry:
    enabled: true
    tm_chains:
      domain: "protein and resid 20:40 and name CA"
  protein_interface:
    enabled: true
    protein_chains:
      first: "protein and chainID A"
      second: "protein and chainID B"
  residue_environment:
    enabled: true
    protein_selection: protein
    water_oxygen_selection: "resname SOL and name OW"
    residue_water_cutoff_A: 3.5
```

This is a generic configuration fragment; disable unrelated default analyses
and supply the project/systems sections. It requires no membrane or glycan.
Definitions do not enable an analysis. `protein_chains` selects exact interface
groups; the legacy `tm_chains` seed behavior remains available for SDC4's full
interface plus TM/motif reductions. Generic membrane-relative measurements
currently require the validated z-normal reference, with orthorhombic local
surfaces/maps. Unsupported references fail explicitly.

The complete [measurement inventory](MEASUREMENTS.md#independent-molecular-mechanism-measurements) and [reuse policy](VALIDATION.md#migration-and-numerical-reuse)
explains the eight switches, preserved historical metric names, corrected
bonded lipid ownership, density carbon selection and recovery boundaries.

For glycan-only hydration, set `analyses.hydration.include_protein: false` and
`include_membrane: false` alongside the selected `glycans`. These switches
otherwise default to true to preserve existing general hydration behavior.
Lipid H-bond `species_selections` can explicitly label bonded multi-residue
species in other force fields; molecular IDs remain full-topology identities.

## Workflows and saved results

### Run a full SDC4 analysis

`synd4_full_mechanisms.yaml` configures two membrane conditions and **six replicas**; its output directory is separate from `synd4_baseline.yaml`.

```bash
python -m pip install -e '.[sasa]'
mdscope validate synd4_full_mechanisms.yaml
mdscope run synd4_full_mechanisms.yaml

# On an array/HPC run, process replicas first; then:
mdscope finalize synd4_full_mechanisms.yaml

# Recalculate from saved replica outputs, no XTC reread:
mdscope statistics synd4_full_mechanisms.yaml
mdscope plotting synd4_full_mechanisms.yaml
```

- `run`: replica processing and numerical finalization.
- `replicate --index N`: one replica, no project finalization.
- Saved-data recomputation: [commands below](#recompute-statistics-and-figures-without-rereading-trajectories).

### Environment variables

Scientific settings belong in YAML; these variables control logging, resources, environment setup and test tooling.

| Variable | Reader | Default when unset | Effect |
|---|---|---|---|
| `MDSCOPE_DEBUG` | CLI | Disabled | `1` re-raises expected user-input errors with traceback |
| `MDSCOPE_PROGRESS_EVERY_PERCENT` | `core/progress.py`, Slurm replicate runner | `1` | Percentage steps for progress when total work is known |
| `MDSCOPE_PROGRESS_EVERY_FRAMES` | `core/progress.py` | `25` | Frame steps for progress with unknown total |
| `MDSCOPE_PROFILE` | `core/profiling.py`, interaction statistics; Slurm and real-data scripts | Off in Python; `1` in replicate/real-data scripts | Collect wall-time profiling data |
| `MDSCOPE_STATS_WORKERS` | `statistics/common.py`, statistics Slurm script | `SLURM_CPUS_PER_TASK` when available; otherwise module default | Worker count for supported statistics operations |
| `MDSCOPE_ORDER_FINALIZE_MEMORY_MB` | `pipeline/fused_membrane.py` | `256` | Memory budget (MiB) for lipid-order finalization |
| `MDSCOPE_ENV_SETUP` | `slurm/job_env.sh` | ARC example Miniconda `mdanalysis` environment | Path to a shell setup script; `none` uses inherited environment |
| `MDSCOPE_REAL_DATA` | `scripts/run_real_data_checks.sh` | `examples/data` | Real test-data directory |
| `MDSCOPE_REAL_OUTPUT` | `scripts/run_real_data_checks.sh` | `real_test_results` | Destination for real-data checks |
| `MDSCOPE_HBOND_BENCH_FRAMES` | Real-data H-bond benchmark via `scripts/run_real_data_checks.sh` | `8` | H-bond benchmark frame count |
| `MDSCOPE_BOX_FRAMES` | `scripts/run_real_data_checks.sh` | `40` (box sweep), `200` (clearance) | Frame cap for optional box-geometry checks |
| `PYTHONUNBUFFERED` | Slurm and real-data shell scripts / Python runtime | `1` in scripts | Flush Python log output promptly |

`SLURM_CPUS_PER_TASK` and `SLURM_ARRAY_TASK_*` are scheduler-provided
settings, not MDscope-specific environment variables.

### Slurm jobs

- Submit `slurm/{run,finalize,statistics,plotting}_mdscope.sh` from the checkout with validated YAML; each sources `slurm/job_env.sh`.
- Install once in the job environment with `python -m pip install -e '.[sasa]'`; jobs never install packages.
- Jobs verify importability and log version, source path and commit; setup failures exit with instructions.

| Setting | ARC example (script default) | Other sites |
|---|---|---|
| Account, partition | `#SBATCH -A bevanlab`, `-p normal_q` | `sbatch -A ACCOUNT -p PARTITION ...`; command-line flags override `#SBATCH` lines |
| Environment | Miniconda env `mdanalysis` | `MDSCOPE_ENV_SETUP=/path/setup.sh` (bash file sourced by the job) or `MDSCOPE_ENV_SETUP=none` (keep the environment exported by `sbatch`) |
| Replica array | `--array=0-5` (six replicas of `synd4_full_mechanisms.yaml`) | `--array=0-<N-1>`, N from the schema-only plan |

`slurm/run_mdscope.sh` runs one task per YAML replicate, indexed in plan order; the plan reads no topology or trajectory:

```bash
N=$(mdscope plan CONFIG.yaml --format json | python -c 'import json,sys; print(len(json.load(sys.stdin)["replicates"]))')
sbatch -A ACCOUNT -p PARTITION --array=0-$((N-1)) slurm/run_mdscope.sh CONFIG.yaml
```

Every task repeats this derivation and exits before analysis, printing the expected `--array` range, unless the submitted array is exactly `0..N-1` (`SLURM_ARRAY_TASK_MIN/MAX/COUNT`). Reprocess one failed replica with `mdscope replicate CONFIG.yaml --index I` in its own job, not with a partial array.

The statistics job reports its current stage and elapsed time in `slurm-out/mdscope/mdscope_statistics-<jobid>.out`. Long stages print a heartbeat every minute. Set `progress.enabled: false` to suppress progress messages.

Metric-level inference controls: [Configuration](STATISTICS.md#selective-metric-inference).

### Data flow

See [Architecture](ARCHITECTURE.md#data-flow) for shared execution,
specialized passes and offline processing. A schema-only `mdscope plan`
lists the selected work and registered outputs. Protein fitting never rotates
source-frame membrane measurements. Protein H bonds/DSSP use MDAnalysis private
`_single_frame` interfaces: rerun real-data parity after backend upgrades.
Fixed and dynamic leaflet populations differ; see
[Scientific contracts](MEASUREMENTS.md#scientific-and-numerical-contracts).

### Restart and file retention

Keep restart caches until the stream completion marker is written. Parts are under `<replica>/cache/fused_{membrane,extensions,distance}/`; timing files are `fused_*_timings.json` and `stage_timings.json`. Archives consume disk.

Use one finalization/plotting writer per project. Failed publication preserves prior outputs, but an unfinished attempt must be finalized before reuse. See [recovery contracts](ARCHITECTURE.md#replica-execution-and-recovery).

### SDC4 topology checkpoints

- Audit both topologies: water/ions, lipid anchors, HS attachments, configured motifs and analysis frames. Release-specific identities and measurements: [SDC4 analyses](MEASUREMENTS.md#syndecan-4-sdc4-mechanisms).
- The YAML owns the enabled measurement list and atom selectors. Preflight audits both GGIVG TM sequences through the same resolver as runtime; `require_gxxxg: true` fails early when either is missing. Validate rebuilt topologies.
- Geometry/SASA assumptions: [Scientific contracts](MEASUREMENTS.md#scientific-and-numerical-contracts).
- Adding fused measurements to completed runs replays only missing outputs in one shared pass. Re-finalize statistics afterwards.

### Find and interpret results

| Path under `project.output` | Read it for |
|---|---|
| `<system>/<replica>/summary/` | Scalar metrics, diffusion and per-replica summaries |
| `<system>/<replica>/profiles/` | RMSF, density, SASA, membrane order, residue distances |
| `<system>/<replica>/interactions/` | Events, occupancy, residence/lifetimes |
| `<system>/<replica>/extensions/` | Solvation, lipid neighbors/footprint, SDC4/HS and K audits |
| `project_summary/statistics/findings.md` | Fast review of valid interval exclusions and coverage |
| `project_summary/statistics/evidence/findings.parquet` | Full unfiltered estimates, uncertainty, categories, support and provenance |
| `project_summary/statistics/evidence/ranked_findings.parquet` | Configured deterministic review view |
| `project_summary/statistics/evidence/patterns.parquet` | Exploratory patterns linked to their exact member findings |
| `project_summary/statistics/coverage/contrast_coverage.parquet` | All registered comparisons, including unavailable status |
| `project_summary/statistics/output_inventory.parquet` | Saved products and Parquet row counts |
| `project_summary/shared_states/` | Model, frame assignments and replica populations |

```bash
mdscope report /path/to/project_summary/statistics
mdscope scan-residue-regions /path/to/project_summary/statistics
```

- Region scan: ≥3 consecutive residues on the same chain, finite in **every** expected replica, with nonoverlapping replica ranges and consistent direction; requires ≥2 replicas per condition. It is exploratory, **not** a simultaneous CI.
- RDF-shell contrasts average saved curves using shell volumes; multi-origin diffusion contrasts refit shared supported lag windows. Require complete replica coverage.
- Matched scalar windows: `statistics.matched_window_ps: auto` or `[start,stop]`. Coupling requires a common regular grid. HS episodes retain censoring.
- Relative membrane position and lipid density maps have distinct reference/area conventions; do not infer binding affinity from proximity.
- Three independent replicas per condition give limited permutation resolution; inspect temporal stability and each replicate before interpreting biological contrasts.

### Recompute statistics and figures without rereading trajectories

When replica products are complete, statistics, residue-response regions, lipid-contact matrices and figures are recomputed from saved data only:

```bash
mdscope statistics analysis.yaml            # validates/reuses unchanged families
mdscope plotting analysis.yaml
mdscope scan-residue-regions RESULTS/project_summary/statistics   # residue-response tables from a complete export
mdscope statistics analysis.yaml --results-dir PATH   # finalize results stored elsewhere
```

Changing `analyses.lipid_contacts.classes` or `statistics.residue_response` settings affects only these offline products, not the per-frame observers. Rerun the replica pipeline only for genuinely missing measurement products. Definitions of these products: [Analyses](STATISTICS.md#residue-response-heatmap) and [lipid contacts](MEASUREMENTS.md#lipid-contact-classes-and-statistics).

[Configuration](#configuration) · [Analysis definitions](MEASUREMENTS.md#scientific-analyses) · [Scientific audit](VALIDATION.md#scientific-audit)

#### Clean rerun after residue identity corrections

Use a new `project.output`; do not combine historical residue profiles with corrected producers. From the updated checkout and activated ARC environment:

```bash
git switch main
git pull --ff-only origin main
python -m pip install -e '.[sasa]'
python - <<'PYCONFIG'
from pathlib import Path
import yaml
cfg = yaml.safe_load(Path("synd4_full_mechanisms.yaml").read_text())
cfg["project"]["output"] = "results_residue_identity_clean"
Path("synd4_residue_identity_clean.yaml").write_text(yaml.safe_dump(cfg, sort_keys=False))
PYCONFIG
mdscope validate synd4_residue_identity_clean.yaml
mdscope plan synd4_residue_identity_clean.yaml --check-topology
mkdir -p slurm-out/mdscope
analysis_job=$(sbatch --parsable slurm/run_mdscope.sh synd4_residue_identity_clean.yaml)
finalize_job=$(sbatch --parsable --dependency=afterok:"${analysis_job}" slurm/finalize_mdscope.sh synd4_residue_identity_clean.yaml)
sbatch --dependency=afterok:"${finalize_job}" slurm/plotting_mdscope.sh synd4_residue_identity_clean.yaml
```

The analysis job runs the replica array; dependent finalize computes statistics, then the plotting job renders saved products. If statistics fails, fix the reported cause and resubmit only finalize. For a separate plotting rerun: `mdscope plotting synd4_residue_identity_clean.yaml`. Check configured topology/trajectory paths and ensure the new output directory is unused before submitting.

Independent saved projects can be combined with `mdscope evidence --project A
--project B --output combined`. Unknown or incompatible provenance is rejected;
see [saved-data evidence](STATISTICS.md#deterministic-saved-data-evidence).

## MDscope Studio

Optional local YAML authoring; free, no account or results required.

```bash
pip install -e '.[studio]'
mdscope-studio
```

- Open Streamlit's localhost URL; VS Code port forwarding also works.
- Save exported YAML in the configuration directory chosen in Studio. Relative input/output paths resolve there.
- Studio reads topology and explicitly requested saved results; it runs no trajectories, inference or production rendering.
- Previews are **ILLUSTRATIVE — NO MD RESULTS**. Figure entries show production IDs/destinations, not computed example plots.

### Author a configuration

1. **Project & systems:** project, conditions, replicas, paths, sampling and reusable groups.
2. **Selections & analyses:** global/analysis settings and named runs. Group fitting belongs under RMSD. Group RMSD intersects `selections.features`; group Rg intersects its own selection. Group filters retain the global scalar.
3. **Statistics:** choose inference and exact metric identities.
4. **Figures:** browse analysis → primary/secondary/tertiary; use **Use primary baseline**, then optionally **Add secondary details** or **Add tertiary diagnostics**. Statistical-type controls and exact IDs remain available. New projects stay opt-in.
5. **Review & export:** run explicit production preflight when topology-verified export is enabled. Background metadata does not replace it.

#### Topology inspection

- Nonblocking background parsing shows atom/residue counts, SegIDs, chain IDs, residue names, previews and group matches.
- Group edits reuse cached topology; changed topology path/file revision invalidates it. No XTC is loaded.
- Protein/features/alignment defaults are checked only when consumed by enabled analyses. Supported lipid-only and explicit nonprotein solvation configurations require no protein.
- Structural analyses restore their selection requirements. Successful preflight does not establish trajectory atom order, every observer's chemistry or convergence.

### Editor coverage

| Capability | Interface |
|---|---|
| Project settings, groups, RMSD/Rg, selection provenance | Guided; groups support add/duplicate/rename/delete |
| Supported analysis options | Backend controls plus Advanced YAML |
| Named SASA/density/residue-distance runs | Add/delete, inherited option panels |
| RMSD/Rg inference | Guided variables; other families use exact selectors |
| Figures | Shared catalog, exact IDs, descriptive/statistical prerequisites |
| Artifact schemas | Registered columns, row grain and axes; unknown shapes remain unknown |
| Statistics previews | Writer-verified base schemas for six families |
| Option help | Backend semantics, references and units |
| Post-run figure editor | Deferred |

### Import and export

- New inference/figure defaults are off; inactive scalar figures are removed.
- Imported legacy all-variable/all-figure switches survive no-op export until the corresponding hierarchy is edited; no separate Legacy/Exact mode.
- Explicit figures override conflicting legacy family/variant switches; unrelated switches survive.
- YAML comments/formatting do not survive export. Review before replacing an existing configuration.
- Wide previews show guaranteed columns only; topology-dependent dimensions/metrics and variable JSON keys are not invented.
- Exact dynamic identities are checked against saved data during backend execution.

### Inspect existing results

- Inspection is explicit and read-only, using execution's persisted-input validator.
- Statistics/Figures show replica coverage and validation reasons. Scheduled work is distinct from verified products; incomplete data, scientific-setting mismatches and unknown provenance cannot authorize reuse.
- Draft/results-path changes invalidate inspection; refresh it. Saved-only inputs do not enable trajectory analyses in exported YAML.
- Verified raw RMSF supports static figures. Temporal RMSF inference additionally needs matching feature-atom metadata and the complete aligned-coordinate cache; finalization rechecks it before replacing results.

Settings and reuse rules: [Configuration](#existing-results-and-readiness).


### Saved scientific figure inputs

DSSP diversity uses the saved replica summary clock when present. Protein
H-bond profiles use the H-bond producer's residue axis and static role
companions, not DSSP assignments. If historical H-bond outputs lack those
companions, regenerate that analysis for the new profiles; no additional
trajectory pass is needed for current outputs.

### Optional membrane density snapshot

Run the extraction explicitly for an orthorhombic, membrane-relative z density
run. Select the exact system, replica and trajectory frame.

```bash
python scripts/extract_density_snapshot.py CONFIG.yaml --run RUN --system SYSTEM \
  --replicate REPLICATE --frame 0 --slab-width-A 8 --output snapshot
```

The new directory contains projected atom positions in Å, the selection
inventory, and a provenance manifest. Its clock is the trajectory frame time.
The table illustrates one sampled configuration. Compare ensemble densities
using the saved numerical profiles.

### Saved-data prototype review

Non-synthetic reviews require a completed statistics manifest and a current evidence receipt (or an explicitly disabled evidence generation). Synthetic fixtures alone may omit receipts. The canonical evidence validator checks all declared sources and products without loading unrelated tables. Mixed CI definitions are identified with numbered panel codes and an explicit level/method key; unavailable methods are labeled as such. Condition and replica enrichment views share an absolute scale when requested together.

The #321 review script accepts a configuration, one saved statistics directory,
an output destination outside that directory, and two configured system keys.
It subtracts the first system from the second and writes fixed-canvas PNG/SVG
pages, CSV values, and source and presentation receipts.
Add `--replicas` to include saved replica angle distributions, DSSP profile
traces, and enrichment matrices. These use the corresponding replica tables.
Use a dedicated output directory. The review script does not run finalization or invoke CLI, Studio, or
production figure selection.

```bash
python scripts/render_reporting_review.py project.yaml results/project_summary/statistics \
  reporting-review condition_a condition_b --figure density_1d.profiles
```

To reproduce the visual review, extract the approved v3 ZIP and run
`python scripts/prepare_reporting_review_fixture.py extracted-v3 fixture`.
Pass `fixture/review.yaml`, `fixture/statistics`, and `--synthetic` to the
renderer with the system keys `With glycolipids` and `Without glycolipids`.
Repeat `--figure` for `bilayer_normal.angle_effects`, `dssp.state_profiles`,
and `lipid_contacts.enrichment_atlas` to select the three reference compositions.
The fixture uses invented values and intervals.

Topology overlays are optional. Supply the exact saved chain and the one-based
position on its topology axis. A `region` uses inclusive `start` and `end`.
The only supported run for this review is the single saved `dssp` run.

```yaml
plots:
  annotations:
    sequence:
      - kind: line
        run: dssp
        chain: A
        position: 39
        label: Attachment site
```

An omitted sequence list draws no topology overlays. The renderer rejects
unknown chains and positions in topology gaps. Editing an overlay changes the
rendering receipt and pages while reusing the same numerical inputs and CSVs.

The replacement catalog selects exact composition IDs with repeatable
`--figure` arguments. For example, select `density_1d.profiles`,
`dssp.diversity_regions`, or `lipid_contacts.neighbor_count_atlas`.
Each selected composition publishes its PNG, SVG, numerical exports and
source receipt in its own owner and composition directory.

The extended catalog uses the same exact-ID selector for saved scalar effects,
interaction intervals, H-bond connectivity and participation, RDFs, survival,
diffusion, coupling, shared states, integrative residue response and sampling QC.
Run `python scripts/audit_reporting_catalog.py CONFIG.yaml audit` to generate
analysis coverage and exact configured legacy dispositions. Add `--runtime-ids`
with a JSON list of saved-data IDs to include dynamically discovered figures.

Saved replica products are resolved from the statistics manifest's replica
population and output paths. Density snapshot inputs must first be explicitly
extracted into `project_summary/density_snapshots/<snapshot-name>`. Their
extractor receipts are checked before rendering. Spatial and survival figures
retain individual replicas.

After the synthetic review tests, run
`python scripts/catalog_acceptance.py PYTEST_BASETEMP acceptance.json`.
The command fails if any implemented exact composition has no executed page.

Optional detailed temporal matrices, raw contact episodes and joint-distribution
specialist figures remain available through the existing production IDs.
The replacement catalog uses their saved scalar, profile, interaction or region
composition when available. Sparse raw residue-contact events do not acquire a
new occupancy estimate during plotting. Named hydrophobic moieties, reference
populations, continuous/intermittent residence definitions and matched-window
state estimates retain their existing specialist views and full numerical
products pending cutover review.
