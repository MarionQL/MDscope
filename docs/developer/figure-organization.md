# Figure organization and validation

## Contract

- Scientific owner and presentation tier are independent of storage/statistics family.
- `contracts/plot_validation.py`: IDs, prerequisites, tiers, legacy and canonical destinations.
- `registry.figure_descriptor`: exact configured variable ownership, reusing the statistics/table owner. Unrecognized identities are `unmapped`; ambiguous normalized identities fail before publication.
- `reporting/plot_ids.py`: reversible filenames, presentation text and disk saving. Existing IDs survive migration.
- `reporting/templates.py`: paginated, unit-explicit heatmaps shared by interaction, lipid-contact and standardized residue-response renderers. `overview.py`: replica violins and saved-effect intervals; existing profile/trace drawing paths remain shared production renderers.
- `figure_generation`: prepare, validate and publish with rollback; obsolete selected pages retire only after successful rendering. Unselected user files survive. Per-analysis tables share `<analysis>/secondary/` with detail plots.

The generated [historical migration matrix](https://github.com/MarionQL/MDscope/blob/6d3895f3030cbb846a488c4b73c3251eebf92dd6/docs/developer/figure-migration.csv) audits maintained YAML identities plus synthetic saved-data examples. It is review evidence, not a metadata registry. Unknown dynamic identities remain visible instead of acquiring an owner from a guessed biological label. Diffusion/shared-state PNGs move into the hierarchy; their numerical tables stay in place. Historical replica SDC4 PNGs remain rejected legacy products. PDFs retain exact source-row/page identities.

## Reproduce visual review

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

## Evidence

See [PR #301](https://github.com/MarionQL/MDscope/pull/301) and [PR #303](https://github.com/MarionQL/MDscope/pull/303) for historical measurements and visual reviews. Use the current generated `preview_manifest.json` and CI review artifact for exact figure counts, timings and coverage.

## Scalar contrast product audit — #302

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

## Compact statistics-table PDFs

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
