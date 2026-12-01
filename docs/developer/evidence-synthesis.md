# Deterministic saved-data evidence

`statistics/evidence.py` owns normalization, evidence categories and ranking;
`statistics/patterns.py` owns exploratory pattern detection. Reports and Studio
consume these saved products. Neither synthesis nor rendering performs inference,
opens a trajectory, or uses a language model.

## Statistical inventory and consolidation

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

## Products and semantics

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

## Independent projects and recovery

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

## Reuse

Scientifically unchanged trajectory products and existing contrast CIs remain
reusable. Run offline statistics once to create receipts, newly added absolute
condition intervals and normalized evidence. Further synthesis-only changes do
not require inference or trajectories. Duplicate time-series lipid-pair statistical
products are superseded by the dedicated molecule-based family. No numerical
trajectory estimator is changed by this milestone. These checks do not establish
production convergence or validate full-replica SDC4 conclusions.

Observable units are resolved through the shared producer registry, including atom-pair, residue, molecular and occupancy populations. `units_verified` distinguishes explicit units from unresolved producer metadata. Cross-project integration rejects unresolved observable units; it never treats two unknown unit labels as compatible.
