# MDscope #348 · Chunk B owner review

The target remains the 49 estimators in the approved specification. Use the existing validated kernels, shared execution and recovery machinery, and receipt-checked publication. Replace SDC4-specific orchestration where the target requires a configurable analysis. No legacy declaration creates an additional scientific requirement. The original forward dispositions remain 15 consolidate, 33 extend, and one implement. The layer matrix distinguishes a new inference or evidence path from a new scientific kernel.

The inspected revision is `3ae46b28322f420200ebf3546be07ba1a8fb24b1`, with the approved document blob `7f152b0ebe26df376cec395ad93645317bbcf852`. This packet adds to the original Chunk B evidence using the saved Chunk A AST and plans. No analysis, trajectory, pytest or regression run is part of this review.

## Owner clarifications applied

- **Measurement resolution.** RMSF, SASA and SASA burial resolve individual protein or applicable sugar residues. Conventional protein RMSF uses Cα. The pinned SASA contract also explicitly provides an approved bonded lipid-type branch, with area summed within each lipid and eligible molecules weighted equally. The clarification specifies protein and sugar resolution and does not revoke that branch. Whole-selection totals cannot stand in for residue outputs.
- **Evidence resolution.** Resample ordered evidence under the approved dependence-aware procedure and recompute the estimator for each draw. Exact reduced frame values can suffice for linear means. Ratio, circular, matched-pair and nonlinear estimators need the representation in their row. An RMSF summary loses the fitted positional moments needed for temporal uncertainty. Current `statistics/profiles.py::_prepare_profile` already uses block weights on aligned coordinates and squared coordinates, computes nonnegative positional variances within each draw, takes atom-level square roots, then averages within residues. Retain that path for compatible inputs. A validated moments format may replace a coordinate cache only when it supports every block the implemented sampler can draw.
- **Reporting resolution.** Default publication uses system aggregates, compatible contrasts and supported confidence intervals. Descriptive diffusion preserves a point estimate. Single-origin MSD is a diagnostic. Multi-origin lag and episode-duration survival are intrinsic estimator axes. Opt-in scalar histories and selected higher-dimensional diagnostics use compatible existing evidence and receipts. Plot settings must not govern retention or inference.
- **Cutover.** Preserve production data. Updates target the scientific definition and current callers. Compatibility alone does not justify retaining obsolete implementations.

## Existing ownership and consolidation

| Area | Reuse | Cutover dependency |
|---|---|---|
| Measurement and recovery | Alignment and periodic primitives, fused observer lifecycle, atomic persistence | Wire configurable estimators through the existing registry and maintain identity, support, checkpoint and replay semantics |
| Contacts and H-bonds | Sparse contact search, bonded owner mapping, HBA detection, targeted reductions | Move legacy residue, atom and molecule consumers to explicit pair/triplet contracts with eligible frame grids |
| Structure | RMSD, compatible weighted Rg, existing assignment and FreeSASA kernels, SASA identity join | Extend fit/measurement selections and per-residue temporal RMSF and verify sugar coverage |
| Solvation and spatial profiles | Exact matching and histogram primitives, existing named profile runs and exposure metadata | Separate absolute density from dimensionless normalization and move frames/blocks into the saved inference contract |
| Inference | Profile and scalar reducers, existing sampling support, manifests | Add missing nonlinear, paired, spatial and episode reductions and verify correct contrasts |
| Reporting | Catalog, reader and evidence receipts | Replace fixed figure ownership with approved aggregate grammar plus explicit diagnostics |

Detailed owned routes are in [ownership.tsv](ownership.tsv). The [reverse crosswalk](reverse-ownership.tsv) keeps all original declaration keys, assigns their role and ownership group, and records the inherited group disposition. This is a cutover classification, not a file deletion list. The [source symbols](source-symbols.tsv) include the existing declarations and signatures. [Verified call edges](call-edges.tsv) are actual direct calls from the baseline AST; saved-path consumers are separately documented in the owned routes.

## Dynamic coverage and evidence reuse

[Dynamic products](dynamic-products.tsv) traces conditionally written artifacts and nondefault execution routes outside a single plan. `registry.required_artifacts` is the canonical route for named-run and conditional companions. The plan schemas are preserved with their completeness flags in [source-schemas.json](source-schemas.json). A planned path is not proof that a producer emitted it. For target selection and cutover, inspect dynamic keys in actual manifests when available. No production data was accessed. Unknown production compatibility remains an evidence qualification rather than a missing source owner.

Compatible saved RMSD/Rg scalar streams, same-grid per-residue SASA, frame density with the exact existing bin definition, complete grouped pair series, and saved lag curves for descriptive diffusion are the main saved-only opportunities. Missing atom/physical-pair distinction, missing frame eligibility, summary-only RMSF, grid totals without exposure and origin-averaged MSD without resampling evidence are concrete blockers to valid reuse. Prefer a saved-only reduction when sufficiently complete matched evidence exists. This packet authorizes no further measurement passes.

## Remaining validation and review decisions

1. **RMSF evidence format (#352, #356).** Candidate representations are fitted coordinate parts or moments indexed at the granularity needed for arbitrary supported contiguous sampled blocks. Require numerical parity for nonlinear fluctuation, both protein and applicable sugar identities, and storage cost evidence before selecting a replacement format.
2. **MSD origin support (#354, #356).** Existing saved means support descriptive use. Validate ordered origin contributions or sufficient source coordinate evidence before selecting a temporal bootstrap representation.
3. **Episode support (#355, #356).** Validate shared horizon selection, onset/censor support, frame completeness and bootstrap at replica level. Legacy event/lifetime summaries are not RMST evidence by themselves.
4. **Scope (#157).** Leave protein-distance-conditioned hydration out of this inventory, as accepted in D05. Current marginal counts and distances do not establish same-frame joint coverage and within-bin water identities.
5. **Owner gate.** D01–D09 are accepted as general recommendations, subject to independent validation. D10 is closed for the architectural disposition of the reviewed declarations and dynamic routes. Confirm the owner boundaries before Chunk C. Production compatibility remains unknown; keep it separate from the design review. Chunk C and #349 have not begun.

See the [dependency graph](current-flow.mmd), [seven-layer estimator matrix](estimator-implementation.tsv) and [executed check results](completeness.tsv).
