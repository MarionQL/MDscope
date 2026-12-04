# Architectural decisions and review questions

Scores use 1–5 and weights of maintainability 30%, scientific correctness/reproducibility 25%, usability 20%, compute/development efficiency 15%, documentation 10%. Scores are comparative design judgments. Integrity, scientific correctness, reproducibility and recovery are mandatory before any weighted choice can be accepted.

| Alternative | M | S | U | E | D | Weighted /5 |
|---|---:|---:|---:|---:|---:|---:|
| One `analyses` namespace, family algorithms, existing contracts and lifecycle | 5 | 5 | 4 | 4 | 4 | 4.55 |
| Preserve distributed producers and add new wrapper ownership | 2 | 3 | 3 | 3 | 2 | 2.60 |
| Grouped temporal evidence with matched eligibility and targeted supplemental roles | 5 | 5 | 4 | 4 | 4 | 4.55 |
| Universal raw contact-event table as default | 2 | 3 | 2 | 1 | 2 | 2.10 |
| Extend the existing inference engine with explicit reducer inputs, shared draw policy | 5 | 5 | 4 | 4 | 4 | 4.55 |
| Repeat resampling in separate family engines | 2 | 3 | 3 | 2 | 2 | 2.45 |

Use family ownership and keep validated numerical subroutines. Existing fused/persistence and publication layers retain their roles. Grouped evidence has manageable memory and storage and preserves exact estimands with eligibility. Store physical identities for bridges/episodes as needed during extraction and retain provenance-complete reduced evidence. A single event table cannot represent all missingness and nonlinear sampling roles. Common inference controls scheduling, support and direct contrasts. Individual science defines its own point calculation and valid resampling; global reducer dispatch is explicit and stays in the existing dispatcher.

## Approvals still needed

- Confirm stable estimator IDs, run identity representation and producer split before #349. IDs in this packet are proposed. The existing registry is a derived view.
- Validate RMSF evidence compression against existing aligned-coordinate weighted moments under all permitted contiguous block draws (#352/#356). Retain aligned parts for supported reuse until a smaller representation passes parity.
- Compare bounded MSD origin contributions and aligned **source** position evidence under the approved no-block-stitching rule (#354/#356). Publish a descriptive curve with unsupported CI when dependence-preserving evidence is absent.
- Validate common supported episode horizon, onset/censor semantics and equal-replica support (#355). Reserve changing gap conventions for data with sufficient event provenance.
- Freeze default compression/row group/NPZ packing after #349 and ARC evidence at #325. Confirm physical default only after measured random/window reads, bootstrap memory, bytes, precision and fault recovery.
- Review phenotype and grouping compatibility examples and palette/plot parity at #357. #157, local curvature/thickness/APL, fitted shared states and automatic pattern discovery remain deferred per parent scope.
