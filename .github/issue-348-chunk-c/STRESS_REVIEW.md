# Chunk C final architectural stress review

**Recommendation.** Freeze the accepted scientific ownership and shared stages once the owner approves the narrow interface corrections below. Keep the 49 estimators, eight ownership families, existing lifecycle and four reporting families. Use the previously validated [target tree](TARGET_ARCHITECTURE.md). This pass changes interfaces inside existing proposed owners and adds no new runtime module.

## Findings and corrections

| Finding | Decision |
|---|---|
| The old identity signature requires resolved selections that themselves carry a topology identity map. APL and nearest-distance helpers also promise eligibility they cannot infer from numeric arguments. | Build from topology plus validated atom-index selections and explicit chemistry mapping before binding group axes. Numeric helpers return aligned values and status only. Compose the keyed contribution at the existing observer boundary. |
| A bounded renderer cache still allows an unbounded initial table read. An inventory typed as all statistical records defeats the projection boundary. | Plan from completed manifest metadata, project only the exact figures from the saved reader, derive full-composition identity order and limits deterministically, and render bounded tiles. Retain one catalogue and transaction. No new renderer registry. |
| A single manifest digest can conflate scientific identity with encoding bytes, invalidating seed keys on a lossless rewrite. | Separate scientific fingerprint and physical generation receipt. Lossless verified storage changes refresh receipts without changing estimands or draw keys. Unsupported conversions cannot reuse science keys. |
| Runtime pipeline and registry layers can accidentally make classifiers or observers a second authority for existing estimators. | Definitions remain declarative in `contracts/measurements.py`. Expand and validate once, with one executable binding per owning computation. Keep `registry` read-only, and observer assembly/replay in pipeline. Evidence validators check shape and roles, not an independent allow-list of estimator IDs. |
| Generic multi-system plotting and replay can accidentally couple data views to retention, system labels or chemistry fallback. | Use explicit plan keys, axis mappings and supported presets. An optional history cannot force acquisition or replay. Generic protein/ligand analyses must not bind leaflet anchors. Biological styles and labels are display inputs. |

Source facts: `SavedProducts.read` reads complete Parquet before checking cache memory; `matched_grid` currently requires identical timestamps across independent replicas; `FusedExtensions` already possesses update/flush/prune/finalize; `lipid_ownership` has an explicit anchor path and a CHARMM-GUI-specific fallback. These are migration evidence, not proof the proposed runtime works. The exact contrast reversal already has a useful linear orientation precedent in the current display helper. The target moves this rule to canonical statistical records, preserves wrap-aware circular semantics, and never seeds a new direction.

## Complexity and reviewability

The [interface audit](INTERFACE_AUDIT.md) covers every typed proposal from the interface file. Logical names such as FrameView, FrameContribution, EvidenceBatch, StatisticalRecord and FigurePlan describe boundary payloads. Use plain records/views, existing array/table representations and current lifecycle methods; no parallel generic wrapper hierarchy, observer protocol class per estimator, plugin entry-point registry, abstract storage service, system-specific renderer dispatch or per-estimator renderer class is justified. Keep the three scientific split packages already reviewed. Scalar/categorical/spatial/pairwise preparation and drawing are independent family functions under the existing proposed modules; a future split requires evidence of a genuinely separate dependency, algorithm or test boundary.

Independent kernel tests can precede pipeline connection. Supply pinned numeric arrays, topology/criteria role fixtures, expected units and invalid masks. Verify projection, pair multiplicity, degeneracy, identity and exact SASA pairing locally in the numerical owner before replay/export tests. Fixture receipts also permit inference and rendering tests without loading trajectories. Do not block kernel work on compression choices. Real cutover still depends on kernel parity, exact evidence roles, downstream coverage, storage/preflight behaviour, and recovery/receipt validation. Chunk D will sequence those tasks.

## Weighted engineering assessment

Scores are review judgments on 1–5, in the approved order: maintainability 30%, scientific correctness/reproducibility 25%, usability 20%, computation/development 15%, documentation 10%. Scientific validity, integrity and recovery remain mandatory.

| Candidate | M | S | U | E | D | Weighted |
|---|---:|---:|---:|---:|---:|---:|
| Revised C before this stress review | 4 | 4 | 4 | 3 | 4 | 3.85 |
| Same architecture with the five targeted boundary corrections above | 5 | 5 | 4 | 4 | 4 | 4.55 |

The evidence for adjustment is narrow: a dependency cycle in identity construction, a documented whole-record allocation risk, and an undefined distinction between physical and scientific fingerprints. Resolving those improves independent implementation, memory bounds and reproducible reuse. The scores are not measured runtime performance. No alternate scientific architecture is needed.

## Review material and remaining gates

- [Change-impact matrix](CHANGE_IMPACT.md), [data lifecycle and redundancy](DATA_LIFECYCLE_AUDIT.md), and [scientific generalization cases](GENERALIZATION.md).
- [Final folder tree](TARGET_ARCHITECTURE.md), [targeted interface changes](FUNCTION_INTERFACES.md), [data contracts](DATA_CONTRACTS.md), and [single reporting path](REPORTING_DESIGN.md).
- [Executed stress checks](STRESS_VALIDATION.md). The prior Chunk C validation report remains the provenance for its unchanged checks and diagrams.

Benchmarks must determine exact reader projection, decoder/search reuse, representation and compression, scratch versus rereads, end-to-end working memory and exact quantile parity. RMSF moments, origin-dependence support, physical-time coverage and common episode horizon remain independent validation gates. Retain the approved default of 2,000 bootstrap draws. No production trajectory analysis, runtime changes or Chunk D / #349 implementation is part of this review.
