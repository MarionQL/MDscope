# MDscope #348 · Chunk C owner review

The proposed architecture puts the eight numerical families in `src/mdscope/analyses/`. Existing packages continue to own validated YAML, topology identities, streaming and replay, atomic evidence, saved-data inference and receipt-checked publication. One declarative estimator definition drives each request and the registry remains a derived view. #349 must stabilize exact run identities, eligibility, time/coordinate provenance and logical evidence roles before the family changes.

## Implementation effort and risks

| Family | Relative effort | Primary change |
|---|---|---|
| Contacts (#350) | High | Consolidate physical pair, atom-pair and unique-site reductions with bonded identity and attested zero coverage |
| H-bonds (#351) | High | Reuse chemistry and detector inputs, preserve triplets, share physical-pair reductions behind a stable interface |
| Geometry and structure (#352) | High | Generalize validated orientation, nearest-distance, alignment and accessible-area kernels while preserving per-residue evidence |
| Membrane and distributions (#353) | High | Share anchor geometry and retain matched spatial exposures with bounded histograms |
| Displacement (#354) | High | Keep FFT and fit algorithms, validate origin evidence and retain descriptive diffusion |
| Derived statistics (#355) | High | Add matched state/correlation inference and common-horizon survival/RMST from consistent eligibility |
| Inference and reporting (#356–#357) | High | Preserve unfiltered records, direct contrasts and validated support through a shared inference engine and four figure families |

Key reusable behavior includes bonded lipid identity, exact hybrid nearest search, fitted RMSD/RMSF moments, FreeSASA calculations and matched joins, efficient FFT lag curves, sampled timing primitives, block-index routines, and phase-safe publication. New capabilities include precise pooled-identity reductions, support-qualified evidence protocols, dimensionally correct spatial exposures, common supported RMST, and canonical contrasts with unrounded occupancy screening. Final legacy removal depends on the migrated caller and recovery audits at #358.

## Shortest scientifically valid saved-data path

Inventory each completed project's manifests and exact measurement identities, including topology correspondence, window, units, criteria and expected replicas. Start with compatible saved per-residue SASA/burial and scalar streams for known matching definitions. If residue RMSF has compatible aligned coordinate parts, reuse the existing per-draw moment computation. Existing valid matched lag means can support descriptive diffusion with a common fit window. Admit other estimators only when their required grouped evidence and support are present. Keep already complete validated statistics when scientific identity, receipts and inference policy match. Otherwise rerun only the matching saved-data inference and publish from its complete canonical records. Use independent projects as separately identified replica sources, with explicit scientific correspondence and comparable physical windows. Histories require a separate request. Report evidence gaps and unsupported CI instead of reusing mismatched summaries. No new trajectory analysis is authorized by this blueprint.

## Review order

1. Approve the ownership and proposed identity/evidence boundaries in [TARGET_ARCHITECTURE.md](TARGET_ARCHITECTURE.md) and [DATA_CONTRACTS.md](DATA_CONTRACTS.md).
2. Review reusable functions, proposed algorithms and exact estimator routes in the [file blueprint](FILE_BLUEPRINT.md), [function interfaces](FUNCTION_INTERFACES.md) and [estimator pathways](ESTIMATOR_PATHWAYS.md).
3. Review four-family publication and contrast conventions in [REPORTING_DESIGN.md](REPORTING_DESIGN.md). Confirm display settings remain independent from scientific evidence.
4. Resolve the open contract and benchmark choices in [DECISIONS.md](DECISIONS.md). Review design checks in [VALIDATION_REPORT.md](VALIDATION_REPORT.md).

## Diagrams

- [Whole-system overview](diagrams/whole-system.svg) ([editable DOT](diagrams/whole-system.dot))
- [Package dependencies](diagrams/package.svg) and [principal module dependencies](diagrams/modules.svg)
- [Scientific data flow](diagrams/scientific-flow.svg) and [contract ownership](diagrams/contracts.svg)
- Focused calls for [configuration](diagrams/config-calls.svg), [streaming](diagrams/execution-calls.svg), [replay](diagrams/replay-calls.svg), [inference](diagrams/inference-calls.svg) and [publication](diagrams/publication-calls.svg)
- [Implementation prerequisites](diagrams/implementation.svg)

Each diagram has a matching editable DOT source. The packet is temporary planning evidence. Chunk D and #349 are gated on owner review. #348 remains open.

## Focused owner corrections

Start with the [change summary](CHANGE_SUMMARY.md), then see the [end-to-end walkthroughs](WALKTHROUGHS.md), [observer lifecycle](LIFECYCLE.md) and [bounded inference design](BOUNDED_INFERENCE.md). These resolve the current review questions on module cohesion, paired and independent time support, and memory-bounded canonical contrasts.

## Final architectural stress review

Start with [STRESS_REVIEW.md](STRESS_REVIEW.md) and [STRESS_VALIDATION.md](STRESS_VALIDATION.md) for the focused interface corrections, ten impact cases, five generalization cases, and benchmark gates. Prior checks and the target tree remain evidence at their original revision.
