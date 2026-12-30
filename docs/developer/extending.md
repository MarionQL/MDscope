# Extend MDscope

```mermaid
flowchart LR
    E[Estimator contract] --> O[Options and binding]
    O --> K[Frame evidence producer]
    K --> A[Saved inference adapter]
    A --> C[Composition compatibility]
    C --> R[Shared reporting and receipts]
```

| Change | Edit | Verify |
|---|---|---|
| An approved estimator | [Measurement and evidence roles](../../src/mdscope/contracts/measurements.py), [YAML options](../../src/mdscope/config/options.py), the owning analysis and execution route | Independent numerical oracle, exact binding and recovery, reviewed meaning and limitations |
| Saved inference | [Dispatch](../../src/mdscope/statistics/dispatch.py) and the owning statistics module | Estimand, temporal dependence, replica support, contrast direction and bounded reads |
| Figure composition | [Reporting contracts](../../src/mdscope/contracts/reporting.py) and the owning renderer in [reporting](../../src/mdscope/reporting) | Actual saved fixture, exact exports, page admission and legible support indicators |

Update the manual and regenerate the references. Reuse the existing scientific identity, evidence transaction, inference policy and shared layout interfaces.

## Where each family lives

A family is the first level of `analyses.<family>.<estimator>.<run>`. Each row lists the code that every estimator of that family passes through. The columns are in the order a run moves through them. Its options come from the one option authority, [`config/options.py`](../../src/mdscope/config/options.py) (`ANALYSES`). Its expander in [`config/runs.py`](../../src/mdscope/config/runs.py) turns runs into canonical requests. The frame producer is built by `build_observers` in [`pipeline/observers.py`](../../src/mdscope/pipeline/observers.py). Saved inference routes through `ADAPTERS` in [`statistics/dispatch.py`](../../src/mdscope/statistics/dispatch.py).

| Family | Expander | Frame producer | Saved inference |
|---|---|---|---|
| `membrane` | `_membrane_requests` | [`analyses/membrane.py`](../../src/mdscope/analyses/membrane.py) | [`statistics/membrane.py`](../../src/mdscope/statistics/membrane.py); APL in [`statistics/dispatch.py`](../../src/mdscope/statistics/dispatch.py) |
| `geometry` | `_geometry_requests` | [`analyses/geometry.py`](../../src/mdscope/analyses/geometry.py) | [`statistics/framewise.py`](../../src/mdscope/statistics/framewise.py) |
| `structure` | `_structure_requests` | [`analyses/structure/`](../../src/mdscope/analyses/structure) | [`statistics/framewise.py`](../../src/mdscope/statistics/framewise.py), [`statistics/surface.py`](../../src/mdscope/statistics/surface.py), [`statistics/rmsf.py`](../../src/mdscope/statistics/rmsf.py) |
| `displacement` | `_displacement_requests` | [`analyses/displacement.py`](../../src/mdscope/analyses/displacement.py) | [`statistics/displacement.py`](../../src/mdscope/statistics/displacement.py) |
| `distributions` | `_distribution_requests` | [`analyses/distributions/`](../../src/mdscope/analyses/distributions) | [`statistics/distributions.py`](../../src/mdscope/statistics/distributions.py) |
| `contacts` | `_contact_requests` | [`analyses/contacts/`](../../src/mdscope/analyses/contacts) | [`statistics/pairwise.py`](../../src/mdscope/statistics/pairwise.py), [`statistics/composition.py`](../../src/mdscope/statistics/composition.py) |
| `hydrogen_bonds` | `_contact_requests` with `"hydrogen_bonds"` | [`analyses/hydrogen_bonds.py`](../../src/mdscope/analyses/hydrogen_bonds.py) with the contact reductions | [`statistics/pairwise.py`](../../src/mdscope/statistics/pairwise.py) |
| `derived` | `_derived_requests` (expanded last) | none: reducers over saved parents in [`analyses/derived.py`](../../src/mdscope/analyses/derived.py) | [`statistics/derived.py`](../../src/mdscope/statistics/derived.py) |

`hydrogen_bonds` holds the H-bond variants of `connected_partner_fraction` and `shared_entity_bridge_occupancy`, which share their estimator IDs with `contacts`. The family of a request is recovered from its `chemistry` criterion by `measurement_path`. Publication routes a measurement by its evidence role and grouping in [`reporting/selection.py`](../../src/mdscope/reporting/selection.py); a new estimator needs no reporting change unless its shape is new.

## Add an approved estimator

1. Define it in [`contracts/measurements.py`](../../src/mdscope/contracts/measurements.py): its ID, family, evidence roles, grouping and publication capabilities.
2. Declare its options under its family in `ANALYSES` ([`config/options.py`](../../src/mdscope/config/options.py)). Required scientific choices stay required. A default needs a scientific justification.
3. Expand its runs in the family's expander ([`config/runs.py`](../../src/mdscope/config/runs.py)). Validate options there and refuse invalid combinations by name. Every option that changes the measurement must reach the request's criteria or selections, so it changes identity.
4. Add the frame producer to the family's analysis module and construct it in `build_observers`. A producer reads only the frame view it is given and writes no files. Size large work from the shared `core.resources.Allowance` it receives, not from a per-run option: `reserve` tables kept for the stream before building them, claim the smallest unit of per-frame work you cannot divide with `require_batch` (it may use whatever the tables and retained rows do not hold), size divisible chunks when they run from `allowance.scratch(fixed)` (capped at `SCRATCH_CAP`, beyond which batching buys no speed), check what a frame accumulates against `allowance.spare`, and report `frame_bytes` for rows retained until a flush (the stream flushes as often as all producers together require). Refuse only work that cannot be divided, with `allowance.refuse`. A producer whose stored rows per frame are large reports `stripe_frames`, the frames one evidence stripe holds; that format limit is independent of memory, and the stream refuses a longer chunk before reading any frame. A fitted estimator reads only its fit's sites and its own atoms (see `_fitted_view` in [`pipeline/streaming.py`](../../src/mdscope/pipeline/streaming.py)).
5. Route saved inference: add the estimator to `ADAPTERS`, or to the pairwise terms, and implement any new estimand in the owning statistics module. Inference reads saved evidence only.
6. Add the estimator and every option to [`examples/reference.yaml`](../../examples/reference.yaml), explaining how each value affects the result, and run `python scripts/generate_docs.py --write`, which refuses an option the file does not show. [`tests/integration/test_complete_catalog.py`](../../tests/integration/test_complete_catalog.py) executes that example's analyses end to end and fails if any estimator is missing from it.
7. Write an independent numerical oracle in `tests/analyses/` and a saved-inference test in `tests/statistics/`, and describe the meaning and limitations in [`docs/science/measurements.md`](../science/measurements.md).

## Add an option to an existing estimator

Declare it in `ANALYSES`, read it in the expander, and decide whether it is scientific (it enters the request's criteria and so its identity) or a resource or presentation setting (it does not). Show and explain it in [`examples/reference.yaml`](../../examples/reference.yaml), then regenerate the references. Then add one test that a changed value changes the fingerprint, or that it does not if the option is non-scientific.
