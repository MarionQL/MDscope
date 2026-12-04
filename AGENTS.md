# MDscope agent guide

This branch is the clean rebuild (see [Architecture](docs/ARCHITECTURE.md)). Read only relevant sections, then inspect implementation and tests. Expand reading when another scientific or execution contract is affected.

| Task | Start here |
|---|---|
| Add a measurement producer | [Adding a measurement producer](docs/ARCHITECTURE.md#adding-a-measurement-producer), [estimators](docs/MEASUREMENTS.md#3-measurement-inventory) |
| Fix execution/restart | [Replica execution and recovery](docs/ARCHITECTURE.md#replica-execution-and-recovery) |
| Review design/scope | [Blueprint deviations](docs/ARCHITECTURE.md#blueprint-deviations), [pinned blueprint](https://github.com/MarionQL/MDscope/blob/9ea9a266f2b7737616a0be13663090772f3b4563/docs/SCIENTIFIC_REFACTOR_BLUEPRINT.md) |
| Reuse legacy numerics or reference tests | [Retained and removed components](docs/ARCHITECTURE.md#retained-and-removed-components) |

## Delivery

- Inspect active PRs and prior evidence; resume rather than repeat. Use focused branches and PRs into the rebuild branch, never direct commits.
- Complete the authorized milestone, tests and issue tracking; stop only for a real blocker or decision.
- Extract validated numerical functions and reference tests from the reference revision selectively; never copy whole legacy modules. Avoid speculative abstractions, registries, adapters, dynamic dispatch and dependencies. Preserve units, populations, coordinate frames, missingness, provenance and recovery.
- Every PR updates affected architecture and scientific documentation or explains why none change. Report executed evidence, failures, skips and limits; numerical agreement is not convergence.
- Write meaningful estimator and public/recovery docstrings, not signature paraphrases.

## Deterministic inspection

```bash
python scripts/architecture_map.py --output /tmp/mdscope-architecture
python scripts/architecture_map.py --check-docs --check-links
python scripts/architecture_map.py --docs-section 'docs/ARCHITECTURE.md#replica-execution-and-recovery'
```

Regenerate the package diagram with `--write-docs` after dependency changes. Run `python -m pytest -q tests` locally; CI runs it on Python 3.11–3.13.
