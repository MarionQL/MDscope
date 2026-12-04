# MDscope agent guide

Read only relevant sections, then inspect implementation and tests. Expand reading when another scientific or execution contract is affected.

| Task | Start here |
|---|---|
| Add/refactor a measurement | [Adding an analysis](docs/ARCHITECTURE.md#adding-an-analysis), [estimators](docs/MEASUREMENTS.md#3-measurement-inventory) |
| Fix execution/restart | [Replica execution and recovery](docs/ARCHITECTURE.md#replica-execution-and-recovery) |
| Change figures/authoring | [Reporting and authoring](docs/ARCHITECTURE.md#reporting-and-authoring) |
| Change YAML/CLI/HPC | [Configuration](docs/USAGE.md#configuration), [workflows](docs/USAGE.md#workflows-and-saved-results) |
| Change inference/evidence | [Statistics](docs/STATISTICS.md#replicate-statistics-and-identity) |
| Validate/migrate results | [Validation](docs/VALIDATION.md#check-policy), [migration](docs/VALIDATION.md#migration-and-numerical-reuse) |
| Review design/scope | [Cohesion and scope](docs/ARCHITECTURE.md#cohesion-and-scope) |

## Delivery

- Inspect active PRs and prior evidence; resume rather than repeat. Use focused branches and PRs, not direct main commits.
- Complete the authorized milestone, integration, tests and issue tracking; stop only for a real blocker or decision.
- Reuse environments, pinned assets and valid evidence. Batch coherent changes; run targeted checks locally, delegate the full matrix to CI, and report exact revision and pending checks without waiting. Never weaken scientific or recovery gates.
- Reuse canonical implementations; avoid speculative abstractions, duplicate registries and dependencies. Preserve units, populations, coordinate frames, missingness, provenance and recovery.
- Every PR updates affected implementation, architecture, usage and scientific sections or explains why none change. Document recalculation requirements and unresolved limits. Report executed evidence, failures, skips and production limits; numerical agreement is not convergence.
- Write meaningful estimator and public/recovery docstrings, not signature paraphrases. Use the generated advisory documentation review to identify gaps.

## Deterministic inspection

```bash
python scripts/architecture_map.py --output /tmp/mdscope-architecture
python scripts/architecture_map.py --affected-tests  # advisory pytest command and reasons
python scripts/architecture_map.py --check-docs --check-links
python scripts/architecture_map.py --docs-section 'docs/STATISTICS.md#replicate-statistics-and-identity'
python scripts/check_config_contracts.py --output /tmp/mdscope-config-reference
```

Use `--docs-section FILE` to list headings, or `FILE#ANCHOR` to retrieve just that section. Use generated source locations, signatures, dependencies, documentation-review candidates, YAML schema/defaults and output plans. Regenerate the architecture diagram with `--write-docs` after dependency changes. Never commit duplicate inventories. For focused tests, follow [affected-test selection](docs/VALIDATION.md#affected-test-selection); use the full required CI matrix before merge.
