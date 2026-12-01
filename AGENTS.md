# MDscope agent guide

Read the guides relevant to the change:

| Task | Source of truth |
|---|---|
| Scope, modularity, GitHub Flow, reviews | [Contributing](docs/developer/contributing.md) |
| Ownership, execution, recovery | [Architecture](docs/developer/architecture.md) |
| Architecture decisions and compatibility gates | [ADR-0002](docs/developer/adr/0002-evidence-first-architecture.md) |
| Coordinates, PBC, units, identities, estimators | [Scientific contracts](docs/developer/scientific-contracts.md) |
| Saved-data inference, evidence and reuse | [Evidence synthesis](docs/developer/evidence-synthesis.md) |
| Independent mechanism measurements and migration | [Mechanism contracts](docs/developer/mechanism-decomposition.md) |
| Known scientific limits and verification gaps | [Scientific audit](docs/developer/scientific-audit.md) |
| Checks, commands and evidence reuse | [Check policy](docs/developer/check-policy.md) |
| SDC4 numerical references | [SDC4 fixtures](docs/developer/sdc4-fixtures.md) |
| Generalization with SDC4 compatibility | [YAML contract](docs/configuration.md#yaml-contract-for-generalization) |
| User settings and execution | [Configuration](docs/configuration.md) · [Analyses](docs/analyses.md) · [Workflows](docs/workflows.md) |

## Delivery

- Complete the authorized milestone across implementation, integration, tests and issue tracking. Small commits are review units, not stopping points.
- Stop for a real blocker or user decision, not an arbitrary patch size or number of passing tests.
- Use a focused branch and PR; do not commit directly to `main`.
- Report executed evidence, failures, skips and production limits. Numerical agreement does not establish physical interpretation or convergence.

## Efficient execution and documentation

- Inspect active branches, PRs and prior validation before starting; resume incomplete work instead of repeating completed investigations.
- Reuse existing environments, pinned assets, fixtures and relevant evidence. Batch coherent changes; avoid repeated installs, repository-wide scans, redundant narration and speculative refactoring.
- Run focused local checks under the [check policy](docs/developer/check-policy.md); delegate the full matrix to CI. Push tested coherent changes and report the exact revision and pending checks without waiting for hosted CI. Never weaken a scientific or recovery gate to save time.
- Before every PR, review the applicable architecture, implementation, configuration, output and scientific documentation against changed behavior. Update affected sections in the same PR, or explain why no documentation changes are needed. Preserve migration/recalculation requirements and unresolved scientific limitations.
- Regenerate the existing architecture diagram with `python scripts/architecture_map.py --write-docs` after dependency changes; use `--check-docs` to verify it. Use generated catalogs and static source inspection for mechanically derivable facts; do not maintain parallel inventories by hand.
- Write concise docstrings for non-obvious scientific estimators, public contracts and execution/recovery boundaries. Explain units, populations, assumptions, missingness and side effects when relevant; do not paraphrase signatures or bulk-add boilerplate. Use `documentation_review.json` in the generated architecture artifact to prioritize gaps; inspect actual implementations before writing scientific descriptions.
