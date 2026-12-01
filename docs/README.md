# Documentation

**Start:** [Installation and CLI](../README.md) · [Synthetic quickstart](quickstart.md) · [Full SDC4 YAML](../synd4_full_mechanisms.yaml)

| Goal | Read |
|---|---|
| Run/restart/finalize, Slurm, saved outputs | [Workflows](workflows.md) |
| Configure analyses, runs, plots and statistics | [Configuration](configuration.md) |
| Understand observables, assumptions and output tables | [Analyses](analyses.md) |
| Figure organization, publication and visual validation | [Figure guide](developer/figure-organization.md) |
| Independent mechanism estimators and numerical reuse | [Mechanism contracts](developer/mechanism-decomposition.md) |
| Package layout, ownership, execution and recovery | [Architecture](developer/architecture.md) · [ADR-0002](developer/adr/0002-evidence-first-architecture.md) |
| Preserve units, PBC and numerical meaning | [Scientific contracts](developer/scientific-contracts.md) |
| Saved-data evidence, categories and recovery | [Evidence synthesis](developer/evidence-synthesis.md) |
| Scientific caveats, unverified claims and test coverage | [Scientific audit](developer/scientific-audit.md) |
| Validate SDC4 fixtures and release evidence | [SDC4 fixtures](developer/sdc4-fixtures.md) · [Release checklist](developer/release-validation.md) |
| Contribute or refactor | [Contributing](developer/contributing.md) · [Check policy](developer/check-policy.md) |
| Configure Studio | [Studio](studio.md) |

Generated implementation references: `python scripts/architecture_map.py --output /tmp/mdscope-architecture` and `python scripts/check_config_contracts.py --output /tmp/mdscope-config-reference`. Both are available as CI artifacts; do not commit copies of the generated inventories.

These are the maintained guides; each fact has one home. Live priorities are the [open issues](https://github.com/MarionQL/MDscope/issues); past reviews and implementation history are in Git history and closed issues.
