# Architecture

```text
src/mdscope/
  config/       YAML options and canonical request expansion
  contracts/    Measurement, evidence, statistics and figure contracts
  core/         Molecular identities, binding and evidence I/O
  analyses/     Frame-level scientific kernels
  pipeline/     Input admission, execution and replay
  statistics/   Saved reductions and uncertainty
  reporting/    Figure admission, layout and publication
```

| Boundary | Canonical ownership |
|---|---|
| YAML → request | Option schema and resolved scientific identity |
| Request → evidence | Topology/time binding, input receipts and immutable evidence transaction |
| Evidence → statistics | Adapter dispatch, independent replicas, matched support and resampling policy |
| Statistics → publication | Exact records, compatible composition, shared style and artifact receipts |

## Package dependencies

<!-- BEGIN GENERATED package dependencies; regenerate with: python scripts/architecture_map.py --write-docs -->
```mermaid
flowchart TD
    analyses["analyses/"]
    cli["cli.py"]
    config["config/"]
    contracts["contracts/"]
    core["core/"]
    errors["errors.py"]
    pipeline["pipeline/"]
    reporting["reporting/"]
    statistics["statistics/"]
    analyses --> core
    cli -.-> pipeline
    cli -.-> reporting
    cli -.-> statistics
    config --> core
    config --> errors
    core --> contracts
    pipeline -.-> analyses
    pipeline --> config
    reporting --> config
    statistics --> analyses
```

<!-- END GENERATED package dependencies -->
