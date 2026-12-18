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

## One configuration path

| Step | Module | Owns |
|---|---|---|
| Declared options | `config/options.py` | Every key, kind, default and choice; the JSON Schema and the generated reference derive from it |
| Document check | `config/options.py::check_document` | Undeclared keys, values and removed keys with their migration messages |
| Normalization | `config/normalize.py::analysis_runs` | `@name` expansion, family defaults, fits and run names, in one pass |
| Requests | `config/runs.py` | Estimator defaults, applicability and canonical scientific identity; paths `family.estimator.run` |
| Explicit form | `config/resolution.py` | `mdscope resolve`: the explicit YAML and its receipt, built only from the steps above |
| Figure choice | `reporting/selection.py` | Baseline figures from saved result shapes, path-keyed overrides and one decision per measurement |

A new option, default or estimator is declared once in `config/options.py`. Schema, reference, examples and `resolve` follow from it. Topology census, bound atom identities, physical sampling grids and automatic distribution boundaries belong to execution receipts, never to syntax resolution: `config/runs.py` expands an automatic grid only given the study's periodic support (`core/grids.py`), which `pipeline/grids.py` scans before planning and every later command recomputes from its record. Recorded grid metadata enters through one admission (`pipeline.grids.Admission`), used by execution, replay and saved-only statistics alike. Receipts are written and read under one allowance (`pipeline.runner.RECEIPT_BYTES`): `check_grid_record` and `check_receipt` refuse, before measurement, what `read_receipt` could not admit again. Numerical policies that change what an estimator observes enter its identity as criterion values (`contracts.measurements.FACE_SPACING`, `SELECTION_CENTER`), on exactly the requests they affect.

## Working memory

The CLI detects a process allowance once. Standalone inference and publication calls use the same detector when their caller supplies no remaining allowance. `statistics/common.py` reserves retained manifests before verification and reuses the space for the largest projected stripe or manifest reload. The remainder sets the numerical tile size. A publication holds its inventory and receipts across figures. Each figure uses the remaining space for records, artists and one page. Only resource refusals permit a smaller page retry. Integrity failures still abort the generation.

## Figure layout

`reporting/prepare.py` batches compatible scalar identities and bounds the number of panels from saved windows. `reporting/layout.py` defines page dimensions and category capacity for both resource admission and drawing. `reporting/render.py` measures text, fits legends and prepares shared headings for export. Display aliases never replace saved identities. The geometry regressions in `tests/reporting/test_adaptive_layout.py` check tick and legend bounds alongside numerical export integrity.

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
    statistics --> errors
```

<!-- END GENERATED package dependencies -->
