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

## Coordinate phases of one stream

`pipeline/streaming.py` reads a replica's trajectory once. Each observer declares the coordinates it reads (`coordinate_role`, checked against `contracts/measurements.py`):

| Phase | Frames | Coordinates |
|---|---|---|
| `source` | Sampled | The stored frame, read-only, with its cell |
| `fitted` | Sampled | One view per fit and site set, built from the source frame: sites made whole (`core/periodic.py::RECONSTRUCTION`), then superposed by its fit's transform, computed once per fit and frame from the source frame. No view starts from another's result |
| `native_source` | Every stored frame from the first sampled frame to the last | The source frame, for displacement only (`analyses/displacement.py`); each stored frame is wrapped into its own primary cell and steps are minimum images in the destination cell (`DISPLACEMENT_RECONSTRUCTION`) and sampled frames receive the summed increments |

Only when a `native_source` observer exists does `_native` iterate the stored frames; otherwise the reader is indexed at the sampled frames. A resumed stream seeds the displacement source at the previous sampled frame, so checkpoints hold no floating-point state; a stored time that does not strictly increase breaks displacement continuity instead of stopping the stream. Periodic geometry has one owner, `core/periodic.py::PeriodicCell` (`wrap`, `minimum_image`, the narrowest width); kernels derive periodicity from the recorded cell and never from a configuration switch.

## Saved evidence

One generation is one measurement of one replica: `manifest.json` and `evidence.pack` (`core/evidence_io.py`). A part is one (role, group) over one stripe of frames, or that stripe's shared time grid. The pack holds the encoded parts end to end; the manifest gives each part's offset, size, digest of the encoded bytes and digest of the decoded rows. Readers fetch and verify the ranges they project, never the whole pack. `scientific_id` covers what the rows mean and hold; `physical_id` also covers the encoding, stripes and offsets. Version 2 generations, one file per part, are read but no longer written.

## Working memory

`core/resources.py` is the only memory authority: `Allowance.detect` resolves the process allowance once per command (`execute` per replica) from the detected limits and the optional top-level `memory`, and `MemoryLimitError` names an indivisible unit that cannot fit. Standalone inference and publication calls use the same detector when their caller supplies no remaining allowance (`available_bytes`). Each persistent structure is charged once, by the code that keeps it: `pipeline.runner.saved_sources` charges the bindings its sources keep (`binding_retained_bytes`), and `statistics.common.admit_inputs` the whole manifests inference keeps, then the largest projected stripe or manifest reload, which every read reuses in turn. The remainder sets the numerical tile size, capped where wider tiles buy nothing. A publication holds its inventory and receipts across figures; each figure uses the remaining space for records, artists and one page. Only a resource refusal permits a smaller page or, for an automatic scalar group, one page per member; integrity failures still abort the generation. Retired configuration keys and their migration are declared once (`config.options.RETIRED_KEYS`).

## Figure layout

`reporting/prepare.py` batches compatible scalar identities and bounds the number of panels from saved windows. `reporting/layout.py` defines page dimensions and category capacity for both resource admission and drawing. `reporting/render.py` measures text, fits legends and prepares shared headings for export. Display aliases never replace saved identities. The geometry regressions in `tests/reporting/test_adaptive_layout.py` check tick and legend bounds alongside numerical export integrity.

## Searchable source map

**[Open the source map](https://marionql.github.io/MDscope/)**: a graph of how all modules import each other and all functions call each other. Each module, class and function also has its own entry with its signature, docstring, callers and calls. Calls are resolved statically, so a function without a listed caller may still be used.

The [source map workflow](https://github.com/MarionQL/MDscope/actions/workflows/source-map.yml) publishes it again whenever the source changes on `main`. For a branch, open `architecture.html` from the workflow's run, or build it with `python scripts/architecture_map.py --output architecture-map`.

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
    pipeline --> analyses
    pipeline --> config
    reporting --> config
    statistics --> analyses
    statistics --> errors
```

<!-- END GENERATED package dependencies -->
