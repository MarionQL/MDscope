# Extending MDscope

Each extension touches a small, fixed set of files. Nothing is discovered
dynamically: every capability is one explicit entry in a table that loading,
the CLI, the generated reference and the tests read. After any change to
`config/options.py`, regenerate the reference:

```bash
mdscope reference > docs/CONFIGURATION.md
python -m pytest -q tests
```

## Add an analysis (a measurement users can configure)

The estimator must already be approved in [MEASUREMENTS.md](MEASUREMENTS.md).

| Step | File | Interface |
|---|---|---|
| Estimator, units, groups, evidence roles | `contracts/measurements.py` | `EstimatorDefinition`, `_EVIDENCE_ROLES` |
| YAML keys, defaults, choices, help | `config/options.py` | an `Owner` entry in `ANALYSES`, or one more estimator in an existing owner's `estimators` |
| Request expansion and semantic checks | `config/runs.py` | `_<owner>_requests(runs)` yielding `_measurement_request(...)`; `measurement_requests` calls it |
| Frame producer | `analyses/<family>/` | an observer with `update(frame)` / `flush(grid)` |
| Observer construction | `pipeline/observers.py` | one direct call in `build_observers(plan)` |
| Saved inference route | `statistics/dispatch.py` | `ADAPTERS[estimator]`, or a reason in `UNAVAILABLE` |

`run_options` rejects keys the new estimator does not declare before the
expander runs, so the expander checks values only. The frame loop, commit,
recovery, missing-only replay, statistics generation and publication need no
change. Use deterministic synthetic fixtures with independent analytic
oracles (`tests/analyses/`).

## Add a statistical reducer (saved inference)

| Step | File | Interface |
|---|---|---|
| Reducer | `statistics/<name>.py` | `infer_<name>(request, sources, policy, *, contrast, budget_bytes)` yielding `StatisticalRecord` |
| Route | `statistics/dispatch.py` | the adapter name in `ADAPTERS` and its function in `infer_configured` |

Admit evidence with `common.admit_replicas` (exact identity, system
definitions, bound populations) and `common.common_window`; read it with the
projected `core.evidence_io.iter_evidence` within `budget_bytes`; reuse
`scalar.infer_scalar` for replica, equal-replica system and direct-contrast
records. Inference opens no trajectory. `mdscope catalog`, `plan` and
`statistics` report the new availability from the same table.

## Add a plotting composition

A composition is a visual choice for an existing saved result shape
(`categories`, `ordered`, `step`, `history`, `sequence`, `map`, `atlas`).

| Step | File | Interface |
|---|---|---|
| Declaration | `contracts/reporting.py` | `COMPOSITIONS[id] = Composition(id, "saved_publication", family, geometries, summary)`; optional `estimators=(...)` restricts it |
| Drawing | `reporting/spatial.py` | `PAGE_COMPOSITIONS[id] = generator(data: PreparedSavedFigure, systems, annotations, style)` yielding Matplotlib `Figure`s |
| Page size | `reporting/layout.py` | reuse a page function (`category_page`, `line_page`, `map_page`, `atlas_tile`, `scalar_page`, `structural_page`) and admit it with `admit_page` before allocating the `Figure`, so admission and drawing agree |

Users select it with `composition: <id>` in a `saved_publication` figure.
Configuration validation, family and shape compatibility checks
(`draws`, `saved_geometries`), `mdscope catalog`, the JSON Schema and
CONFIGURATION.md follow from `COMPOSITIONS`;
`spatial.py` refuses to import if a declared composition has no generator.
A generator receives prepared, admitted data only (`PreparedSavedFigure`:
`rows`, `ordered`, `categories`, `category_series`, `map_panels`, `scales`,
`limits`, `interpretation`); it never reads records, plans figures or infers.
No estimator, trajectory execution, evidence persistence or statistical
inference changes. `category_contrasts` is the permanent example;
`test_disposable_composition_extends_the_authority_without_touching_science`
(`tests/reporting/test_saved_profiles.py`) adds and removes one in a test and
checks that the exact export is unchanged.

## Change common aesthetics

| What | File |
|---|---|
| Defaults and validated user overrides (`dpi`, `font_size`, `small_font_size`, `line_scale`, `marker_scale`, `size_scale`) | `contracts/reporting.py`: `FigureStyle`, `STYLE_LIMITS`, `FigureStyle.rc()` |
| Page dimensions and pagination, shared by admission and drawing | `reporting/layout.py` |
| Drawing that reads the style | `reporting/render.py`, `profiles.py`, `spatial.py` |

Users set `style:` in their publication section; only the keys above are
accepted. A default change alters every figure: compare figure bytes against
the previous defaults, state the intended visual change in the PR, and keep
`records.jsonl` and statistics digests unchanged (`tests/test_cli.py`
checks this for style and composition changes). Page size and `dpi` enter
the page byte charge, so a larger style can be refused before drawing
(`lower style.dpi or style.size_scale`).
