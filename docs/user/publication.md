# Publish from saved statistics

```mermaid
flowchart LR
    C[YAML: figures, systems, style] --> P[mdscope publish]
    S[Statistics manifest and exact records] --> P
    P --> F[Figures]
    P --> J[Unfiltered records.jsonl]
    P --> R[Manifest: file hashes and not_drawn diagnostics]
```

```yaml
saved_publication:
  study_label: Synthetic lattice bilayer
  formats:
    - svg
    - png
  figures:
    - measurement:
        estimator_id: density_1d
        run_id: heads
      composition: ordered_profile
```

```bash
mdscope publish study.yaml --statistics results/statistics --output figures-v2
```

Select a named measurement and a [compatible composition](../reference/figures.md). Use the same scientific configuration that produced the statistics. Label, color, output format and style changes can reuse the exact statistics. Scalar and structural publication also match configured scientific identities.

Use `manifest.json` to identify requested records, rendered artifacts and explicit `not_drawn` reasons. The numerical export retains the complete input records even when a panel is ineligible. See [figure interpretation and gallery](../science/figures.md).
