# MDscope

MDscope measures molecular dynamics trajectories and compares independently replicated systems. Configure a study in YAML, reuse saved evidence for statistical inference, and publish figures with exact numerical exports and provenance receipts.

```mermaid
flowchart LR
    I[Topology, trajectories and YAML] --> V[Validate and plan]
    V --> E[Execute]
    E --> S[Saved evidence]
    S --> T[Statistics]
    T --> P[Publication]
```

[![Synthetic MDscope publication examples](docs/assets/figures/montage.png)](docs/science/figures.md)

```bash
python -m pip install .
mdscope catalog
```

Supports Python 3.11–3.13. Install with `.[sasa]` for SASA and configure the exact external `mkdssp` version for DSSP.

| Get started | Learn more |
|---|---|
| [Run the synthetic quickstart](docs/user/quickstart.md) | [Full manual](docs/index.md) |
| [Configure a study](docs/user/configuration.md) | [Measurements and uncertainty](docs/science/measurements.md) |
| [Publish saved results](docs/user/publication.md) | [Figure gallery](docs/science/figures.md) |
| [Contribute](CONTRIBUTING.md) | [Generated reference](docs/reference/index.md) |
