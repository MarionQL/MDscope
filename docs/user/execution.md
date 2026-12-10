# Execute and recover

```mermaid
flowchart LR
    C[Configuration] --> B[Bound requests]
    B --> T[Staged evidence and receipts]
    T --> V[Validate complete generation]
    V --> E[Committed evidence]
    E --> S[Saved inference]
    E --> R[Replay missing work]
    R --> T
    S --> P[Publication]
```

```bash
mdscope execute study.yaml
mdscope statistics study.yaml --output statistics-v1
mdscope publish study.yaml --statistics statistics-v1 --output figures-v1
```

| Changed | Start with |
|---|---|
| Inputs, sampling, fit or measurement settings | Plan and execute the new scientific requests |
| Missing evidence for a previously configured request | Run execute again on the same configuration and inputs |
| Statistics window, draw policy or contrast | Run statistics from the compatible saved evidence into a new directory |
| Figure style, format or composition | Publish from the same statistics into a new directory |

`execute` reports kept and produced evidence. Retained generations are identified by scientific settings and input receipts. An incompatible stored generation causes refusal. Preserve it and use a fresh output root for changed source inputs. Statistics and publication each require a new destination.

```mermaid
flowchart TD
    Q{Changed trajectory processing?}
    Q -->|Yes or missing evidence| E[Execute]
    Q -->|Compatible saved evidence| S{Changed inference?}
    E --> I[Statistics]
    S -->|Yes| I
    S -->|Presentation changes| P[Publish from saved statistics]
    I --> P
```

### Local and Slurm

Run one command locally, or dispatch disjoint system names under an approved allocation. Keep the same YAML and let both tasks finish before joint inference.

```bash
srun --exclusive -N1 -n1 mdscope execute study.yaml --system plain &
first=$!
srun --exclusive -N1 -n1 mdscope execute study.yaml --system enriched &
second=$!
status=0
wait "$first" || status=1
wait "$second" || status=1
if [ "$status" -eq 0 ]; then
  mdscope statistics study.yaml --output statistics-v1
fi
```

The runner processes replicas within a system serially. Use unique outputs and disjoint input sidecar ownership for parallel system tasks. For ARC, follow the [qualification procedure](../../scripts/qualification/README.md).
