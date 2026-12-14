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

Before planning, `execute` resolves automatic distribution grids once for the whole study: it reads the cell of every sampled frame of every configured replica (XTC cells from the 52-byte frame headers, without decompressing coordinates; other formats one decoded pass). Axis-aligned cells are evaluated in batches, at a few microseconds per frame; each distinct sheared or triclinic cell builds the kernels' full cell factorizations, at roughly a millisecond, whatever `--system` selects, and records the supports, limiting replicas and exact edges in every executed replica's `inputs.json`. A later or resumed execution reuses a recorded support while the trajectory's content, the frames and the policy are unchanged, so it scans nothing and resolves the same grid; system-by-system and combined execution produce the same evidence. `statistics` recomputes the grids from the receipts and refuses receipts that disagree or do not recompute, and records them for `publish`; neither reads a trajectory. The input receipts are trusted local records, like the digests they also hold: keep them with the evidence.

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

The runner processes replicas within a system serially. Use unique outputs and disjoint input sidecar ownership for parallel system tasks. With automatic distribution grids, each task's preflight also reads every other system's cells (and hashes any trajectory no receipt attests yet), so parallel tasks resolve the same grids; opening another system's XTC lets MDAnalysis create its missing offset sidecar, under MDAnalysis's own file lock. Where sidecar ownership must stay disjoint, give the grids explicit boundaries or create the sidecars before dispatch. For ARC, follow the [qualification procedure](../../scripts/qualification/README.md).
