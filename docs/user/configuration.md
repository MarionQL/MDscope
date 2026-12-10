# Configure a study

```mermaid
flowchart LR
    Y[Study YAML] --> S[systems → replicas → source files]
    Y --> B[populations, selections, frames, fit]
    Y --> A[analyses → owner → named runs]
    Y --> I[statistics → window, support, contrast]
    Y --> P[publication → systems, figures, style]
    Y --> E[execution → chunks and budgets]
```

| Setting | What to specify |
|---|---|
| System identity | Stable system name, chemistry and condition. Labels and colors are presentation settings. |
| Replicas | Independent simulations. Each has its own trajectory and can override the system topology, including replica-specific solvent counts. |
| Populations | One selected anchor per molecule. Declare counts, including zero for a configured absent species. |
| Named runs | Use descriptive names for distinct cutoffs, selections or other scientific settings. Names contribute to identity. |
| Frames | Select source frame indices with `frames.start`, `stop` (exclusive) and `stride`. Statistics windows refer to physical time in ps. |
| Fit | Choose corresponding atoms and an optional reference. The reference must preserve unambiguous chain, residue and atom correspondence. |
| MSD | Set the replica's validated unwrapped `msd_trajectory` with matching atoms and frame times. |
| Publication | Choose one publication section for a generation. |

```mermaid
flowchart LR
    S[System or condition] --> R1[Independent replica 1]
    S --> R2[Independent replica 2]
    R1 --> F1[Ordered frames]
    R2 --> F2[Ordered frames]
```

Check proposed selections with `mdscope plan CONFIG --bind`. View [worked templates](../../examples) and the [option reference](../reference/configuration.md). Replace all template input paths and verify selections on each topology.

Generate a JSON Schema with `mdscope schema > mdscope.schema.json` and associate it with your study YAML in a JSON Schema-capable editor. This provides field and choice completion. Use binding validation for molecular correspondence and population counts.
