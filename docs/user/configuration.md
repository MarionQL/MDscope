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
| Publication | `publication` draws a baseline figure for every measurement; `publication.figures.<family.estimator.run>` overrides one. |

```mermaid
flowchart LR
    S[System or condition] --> R1[Independent replica 1]
    S --> R2[Independent replica 2]
    R1 --> F1[Ordered frames]
    R2 --> F2[Ordered frames]
```

| Example | Use |
|---|---|
| [Starter](../../examples/starter.yaml) | One active Cα RMSD run, with optional analyses commented out |
| [Complete catalog example](../../examples/estimator_reference.yaml) | Schema and planning coverage for every estimator |
| [Domain-specific examples](../../examples) | Patterns for soluble proteins, oligomers and membranes |

Replace paths, molecule counts and selectors. Use `mdscope validate study.yaml --bind` to check selections against the configured topologies. Use the [option reference](../reference/configuration.md) for omitted defaults.

### Associate the schema

Generate the schema beside your study YAML.

```bash
mdscope schema > mdscope.schema.json
```

With the YAML extension in VS Code, add this comment as the first line of `study.yaml`. The path is relative to that file.

```yaml
# yaml-language-server: $schema=./mdscope.schema.json
```

The schema supplies field and choice completion. Bound validation also checks molecular correspondence and population counts.

### DSSP backend version

Omit `backend_version` from enabled DSSP runs to discover the installed version automatically. Remove illustrative version pins when adapting templates.

```bash
mdscope resolve study.yaml --output study.resolved.yaml
```

The command writes a new YAML beside the original, preserving relative paths and the exact version in each active DSSP request. It never replaces an existing file. Keep your commented original for editing and the resolved YAML for execution, saved statistics and publication.

| Configuration | Behavior |
|---|---|
| Omitted version | Resolve using the installed `mkdssp` executable |
| Explicit version | Preserve the pin; check it when producing DSSP evidence |
| Disabled DSSP run | No discovery needed |
| Saved-only statistics and publication | Use the resolved or explicitly pinned YAML; no executable discovery |

Validation and planning can discover omitted versions for inspection. Execution requires the resolved pin to avoid an ambiguous saved scientific identity. If the backend changes, create a new compatible study generation rather than mixing versions.
