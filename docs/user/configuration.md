# Configure a study

```mermaid
flowchart LR
    Y[Study YAML] --> S[systems → replicas → source files]
    Y --> B[populations, selections, frames, fits]
    Y --> A[analyses → family → estimator → named run]
    Y --> I[statistics → window, support, named contrasts]
    Y --> P[publication → baseline figures and overrides]
    Y --> E[execution → chunks; optional memory]
```

The smallest study names one system, its replicas and one measurement:

```yaml
systems:
  control:
    topology: inputs/control.pdb
    replicas:
      r1: {trajectory: inputs/control-r1.xtc}
      r2: {trajectory: inputs/control-r2.xtc}
fits:
  chain_a_ca: {selection: chainID A and name CA}
analyses:
  structure:
    rmsd:
      backbone: {selection: chainID A and name CA, fit: chain_a_ca}
```

| Setting | What to specify |
|---|---|
| `output` | Results directory, relative to the YAML file (default `mdscope_results`). |
| `systems` | Stable system names. A system names its topology, or each replica names its own; `composition` optionally asserts population counts against the census each topology binds. `label` and `color` are presentation only. |
| Replicas | Independent simulations under `systems.<name>.replicas`. Each has a trajectory and may override the topology and `fit_references`. The trajectory is the production trajectory as written by the engine, with its own periodic images; displacement is reconstructed from it (no separately unwrapped or processed copy). A replica topology may hold different numbers of molecules that no population names (for example bulk water or ions), or of a population its system declares `replica_specific`, and a different atom order. |
| `populations` | One anchor atom per molecule of each species. A molecule type is its canonical bonded graph (atom names, residue names and the types, elements, masses and charges the topology provides, bonds and anchor), whatever order the topology writes atoms, residues or bonds in; the file's exact bytes are a separate identity. The canonical order is found by an exact, bounded search; a molecule whose equivalence cannot be established within that bound is refused (no molecule type of the pinned membrane topologies comes near it). A count of zero under `composition` declares an absent species. Every replica of a system must bind the same molecule type of every configured population, and the same count unless the system declares the population `replica_specific` (`composition: {SOL: replica_specific}`): solvent or ions that legitimately differ between independently prepared replicas. Such a population must be present in every replica, and each replica keeps its own count. A measurement whose groups or denominators count it (its eligible molecules, such as a per-molecular-type SASA of the water) still compares only replicas that bind equal counts, and is refused otherwise; one that only uses it as partners (water as a contact partner, say) is compared. Nothing is inferred from residue names. |
| `selections` | A named library of MDAnalysis expressions. Any atom-selection option, fit selection or population anchor may be the quoted reference `"@name"`; references are expanded before identity, so renaming one changes nothing. |
| `analyses` | `family.estimator.run` (for example `contacts.contact_occupancy.dimer`). Run names are part of each measurement's identity and its path. A family's `defaults` fill options its runs omit: run > family default > estimator default. |
| `frames` | Source-frame indices (`unit: frame`, the default) or physical time (`unit: ps` or `ns`), with an exclusive `stop` and a `stride`. Physical times are resolved per replica on stored trajectory timestamps; see [physical-time sampling](#physical-time-sampling). |
| `fits` | Named alignments `{selection, reference}`. Each RMSD and RMSF run names one with `fit: <name>`. Reference precedence: `replicas.<r>.fit_references.<name>` > `fits.<name>.reference` > topology coordinates. |
| Bins | Omit them: density and RDF grids are resolved from the trajectories' cells at the estimator's default width. `bins` sets the width or explicit boundaries, `edges_A` explicit (also nonuniform) edges; never both. See [distribution grids](#distribution-grids). |
| `publication` | Draws a baseline figure for every measurement. `publication.figures.<family.estimator.run>` overrides one. See [publication](publication.md). |

```mermaid
flowchart LR
    S[System] --> R1[Independent replica 1]
    S --> R2[Independent replica 2]
    R1 --> F1[Ordered frames]
    R2 --> F2[Ordered frames]
```

## Physical-time sampling

With `frames: {unit: ps | ns, start, stop, stride}`, each replica's sample is resolved on the timestamps its trajectory stores, and `ns` is the same request as the equivalent `ps`. The first sampled frame is the first whose recorded time is at or after `start`; frames at or after `stop` are excluded; the stride must be an exact whole number of stored intervals.

Stored times are not compared within a fixed tolerance. XTC files store single-precision times, which at 1 μs are known only to about ±0.03 ps. MDscope rebuilds the exact decimal grid (`first + k × interval`, with the fewest decimal digits) that every stored time of the window agrees with at its precision, and compares the bounds and stride with that grid exactly. It refuses rather than rounds:

- times closer together than their stored precision, or not on one regular grid;
- times that fit two equally short grids;
- a `start` or `stop` within a stored time's precision that is not its recorded time (it cannot be placed before or after that frame);
- a stride that is not a whole number of intervals.

Reading the timestamps is the only trajectory access planning adds, and only for physical sampling. XTC times are read from the frame headers at MDAnalysis' frame offsets, without decoding coordinates. Other formats need one extra pass that decodes every frame once, which `execute` discloses. Reading and resolving the times peaks at about 57 bytes per stored frame. Before anything is read, a trajectory is admitted at 96 bytes per frame within a 512 MiB timestamp bound (about 5.6 million stored frames); a longer one is refused, with frame-index sampling suggested instead. The bound covers what MDscope itself allocates to read and resolve timestamps once the trajectory reader is open, not what the reader library allocates to open the file (for example its frame offsets). The resolution is kept, so a replay of unchanged inputs reads nothing. `plan` and `validate --bind` never open a trajectory.

Frame-index sampling stays available for input that is refused. `execute` prints each replica's resolution; the exact grid is recorded in `inputs.json`, with the stored times of the window's edges: the frame before the first included frame, the first and last included frames, and the first excluded frame. Every stored time is compared at its own precision (single precision: half a float32 spacing at that time) during resolution, while streaming, in published evidence and when an interrupted run is recovered. Before a saved resolution is reused, nothing it records is trusted on its own: the frame step must follow from the requested stride and the recorded interval, the storage must be one the trajectory format allows (XTC: single precision), the attested trajectory time receipt must be well formed, its first and last times must lie on the grid, and the recorded edges must reproduce the selection the request makes, so a window cannot be widened or narrowed while keeping its old frames. Every saved sample's source frame and stored time, and every committed part of an interrupted run, must then match the resolution, or the inputs are refused without writes. Without rereading the trajectory, MDscope cannot establish the stored times of frames it did not sample, nor which of several agreeing decimal grids they would select; it trusts the time receipt and edges as recorded, and a deliberate rewrite of every receipt and digest is outside what it detects. Remove `inputs.json` to resolve again from the trajectory.

## Distribution grids

Density and RDF grids need no boundaries. From the least to the most specified:

| Configuration | Grid |
|---|---|
| no `bins`, no `edges_A` | automatic boundaries at the default width: `density_1d` 1 Å, `density_2d` and `density_3d` 2 Å, `rdf` 0.1 Å from 0 Å |
| `bins: {width: 1}` | automatic boundaries at that width |
| `bins: {extent: 20, width: 1}` | −20 to +20 Å on every axis about the grid origin |
| `bins: {x: {start: -10, stop: 30, width: 0.5}}` | one axis's own boundaries and width; other axes follow the shared settings |
| `edges_A: [[-20, -5, 0, 5, 20]]` | explicit edges, also nonuniform (advanced) |

Axes are named: the density axis in 1D, `x` and `y` in 2D, `x`, `y` and `z` in 3D. An axis's own `width` or `extent` overrides the shared one; an axis with `start` and `stop` (both, and without `extent`) is explicit. An RDF's `bins` are `{start, stop, width}` with `start` 0 by default; an omitted `stop` is automatic. Combining `bins` with `edges_A`, giving `start` without `stop`, or `start`/`stop` with `extent` is refused. A grid rotated in the plane (`direction_xy`, `domain_pair`) is automatic on both axes or on neither.

```yaml
analyses:
  distributions:
    density_1d:
      profile: {population: name P, reference: membrane, membrane: name P}        # automatic, 1 Å
    density_2d:
      lateral: {population: resname CHOL, bins: {width: 1}}                       # automatic, 1 Å
    density_3d:
      hydration: {population: resname SOL and name OW, reference: selection,
                  center: "@protein", bins: {extent: 20, width: 2}}              # −20…20 Å about the protein
    rdf:
      water: {target: "@protein", partner: resname SOL and name OW, reference: bulk}   # 0 Å to the automatic cutoff
      water_20A: {target: "@protein", partner: resname SOL and name OW, reference: bulk,
                  bins: {stop: 20, width: 0.2}}
```

**Automatic boundaries.** `mdscope execute` resolves every automatic axis once for the whole study, before it measures anything, from the sampled frames of every configured system and replica (also those `--system` does not select): never per replica, and never from the topology's box or the first frame alone. Each axis is ±n × width about the grid origin, with the largest n whose bins lie inside the smallest cell that any sampled frame offers:

- 1D: half the periodic face spacing along the density axis (unsheared triclinic faces included);
- 2D and 3D: half the orthorhombic cell length of each axis (only orthorhombic frames are measured);
- a grid turned by `direction_xy` onto a cell axis (`[0, 1]`, `[-1, 0]`, …): each axis keeps the half-length of the cell axis it runs along; along any other fixed direction the grid is square and its corners stay inside both cell axes; one turned by `domain_pair` every frame is square too, half the narrower cell length / √2. A square grid is a conservative bound, valid at every orientation;
- RDF, `reference: bulk`: the largest `start + k × width` below both 15 Å and the radius the periodic pair search admits in every sampled cell (just under half the narrowest cell width);
- RDF, `reference: aqueous`: the same over the orthorhombic cells alone, since an aqueous slab is measured in no other, so a smaller sheared frame does not narrow it. This is conservative: orthorhombic cells too thin for the slab, which measure no frame, still count. Every replica needs an orthorhombic cell thicker than the slab (`2 × half_width_A` along `axis`).

These are cell-level limits: a frame's cell alone decides them. Whether a measured frame is then observed can still depend on its coordinates (the RDF search's guard band, the membrane's periodic center), which only measurement reads.

Boundaries are rounded inward, so the width is kept exactly and no automatic bin extends beyond any sampled cell. Coverage is decided by the same test that measurement applies to each frame, on the same cell lengths and face spacings: half of a 60 Å cell holds exactly 30 bins of 1 Å (the face-spacing policy in the measurement reference; 1D and membrane-referenced densities measured under the earlier rule have other identities and are measured again). Resolved boundaries are exact decimals of the width (29 bins of 1.36 Å reach ±39.44 Å); a width written with so many digits that a boundary cannot be stored exactly is refused, never rounded. A resolved grid is the same measurement, with the same identity, as the same edges written explicitly. Changing the width, the frames or a trajectory can change the grid; existing evidence for the previous grid is then refused and left in place, as for any changed setting. Grids that no cell could support (an automatic RDF whose first shell ends beyond 15 Å, a square rotated grid with one explicit axis) are refused before any trajectory is read. Two limits bound a grid's size, both checked before anything is allocated: one evidence row holds at most 1 MiB whatever the memory (choose a coarser `bins.width`, a smaller `bins.extent` or explicit boundaries), and the grid and one frame's histogram work must fit the process memory allowance (run with more memory, or use fewer bins). A long `trajectory.chunk_frames` over a fine grid can also exceed the frames one stored evidence stripe holds; it is refused before any frame is read, naming the largest chunk that fits. MDscope never coarsens a grid on its own.

Explicit boundaries are measured as written. A bin outside a frame's cell is reported as unsupported in that frame (an invalid denominator), never resized.

**Pinning a figure.** `mdscope plan` lists an automatic run as `auto grid`: its configured identity is a placeholder, never a measurement's. After execution each input receipt records the resolved run's `scientific_id` under `grids.runs`; `publication.figures.<path>.scientific_id` may pin that identity (or be omitted). Publication checks it against the grid the statistics generation was measured on and refuses a placeholder or a stale identity.

**Selection-centered density.** `reference: selection` with `center: <selection>` places the grid origin, in every frame, at the geometric center of that selection's coherent periodic image, so a protein that crosses a box face is centered correctly. A selection spread over half a period or more has no unique image; its frame is reported as missing. The grid follows the selection's translation only: it never rotates, so a turning protein smears its surroundings in the map. The `center` selection and the measured `population` are independent; `center` is used only with `reference: selection`.

## Examples at three levels

| Level | Example | Use |
|---|---|---|
| Minimal | [Starter](../../examples/starter.yaml) | One active Cα RMSD run, with optional analyses commented out |
| Realistic | [Membrane composition](../../examples/membrane_composition.yaml), [syndecan-4 and glycolipids](../../examples/sdc4_glycolipids.yaml), [oligomer interface](../../examples/oligomer_interface.yaml), [soluble PDZ](../../examples/soluble_pdz.yaml) | Domain studies with named selections, family defaults, several fits and publication overrides |
| Complete | [Every estimator](../../examples/estimator_reference.yaml) and its [explicit form](../../examples/estimator_reference.explicit.yaml) | Every estimator, then the same study with every selection expanded and every default stated |

Replace paths, molecule counts and selectors. Use `mdscope validate study.yaml --bind` to check selections against the configured topologies. Use the [option reference](../reference/configuration.md) for omitted defaults.

## Resolve the explicit form

```bash
mdscope resolve study.yaml --output study.explicit.yaml --receipt study.resolution.json
```

`resolve` writes a new YAML beside the original that requests exactly the same measurements. In that YAML:

- every `"@name"` reference is expanded and `selections` is dropped;
- family `defaults` are written into the runs that take them;
- every omitted option with a declared default is stated where the run uses it;
- omitted DSSP backend versions are pinned.

The optional receipt records:

- every measurement's path, scientific identity, options and dependencies;
- where each option came from: the run, a family default or an estimator default;
- each fit's reference per replica, and where that reference came from;
- the DSSP pins and the canonical sampling request.

Neither file can replace an existing file, and nothing is written unless the explicit form requests the same measurements. Resolution reads no topology or trajectory. The topology census, bound atom identities and physical sampling grids are recorded in each replica's `inputs.json` by `validate --bind` and `execute`. The explicit form reuses its source's evidence and statistics unchanged.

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
mdscope resolve study.yaml --output study.explicit.yaml
```

The explicit YAML keeps relative paths and records the exact version in each active DSSP request. Keep your commented original for editing, and the explicit YAML for execution, saved statistics and publication.

| Configuration | Behavior |
|---|---|
| Omitted version | Resolve using the installed `mkdssp` executable |
| Explicit version | Preserve the pin; check it when producing DSSP evidence |
| Disabled DSSP run | No discovery needed |
| Saved-only statistics and publication | Use the resolved or explicitly pinned YAML; no executable discovery |

Validation and planning can discover omitted versions for inspection. Execution requires the resolved pin to avoid an ambiguous saved scientific identity. If the backend changes, create a new compatible study generation rather than mixing versions.
