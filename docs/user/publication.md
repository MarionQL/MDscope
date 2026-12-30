# Publish from saved statistics

```mermaid
flowchart LR
    C[YAML: publication] --> P[mdscope publish]
    S[Statistics manifest and exact records] --> P
    P --> F[Baseline and requested figures]
    P --> J[Unfiltered records.jsonl]
    P --> R[Manifest: file hashes and one disposition per measurement]
```

The smallest publication section draws one baseline figure for every configured measurement:

```yaml
publication:
  formats: [svg, png]
```

```bash
mdscope publish study.yaml --statistics results/statistics --output figures-v2
```

The baseline figure follows the saved result shape:

| Saved results | Baseline figure |
|---|---|
| RMSF, SASA and burial profiles | `structural_profile` |
| Pair contact, H-bond and episode estimates (with their occupancy screen), and feature-pair correlations | `pair_atlas` |
| Coordination and unique H-bonded partner estimates grouped without a `union` axis (with their occupancy screen) | `pair_atlas`, or `category_estimates` where the estimator has no pair view |
| Residue sequence profiles | `sequence_profile` |
| One value per group, without an occupancy screen | `scalar_forest` |
| Discrete groups such as lipid type and leaflet | `category_estimates` |
| Other ordered axes | the axis's default profile |

Temporal histories, such as single-origin MSD, and 3D maps are drawn only on request: a 3D map needs `slices`. `systems` defaults to every configured system, with labels and colors from `systems.<name>`. A system without a `color` takes the next of eight color-vision-safe defaults; past eight systems the defaults repeat, so set `color` to keep every system distinct. Each estimate is drawn in its system's color, filled with a supported interval and hollow without one; a contrast takes the color of the system its interval favors, and gray when its interval includes zero. Any subset of the systems of a complete statistics generation can be published without inferring again: figures show the selected systems' estimates, in the listed order, and only contrasts whose two systems are both selected. With one system, figures show estimates without contrasts. `contrasts` lists names from `statistics.contrasts` to draw, for example:

```yaml
publication:
  systems: [with_gm3, without_gm3]
  contrasts: [gm3_removal]
```

Omitting `contrasts` draws every saved contrast between the published systems. An unknown name, or a name whose systems are not both published, is refused. Names that label the same ordered pair draw it once. The exact numerical export always keeps every saved record, and the publication receipt lists the drawn contrasts by name. Systems may publish different residues, as oligomers of different sizes do: a figure plans only the residues and groups its published systems hold, so a compatible subset publishes normally. Residues are never matched by sequence position. If the published systems hold different residues at one position, such as GLY 2 in some and ALA 2 in others, the profile names both and is not drawn. Its baseline figure is marked unsupported, while a profile you explicitly selected stops the publication. Publish the systems that share the residue instead.

## Compare groups across systems

By default, scalar figures combine up to three groups when they share the same measurement request, coordinate, units and saved panel windows. Named compositions retain their configured membership. Set `publication.mode` to `separate` for one scalar figure per group. When labels would collide, the figure assigns short identifiers in publication order and includes the full system names on that page. These identifiers can change when the system order changes.

Category figures use fewer rows per page as the number of systems or contrasts grows, and wrap long system and group labels. Large profile legends sit beside the curves. Under a small memory allowance pages split further, never the grouping of a named composition (see [memory](#memory)).

## Override one measurement

Overrides are keyed by the measurement path `family.estimator.run`. Every other measurement keeps its baseline figure.

```yaml
publication:
  study_label: Synthetic lattice bilayer
  formats: [svg]
  figures:
    membrane.lipid_order.order: {composition: category_contrasts}   # a different composition
    geometry.endpoint_distance.span: {enabled: false}                # no figure
    structure.rmsf.backbone:                                         # two distinct figures
      - {composition: structural_profile}
      - {composition: sequence_profile}
```

`family` selects the default composition of a figure family, and family-specific options such as `connectivity` imply their family. `baseline: false` draws only the measurements named under `figures`. An optional `scientific_id` refuses statistics from a different scientific configuration. See the [composition reference](../reference/figures.md) for compatible shapes and options.

## Read the receipt

Use the same scientific configuration that produced the statistics. Label, color, format, style and figure choices reuse the exact statistics without reading trajectories or repeating inference.

`manifest.json` records:

- one final disposition per measurement, after rendering:
  - `generated`: its composition and the artifacts drawn for it;
  - `skipped`: not requested (`enabled: false`, or `baseline: false` without an override), or every figure that
    would draw it did not fit the memory allowance (`Over the memory allowance: …`, naming the bytes needed and
    available, with the remedy), with the reason;
  - `unsupported`: no figure could be drawn (an unsupported result shape, a supplementary view not requested, or a
    selected figure whose plan was ineligible or drew no records), with the planner's or renderer's reason;
- every rendered artifact with its file hash;
- `not_drawn`: every disposition other than `generated`.

`mdscope publish` prints the same dispositions, one line each, before the output directory, including any figure skipped beside the ones drawn.

## Memory

Publication uses the process memory allowance of `execute` (see [execution](execution.md#memory)) and prints it before the first read. It keeps the statistics inventory and figure plans, then reads and draws one figure at a time from the rest. Layout adapts to that space; the numbers drawn do not:

- A pair atlas is drawn in tiles of up to 24 × 24 cells and three panels; a tile whose page would not fit is split in half, again if needed.
- A category figure keeps its rows per page under a small allowance, halving them until a page fits beside its records and artists.
- An automatic scalar group that does not fit is drawn as one page per member (`…_p01`, `…_p02`). A named composition keeps exactly the grouping it was given.

The cells, values, marks and colour scales drawn are the same whatever the split, but page boundaries, the number of pages, their file names and the artifact hashes in the receipt can differ between machines with different memory. The exact export (`records.jsonl`) and the dispositions do not. A figure that does not fit even at its smallest page never stops publication: its partial pages are removed, the other figures are drawn, and it is reported, either as a `skipped` measurement with its reason or under `skipped_figures` of a `generated` one. Lower `style.dpi` or `style.size_scale`, narrow the figure, or run with more memory to draw it. Any other refusal (a record digest that differs from its receipt, statistics that change during publication, an incompatible measurement context, publication metadata that does not fit) publishes nothing.

The exported `records.jsonl` keeps every input record, even when a panel is ineligible or skipped. See [figure interpretation and gallery](../science/figures.md).
