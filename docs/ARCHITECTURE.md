# Architecture and implementation

This branch is the clean rebuild of MDscope toward the approved
[scientific specification](MEASUREMENTS.md) and the pinned
[implementation blueprint](SCIENTIFIC_REFACTOR_BLUEPRINT.md).
It keeps the accepted canonical contracts and evidence infrastructure (#349,
#359) and builds the approved architecture directly. It has no compatibility
obligation to legacy YAML, CLI, saved-data formats, execution paths, output
layouts or internal APIs. The legacy implementation remains on `main` and at
integration revision [`3d98d42`](https://github.com/MarionQL/MDscope/tree/3d98d426f6a51fb5f762f79f36e4a3a71dc6f699),
from which validated numerical functions and reference tests are extracted
selectively as each producer is rebuilt. Research data and history are not
touched.

## Packages and dependency direction

```text
contracts/   estimator definitions and measurement keys, evidence, statistics and figure-composition contracts
config/      the YAML authority (options.py), loading, request expansion and topology binding (runs.py)
core/        topology identity, evidence generations (evidence_io.py), frame view, rigid fit, persistence
analyses/    numerical producers of the eight scientific families
pipeline/    replica planning, observer construction, the shared frame stream and the study runner
statistics/  saved-only inference adapters and their routing table (dispatch.py)
reporting/   pure publication preparation and layout; Matplotlib rendering in render/profiles/spatial
cli.py       the mdscope command: catalog, schema, reference, validate, plan, execute, statistics, publish
```

Lower layers never import higher ones (`tests/contracts/test_import_layering.py`).
Scientific producers will live in `analyses/<family>` for the eight approved
families (geometry, structure, membrane, contacts, hydrogen bonds,
distributions, displacement, derived). A family owns numerical kernels, not
scheduling. Saved-evidence inference and figure publication are rebuilt in
`statistics/` and `reporting/` by their owning issues.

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
    pipeline -.-> analyses
    pipeline --> config
    reporting --> config
    statistics --> analyses
```

<!-- END GENERATED package dependencies -->

## Authoring and the command line

One YAML document describes a study: `project`, `systems` (topology,
composition, chemistry, condition, replicas), `frames`, `execution`, `fit`,
`populations`, `leaflet_cohort`, `selections`, `analyses`, `statistics` and
at most one publication section. `config/options.py` declares every key with
its help, default and choices; it is the only authority:

- `config.load_config` refuses undeclared keys at every level with the
  closest declared key, checks every value against its declaration
  (`options.check_value`: kind, choices, required, nullable, numeric range,
  nested `fields` and list `items`), checks systems, populations and
  contrasts, and expands every run with `measurement_requests`, so an
  unmeasurable run fails at load time;
- `measurement_requests` checks each named run against its estimator's
  options (`options.run_options`; `run: false` reserves a disabled run)
  before interpreting values, and reads every default through
  `options.declared`, never a literal; scientific cross-field checks stay
  with the expander that uses the value;
- `mdscope schema` (JSON Schema for editor completion), `mdscope catalog`
  and [CONFIGURATION.md](CONFIGURATION.md) (`mdscope reference`, checked by
  `tests/test_cli.py`) are generated from the same tables.

```text
mdscope catalog                         measurements, saved inference, compositions, style limits
mdscope validate study.yaml --bind      load, expand, and resolve every selection on each topology
mdscope plan study.yaml [--json]        exact estimator/run/scientific_id readback
mdscope execute study.yaml              plan_replica + run_replica per replica; missing-only replay
mdscope statistics study.yaml           saved-only inference into one statistics generation
mdscope publish study.yaml --statistics DIR --output DIR
```

`pipeline/runner.py` resolves each replica's topology (its own `topology`,
else its system's), trajectory identity, frame slice, fit reference (the
replica's `fit_reference`, else `fit.reference`, else the topology's
coordinates), species anchors and fixed leaflet cohort, then calls the
accepted `plan_replica` / `run_replica` and publishes matched burial.
Evidence lives under `<output>/replicas/<system>/<replica>`.

Input identity. Trajectories (ordinary and MSD) are identified by the
SHA-256 of their bytes (`core.provenance.file_digest`), so a file with
different content of the same size and name can never reuse evidence: its
sampled-frame identity changes and planning refuses the existing evidence,
leaving it in place. Each replica keeps `inputs.json`: every input's digest
with the filesystem receipt it was computed under (resolved path, size,
`mtime_ns`, `ctime_ns`, inode, device), the configured frames, source and
MSD source identities, topology and fit-reference identities, the fit
definition and the fixed leaflet cohort. A digest is reused only while that
receipt is unchanged, so replay hashes nothing and opens no trajectory; a
new or touched file costs one sequential read, and a file that changes while
it is read is refused. The receipt is written only after planning has
validated every existing measurement against it. Limitation: an in-place
rewrite that restores size, modification and status-change times, inode and
device is not detected without hashing; `ctime_ns` cannot be set by
ordinary tools.

Binding preflight (`validate --bind`, `execute`) opens every distinct
topology once, requires each configured population to bind exactly its
declared count (a declared positive count with no anchors is refused), and
checks that an external fit reference holds every topology atom in the
same order. The canonical labels include chain, residue name, residue
number, insertion code and atom name. A reference may rename chains only
when unchanged labels and unique ordered site signatures establish a
one-to-one correspondence. Exchanging identical chains with repeated
residue numbering fails the order check.

Saved-only statistics uses each replica's `inputs.json` to match the
configured topology, trajectory and optional MSD source declarations,
population selectors, declared molecular counts (including zero for absent
anchor species), chemistry, condition, sampling, fit and fixed-cohort
definition to the saved source and binding identities. Labels and colors
are presentation fields and can change independently. Available files are checked against
their filesystem receipts without hashing or opening them. A study can
move its YAML and results together with the same relative declarations and
without the original inputs. Run `execute` to attest changed declarations
or relocated input files against existing evidence. It can refresh older
input receipts if the files are still available and the bindings agree.
Use a separate output generation for scientifically different inputs.

Saved burial must carry its exact configured parents' current receipts.
The budget covers concurrently retained child and parent manifests, one
transient decode and the remaining verification work. Saved statistics
charges each input receipt while it is live and subtracts retained
bindings and group inventories from the downstream allowance.
`validate` and `execute` need the inputs. `plan`, `statistics` and
`publish` can run without them.

`statistics/dispatch.py` holds one explicit routing table from estimator to
saved inference adapter (`inference_availability`); a configured run without
an adapter is never inferred approximately: it is logged and listed with its
reason under `unavailable` in the statistics receipt. Residue- and
population-resolved surface and RMSF inference read the complete group
inventory every replica publishes (`dispatch.group_inventory`); a replica
missing a group is refused, naming it, while a declared absent species stays
as an `ABSENT_POPULATION` group. `publish` resolves each figure's
`{estimator_id, run_id}` to the configured key (a stale `scientific_id` is
refused), refuses a figure whose estimator has no saved inference or whose
composition cannot draw it (also at `validate`), and reads saved statistics
only. The scalar and structural CLI sections draw compatible records
whose full measurement keys match the study, including criteria and
dependencies. The manifest lists excluded keys and their reasons under
`not_drawn`. The exact export always holds every record. To regenerate
historical figures, use the matching study configuration with the saved
statistics generation.

### Saved inference coverage

Framewise geometry and structure use the same saved-role projection and scalar
inference. Each group keeps its exact unit, physical window and observation
states. Nearest-distance profiles require complete matching residue groups.
RMSD attests canonical fit and measurement sites and their reference
coordinates separately, then tags their combined identity in the existing
fit correspondence receipt. Local atom ordering and unrelated populations
can differ. Both exact selected references must agree and the selected
identities must be unambiguous. The replica-local frame provenance still
records the full ordered reference and reconstruction policy. A fit-only
RMSD receipt requires a fresh compatible RMSD generation. Nearest-distance
scalar and categorical views use exact saved groups, and residue profiles
use the same records with their saved numerical coordinates. Signed crossing and dihedral estimates use circular
replica means and direct wrapped contrasts. The exact export stores percentile
offsets around the point. Scalar plots split arcs at the ±180° seam.
Conformational bins are checked against their joint frame grid and partition
each eligible frame. DSSP uses its saved full assignments and exact chain
and residue groups, with one denominator per assigned residue/frame. A
`dssp` run may declare `state_groups` as names mapped to distinct full
codes (for example `{helix: HGI, strand: EB}`); omission reports every full
state. The named state definition is part of the scientific request.
Occupancies from the same observation share draw indices and use the
most conservative temporal support of their joint indicators. Missing
or irregular coverage keeps supported points but disables affected intervals.
DSSP sequence panels separate chains and shade runs of at least four
adjacent pointwise contrast intervals excluding zero in the same direction.
Sequence profiles require unique numeric residue positions within each chain.

Presentation (`style`, `formats`, labels, colors, compositions) never enters
a request, so `plan` identities, statistics and exact exports are unchanged
by it. Extension steps are in [EXTENDING.md](EXTENDING.md).

## Replica execution and recovery

One replica is executed in three explicit steps; nothing else schedules frames.

```python
plan = plan_replica(requests, topology, repout, replica=key, trajectory_id=tid,
                    frames=slice(0, None, 10), fit=fit, species_anchors=anchors)
manifests = run_replica(plan, build_observers(plan), open_trajectory, repout,
                        chunk_frames=100, encoding="npy")
```

1. **Preflight** (`pipeline/observers.plan_replica`). Validates the exact
   `MeasurementRequest`s, binds their selections and bonded populations to the
   topology (`config/runs.bind_measurement_selections`) and makes one
   `EvidenceBinding` per request. Requests in the `saved` phase (derived
   reducers) are not frame work and are skipped. Requests needing
   `validated_msd_source` coordinates or dependency receipts are refused with
   the reason. Each measurement's published generation is classified: ready
   if it validates completely for the exact request, binding, replica, sampled
   frames and fit reference. Admission verifies actual source indices, zero-based
   ordinal coverage within any configured stop, and equal frame-grid digests
   across available measurements of the replica. When the source length is
   unknown, the configured stop provides an upper bound and the selection
   may end earlier at EOF. Absent evidence is missing. Anything else
   stops the plan with every invalid path named, before any write. Invalid
   evidence is never replaced or reinterpreted.
2. **Observers** (`pipeline/observers.build_observers`). The only constructor
   of frame observers, for pending keys only. An observer implements
   `update(FrameView)` and `flush(FrameGrid) -> tuple[EvidenceBatch, ...]`,
   declares its `keys` and `coordinate_role`, writes no files and keeps no
   state across a flush.
3. **Stream** (`pipeline/streaming.run_replica`). Opens the trajectory only if
   frames remain and closes it afterwards. Open each replica with its own
   topology file and atom ordering. The reader Universe must match the
   ordered #349 topology identity that was bound in preflight. The stream
   represents the source selection as a range and allocates indices one
   chunk at a time. For each sampled frame, every
   source observer receives a read-only view of the decoded coordinates and
   cell; then, if fitted measurements are pending, the fit sites are placed
   in one reconstructed periodic image, the frame's one rigid fit onto the
   fit reference is computed (`core/alignment.py`), and each fitted site set
   is given its own fitted copy, without a cell, in turn. Non-finite coordinates mark the
   frame invalid; observers record it as a missing observation. After each
   chunk of `chunk_frames` frames every observer is flushed with the chunk's
   frame grid and `commit_evidence_part` commits the batches.

### Files and commit

```text
<repout>/evidence/<estimator>/<run>/                 published generation (core.evidence_io)
<repout>/stream/checkpoint.json                      restart state; replaced last per chunk
<repout>/stream/parts/<estimator>/<run>/part-NNNNNN/ one committed generation per chunk and measurement
```

`commit_evidence_part` requires the next part number, a batch for exactly
every key of the stream, exact bound identities, and complete agreement with
the pipeline's phase-specific grid (ordinal, source index, time, validity,
replica and provenance). The evidence writer checks role schemas and support.
The pipeline writes one immutable
`write_evidence` generation per measurement, checks role/group schema continuity with the
previous committed chunk, then replaces the checkpoint
atomically with their physical IDs. When every chunk is committed each part
is verified once and projected over all of its streams, decoding one stripe
at a time, so receipt verification is linear rather than quadratic in a
part's streams; the stripes are written as one published generation per
measurement, and `stream/` is removed. The writer encoding is an explicit
argument; no storage default is selected.

A named displacement run uses the validated source phase. By default this
borrows the same untransformed source frame as the other source observers.
An alternate reader requires an explicit `msd_trajectory_id` in
`plan_replica` and `open_msd_trajectory` in `run_replica`. The pipeline
checks topology identity, atom order and full frame count before starting
the stream. Each sampled frame must match the primary frame index and time
within 1e−8 ps before the chunk commits. The alternate identity is bound
to the measurement and checkpoint. Ready displacement evidence and
publication-only recovery require neither trajectory reader.

### Recovery contract

Recovery is central: observers never prune or restore anything.

| Interruption | On the next run |
|---|---|
| Checkpoint missing | An empty or absent stream can start. A nonempty stream is preserved and refused. |
| During update or flush, or before the checkpoint replacement | The previous checkpoint stands; unrecorded parts and writer staging are pruned; the stream resumes at the first uncommitted chunk with fresh observers |
| After a part was committed | Validate inventory counters and exact keys, part receipts and bound identities, source selection, shared coverage across roles and phases, and checkpoint last time before pruning. |
| During publication | Published measurements are ready; the rest are published from the verified parts without reading the trajectory |
| Inputs changed | A different replica, topology, grouping, sampled frames, fit reference, measurement set, `chunk_frames` or encoding refuses the restart unchanged; remove `stream/` to start again |

On replay and publication recovery, the writer compares the completed grid
with the admitted ready-sibling digest before renaming staged evidence.
A mismatch preserves published evidence and committed parts.
Recovery verifies each measurement's chunks in order, keeping only that
measurement's previous manifest for the exact schema comparison. It uses
the same per-measurement manifest budget as normal checkpoint commits and
compares common coverage using each chunk's grid digest and time window.

Ready measurements are never scheduled, read or rewritten, so a missing-only
replay draws one pass for all pending siblings and leaves completed siblings
byte-identical. With nothing pending and no interrupted stream, no reader is
opened. A nonblocking advisory lock on the replica output directory serializes
writers through recovery and publication. A competing invocation must replan
if publication changed after its preflight. The lock relies on the filesystem's
support for POSIX directory `flock` and on writers using this entry point.

The trajectory content receipt is caller-supplied via `trajectory_id`.
Formats that store coordinates without atom identities, such as XTC, must be
paired with their true ordered topology by the caller. The pipeline can verify
the reader's attached topology and sampled indices. Coordinates alone cannot
prove atom correspondence.

Independent TPR files are expected to describe replicas of the same intended
molecular composition, chemistry, and experimental condition within a system.
Bind and validate each topology locally. Topology fingerprints and atom indices
can differ between equivalent replicas. Before aggregation, configuration and
inference must establish equivalence of the relevant molecular identities,
eligible populations, and measurement definitions. A material change in system
composition requires separate treatment from ordinary replica variation.

## Whole-leaflet APL

Enable `analyses.membrane` and supply `headgroup_selection` and the membrane
`axis` (default z). Bind one explicit periodic marker per bonded lipid via
`species_anchors` for each replica. Headgroups must select a subset of those
markers. The marker coordinates measure the two leaflets each frame along
the fractional coordinate normal to the periodic face. This supports skew
cells and translation across periodic boundaries. The largest resolved gap crosses solvent and the second separates the
leaflets. Increasing normal from the solvent gap labels lower then upper.
A tied gap or unresolved assignment yields missing observations.
The jointly supported area and count roles both mark a resolved empty
leaflet as an invalid denominator. The cell area remains available on a
supported opposite leaflet. The writer masks numeric payloads in unsupported
cells and retains their status. `core.membrane.leaflet_apl` owns the ratio
and zero-denominator rule. Per-species marker and eligible counts come from
the bound bonded anchor population. The APL unit is Å² per lipid.

## Membrane geometry and lipid order

`analyses/membrane.py` owns both membrane producers. The accepted
`WholeLeafletAPL` is unchanged: the same identities, numerics, execution and
saved inference. `MembraneGeometry` serves the #353 estimators: global
thickness (04), local bilayer-normal deviation (01), signed surface distance
(15) and lipid C–H order (06). It is one observer for every configured #353
run of a replica, on the source coordinates. Each frame resolves one periodic
face and one leaflet partition per configured axis, and every run reuses
them. Runs keep no coordinates and no state across a flush. Both producers
resolve leaflets with the same band rule, `_periodic_bands`. The APL observer
still runs its own partition, so a configuration that has both pays one
duplicate O(N log N) partition per frame. That keeps the accepted APL
execution byte-identical.

Configure named runs under `analyses.membrane.runs`. `axis` defaults to the
membrane axis, and `budget_bytes` is a resource (default 64 MiB):

```yaml
analyses:
  membrane:
    axis: z
    runs:
      thick: {estimator: thickness, anchors: 'name P'}
      tilt: {estimator: bilayer_normal, anchors: 'name P', radius_A: 15, min_neighbors: 5}
      order: {estimator: lipid_order, carbons: 'name C22 C23 C32 C33', leaflets: dynamic}
      depth: {estimator: signed_surface_distance, anchors: 'name P', target: protein,
              surface: upper, sign: outward, grouping: residue}
```

**Conventions shared by all four estimators:**

- **Periodic face.** The face of axis `k` is spanned by the two other cell
  vectors. Its unit normal points along increasing fractional coordinate `k`,
  and `spacing` is the periodic repeat along that normal.
- **Shear.** In-plane shear is supported. A frame whose cell vector `k` is not
  parallel to the normal (normal shear) is a missing observation.
- **Leaflets.** Leaflets are the periodic bands of every bound one-per-lipid
  marker (`species_anchors`). The largest gap crosses solvent, and leaflets
  are labelled lower then upper from it. A tie is unresolved.
- **Comparable anchors.** A run's comparable anchors must be a subset of the
  bound markers, so each anchor is one physical lipid.
- **Observation states.**
  - An unresolved frame is a missing observation: invalid coordinates, no
    cell, normal shear, unresolved bands, or a minimum image ambiguous at half
    the narrowest cell width.
  - A resolved frame without eligible support in a group is an invalid
    denominator, never a measured zero.
  - A declared species with no molecule is an absent population.
  - A target whose own reconstruction fails, or whose distance lies half a
    period from the surface, is a missing observation of that target only.
    A surface without comparable anchors invalidates every target.

Every run's criterion records `leaflet_geometry`. A fixed cohort is a plan
input rather than observer state, because resume rebuilds observers:
- `plan_replica(..., leaflet_cohort={"axis": "z", "lower": ..., "upper": ...})`
  takes the cohort. `fixed_leaflet_cohort` derives it from a chosen frame.
- Membership is bound to the axis it was resolved along. A fixed run on
  another axis is refused.
- Marker identities must be integer arrays or lists. Float or boolean arrays
  are refused, never truncated.
- It must partition the bound markers exactly.
- Its axis and upper markers are folded into the fixed runs' bound
  scientific identity; the `EvidenceBinding` fields are unchanged. Saved
  evidence from another membership is refused at planning, never
  reinterpreted.
- A fixed run without a cohort is refused before streaming.

| Estimator | Groups | Evidence roles | Definition |
|---|---|---|---|
| `thickness` | `(bilayer,)` | `separation` Å; `lower_anchor_count`, `upper_anchor_count` anchors | Mean upper minus mean lower comparable-anchor height along the normal, unwrapped across the solvent gap. Invalid denominator if either leaflet has no comparable anchor. |
| `bilayer_normal` | `(lower,)`, `(upper,)` | `normal_deviation` °; `fitted_anchor_count` ≤ `leaflet_anchor_count` anchors | Each comparable anchor fits `h = a·u + b·v + c` to its same-leaflet comparable neighbors within `radius_A` (minimum image, self excluded). Tilt is `atan(hypot(a, b))`. A fit needs `min_neighbors` and a lateral scatter condition `λmin/λmax ≥ 1e-6`. The value is the leaflet mean of valid fits. A radius of at least half the narrowest width is a missing frame. No curvature or local thickness. |
| `lipid_order` | `(type, lower)`, `(type, upper)` for each present or declared-absent species | `molecule_order_sum` dimensionless; `ordered_molecule_count` ≤ `ordered_site_count` | Signed −S_CH = −(3cos²θ−1)/2 of every topology-bonded C–H of the configured carbons against the face normal. Bonds average to their site, sites equally within their molecule, then molecules sum per type and leaflet. The frame value is `sum / molecules`, never site-weighted. Leaflets are `dynamic` (each frame's partition) or `fixed` (the replica cohort). |
| `signed_surface_distance` | `(residue key, surface)` or `(surface,)` | `signed_surface_distance` Å; `surface_anchor_count` anchors | The center of each target residue (or of the whole selection), made whole on its own by the shared reconstruction. Its signed normal distance to the `lower`, `upper` or `midplane` surface (mean comparable-anchor height) takes the nearest periodic image along the normal. Within `1e-6` of the spacing from half a period, the two images tie and the target is unsupported rather than given an arbitrary sign. `sign: axis` is along the oriented normal. `outward` is positive away from the bilayer at a leaflet surface. |

**Validation before streaming:**
- Order carbons must be carbon atoms of bound bonded lipids, each with at
  least one bonded hydrogen.
- Topologies without bonds are refused.
- Carbon and hydrogen identities come from topology elements. The explicit
  fallback, only for an atom without an element, is its name (`C…` carbon;
  `H…` or `<digit>H…` hydrogen), always together with the topology bond each
  C–H requires.
- Every C–H hydrogen must have exactly one topology bond.

**Population evidence.** The binding records the comparable-anchor census by
species. For order, it records the tail mapping: each species' per-molecule
carbon-site names with molecule counts. Unequal C–H counts per site and
unequal site counts per molecule therefore stay visible in the saved
evidence.

**Evidence domains.** The canonical role contracts in
`contracts/measurements.py` declare these. Publication and saved admission
both enforce them, through `validate_evidence_batch` and `_Bounds`:

| Role | Bound |
|---|---|
| `normal_deviation` | Between 0° and 90° |
| `molecule_order_sum` | Between −M and +M/2 for M `ordered_molecule_count`, within the shared float rounding allowance |
| `fitted_anchor_count` | ≤ `leaflet_anchor_count` |
| `ordered_molecule_count` | ≤ `ordered_site_count` |
| Thickness anchor counts | Lower and upper together are ≤ the binding's comparable anchors |
| Bilayer-normal anchor counts | The lower and upper leaflet counts together are ≤ the binding's comparable anchors |
| Surface anchor counts | Each target's count is ≤ the binding's comparable anchors. Multiple targets may use the same anchors. |
| Order molecule and site counts | For each species, the lower and upper leaflet counts together are ≤ that species' eligible molecules and carbon sites, respectively |

The four estimators use dense stripes. Order groups must name a bound
species, and `leaflet`, `surface` and `bilayer` labels must use their
closed vocabularies even when the whole stripe is unavailable. Observed
counts in a disjoint leaflet pair are compared on the same frame grid.
If one side is unavailable, the observed side still has its individual
upper bound. Both publication and saved admission use receipt-verified
pairs of stripes within the evidence budget.

A resolved frame with no eligible anchors or too few eligible neighbors
for a normal fit has an invalid denominator. Unresolved coordinates,
geometry or ambiguous reconstruction give a missing observation. Absent
populations have their own state, and measured zeros remain observed.

**Resource bounds**

- `budget_bytes` is per run. The first three quarters cover construction,
  then kept state and scratch for one frame. The last quarter covers retained
  rows and their simultaneous flush payloads.
- The caller supplies the loaded topology and resolved selection arrays.
  Membrane binding separately checks its new census and tail-mapping scratch.
  Observer construction checks the anchor mask, then each larger allocation
  phase against the three-quarter share before it allocates.
  - Order counts matching bonds using blocks of at most 32,768 rows sized
    to the available budget. It reserves the exact matched array before a
    second scan fills it. Chemistry and molecule mapping are charged for
    selected atoms, partners and group bookkeeping.
  - Signed distance reserves the topology-wide sparse graph and component
    labeling before building them. It then reserves construction of each
    reconstruction image in the targets' local fragments, including the
    already kept images. Only the local fragment atoms and images are kept
    for streaming. A large unrelated topology can require a larger budget
    for this one-time graph.
- One-frame scratch includes 128 B per bound marker and axis for the shared
  face and partition, plus 192 B per local-normal neighbor pair in a block,
  192/48/64 B per order C–H bond, site and molecule, or 256 B per reconstruction
  node, target atom and ring closure and 24 B per gathered fragment atom.
- Retained frames are rows in float64 blocks of 64 frames. The charge covers
  the row, its joined copy, role values, states and masks, plus fixed
  block and payload overhead. Lower `chunk_frames` when the retained share
  is insufficient. A construction refusal or a chunk that exceeds its limit
  leaves published evidence intact.
- Runs execute in sequence on each source frame. Kept state and retained rows
  of all configured runs can coexist within their respective run budgets.
  Native-library workspaces and allocator overhead affect process RSS.

**Inference**

- Thickness, normal deviation and signed distance go to the shared scalar
  engine, which averages observed frames.
- Residue profiles carry their residue number as the metric coordinate.
- Order averages C–H bonds within each site and eligible sites equally
  within each molecule. Each replica pools its molecule-order sums and
  eligible molecule counts over observed frames, then divides the pooled
  sum by the pooled count. Moving-block draws resample the matched sums and
  counts together and recompute the quotient. Systems average replicas
  equally and the shared engine computes direct system contrasts.
- Whole-leaflet APL inference stays in `statistics.dispatch`.

## Cartesian density and RDF

`analyses/distributions/density.py` and `rdf.py` are separate source-phase
observers. They use named requests, the shared frame grid and the existing
immutable part transaction. Configure runs under `analyses.distributions.runs`.

```yaml
analyses:
  distributions:
    runs:
      water_height:
        estimator: density_1d
        population: "resname SOL and name OW"
        axis: z
        reference: box_center
        weighting: number
        edges_A: [[-10, -5, 0, 5, 10]]
      water_radial:
        estimator: rdf
        target: "protein and name CA"
        partner: "resname SOL and name OW"
        partner_name: water
        reference: aqueous
        membrane: "name P"
        axis: z
        half_width_A: 15.0
        edges_A: [[0, 2, 4, 6]]
```

- Cartesian grids specify ordered Å edges for the normal axis in 1D, XY in
  2D, or XYZ in 3D. Number weights count selected sites and mass weights use
  their topology masses in daltons. The 1D slab cross section is cell
  volume divided by face spacing. Projected areas and voxel volumes use
  physical edges in supported axis-aligned orthorhombic cells. The producer
  converts the bin measures to nm² or nm³ once. It holds the full physical
  area or volume only for bins contained in the periodic image. Partial
  bins have invalid support. Sites outside the grid are excluded. Supported
  empty bins are observed zeros.
- `reference: membrane` follows the periodic leaflet midpoint along the
  configured normal. Selection grouping needs a `membrane` marker
  selection. `grouping: molecular_type` uses the selected subset of
  topology-bound one-per-lipid markers and supports `leaflets: true` in
  1D and 2D. The binding requires every selected or explicitly absent
  species group, including both leaflets when configured. Population
  absence requires an empty replica-local selection. A present species can
  have an observed zero in a supported leaflet or bin. Invalid source
  frames remain missing. A separate `membrane`
  selection must use compatible bound lipid markers when supplied. With
  no bonded census, it must explicitly select one like-named, chemically
  comparable marker per topology residue. The periodic leaflet resolver
  also requires at least four markers.
- For protein-relative 2D density set `reference: domain_pair` and provide
  `domain_pair: ["first selection", "second selection"]`. The two disjoint
  selections must define compact periodic centers in an axis-aligned
  orthorhombic cell. The nearest-image midpoint translates each frame,
  the first-to-second lateral direction defines +X, and +Y follows the
  right-handed convention. Reversing the order reverses both projected
  axes. Coincident lateral centers, diffuse selections and ambiguous
  half-box separation leave the frame missing. A fixed `direction_xy`
  remains available for the other 2D reference modes.
- RDF counts ordered non-self target-to-partner pairs. Full-cell `bulk`
  exposure excludes each target's self contribution from the ideal
  reference when selections overlap. `aqueous` requires disjoint selections,
  an orthorhombic cell, an unambiguous circular membrane center and positive
  reference density outside the slab. It uses `V_cell × (1 − 2h/L)` and
  keeps full spherical shell volumes. A shell range beyond the unique
  minimum-image domain gives a missing observation. A resolved reference
  with zero density gives an invalid denominator. An empty bound partner
  selection can be absent. A supported shell with no pairs has an observed zero.
- Dense intrinsic axes carry lossless physical bin edge pairs. Cartesian
  evidence stores `bin_weight` and `bin_measure`, plus the cross-section
  for 1D density. RDF stores pair count, expected pairs, target count,
  reference density, and the reference count and volume. The writer and
  saved admission validate the inventory against the binding and check
  scalar values and physical exposures on matched support.
- `statistics.distributions.infer_distributions` reads one group and bin tile
  at a time via the projected evidence reader. Cartesian replicas average
  framewise weight/measure ratios. RDF replicas divide pooled pair counts
  by pooled expected pairs. Moving blocks keep matched contributions
  together. The shared engine handles equal-replica aggregation, support
  and direct contrasts. Records include bin centers in Å, and the source
  evidence retains exact edges and normalization metadata for #369.

Each run budgets grid decoding and keeps its axis metadata charged during
setup and frame work. Retained rows and flush payloads use their own share,
and every committed stripe has an independent byte limit. Saved validation
preflights physical axis arrays with its stripe budget. Planning, saved
reload, checkpoint recovery and conversion check profile manifest bytes
before JSON decoding and inventory construction. Concurrently retained
profile manifests count against that allowance. Before publishing, the
writer also checks that the serialized distribution manifest can be reloaded
under the admission budget. Inference reserves decoded
manifests, criterion metadata and bin centers before dividing the
remaining budget between the reader and one inference tile. Lower
`chunk_frames` or use a smaller grid if a stripe cannot fit. RDF uses the
shared candidate census and bounded search chunks. Native search buffers
are characterized, and production-scale grid inference throughput remains
deferred.

### Saved displacement and descriptive diffusion

Configure named runs under `analyses.displacement.runs`. Each run declares
`estimator: single_origin_msd`, `multi_origin_msd`, or
`diffusion_coefficient`, and an `anchors` selection drawn from the bound
one-per-lipid markers. `axis` defaults to `z` and `grouping` to
`leaflet`. Choose `molecular_type` for species within both leaflets.
The caller supplies the same fixed initial `leaflet_cohort` contract as
fixed-cohort membrane order. Use `fixed_leaflet_cohort` on the initial
source frame to derive it. Membership and species are immutable through
the run, even when a lipid crosses the membrane.

The shared observer transaction stores `displacement_source` in Å.
Each frame and fixed marker retains its two wrapped lateral coordinates
and the matching two lateral periods. Staging, recovery and saved
admission check the complete group inventory, exact atom axis, observation
states, positive periods, primary-cell bounds and common cell support across
populated groups. This physical positional role supplies exact diagnostic
history, lag totals and counts on saved reduction, and fit diagnostics.
It replaces the blueprint's separate reduced role names with one
chunk-recoverable source shape. No independent checkpoint or trajectory
loop is needed.

Use `statistics.displacement.infer_displacement` or the canonical
`infer_measurement` entry with saved replicas. Single-origin MSD returns
replica histories in Å² from the first sampled frame, with physical
elapsed time and no interval or contrast. Multi-origin MSD uses FFT on
each original continuous regularly sampled block. The reducer pools its
lag sums and original origin counts within a replica, then weights
supported replicas equally. A lost sample, unsupported cell, half-period
ambiguity or a jump requiring more than one destination-cell image along a
lateral axis breaks continuity. Single-origin
support ends at the first break. Multi-origin MSD resumes with original
origins inside the later block. Irregular grids are refused for
multi-origin MSD and diffusion. The reducer publishes no temporal
intervals because origin resampling has not been independently validated
in this milestone.

Diffusion runs require `fit_window_ps: [start, stop]`. A per-replica fit
uses at least four supported common positive lags in that physical interval.
Its saved replica record retains the interval, supported first and last
lags, minimum origin count, number of fitted points, slope, intercept,
R² when defined, coefficient and fit reason. A stationary supported
trajectory yields zero. With unequal physical coverage, only replicas that
can support the group's configured fit define the common time window.
A sampled zero lag alone or too few positive lags yields an unavailable
coefficient with insufficient fit support. A window without observations
is missing, and declared empty cohorts retain population absence when
sampled. A nonpositive slope on a nonstationary trace is also unavailable. The descriptive
system mean gives each supported replica equal weight, and the ordered
point contrast subtracts those system means. No diffusion intervals are
produced. Exact Å²/ps slopes convert as `D_nm2_ns = 2.5 * slope_A2_ps`.

The supported reconstruction uses the historical Cartesian minimum-image
step evaluated with the destination frame's axis-aligned orthorhombic
periods. For each lateral axis, apply
`dx = (x[t] - x[t-1]) - L[t] * round((x[t] - x[t-1]) / L[t])`
to the wrapped coordinates and accumulate these steps over each original
block. Box expansion and contraction can contribute affine Cartesian
motion, even for a stationary fractional position. A stationary Cartesian
position inside the primary cell gives zero displacement. This convention
measures local steps in the wrapped image and retains the affine motion
present there. It cannot recover an absolute laboratory trajectory for a
particle in a persistent periodic image of a changing cell. The sample
grid cannot reveal hidden wraps or other aliased motion between frames.
Drift subtraction, finite-size corrections and claims of asymptotic
diffusion remain outside the fit.

The budget reserves typed manifest metadata, source stripes, frame-specific
periods, continuity boundaries and retained replica lag vectors. Each
particle tile holds wrapped positions for the selected history.
Incremental displacements and FFT workspace are limited to the largest
original block. Single-origin histories merge ordered elapsed axes with
one heap entry per replica. Lower `chunk_frames` for wide evidence stripes.
For saved reduction use a shorter common window or raise the byte budget
if one particle cannot fit.

| Numerical responsibility | Reuse at historical revision `3d98d426` |
|---|---|
| Incremental source displacement | Adapted `observables/msd.py::msd_metrics` minimum-image accumulation and `observables/multi_origin_pipeline.py::run_multi_origin_diffusion` destination-frame cell convention. Reused the orthorhombic period check shared with distributions. |
| Source pairing and coverage | Adapted `core/trajectory_sources.py::paired_frames` into the shared stream with exact ordinal and topology checks and a tighter time comparison. |
| Multi-origin lag mean | Extracted `observables/multi_origin_msd.py::multi_origin_msd` unchanged for each particle tile and original continuous block. Blocks of one or two samples use the corresponding exact direct means. |
| Descriptive Einstein slope | Adapted `observables/multi_origin_msd.py::fit_multi_origin_curve` least-squares slope and diagnostics to an explicit physical interval, supported lags and structured failure reasons. |


## Saved scalar inference

Every inference family admits saved evidence through one function,
`statistics.common.admit_replicas`. Each replica supplies a
`contracts.statistics.ReplicaSource`: its evidence root, its topology-local
binding receipt and the configured `SystemDefinition` (species composition
with counts, chemistry and experimental condition). Replicas of one system
must declare equal definitions and bind equal marker and eligible molecular
populations. A bound bonded population must equal the declared composition.
`common_window` takes the inclusive physical intersection and refuses an
empty one. Estimators add only their own evidence-shape checks.

Cross-replica correspondence is equality of canonical group identities.
Producers publish residues as `chain:RESNAME:resid[icode]`
(`core.molecules.residue_keys`, chain labels as `core.sequence.chain_label`)
and molecular species by name, never by topology index. Two bound residues
with one canonical identity stop binding rather than merge. Computational
settings such as scratch budgets are `MeasurementRequest.resources`: they
bound execution and stay outside the scientific fingerprint.

APL role reduction uses the shared core ratio and feeds the
scalar engine, which accepts reduced series without a producer dependency.
The inclusive physical intersection retains each
replica’s sample phase. Framewise area/count is averaged within a replica,
then replicas contribute equally. The scalar budget covers projected reads
and bounded temporary scratch. Supported regular, complete series use the
initial positive autocorrelation sequence and a two-times-g block heuristic
with a manual override. A gap or inadequate support leaves intervals
unavailable. Independent contrasts use direct draws and exact sign/bound
reversal; pairing and optional hypothesis tests belong to later slices.
A replica whose observed frames give no defined estimate (a nonlinear
estimand with an undefined denominator) is an invalid denominator, not a
missing observation; a uniform unobserved state is kept. A draw without a
defined estimate is never dropped: any such draw leaves the record's
uncertainty unsupported, so the interval is never conditioned on defined
resamples, while valid zero draws rank as values.

## Pair occupancy screen and pair inference

`statistics.pairwise.infer_pairwise` admits the saved evidence of one exact
contact or hydrogen-bond product through `common.admit_replicas`, the same
`ReplicaSource`/`SystemDefinition` admission as every saved scalar family. It
covers the pair estimators (occupancy, physical and atom-pair or triplet
counts, directional neighbors and bonds per reference entity, pair
enrichment) and the coordination products: coordination and site-normalized
coordination counts, coordination occupancy, connected partner fraction,
residue occlusion, unique H-bonded partners and shared-entity bridge
occupancy. Each frame's estimate is its numerator roles over its
denominator roles (unique partners over eligible sites or partners, touched
sites over eligible sites), averaged over observed frames. Composition
enrichment is a categorical matched-reference fold, not a pair or
coordination product, and is refused here (table below).

Correspondence across replicas is the canonical identity the producers
publish: `chain:RESNAME:resid` residues and bonded molecular types, unordered
pairs in label order. Every replica of one system must publish the same
identities, so a renumbered or differently composed replica is refused
rather than matched by topology-local position; topology atom order does not
matter. Across systems, the groups are the union, and a system without a
group has an absent population there.

The records are replica, equal-replica system and optional direct contrast
records for every group, screened or not. The section 5 screen applies only
to a pairwise result shape, an interaction identity: both axes are entities
(residue × residue, residue × type, type × type), or a bridge's residue pair
and bridge type. A `union` axis is not an identity: selection-wide totals,
per-residue participation profiles and the coordination of a union target
are labelled `not_applicable` and always keep their inference. Before any
draw, each identity is screened by `statistics.selection.occupancy_union`
on the same evidence's binary presence of that identity under the same
criterion: `pair_presence` for pair estimators, a target with at least one
partner (`unique_partner_count`, or `touched_site_count` for occlusion,
`occupied_target_count` for occupancy) for residue or type × type
coordination, including population targets (any target entity in contact),
and `shared_presence` for a bridge. The screen is exact: integer counts on
complete observed support give `Fraction` occupancies, the replicas of a
system weigh equally and the inclusive 0.20 threshold is exactly 1/5. One
qualifying system keeps inference for every supported side, measured zeros
included. A system without the population takes no part in the screen.
Without a qualifier, unknown support is `unresolved` rather than a confirmed
`screened` identity. Counts, neighbors, enrichment and coordination use the
occupancy only as this prerequisite. Screening labels records and skips
draws; points, states and support counts are identical to an unscreened run.

Points and draws come from `infer_scalar`, extended with the screen gate:
linear estimators average per-frame numerator/denominator, and pair
enrichment uses the ratio of sums `(Σ C_ab P_total) / (Σ C_total P_ab)`.
Bonds and neighbors per reference entity divide by the reference population,
`2 H_AA / N_A` for one type with itself and `H_AB / N_A` in the reference
direction for disjoint types. Coordination occupancy, connected partner
fraction and unique H-bonded partners are equal-target means: each frame's
`occupied_target_count`, `connected_fraction_sum` or `unique_partner_count`
over its `target_population` (one for a union or residue target, the
eligible target entities of a population). A percentile interval is attached only when
every draw and both bounds are finite. A resample whose summed enrichment
denominator is zero has no defined estimate; dropping it would condition the
interval on defined resamples, so the replica, system and contrast intervals
it enters are `unsupported`, while the point stays defined. A valid zero
draw is kept, so a qualifying identity's measured-zero side has the interval
`[0, 0]`. The inference window is the inclusive intersection of every replica
and the policy window (`common.common_window`); an empty intersection, or a
replica without a sampled frame inside it, is refused.

Draws are scheduled by canonical draw coordinate, the blueprint's
`(draw ordinal, occurrence, system slot, replica ID, temporal role)`.
`common.draw_key` hashes the measurement, window, policy and admitted
receipts with the group and the replica (temporal), or the system and
`occurrences` (replica choice), or the system, occurrence and replica
(that occurrence's blocks) into a 128-bit Philox key; `common.draw_rng`
gives draw ordinal `j` its own stream, 2¹²⁸ outputs from its neighbours.
A draw is therefore the same whichever batch, worker, tile or order
computes it, and no key contains a contrast orientation, tile or batch
number. The direct contrast is `high[j] − low[j]` on the same ordinal and
its reversal is the canonical record transformation, exact in sign and
bounds. This changes the shared scalar engine, so every saved scalar family
(APL, surface, RMSF) draws by coordinate on this branch.

The recipe is recorded through the existing statistical provenance: every
supported interval carries `resampling_algorithm`
(`coordinate_keyed_philox_v1`, `contracts.statistics.RESAMPLING_ALGORITHM`;
`None` without draws), and `write_statistics` publishes manifest version 3
with the same recipe on its receipt, refusing a generation that mixes
recipes. `reporting.saved_products` reads version 3 and the earlier version 2.
Version 2 records no recipe, and two recipes wrote it: the identity-seeded
sequential PCG64 recipe of #382–#389 (`identity_seeded_pcg64_sequential_v1`)
and earlier drafts of this branch's Philox draws. Its supported intervals are
therefore never labelled from the version: they are refused unless the reader
attests the recipe of that exact generation as
`(statistics manifest sha256, recipe)` (`read_statistics_inventory`
`attestation`; `publish_project` records it in the publication receipt as
`statistics_resampling_attestation`). An attested generation's supported rows
carry the attested recipe as they are read; its point-only rows, and those of
an unattested generation, have no draws and need none. An attestation that
names another manifest, an unknown recipe or a version 3 generation is
refused, as is a row or receipt whose recorded recipe contradicts its version.
Saved files are never rewritten or redrawn
(`tests/reporting/test_statistics_provenance.py`).

Reads are bounded by one replica and one group tile at a time.
`infer_pairwise` gives the projected reader's stripe lease half of
`budget_bytes`. The other half holds everything live while a group is
inferred: one time column across the replicas, each tile group's state and
role values (`1 + 8 × roles` bytes per frame), the inferred group's scratch
(`INFERENCE_FRAME_BYTES`, 128 per frame: retained estimates and prefixes, one
replica's role products or autocorrelation FFT buffers, and a resampled
copy), 32 bytes per draw for each replica, system and contrast distribution,
and its records and draw coordinate keys (`RECORD_BYTES`, `KEY_BYTES`).
Each group's columns leave the tile as it is inferred, and a completed tile
is released before the next is decoded, so at most one tile is ever live.
`tile_groups` is reduced so these fit, a single group that does not fit is
refused before any read with guidance, and `_read_tile` decodes stripes
straight into arrays sized by the manifest's frame count. Tiles never change
a record. Four replicas × 4000 frames of twelve normalized identities with
reference populations above 10⁶ under a 6 MiB budget now peak at 4.9 MB
(traced) over six tiles; holding the previous tile while decoding the next
peaked at 7.4 MB. This is a bounded equivalent of
the blueprint's reference schedule for the evidence sizes accepted here:
draws are computed per group in Python, not as weight banks over a slab, and
the pair evidence is decoded densely per tile (a projected-scan or spooled
schedule for the representative workload is production optimization).

`tests/statistics/test_pairwise.py` checks pair enrichment, both directional
normalizations and the nonlinear hierarchical direct contrast, interval
included, against independent restatements of the ratio, block, replica and
draw-coordinate recipes; every coordination product, bridges and unique
H-bonded partners against per-frame hand references with shape-aware
screening, population occupancy, connected fraction and unique H-bonded
partners included; a multi-tile budget measurement; participation profiles that stay unscreened when every pair is
screened; and seekable draw ordinals computed out of order.

`scripts/pair_inference_benchmark.py` measures resources on an exact
synthetic fixture (defaults: 1000 H-bond occupancy identities, 2 systems × 4
replicas × 2000 frames, 5% of identities at 30% presence in one system and
the rest at 2%, 200 draws, block 10, 256 MiB budget, seed 20261205). Measured
on Python 3.11.18, NumPy 2.4.6, 4 CPUs, each tile size in its own process
(advisory; raw output in `docs/pair_inference_benchmark.json`):

| `tile_groups` | Records | With interval | Qualified / screened groups | Peak RSS before → after inference | Inference wall time |
|---|---|---|---|---|---|
| 256 | 11000 | 550 | 50 / 950 | 161.2 → 252.7 MiB | 31.2 s |
| 16 | 11000 | 550 | 50 / 950 | 161.0 → 199.1 MiB | 131.9 s |

Measured after the coordinate-keyed draws and preallocated tile reads; the
records, intervals and screen are unchanged from the earlier measurement
(45.7 s and 239.9 MiB at 256, 159.2 s and 199.2 MiB at 16). Peak RSS also
counts the fixture writer and interpreter; the enforced contract is the
`budget_bytes` schedule above. Qualified groups draw in Python, each draw
coordinate building its own Philox stream, which dominates wall time;
smaller tiles re-scan the manifest per tile. The representative 2 × 6 × 20,000 × 100,000
workload has not been run.

| Deferred pair consumer or variant | Owner |
|---|---|
| Contact and H-bond episode, lifetime and survival summaries over pair presence | #355 |
| State-conditioned pair means and raw paired correlations | #368 |
| Canonical pairwise atlas figures and exports from these records | #370 |
| YAML, CLI authoring and extension documentation for pair inference | #372 |
| Integrated scientific and recovery acceptance at production scale | #373 |

## Saved scalar publication

Write a generation with `statistics.manifest.write_statistics` and pass that
directory to `reporting.production.publish_project`. Configure
`scalar_publication.systems` with each project/system key, display label and
condition role or hex color. Named compositions select estimator, run and
group in order. Use the full measurement key, group and coordinate for an
exact selector. A short selector must resolve to exactly one scientific
identity. Combined mode groups these selections and separate mode
uses individual metric figures. Unassigned selections have a separate
fallback. PDF and SVG are the defaults. PNG can be requested.

Publication consumes only saved statistical records and copies their exact
JSON-lines export. The manifest receipts the statistics and every output.
Choose a fresh generation directory for each publication. A failed render or
changed source receipt leaves published generations intact. The scalar writer records
contiguous byte ranges per exact metric in its existing manifest. Planning
reads only that inventory. Each figure reads and verifies its own bounded
ranges and checks that interval bounds agree with uncertainty metadata.
The exact numerical export is copied without decoding.

## Periodic geometry

Named `analyses.geometry.runs` select an estimator and ordered MDAnalysis
`sites`. Each estimator accepts only the options it reads: atom,
center-of-geometry or mass-weighted endpoints; an explicit source-frame
`axis` for projection, span and orientation; `planar`; an angular
`convention` and `output`. A molecular axis (`vector`) is either the
minimum-image vector between two ordered endpoint centers (`endpoints`,
default) or the sequence-oriented principal axis of one reconstructed
selection (`principal`: the largest-eigenvalue direction of its weighted
covariance, signed from its first toward its last site; degenerate or
order-ambiguous selections are unsupported). Crossing uses two such axes,
their centers' minimum-image separation and right-handedness. Orientation
measures one axis against a fixed `axis` or, with `reference: sites`, against
a second endpoint vector from two further sites. Relative position is the
selection center minus its reference center at their nearest image, one
component per named axis of an explicit orthonormal source `frame` (default
x, y, z). Membrane-normal references belong to #353; fitted reference frames
are out of scope.

A source periodic cell is required. `core.periodic.SelectionImage` owns the
one declared reconstruction policy (`RECONSTRUCTION`). Each bonded topology
fragment holding selected sites is made whole along the breadth-first tree
paths joining those sites. Each tree bond is taken as its minimum image.
A non-tree bond closing a ring through any kept tree path is a closure:
its member paths are kept and the reconstructed bond must also lie below the
image limit, otherwise the frame is unsupported, since that ring winds
through a periodic image. Rings off every selected path are ignored.
Fragments, including unbonded single sites, are then placed around the
first fragment at the minimum image of their selected-site centers. Each
image is unique only below half the narrowest cell width (`PeriodicCell.width`).
A bond, torsion step or fragment offset at or beyond that limit leaves the
frame unsupported, so first-site compact imaging of unbonded sites is
certified rather than assumed. Requests with multi-site endpoints or spans
record the policy as their `reconstruction` criterion. Endpoint
displacements between reconstructed centers are their exact nearest image. Nearest distance considers all sites of each
canonically labelled target residue against the explicit partner selection in
scratch-bounded tiles. Orthogonal cells use lattice rounding. Skew cells
use an exact QR lattice search. Empty targets and failed geometry are
unsupported observations. Torsion categories use explicit half-open bins
partitioning [-180°, 180°).

The scalar inference engine accepts circular degree series for crossing and
torsion. System estimates average unit directions of supported replica
estimates. Block length uses the more conservative sine/cosine diagnostic.
Circular interval bounds are signed offsets around the canonical point,
with a 360° period. Ambiguous arcs and unsupported grids have no interval.

## SASA and matched burial

Enable the named SASA requests and install `mdscope[sasa]`. Bind and
execute isolated and environment source requests on the shared stream.
A residue area is the sum of its required topology sites. The
`eligible_atoms` policy (`all` by default, or `heavy`) defines which atoms
are required. Atoms the policy excludes never make a residue incomplete,
and they cannot be targets. A target that omits a required atom is
incomplete and stays unavailable. Bonded lipid-type areas sum full
eligible molecule surfaces before taking an equal-molecule mean. Results
use nm².

An empty target selection is refused at binding. A declared lipid species
with no molecules in the topology is a lipid-type group with an
absent-population state on every valid frame.

The FreeSASA evaluation checks each target against all relevant occluder
sites and uses an analytic area for disjoint inflated spheres. Periodic
evaluation accepts cells only when their heights safely permit a unique
occluding image.

Known limitation: scratch is linear in the occluder count, but each frame
scans every occluder once per target site. That is O(targets × occluders)
distance work plus one FreeSASA call per target, with no cell-list pruning.
Production performance remains open.

Bind the full request set with `bind_measurement_selections` for the saved
`publish_burial` transform. Before reading any parent, it verifies:

- both parents are `sasa` requests, ordered isolated then environment;
- the burial request carries the environment run and its selections;
- every parent stream is one `residue_or_lipid_area` role in nm²;
- the exact target, isolated reference, algorithm, eligible-atom policy,
  radii, probe and frame receipts.

Groups absent from both parents stay absent populations. Logical frame correspondence
allows different physical stripe layouts. The derived evidence retains both
jointly supported parent roles and their receipts. Burial subtracts the
environment role from the isolated role, with no unit conversion at this
stage.

## Aligned RMSD, gyration and secondary structure

Configure named `rmsd`, `radius_of_gyration`, `shape_anisotropy`, and
`dssp` runs with an explicit atom selection. RMSD binds the fit reference
and the potentially separate measurement reference in each topology's
order and reads the shared fitted phase. Collinear fit references are
refused. Degenerate current fit geometry yields missing RMSD.

The fitted phase has one coordinate preparation and one fit per frame. With
a source cell, the fit sites are placed by the shared reconstruction policy
(`SelectionImage`) and the rigid fit is computed from that image. Each fitted
observer's own sites are placed together with the fit sites only, then
translated so that those fit sites coincide with the shared fit image, and
the shared fit is applied. A frame whose fit image is ambiguous is invalid
for every fitted observer; one whose observer image is ambiguous, or places
the fit sites differently, only for that observer. Adding, removing or
replaying another fitted measurement therefore never changes a measurement's
coordinates, values or support. RMSD and RMSF share this preparation, and
the fit reference identity records the policy. Observers on one site set
share one fitted view. Views are built one site set at a time and released
before the next is fitted, so a frame holds one full fitted coordinate array
and the transform's two temporaries, however many fitted site sets are
pending.

Periodic gyration places its selection with the same policy and records it
as the `reconstruction` criterion. It uses positive topology masses by
default, or equal weights when configured. Use nonperiodic mode
for a source already reconstructed into one explicit coherent image. Zero
trace gives zero radius and unavailable relative anisotropy.

DSSP uses full-state `mkdssp`, with its exact version declared in the run.
Install the backend and its required chemical-component data. The temporary
PDB mapping gives each complete backbone segment a separate chain identity
and preserves topology-local chain and residue keys in saved evidence.
Before writing the PDB, the observer places the backbone sites with the shared
reconstruction policy. Within a residue it binds N–CA, CA–C and C–O. A
segment is a run of residues of one chain joined by topology C–N peptide
bonds; a missing bond starts a new segment whatever the residue numbering,
and multi-residue DSSP needs topology bonds. Segments and
chains are placed relative to each other at the minimum image of their
centers, so interchain bridges see one coherent image. An ambiguous image
leaves the frame unassigned. Only the blank loop column and the letters
`HBEGITSP` are admitted from mkdssp. The saved code `C` encodes the blank.
The canonical code alphabet (`contracts.measurements.DSSP_STATES`) is the
`residue_state` evidence domain, so a code outside it is refused when
evidence is written, read or admitted.
Incomplete backbone or omitted assignments remain missing. Configurable
state fractions are reduced from the full saved codes. The backend uses one
temporary frame at a time and the classic DSSP/PDB numbering limits apply.

## Nonlinear residue RMSF

Declare named `rmsf` runs with an explicit fit reference and residue
selection. The default site mode takes one Cα per selected protein
residue. Use `sites: selected` for explicitly declared multi-site
populations. Aligned source chunks preserve each chain/residue's named
Cartesian site evidence. The reader can project a single residue.

`infer_rmsf` admits replicas through `admit_replicas` and then checks, for
the requested canonical `(chain, chain:RESNAME:resid)` residue:

- that every replica publishes that canonical residue (a substituted
  residue is a different identity and is refused);
- the configured site mode's required population (one `:CA` site in Cα
  mode, distinct named sites otherwise) and exact site chemistry/name
  correspondence;
- one exact fit reference among replicas that share a topology;
- one canonical fit correspondence among all replicas
  (`EvidenceBinding.fit_correspondence`): the fit sites' canonical residue
  keys and atom names with their reference coordinates, independent of
  topology atom order. Fits without unique canonical site identities have
  none and are refused.

The caller's `fit_definition` names the fit in the result identity; it is
never the evidence of correspondence. A frame supports a residue only when every required site is
observed. A frame missing any site is a missing observation. Each draw
recomputes weighted site variance, takes site square roots and then
averages sites. One replica can support a temporal interval; hierarchical
system and direct intervals reuse the common resampling machinery.
Missing coordinate series or an irregular retained grid allow supported
point estimates but no temporal confidence interval.

## Structural publication

Write exact structural statistical records and use `structural_publication`
with the existing saved publication transaction. RMSF, SASA and matched
burial are in scope. A residue profile uses the canonical
`(chain, chain:RESNAME:resid)` group and is placed at its resid. A
bonded-lipid result uses one category key. Correspondence across
independently built topologies is equality of these canonical groups,
admitted by `admit_replicas`; no caller mapping is accepted.

Each SASA or burial binding records, per group, its target chemistry and
eligible count (`EvidenceBinding.eligible_population`):

- a residue records its canonical key, its sorted target atom names and its
  atom count;
- a bonded lipid type records its per-molecule atom set and its molecule
  count;
- a declared absent species records an empty set and zero molecules.

`infer_surface` refuses a group with nonuniform site chemistry. It refuses
chemistry that differs between any two contributing sources, and replicas of
one system with different eligible populations. A lipid type that is absent
in every frame stays an absent population through replica, system and
direct-contrast records. The categorical figure labels it explicitly. The bounded scalar record inventory
projects only the exact rows in each preflighted figure.

Residue axes have separate coordinated chain panels and break at missing
estimates or absent sequence positions. Intervals remain pointwise.
Optional sequence annotations come from configuration. Region shading
requires at least four contiguous positions supported in the displayed
series. DSSP state publication belongs to #369. Figures and exact exports
are committed together as immutable generations.

## Geometric pair evidence

Named `analyses.contacts.runs` define exact left and right selections,
residue or bonded molecular-type entity axes, a distance cutoff in Å,
inclusive or strict equality, optional `exclude_neighbors` sequence separation for
residue × residue axes and optional `salt_bridge` chemistry. Requests on the
same left and right atoms share one source search per frame at their largest
cutoff. `contact_pairs` takes MDAnalysis grid candidates with a guard band,
re-measures each candidate with the canonical `PeriodicCell` minimum image
in float64 and filters it exactly; each criterion then filters those hits at
its own cutoff and equality, which equals a direct search. A cutoff must stay
below half the narrowest cell width, where the minimum image is unique.

The contact `budget_bytes` (default 64 MiB) is a computational resource
outside the scientific identity; one shared search uses the smallest
declared budget and holds it for every allocation that is live during one
of its frames. `budget_shares` divides it once, at construction:

| Share | Holds | Accounting | Enforced |
|---|---|---|---|
| candidates, ¼ | grid candidates, exact re-measurement, one chunk's hits | `CANDIDATE_BYTES` per bounded candidate | left atoms are chunked to fit; a single site above it is refused |
| sites, ⅛ | per-atom bins, bounds, census and native grid coordinates | `SITE_BYTES` per searched atom | refused at construction |
| retained, ⅛ | every reduction's frame rows until a flush and the flush payload | `FRAME_BYTES` per group per frame | `max_frames`; the first frame beyond it is refused before it is kept |
| reduction, ½ ÷ reductions | each reduction's groups, accumulators, deduplication copies and frame joins | `GROUP_BYTES` per group, `ROW_BYTES` per accumulated row | groups refused at construction; distinct pairs refused once they exceed it; each chunk's incoming copies are in the candidate share |

Concurrently active reductions (one per criterion and reduction kind:
pairs, coordination or bridges) therefore divide the reduction half rather
than each assuming the whole budget, and separate searches (different
atom sets or chemistries) each hold their own budget. Before any grid search,
`candidate_bounds` bins only the searched atoms, never the whole frame, in
a periodic fractional grid whose bins are at least the search radius wide
along every cell normal, so each left atom's 3×3×3 bin block bounds its
candidates. A frame whose retained rows do not fit is refused with the
largest admissible `trajectory.chunk_frames`.

The constants are upper bounds calibrated with `tracemalloc`: resident
groups measured about 150 bytes, retained rows 16 and flush payload about
36 bytes per group per frame. `scripts/contact_budget_evidence.py` builds,
updates one full retained chunk and flushes a dense residue × residue search
at liquid density (4.5 Å) under the default budget:

| Residues (atoms) | Criteria | Groups per criterion | Frames per flush | Traced peak | Peak RSS growth |
|---|---|---|---|---|---|
| 120 (360) | 1 | 7,260 | 12 | 7.7 MB | 12.5 MB |
| 250 (750) | 2 | 31,375 | 1 | 12.6 MB | 31.1 MB |
| 360 (1,080) | 1 | 64,980 | 1 | 14.4 MB | 33.1 MB |

Each chunk's search releases its candidate pair array and displacement
vectors before the reductions consume the exact hits, so only the hits
(`li`, `ri`, `d2`) and one reduction's transient copies are live together.
In an adversarial cluster (ten 60-atom residues within 2 Å, every bounded
candidate an exact hit, 8 MB budget) one frame's traced peak is 1.6 MB
against the 2.0 MB candidate share; it was 2.2 MB while the search kept
those arrays (`test_dense_chunk_transients_stay_within_the_candidate_share`).

The enforced ledger is the guarantee for allocations Python can see; traced
peaks are observations within it. There is no enforceable total-memory
guarantee. Process peak RSS also counts allocations outside the ledger's
reach:

| Allocation | Scale | Characterization | Enforced |
|---|---|---|---|
| FastNS native result buffers | per candidate pair of one chunk | 81–92 B per pair beyond the returned array (`contact_budget_evidence.py --native`, 1–16 million pairs); released when the search returns, before any reduction runs | no; estimated within `CANDIDATE_BYTES`, so chunking bounds it in proportion |
| FastNS native cell grid | per searched atom and grid cell | float32 coordinates and cell lists | no; estimated within `SITE_BYTES` |
| Allocator arenas, capacity growth and fragmentation | process | not attributable to one allocation | no |

Peak RSS growth in the table above therefore exceeds the traced peak and is
not bounded by the ledger. Retained frame rows are dense over every group, which makes them the
binding share for large residue × residue axes at the default
`trajectory.chunk_frames`; sparse retained rows, a native-grid accounting
term and a whole-run peak-RSS benchmark are documented optimization
opportunities, not implemented here.

MDAnalysis is pinned at ≥ 2.11. `scripts/fastns_triclinic_evidence.py`
compares FastNS self-search pairs with exhaustive lattice minimum images for
40 random cells (24–34 Å edges, 120 atoms, 5 Å cutoff) per angle set:

| Cell angles | 2.10.0 missed pairs | 2.11.0 missed pairs |
|---|---|---|
| 90/90/90 | 0 | 0 |
| 70/80/110 | 51 | 0 |
| 60/60/90 | 0 | 0 |
| 60/70/60 | 50 | 0 |
| 110/100/70 | 10 | 0 |

Neither version returned a pair beyond the cutoff. Missed candidates cannot
be recovered by exact re-measurement, so 2.10 would silently drop contacts
in skewed cells.

`PairReduction` keeps atom-pair multiplicity, distinct physical pairs and
possible-pair exposures apart. Residue entities carry canonical
`chain:RESNAME:resid` labels. Physical self pairs and declared sequence
neighbours are excluded from hits and possible pairs alike. Sequence
neighbours are residues of one labelled chain whose biological resids differ
by at most `exclude_neighbors`; the bound residues need chain or segment
labels, one resid per residue in each chain and no insertion codes, so
topology order is never taken as sequence separation. Identical populations
use unordered pairs with `N(N-1)/2` same-type exposures and two directed
incidences per same-type pair; other populations must be physically
disjoint. A residue × molecular-type pair is a self pair when the residue
belongs to that bonded molecule: the residue counts only other molecules of
the type, in hits and exposures. Molecular-type axes require bonded
ownership, so a multi-residue lipid is one molecular entity but several
residue entities.
Every pair estimator also saves matched sparse presence and eligibility for
screening, including measured zeros on event-free supported frames; an
invalid or cell-less frame is a missing observation. The writer expands
sparse presence within bounded stripes. Salt bridges require verified
opposite charged protein atom roles and exclude inorganic ions.

## Coordination, occlusion, composition and bridges

The same `analyses.contacts.runs` section expands coordination counts,
site-normalized coordination, coordination occupancy, connected partner
fractions, residue occlusion, composition enrichment and shared-entity bridge
occupancy. `left` is the target and `right` the partner. Every contact run on
identical selections, pairs included, reduces the one shared search, within
the smallest declared budget. `CoordinationReduction` counts distinct
partner entities per target group, so a partner touching several sites
counts once and a union is not a sum of residues. It also counts distinct
touched target sites. Targets group as a `union`, per `residue` or as a
bonded `molecular_type` population. Partners are bonded molecular types or a
`union` of residues.

A target atom never counts its own partner entity: its own molecule for
molecular-type partners, its own residue for residue partners.
`exclude_neighbors` also drops partner residues of one labelled chain within
that biological resid separation, validated as for pairs. Target and partner
atoms may overlap only with `exclude_neighbors`. Denominators are exact after
these exclusions, per target unit: a union or residue group is one unit, a
population group's units are its bonded entities. A partner entity is
eligible for a unit only if some pair of their atoms is not excluded. A
group's partner population is the partners eligible for any of its units,
its target population the units with at least one eligible partner (one for
an eligible union or residue), and its site population the target atoms
some partner of that type can reach (for a population, its eligible
entities). A group with no eligible site or partner is an absent
population, never a zero; an empty target or partner selection makes every
group absent.

Per frame a group saves the sum of its units' distinct partners (for a
population, its distinct target-entity × partner-entity pairs), its occupied
units, the sum of its units' connected fractions, each over that unit's own
eligible partners, and its distinct touched sites. The approved population
means (the #347 role-contract amendment, owner-approved) divide these
per-target sums by `target_population`:

| Estimator | Evidence roles | Frame estimate | Union or residue target |
|---|---|---|---|
| `coordination_occupancy` | `occupied_target_count`, `target_population` | occupied / eligible targets: the equal-target mean occupancy | 0/1 over 1, the target's presence |
| `connected_partner_fraction` | `unique_partner_count`, `partner_population`, `connected_fraction_sum`, `target_population` | summed per-target fractions / eligible targets | the one target's connected partners over its eligible partners |
| `unique_hbonded_partner_count` (#351) | `unique_partner_count`, `target_population` | summed per-target partners / eligible targets | the union's or residue's distinct partners over 1 |
| `normalized_coordination_count` | `unique_partner_count`, `site_population` | per-site (union, residue) or per-entity (population) mean | unchanged |

`target_population` is topology-fixed, so the mean of these frame estimates
is the equal-target mean, not presence or partners pooled across the target
union. The population form of `coordination_count` is the normalized count
with a population target and stays refused with that pointer.

The role contracts also declare which aligned role bounds another
(`EvidenceRoleContract.at_most`): `occupied_target_count` and
`connected_fraction_sum` never exceed `target_population`, and
`local_count` and `available_count` never exceed `local_total` and
`available_total`. Publication (`write_evidence`) and saved admission
(`verify_evidence`) compare each pair cell by cell on their observed
support, after the support digests agree, and refuse a contradiction; a
float sum may exceed its integer bound only by 1,024 units in the last place
of the bound, the rounding of a sum of per-target fractions. Zeros, absent
populations, missing frames and an empty local composition (an undefined
pooled ratio) are unaffected. No validation payload is retained: a role
stripe that arrives before its partner leaves only its staged (publication)
or committed (admission) part receipt, and when the partner arrives on the
same group and grid stripe that one stripe is reread, receipt-verified, and
compared. A comparison therefore holds the arriving stripe and one reread
stripe, each within `max_part_bytes`, however many groups a role-major batch
carries. The receipts kept never span grid stripes (a producer delivers a
stripe's bounded roles before the next stripe's, as every producer and
`iter_evidence` do), tracked by one current-stripe marker, and each arrival
costs constant work. For 128 groups whose unmatched occupied-count stripes
total 20 MiB, beyond the 16 MiB admission budget, the writer keeps 0.92 MB
(the live grid stripe, receipts and digests) between the two role batches,
counting only live allocations made under `core/evidence_io.py` after a
warm-up publication, apart from Python 3.11's interpreter-wide interning of
path components, and peaks
at 21.9 MB, the
validation of the caller's own batch; holding the stripes kept 21.7 MB and
peaked at 42.7 MB. Admission of that generation peaks at 1.6 MB. A refused
contradiction leaves no generation or writer staging, so publication can be
retried from the committed parts
(`test_role_major_publication_holds_no_unmatched_validation_payload`).

Every allocation of the reduction is charged to its share before it is
made: its groups (`GROUP_BYTES`), then the per-unit denominators kept for
the run (`UNIT_BYTES` per unit × declared partner group) and one per-frame
count chunk (`COUNT_BYTES` per unit × declared partner group for a chunk of
units fixed at construction: distinct partners, connected fractions, their
occupancy masks and the cast and division temporaries), then, at
construction only, the eligibility class tables (`CLASS_BYTES` per target
or partner atom), the unit × partner-entity reach (one byte each, kept until
every class row is seen) and the chunked exclusion scratch
(`ELIGIBILITY_BYTES` per class pair). Each frame's per-target counts are
reduced one unit chunk at a time, so no unit × group mapping, fraction array
or temporary spans every unit at once. The exclusion scratch is widened only
by the partner types present in the selection; a declared partner category
with no molecule contributes its zero columns to the retained and chunked
per-unit arrays and nothing else. Per-type counts of the reach are taken one
partner type's column block at a time, never by widening the whole reach. The construction scratch is freed before the
first frame, and the remainder after the groups and run denominators bounds
the accumulated partner and site identities at `ROW_BYTES` each. An
oversized configuration is refused before the allocation with the quantity
that exceeded the share and the guidance to raise `budget_bytes` or narrow
the selections. For 4,000 residues × 4,000 waters the 16 MB reach is
refused at a 25 MB budget (it used to be allocated uncharged, a 19.6 MB
construction peak against a 12.5 MB share), and at the default budget the
construction peak is 20.3 MB within the 33.6 MB share
(`test_unit_partner_reach_is_charged_before_it_is_allocated`). For 2,000
target waters against one present ion and 999 declared but absent partner
categories, construction and one frame peak at 20.0 MB within the 67.1 MB
share (the unchunked count used to peak at 82.5 MB), and the 16 MB retained
denominators are refused at a 16 MB budget
(`test_population_counts_with_absent_categories_fit_the_share_or_are_refused`).
The native FastNS cell grid, which scales with box volume, remains the
documented estimate within `SITE_BYTES` described above.

Composition enrichment saves the union target's local counts and the
matched availability per frame. The global reference is the eligible
molecules of each type in the same population. With a `reference` selection
(matched local reference) the target and reference regions are searched
together and must be disjoint. Availability is then the distinct molecules
of each type contacting the reference region in the same frame. Both totals
sum every observed type. Every observed frame keeps its matched counts,
including a reference region without a type in that frame: that is a
measured zero, not an invalid frame, because the fold is judged on pooled
counts (below), and dropping such frames would bias the fold toward frames
whose reference holds the type.

`statistics/composition.py` infers it from saved evidence only. A replica's
fold for a type is the matched composition fold of its pooled observed
frames, `(ΣC_s/ΣΣC)/(ΣA_s/ΣΣA)`. An entirely empty local composition
(`ΣΣC = 0`) or a reference without the type (`ΣA_s = 0`) is undefined, an
invalid denominator; a type absent from a nonempty local composition has
fold zero, and its all-zero draws are valid. Temporal draws resample whole
frames, so the four counts stay paired, in moving blocks sized from the
fold's linearized influence, and recompute the fold in each draw; a draw
whose resampled fold is undefined leaves the interval unsupported instead of
conditioning it on defined draws, and a missing frame leaves the replica
point-only. Equal-replica system means and direct contrasts are the shared
scalar engine's. Composition types are categorical, so no occupancy screen
applies.

`BridgeReduction` joins exact (target residue, partner entity) contacts of
one frame on an identical partner entity. It stores sparse shared presence
per unordered target-residue pair and bridge type. The quadratic group grid
is sized at `GROUP_BYTES` per group against the reduction share before it is
built. Each frame's join expansion is the sum of the squared touching counts
per bridge entity; it and the accumulated contacts split the rest of the
share (`JOIN_BYTES`, `ROW_BYTES`) and the expansion is checked before it is
allocated. A contacts bridge is geometric: the
salt-bridge criterion is approved only for occupancy, counts, coordination,
neighbors and episodes, so a `salt_bridge` bridge is refused. The
hydrogen-bond water bridge reuses this join (Hydrogen-bond triplets).

Deferred variants of rows 16 and 27–32, with their dependencies:

| Variant | Dependency |
|---|---|
| Leaflet-resolved composition enrichment (`leaflet` axis) | Per-molecule leaflet assignment from membrane surface geometry, #353 |
| Spatial (non-contact) composition regions | Region membership from density and radial evidence, #367 |

## Hydrogen-bond triplets

`analyses.hydrogen_bonds.runs` expands H-bond occupancy, counts, unique
H-bonded partners, bonds per reference entity, H-bonded neighbors per
entity and the H-bond-qualified connected partner fraction. Each run names `left`/`right` populations as contacts do, plus
`hydrogens` and `acceptors` chemistry selections; only their atoms within the
populations take part. Chemistry is validated from topology elements before
any frame is read; atom names never stand in for a missing element. Each
declared hydrogen must have element H and exactly one bond, to a donor of
element N, O or S in its own population (`IdentityTable.bonds`); each
acceptor must be N, O, S, F or Cl (`DONOR_ELEMENTS`, `ACCEPTOR_ELEMENTS`).

The user declares which atoms act as hydrogens and acceptors; MDscope does not
infer chemistry. Validation proves only that the declarations are physically
admissible: elements present and in the allowed sets, and a single covalent
donor per hydrogen taken from topology bonds. It does not judge protonation
states, tautomers, charge, or whether an admissible atom is a chemically
sensible acceptor (a carbonyl and an ether oxygen are both O). Those choices
stay with the declaration, which is part of the request's scientific identity.

`hydrogen_bond_triplets` reuses `contact_pairs` for exact donor–acceptor
distances and measures the D–H···A angle at the hydrogen from minimum-image
vectors. The search and its expansion to every bonded hydrogen share the
candidate share of the search budget: donor–acceptor chunks are sized for
the donor with the most hydrogens (`CANDIDATE_BYTES` plus that many
`TRIPLET_BYTES` per candidate) before any hit is expanded. `cutoff_A` (default 3.0 Å) and
`angle_deg` (default 150°) share one `inclusive` convention. A D–H bond or
candidate H···A arm of at most `ARM_TOLERANCE_A` (10⁻⁶ Å) has no direction:
the detector raises `UndefinedGeometry` and the shared search leaves that
frame a missing observation instead of assigning an angle.

`HydrogenBondSearch` is the contact search with those triplets as hits: each
triplet is one left × right row in whichever direction donates, so
`PairReduction` counts triplet multiplicity apart from distinct physical
pairs (pair presence) and `CoordinationReduction` counts distinct partners.
On identical populations a triplet maps both ways but stays one row (donor
left); their reducers count it as one unordered pair or symmetrize it. On
partially overlapping target and partner populations (partner reducers only,
with `exclude_neighbors`; pair and bridge reducers refuse them) a triplet
between two atoms in both populations is one row per direction, so each
target counts its connected partner: for targets A, B and partners A, B, C,
one A→B bond gives each target one connected partner of its two eligible
ones. The partner reducers count distinct target × partner identities, so
the second row adds no triplet or physical pair
(`test_partially_overlapping_targets_each_count_a_shared_hydrogen_bond`).
Both reducers receive every atom's donor/acceptor role bits. An entity pair is
possible only when one entity holds a donor facing an acceptor of the other,
after the self, intramolecular and sequence exclusions of its axes; a group
with no such pair is an absent population, distinct from an eligible
event-free zero. Identical populations count each triplet once and normalize
bonds per reference as `2 H_AA / N_A`. The directed reference population
`N_A` of a type pair (A, B) counts the A entities that hold a role facing some
B entity other than themselves, so entities that cannot donate to or accept
from B are not in the denominator. Without roles (geometric contacts) every
A entity with a B partner counts.

`PairReduction` counts possible pairs from each label's census of entity
role classes and enumerates only excluded entity pairs (a residue with its
own molecule, or sequence neighbors within `exclude_neighbors`). Their count
is fixed before any pair array is built (at most one molecule's residues per
entity, or `2 exclude_neighbors + 1` neighbors per residue), and they are
removed in chunks of `EXCLUSION_BYTES` per pair within the reduction share,
after its groups and the per-entity index arrays. The directed references
are built only when an incidence estimator first reads them, as one label
× label matrix within the groups' share; participation profiles never build
them. A 2000-residue participation profile measured a 1.6 MB construction
peak (289 MB before, against a 16.8 MB share), and a 10000-residue union
total excluding 200 sequence neighbors 5.4 MB (248 MB before, against
67.1 MB).

H-bond runs also take `unique_hbonded_partner_count` and
`connected_partner_fraction` population targets (`molecular_type` target
axis): `CoordinationReduction` applies the same facing-role eligibility to
each target entity's own partner denominator, so the saved
`target_population` and `connected_fraction_sum` follow the coordination
roles above with H-bond-qualified connections.

`hydrogen_bond_count` also takes a `union` partner axis. `["union", "union"]`
is the selection-wide total, each triplet once. `["residue", "union"]` or
`["molecular_type", "union"]` on identical populations is a participation
profile: each triplet counts once for each distinct label it touches, so a
bond between two reported residues counts for both and the profile is not
summed to a total. On disjoint populations it counts each label's triplets
with any partner. These are `PairReduction` groupings of the same triplets,
not a separate detector.

`shared_entity_bridge_occupancy` under `hydrogen_bonds` is the water-bridge
criterion on the same triplets: the bridge entity must donate two different
hydrogens to acceptors of the two target residues in one frame. The search
passes each hit's donated hydrogen to `BridgeReduction`, whose join also
requires distinct hydrogens; a bifurcated single hydrogen or a one-sided
(accepted then donated) path is not a bridge. Target residues without an
acceptor, and bridge types without an entity holding two declared hydrogens,
are absent populations. Other bridge orientations are not covered.

## Derived episodes, survival and matched-state statistics

Estimators 46–49 are saved-only reductions of their exact configured
parents' committed framewise evidence. Nothing is decoded from a trajectory
and no derived evidence is persisted: the parents already retain the event
identity, sampled coverage and matched observations that MEASUREMENTS.md §6
requires ("shared episode records for KM and RMST"; "reuse existing exactly
matched framewise states/observables; no duplicate input series"). Requests
come from `analyses.derived.runs` (`config/runs.py::_derived_requests`) with
the `saved` coordinate role, no selections, and the parents' keys as
dependencies. The frame stream never plans them. The accepted parents and
the episode joining rule (`GapPolicy`) are contract data in
`contracts/measurements.py`, shared by authoring and the kernels.

| Run | Parents | Group | Criterion |
|---|---|---|---|
| `restricted_mean_episode_duration`, `event_survival_function` | `events`: residue × residue contact or H-bond occupancy (one persistent physical target–partner pair per group) | the parent's identity | `horizon_ps` (required), `gap_ps` (default 0), optional survival `duration_step_ps` dividing the horizon |
| `state_conditioned_mean` | `state`: DSSP `codes` + `label` at one residue, a conformational-category bin, or an event identity `present: true/false`; `outcome`: a linear framewise observable | (`outcome feature`, label) | exact state and outcome groups |
| `correlations` | `x`, `y`: two different linear framewise observables | (`x feature~y feature`,) | `method` pearson (default) or spearman |

Episodes measure physical residence, so their parent must identify one
persistent target–partner pair (MEASUREMENTS.md §4). Every label of a
residue axis is one chain-aware topology residue, so only residue × residue
contact and H-bond occupancy qualify. Grouped presence — a molecular-type or
union axis, coordination occupancy (any partner of a species) or a
shared-entity bridge (whose shared partner may change between frames) —
stays present while exchangeable partners replace each other, so its run
length is the persistence of a grouped contact or connectivity state, a
distinct estimand that is not approved. `residence_refusal` refuses such
parents at authoring and again against the admitted parent's fingerprinted
criterion. Grouped presence remains a valid configured *state* for
conditional means.

Linear framewise observables are the contact-family frame quotients that
pair inference already defines and SASA, minimum distance, RMSD and
endpoint distance. Wrapped angles and other pairings are refused until the
#373 audit.

**Kernels** (`analyses/derived.py`, canonical numerical owner):

- `extract_episodes` codes each sample as detected, confirmed absent
  (observed, eligible, valid frame) or unknown. Detections join when no
  unknown sample lies between them and they are adjacent or at most
  `gap_ps` apart. An episode's duration is its observed span
  `t[last] − t[first]`, so a one-frame episode lasts 0 ps. Its onset is
  observed only after a confirmed absence. It ends as an event when a
  confirmed absence outlasts the tolerance; unknown coverage or the window
  end before that censors it. Unknown coverage is never bridged or imputed.
- On a validated regular grid (`regular_cadence`: every step within
  `REGULAR_RTOL` = 1e-6 of the mean step), `extract_episodes(...,
  cadence_ps=Δ)` measures every elapsed time by its whole interval count.
  This covers spans, the gaps that tolerance bridges, and the absences that
  outlast it. Each count k becomes the canonical duration
  `canonical_durations(k, Δ)`: k·Δ written to 12 significant digits.
  - Physically equal sampled spans and interruptions therefore tie and
    compare identically, whatever the time origin or the last bits of the
    observed timestamps. On t = 0.37·i, two-frame spans would otherwise read
    0.7399999999999999, 0.74 or 0.7400000000000002.
  - A failure and a censor of one count share one pre-time risk set.
  - A three-interval span supports a 1.11-ps horizon.
  - `onset_ps` keeps the observed timestamps as provenance.
  - Without a cadence, observed differences are used as they are, so
    genuinely irregular histories keep exact spans.
- `survival_curve` is onset-defined Kaplan–Meier: tied failures act against
  the risk set before their time, censored episodes stay at risk at their
  own time and leave afterwards. It returns the exact step knots with risk,
  event and censor counts; `SurvivalCurve.evaluate` evaluates any durations
  without extrapolation (NaN beyond the largest observed duration unless
  survival reached zero).
- `restricted_mean` is the exact finite step integral to the horizon, or
  `None` when the curve does not support it.
- `state_conditioned_mean` and `paired_correlation` (Pearson, or Spearman
  with average ranks) are the matched-sample reductions; a constant variable
  or fewer than two pairs has no coefficient.

**Inference** (`statistics/derived.py`): `_column` projects one parent
group's role columns on the common window with `iter_evidence`, one stripe
lease at a time, into arrays sized by the manifest.

- `infer_episodes` extracts episodes per replica and identity. Every
  compared history must be sampled at one common regular physical interval.
  The first validated history's canonical cadence becomes the reference.
  The others must match it and use it, and it is recorded as
  `EpisodeSupport.sampling_interval_ps`. All durations are canonical
  interval counts of that cadence. An irregular history or a missing
  trajectory interval is refused, never bridged, and different resolutions
  are never compared. Replicas whose curve supports the horizon form one
  fixed membership for every duration; systems average their curves (or
  RMSTs) equally.
- Saved survival records sit at the exact steps: duration 0, every
  replica's knots inside (0, τ), τ and the optional regular grid. Each
  replica, system and contrast record is then its right-continuous step
  function (a value holds until the next coordinate), so a renderer draws
  the exact curve and its step sum is the RMST. RMST records keep their
  exact `SurvivalStep`s through τ (knot, risk set, completed and censored
  episodes, survival); a system's steps are the equal-replica mean curve
  with summed counts.
- **Persistence refinement (owner-approved).** Per-episode bound tables are
  not saved twice; they are reconstructed exactly from the immutable parent
  evidence. A replica record's provenance is complete for that:
  - the coverage receipt (grid digest) and evidence receipt (parent
    scientific id) select the parent generation;
  - the window, group, gap policy, convention and canonical cadence fix the
    extraction.

  Re-extracting from that provenance reproduces the episode table, the
  episode counts and the saved steps exactly
  (`test_regular_grid_steps_and_rmst_match_interval_count_oracles_and_reconstruct_from_provenance`).
  The exact survival steps stay saved.
- A system interval needs every expected replica to support the horizon
  (MEASUREMENTS.md §5: no complete-population interval while a required
  replica is unsupported). It resamples those replica curves with
  replacement (`draw_key(seed, identity, group, system, "replica_clusters")`;
  one draws × replicas index table per system serves every coordinate);
  episodes are never resampled. Contrasts subtract the systems' draws on the
  same ordinal and need both systems complete. A supporting subset keeps a
  descriptive mean (`EpisodeSupport.status` `incomplete_support`, explicit
  expected and contributing replicas); the small-replica warning counts
  contributing replicas. A replica without support keeps its own record with
  status `horizon_unsupported`. Replicas of one system must publish one
  identity inventory, so only a whole system can lack an identity (an
  absent population); one that is never detected has an empty risk set
  (an invalid denominator, never zero). Pair-shaped parents apply the exact
  20% occupancy screen to the draws only.
- `infer_paired` admits every parent and requires the same replicas and
  systems. Before any column is decoded, every replica's parent manifests
  must share topology, source, frame range, window and grid digest, whether
  or not the selected group exists there; the projected ordinals, source
  indices and times are compared again once decoded. Each parent reuses the
  pair inventory check (`pairwise.group_inventory`): replicas of one system
  publish the same canonical identities, so only a whole system can lack a
  group (an absent population). A SASA parent reuses the surface check of
  bound site chemistry (`surface.surface_group_chemistry`). Linear
  observables use the pair frame quotients (`pairwise.FRAME_TERMS`,
  `frame_terms`), not a copy. Per-sample states keep absent population, missing
  observation and invalid denominator apart. A conditional mean is the
  ratio of in-state outcome sums, passed to `infer_scalar` as rows
  `(outcome, 1)` in the state and `(0, 0)` outside it (any sample with a
  valid label), so every paired moving-block draw recomputes it; an
  in-state sample needs a valid outcome. Its dependence diagnostics are the
  ratio linearization and the in-state indicator, and `infer_scalar`'s
  `observations` hook makes its effective support the in-state outcome
  count over their largest statistical inefficiency, so it never exceeds the
  in-state observations (a constant in-state outcome no longer counts every
  frame). `ConditionalSupport` keeps the valid-label, state-assigned,
  jointly valid and in-state outcome counts and why a mean is unavailable:
  a state never visited is an absent population, a visited state without a
  valid in-state outcome is missing (or invalid), and no label coverage is
  missing. A label group that is not published, or is published with every
  sample an absent population, is `state_population_absent`. Occupancy is a separate record
  (`metric_coordinate ("state_occupancy",)`) over every valid label.
  Correlations pass matched `(x, y)` rows, so each draw resamples x and y
  together and recomputes (re-ranks) the coefficient.

Each adapter splits its budget between a decoder lease and the rest
(`derived._admit_metadata`). Before `admit_replicas` loads any parent manifest,
the split uses only manifest file sizes (`evidence_io.manifest_read_bytes`,
shared with the profile preflight). It distinguishes three kinds of
allocation:

1. **Persistent (the rest).** Each retained manifest is charged 16 KiB plus 5
   bytes per file byte. That covers the decoded receipts and part inventory,
   and the inventory projection `iter_evidence` holds while that manifest's
   column decodes. The rest must hold every persistent charge before the
   numerical working set is charged (see "Before decoding"); otherwise the
   run is refused before loading.
2. **Transient (the lease).** One whole decode of a manifest is allowed 16 KiB
   plus 10 bytes per file byte, and the largest parent's allowance is used.
   A decode includes its JSON, its recomputed receipts and digests, and its
   inventory build. It happens when `admit_replicas` loads a manifest, and
   when `iter_evidence` reloads it once per decoded column to refuse stale
   evidence. The lease is half the budget, or this allowance if that is
   larger. Ordinary multi-replica configurations already satisfy the
   allowance and keep half the budget; a single large replica, or one
   manifest much larger than the others, raises the lease. If the remaining
   budget cannot hold the persistent charges beside that lease, the run is
   refused before any manifest is loaded.
3. **Stripes (the lease).** `verify_evidence` and each `iter_evidence` stripe
   are admitted against the lease (`_require_budget`). A decode never
   overlaps a decoded stripe:
   - a load in `admit_replicas` precedes its verification;
   - a reload precedes the first stripe of its column, after the previous
     column's generator is exhausted, and is released before that first
     stripe.

   The only state that overlaps a stripe is the column's inventory, which
   is part of the persistent charge.

So at any moment the run holds the persistent charges and the numerical
working set (the rest), plus either one decode or one admitted stripe (the
lease).

Measured on one manifest (from 2.6 KB to 1.6 MB):

| Python | Decode peak (× file size) | Decode / transient allowance | Retained + inventory / persistent charge |
|---|---:|---:|---:|
| 3.12, 3.13 | 4.5–6.8 | up to 0.47 | up to 0.70 |
| 3.11 | 5.8–9.1 | up to 0.81 | up to 0.75 |

On 3.11 a decode can reach 1.6 times the manifest's persistent charge. Most
of that is digest and decode scratch. The transient allowance covers it
without relying on capacity the retained manifests leave unused. Under the
previous half-budget lease, a single metadata-bound replica peaked at 99.3%
of its least budget on 3.11. Under the corrected split it peaks at 66.9%
(42–43% on 3.12 and 3.13). The repeated whole-manifest reload per column
costs time; it is left for deferred performance work, and the staleness
check is unchanged.

**Before decoding.** Before any column is decoded, the rest must also
cover:

- one replica's history and its scratch (`EPISODE_FRAME_BYTES`, measured at
  75–105 bytes per frame);
- one identity's retained curves or matched rows;
- the evaluation of those curves at every coordinate;
- the draw tables and distributions;
- one coordinate's records.

The check uses dimensions only:

- **Knots.** Canonical durations give a curve restricted to τ at most
  ⌊τ/Δ⌋ + 2 knots (0 to ⌊τ/Δ⌋ intervals and the first step beyond), and
  never more than its onset-observed episodes. Δ is first estimated from
  each manifest's sample count and mean spacing.
- **Correction.** Once a history's times are validated, its own cadence
  corrects the bound. A larger bound (for example, a missing interval
  outside the window inflating the manifest spacing) is charged before that
  replica's curve is built. A kept curve can never exceed its admitted
  bound.
- **Grid.** The optional duration grid is counted from
  `horizon_ps / duration_step_ps` and never built, so an oversized grid is
  refused before any allocation.
- **Coordinates.** Survival coordinates and their evaluated values, counts
  and draws are charged per knot. RMST charges its exact steps.

**Lifetimes.** Each identity's curves, evaluations, cluster tables and draws
belong to one function call (`identity_records`). They are released before
the next identity is decoded. Paired inference decodes one replica's feature
columns at a time; a column never outlives its replica's iteration or the
generator yield that hands over its matched rows.

**Measurement.** `tests/statistics/test_derived.py` measures the run-owned
`tracemalloc` peak at the least budget each adapter accepts, after a warm-up
run. Interpreter-global growth (interned paths, imports) is not charged to
the run. Memory-mapped `.npy` stripes are file-backed pages, which
`tracemalloc` does not trace; they are not counted as run-owned allocations.
The tests cover:

- dense histories;
- twelve replica curves with hundreds of observed durations (refused below
  the least budget before any decode);
- the cadence correction (refused before the curve it guards);
- manifest preflight (refused before any manifest is loaded);
- metadata-heavy parents, where manifests with many identities and parts
  decide the least budget, in three layouts:
  - four equal replicas, whose least budget keeps half-budget leases;
  - one replica, at its exact least budget, where the reload allowance sets
    the lease;
  - unequal manifests, where the largest reload sets the lease.

  In each, the tests check refusal before any manifest is loaded below the
  persistent charge plus the reload allowance. They check that each
  `iter_evidence` reload comes before its column's first stripe, after the
  previous column is exhausted, and is released before the next. They also
  check that each reload fits the lease, that the retained state fits the
  rest, and that the run peak fits the budget. On 3.11 they also confirm
  that the single-replica reload exceeds the whole persistent charge.
- weak-reference checks that no earlier replica's column, and no earlier
  identity's curve or evaluation, survives the next decode.

## Adding a measurement producer

A frame producer needs its approved `EstimatorDefinition` (already declared),
frame contracts for its evidence roles in `contracts/measurements.py`
(`_EVIDENCE_ROLES`), and request expansion in `config/runs.py` if the YAML
does not produce it yet. The code is one observer class in its family module,
`analyses/<family>.py`, and one direct call in `build_observers`:

```python
if family == "membrane":
    observers.extend(membrane.observers(requests, plan))
```

The frame loop, commit, recovery, replay and publication need no change. The
two synthetic observers in `tests/pipeline/test_replica_stream.py` (about 40
lines each, for whole-leaflet APL roles and aligned RMSD) show the complete
contract; [EXTENDING.md](EXTENDING.md) lists every file an analysis touches. A producer that needs state across chunks (multi-origin
displacement, episodes) must add checkpointed state explicitly when it lands.

## Retained and removed components

| Retained | Why |
|---|---|
| `contracts/measurements.py`, `contracts/outputs.py` evidence types, `config/runs.py` requests and binding, `config/validation.py`, `core/molecules.py` | Accepted #349 identity contracts |
| `core/evidence_io.py`, `pipeline/persisted_inputs.validate_saved_evidence` | Accepted #359 evidence generations and admission; the persisted-input module keeps only this function |
| `core/alignment.fit_transform`, `apply_transform` | Validated Kabsch fit, extracted for the fitted phase |
| `core/glycans.py`, `core/sequence.py`, `core/persistence.py`, `core/provenance.py` | Imported by the retained contracts and topology binding |

Removed from this branch: the legacy CLI and authoring, planning and
registry, all legacy observers (`observables/`, `interactions/`,
`mechanisms/`, `systems/`), legacy statistics and reporting, the fused
pipeline (`fused_*`, `runner`, `replica_tasks`, `preflight`), chunk-file
checkpoints, the SDC4 YAML and SLURM scripts, and every test of removed
behavior. #372 removed the legacy YAML schema (`config_schema.py`,
`config/defaults.py`, `config/validators/`, `config/mechanisms.py`, the
legacy `OPTION_RULES`), the legacy output descriptors of `contracts/outputs.py`,
the legacy statistics metric contracts of `contracts/statistics.py`,
`contracts/state_feature_spec.py` and the uncalled `core/motifs.py` schema.
Retained accepted tests moved to `tests/contracts/test_measurement_contracts.py`
and `tests/core/test_evidence_io.py`.

## Blueprint deviations

| Blueprint | Implemented | Reason |
|---|---|---|
| `build_observers(requests, topology, repout, *, pending)` | `build_observers(plan)` | The plan carries requests, bindings, pending keys and the fit; observers write nothing, so they need no output path |
| Observer `update / flush / prune_from / finalize` | `update / flush(grid)` | The pipeline owns pruning, commit and publication; per-observer pruning and finalization have no remaining responsibility |
| `commit_evidence_part(repout, part, batches, *, checkpoint) -> None` | takes the bound plan and pipeline grids, returns the new checkpoint | The plan supplies exact requests and bindings. Independent pipeline grids establish sample identity and coverage. |
| Separate stream and replay entry points in the historical design | One `run_replica` | Missing-only replay uses the same stream over the pending keys |
| `hydrogen_bond_triplets(frame, selection, *, criterion) -> TripletHits` and `reduce_hydrogen_bonds` | `hydrogen_bond_triplets(cell, positions, donors, hydrogens, acceptors, *, cutoff, scratch_bytes)` feeding `HydrogenBondSearch`, the contact search with triplet hits | Triplets reduce through the accepted pair and partner reducers instead of a parallel H-bond reducer; evidence for estimators 25/26 is `triplet_incidence` or `incidence_count` with `incidence_population` and pair presence/eligibility, not `triplet_population` alone |
| `membrane_observation(frame, anchors, request) -> FrameContribution` | `MembraneGeometry`, one observer whose runs read a shared per-frame face and leaflet partition and retain role rows | Matches the accepted observer protocol (`update`/`flush`) and resolves each axis's partition once for all runs |
| `grouped_ch_order(vectors, unit_normal, molecule_ids, leaflet_types) -> FrameContribution` | `grouped_ch_order(vectors, unit_normal, site_ids, site_molecules, molecule_groups, n_groups)` returning per-group molecule sums, molecule counts and site counts | Sites must average their bonds before molecules average sites; molecule ids alone would weight sites by their hydrogen count |
| Leaflet membership in the observer | Fixed cohort as `plan_replica(leaflet_cohort=...)`, folded into bound identity | Observers keep no state across a flush and are rebuilt on resume |
| One value role per estimator (`separation`, `angle_and_support`, `signed_order_counts`, `signed_surface_distance`) | Explicit support roles beside each value (thickness 3, normal 3, order 3, distance 2) | The accepted precedent replaced compound roles with explicit, unit-checked roles |
| Normal shear refused | Missing observation per frame | A sheared frame is unsupported geometry, not a configuration error; the replica keeps its other frames |
| `survival_curve(...) -> EvidenceBatch`, `restricted_mean(curve: EvidenceBatch, ...)` | `SurvivalCurve`, a typed step curve with knots, risk, event and censor counts and grid values | Approved in review. The exact steps are saved on the statistical records (`SurvivalStep`, survival coordinates at every knot), not as a separate evidence batch |
| Derived evidence (`replica_risk_curve`, `paired_state_outcome`, `paired_observables`) | Saved-only reductions of the parents' committed framewise evidence, with typed `EpisodeSupport` on the records | MEASUREMENTS.md §6 asks for shared episode records and no duplicate input series; the parents' evidence already holds them |
| `authoring.py`, `registry.py`, `planning.py`, `config/editor.py` | `config/options.py` (authority), `config/runs.py` (expansion), `cli.py` | One declarative table serves loading, expansion, schema, catalog and docs; a separate registry, planner or editor would duplicate it |
| `pipeline/preflight.py`, `pipeline/replica_tasks.py` | Topology preflight in `cli._bind` and `plan_replica`; replicas run in order in `pipeline/runner.py` | Binding already happens in `plan_replica`; no scheduler or task layer is needed for sequential replicas |
| Project-level locking and saved-only publication | One advisory lock per replica and saved consolidation inside `run_replica` | #300 protects its replica transaction. Project-level publishing and reader coordination belong to later assignments. |

## Validation

```bash
python -m pytest -q tests
ruff check src tests scripts
python scripts/architecture_map.py --check-docs --check-links
mdscope reference > docs/CONFIGURATION.md   # after changing config/options.py
```

`tests/pipeline/test_replica_stream.py` compares the stream with independent
analytic references and injects flush, checkpoint, part-writer and
publication failures, damaged and missing committed parts, changed inputs,
invalid published evidence and unschedulable requests. It also verifies exact
batch admission, matched and mismatched topology ordering, two replicas with
independent PDB files and atom counts, non-unit sampling stride, exclusive
writer behavior, and preservation of streams with corrupt or missing
checkpoints. The fixtures exercise neither production trajectory decoding
nor locks on distributed filesystems.

## Saved categorical and spatial publication

`publish_project` also accepts a `saved_publication` section with the
same ordered `systems` and `formats` as scalar publication. Provide
`figures` as a list of `{measurement, family}` entries. The measurement
is the complete saved key `{estimator_id, run_id, scientific_id}`; in YAML
`mdscope publish` resolves it from `{estimator_id, run_id}`.
Eligibility follows the estimator contract and exact saved axes. An
unavailable selection receives a reason in the publication manifest.

- Categorical figures show system points and supported intervals with
  separate direct contrasts. Optional `category_order` lists exact group
  tuples. Each page uses the same configured system and saved direct
  contrast offsets and legends. Omitted rows, saved missing observations,
  absent populations and screened results have distinct labels, and
  observed zero is plotted at zero. Conditional outcomes and state
  occupancy stay in separate figures with distinct quantity titles.
  The original support diagnostics stay in the exact export.
- Sequence profiles facet chains and saved states. Lines and intervals
  break at unsupported positions or skipped residues. Sequence regions
  reuse the shared annotation logic on runs of at least four supported
  residues. Comparable DSSP state occupancy remains unavailable for saved
  full-state evidence alone. The mandatory #373 inference path requires validated recoding
  and residue correspondence plus a saved inference adapter that passes
  the observed-frame indicator through the existing scalar system and
  direct contrast machinery. The publication fixture uses genuine
  DSSP-derived conditional occupancy, checks against `dssp_fractions`,
  and records DSSP profile unavailability separately.
- Intrinsic profiles use saved positions, radii, lags or durations.
  Kaplan–Meier curves use post-steps at the exact numerical knots. Matched
  series align to their saved coordinate domain before drawing, with
  an explicit break when a system or contrast row is omitted. Replica
  histories keep their own irregular sample times. Compatible ordered
  and categorical pages share value limits for each panel role.
  Explicit `history: true` can display saved single-origin MSD diagnostics.
- Two-dimensional maps show saved bin centers, shared physical extents
  and absolute and symmetric contrast scales shared across requested slices.
  Three-dimensional records
  use `slices: [{axis: x, at: 1.0}, ...]` with an exact saved center on
  each requested orthogonal axis. The renderer does not infer bin edges,
  integrate slices or estimate uncertainty. Pointwise support marks
  accompany the quantitative color scale.

The metadata plan admits exact records through the existing projected
reader. The publisher writes an immutable generation with the full
unfiltered `records.jsonl` and digests, including records outside a
requested slice. Figures name a visual composition from
`contracts/reporting.COMPOSITIONS` (default: the result shape's default).
`saved_geometries(estimator)` derives the shapes an estimator's records can
resolve to from its contract, so the catalog, validation and the planner
offer the same compositions, and the planner refuses an undeclared shape;
`category_contrasts` draws the same saved categorical records as
`category_estimates` without the estimate panel. The disposable lollipop
test adds a composition with one entry in `COMPOSITIONS` and one in
`reporting/spatial.PAGE_COMPOSITIONS` and compares the exact export with the
regular renderer; no scientific kernel, trajectory execution, persistence or
inference edit is required ([EXTENDING.md](EXTENDING.md)).

### Embedded legends and publication provenance

Saved publication places scientific quantities, biological labels, units,
contrast direction, pointwise confidence levels and relevant support
symbols in the figures. Original figures, exact numerical records and
publication receipts share one staged generation.

Use `publish_project(..., measurement_context=requests)` to supply the
original canonical `MeasurementRequest` values, including exact parents
when applicable. Reporting verifies the scientific fingerprints and
uses the existing request validator before displaying selections and
criteria. An entry applies only to its exact measurement key. When an
essential criterion is absent, the display omits that value and the
receipt indicates whether the request context was verified. The optional
`study_label` is a short display label and does not affect scientific
identity or saved records.

`reporting/interpretation.py` owns labels and compact embedded keys.
Scientific meaning comes from canonical requests, estimator definitions
and saved support. Complete computational provenance and saved diagnostic
counts stay in the numerical export. The review index points to figures,
exact measurement identities, numerical exports and receipts. Its contact
sheets separate synthetic scientific examples from engineering stress
fixtures.

Comparable per-residue DSSP inference is a mandatory #373 deliverable
under the owner-approved transfer from #369. Saved publication explicitly
reports its unavailability until the required statistical records exist.

## Saved pairwise atlas and ordered connectivity

Select `family: pairwise` for an exact saved measurement with two
scientific identity axes. RMST, physical residue pairs and explicit
target-by-species coordination retain the producer's leading group axes.
A conditional selection-by-state composition uses categorical figures.
Correlation inference stamps two exact endpoint measurement/group identities
beside its original composite group key. The reader checks the row metadata
against the corresponding range receipt. Earlier correlation results without
those endpoints can be exported and have an explicit atlas refusal.
Remaining group labels and intrinsic coordinates
form separate facets. Within and across atlas pages, systems and saved
ordered contrasts show the same rectangular axes. Missing cells are
unmeasured, and an existing directional record is never mirrored. Migrating
the shared matrix pagination and scales from historical
`prototype_draw.py::lipid_pages` preserves every directed cell.
Occupancy displays fractions as percentages and contrast effects as
percentage points. Correlations use −1 to +1 in absolute panels. Contrast
normalizations are symmetric about zero and reuse the ordered system colors.
Pointwise support markers distinguish excluded zero, unavailable uncertainty,
population absence, missing observations and screening. Screening is read
from the saved records and never recalculated during publication. Supply
`pair_order` as two complete ordered lists of saved identity strings. An axis
entry can also be `{id, chain, position}` for topology-validated sequence
annotations supplied by the caller, with separate chain blocks and rising
positions. The default is deterministic lexical order with no inferred
biological relationships.

Optional `connectivity` supplies two labeled `tracks` of ordered
`{id, position}` nodes and a positive `local_separation` in sequence
positions. Exactly two configured systems and the saved contrast in that
order are required. Only supported nonnegative pair estimates are eligible.
Short intratrack connections are shown above the track and long ones below.
Intertrack connections join the two ordered tracks. Width encodes the
larger system estimate. The occupancy neutral difference defaults to 0.10
in fraction units. Other nonnegative estimators need an explicit
`neutral_difference` in their native units. Connection color is
descriptive and the dashed line identifies unavailable uncertainty.
Reciprocal arrows that would share paths are refused. Dense sets,
incompatible signed measures and unsupported diagnostic
requests retain the atlas and a reason in the generation receipt.

Saved non-scalar publication defaults to a 128 MiB admission budget. Half
covers the statistics inventory, retained plans and file receipts. The
other half covers a panel projection and drawing, including decoded rows,
index and artist estimates and three 160 dpi RGBA surfaces. This is a
Python-visible admission model. Native renderer and allocator memory are
characterized separately. Saved presentation inputs, including axis order,
connection tracks and sequence annotations, are charged before normalization.
Equivalent validated annotations share one overlay. Before generating atlas
overlays or a saved sequence page, the publisher bounds applicable fragments,
extra drawing objects and associated text. Output receipts are reserved for
each planned page, including optional connectivity.

Atlas preparation streams one exact range per cell for shared scales and
support, and retains metadata and a sparse optional connection list.
The second pass projects at most a 24 × 24 tile and three panels at a time.
For the 25 × 26 three-panel review atlas, combining numerical subtiles would
need only 15,600 B for the dense float64 values. The existing 16 KiB-per-cell
display allowance alone would exceed 30 MiB before raster and layout charges.
This exceeds the drawing half of the 56 MiB review budget; the figure remains
paginated and each page reports its coverage. Larger page assembly would
require its own admitted rendering layout. Atlas sequence marks use marginal
tracks that leave data colors unobscured.
Tiles split further when their read and drawing charges require it.
Prepared tiles carry arrays and support masks. Numerical records are
released before drawing and the previous page is released before decoding the
next tile. A single inadmissible cell or an oversized spatial or ordered
panel fails with guidance. Full unfiltered exports and figure receipts
remain in one atomic publication generation.
