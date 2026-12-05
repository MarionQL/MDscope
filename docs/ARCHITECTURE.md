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
contracts/   estimator definitions and measurement keys, evidence and frame contracts (no mdscope imports)
config/      YAML loading and validation; MeasurementRequest expansion and topology binding (config/runs.py)
core/        topology identity, evidence generations (evidence_io.py), frame view, rigid fit, persistence
pipeline/    replica preflight, observer construction and the shared frame stream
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
    config_config_schema["config/ + config_schema.py"]
    contracts["contracts/"]
    core["core/"]
    errors["errors.py"]
    pipeline["pipeline/"]
    reporting["reporting/"]
    statistics["statistics/"]
    analyses --> core
    config_config_schema --> core
    config_config_schema --> errors
    core --> contracts
    pipeline -.-> analyses
    pipeline --> config_config_schema
    reporting --> config_config_schema
    statistics --> analyses
```

- `config/ + config_schema.py` import each other and are drawn as one node.
<!-- END GENERATED package dependencies -->

`config/` and `contracts/` still carry the legacy YAML schema, output
descriptors and publisher declarations that the accepted
`measurement_requests` expansion depends on. They are replaced with the YAML
migration (#372) and the reporting rebuild (#357), not here.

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
   cell; then, if fitted measurements are pending, the fit and fitted sites
   are placed in one reconstructed periodic image, the frame is rigidly fitted
   (`core/alignment.py`) onto the fit reference and every fitted observer
   receives the fitted copy without a cell. Non-finite coordinates mark the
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
atomically with their physical IDs. When every chunk is committed the parts
are re-read stripe by stripe, written as one published generation per
measurement, and `stream/` is removed. The writer encoding is an explicit
argument; no storage default is selected.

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

## Saved scalar inference

`statistics.dispatch.infer_measurement` admits exact saved APL evidence and a
replica-local binding with explicitly configured composition, eligible
population, chemistry and condition. Replicas of one system must agree on
those declarations. Saved per-species bonded populations must agree with
the configured marker composition and exact eligible population. Chemistry
and conditions outside that topology-bound cohort remain explicit
declarations. APL role reduction uses the shared core ratio and feeds the
scalar engine, which accepts reduced series without a producer dependency.
The inclusive physical intersection retains each
replica’s sample phase. Framewise area/count is averaged within a replica,
then replicas contribute equally. The scalar budget covers projected reads
and bounded temporary scratch. Supported regular, complete series use the
initial positive autocorrelation sequence and a two-times-g block heuristic
with a manual override. A gap or inadequate support leaves intervals
unavailable. Independent contrasts use direct draws and exact sign/bound
reversal; pairing and optional hypothesis tests belong to later slices.

## Pair occupancy screen and pair inference

`statistics.pairwise.infer_pairwise` admits the saved evidence of one exact
pair estimator from contacts or hydrogen bonds over every compared replica.
It yields replica, equal-replica system and optional direct contrast records
for every pair group of any replica, screened or not; a replica without a
group has an absent population there. Before any draw, each group is screened
by `statistics.selection.occupancy_union` on the same evidence's binary pair
presence. The screen is exact: integer counts on complete observed support
give `Fraction` occupancies, the replicas of a system weigh equally and the
inclusive 0.20 threshold is exactly 1/5. One qualifying system keeps
inference for every supported side, measured zeros included. A system without
the population takes no part in the screen. Without a qualifier, unknown
support is `unresolved` rather than a confirmed `screened` identity. Counts,
neighbors and enrichment use the occupancy only as this prerequisite.
Screening labels records and skips draws; points, states and support counts
are identical to an unscreened run. Points and draws come from
`infer_scalar`, extended with the screen gate: linear estimators average
per-frame numerator/denominator, and pair enrichment uses the ratio of sums.
Draws are keyed by identity, group and replica or system, never by tile or
contrast orientation. `tile_groups` and the byte budget bound the groups
decoded together without changing any record, and reversal is the canonical
record transformation.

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
`axis` for projection, span, relative position and orientation; `planar`;
an angular `convention` and `output`. The molecular axis is the
minimum-image vector between two ordered endpoint centers. Principal axes,
fitted reference frames and surface normals are out of scope. Relative
position is the signed component along the declared axis.

A source periodic cell is required. `core.periodic.SelectionImage` owns the
one declared reconstruction policy (`RECONSTRUCTION`). Each bonded topology
fragment holding selected sites is made whole along the breadth-first tree
paths joining those sites. Each tree bond is taken as its minimum image.
Fragments, including unbonded single sites, are then placed around the
first fragment at the minimum image of their selected-site centers. Each
image is unique only below half the narrowest cell width (`PeriodicCell.width`).
A bond, torsion step or fragment offset at or beyond that limit leaves the
frame unsupported, so first-site compact imaging of unbonded sites is
certified rather than assumed. Requests with multi-site endpoints or spans
record the policy as their `reconstruction` criterion. Endpoint
displacements between reconstructed centers are their exact nearest image. Nearest distance considers all sites of each
selected target residue against the explicit partner selection in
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

The fitted phase has one coordinate preparation. With a source cell, the
fit sites and every planned fitted measurement site are first placed by the
shared reconstruction policy (`SelectionImage`). Then the rigid fit is
computed and applied. A frame whose image is ambiguous is invalid for every
fitted observer. RMSD and RMSF therefore share one reconstruction, and the
fit reference identity records the policy.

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
reconstruction policy. Within a residue it binds N–CA, CA–C and C–O. It joins
consecutive residues of one chain by the peptide C–N bond. Segments and
chains are placed relative to each other at the minimum image of their
centers, so interchain bridges see one coherent image. An ambiguous image
leaves the frame unassigned. Only the blank loop column and the letters
`HBEGITSP` are admitted from mkdssp. The saved code `C` encodes the blank.
Incomplete backbone or omitted assignments remain missing. Configurable
state fractions are reduced from the full saved codes. The backend uses one
temporary frame at a time and the classic DSSP/PDB numbering limits apply.

## Nonlinear residue RMSF

Declare named `rmsf` runs with an explicit fit reference and residue
selection. The default site mode takes one Cα per selected protein
residue. Use `sites: selected` for explicitly declared multi-site
populations. Aligned source chunks preserve each chain/residue's named
Cartesian site evidence. The reader can project a single residue.

`infer_rmsf` checks the following for the requested common chain/residue:

- exact local bindings;
- the configured site mode's required population (one `:CA` site in Cα
  mode, distinct named sites otherwise);
- exact site chemistry/name correspondence;
- one exact fit reference among replicas that share a topology.

The caller attests cross-topology fit correspondence and system
definitions. A frame supports a residue only when every required site is
observed. A frame missing any site is a missing observation. Each draw
recomputes weighted site variance, takes site square roots and then
averages sites. One replica can support a temporal interval; hierarchical
system and direct intervals reuse the common resampling machinery.
Missing coordinate series or an irregular retained grid allow supported
point estimates but no temporal confidence interval.

## Structural publication

Write exact structural statistical records and use `structural_publication`
with the existing saved publication transaction. RMSF, SASA and matched
burial are in scope. A residue profile declares a common sequence
coordinate and a chain/residue key. A bonded-lipid result uses one
category key. Group correspondence across independently numbered
topologies is supplied at inference, but it must match the bound chemistry.

Each SASA or burial binding records, per group, its target chemistry and
eligible count (`EvidenceBinding.eligible_population`):

- a residue records its name, its sorted target atom names and its atom count;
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
inclusive or strict equality, optional same-chain `exclude_neighbors` for
residue × residue axes and optional `salt_bridge` chemistry. Requests on the
same left and right atoms share one source search per frame at their largest
cutoff. `contact_pairs` takes MDAnalysis grid candidates (≥ 2.11, which fixes
missed triclinic neighbours) with a guard band, re-measures each candidate
with the canonical `PeriodicCell` minimum image in float64 and filters it
exactly; each criterion then filters those hits at its own cutoff and
equality, which equals a direct search. A cutoff must stay below half the
narrowest cell width, where the minimum image is unique.

`PairReduction` keeps atom-pair multiplicity, distinct physical pairs and
possible-pair exposures apart. Physical self pairs and declared sequence
neighbours are excluded from hits and possible pairs alike. Identical
populations use unordered pairs with `N(N-1)/2` same-type exposures and two
directed incidences per same-type pair; other populations must be
physically disjoint. Molecular-type axes require bonded ownership, so a
multi-residue lipid is one molecular entity but several residue entities.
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
identical `left`/`right` selections, pairs included, reduces the one shared
search. `CoordinationReduction` counts distinct partner entities per target
group, so a partner touching several sites counts once and a union is not a
sum of residues. It also counts distinct touched target sites and keeps the
site and partner populations. Targets group as a `union` or per `residue`.
Partners are bonded molecular types or a `union`. Target/partner overlap
requires `exclude_neighbors`, which drops same-chain residue hits within that
separation. An absent or declared-but-missing partner species and an empty
target are absent populations, never zeros. Composition enrichment saves the
union target's local counts with the same population's available counts and
both frame totals, so inference recomputes `(C_s/ΣC)/(A_s/ΣA)` from matched
exposures. `BridgeReduction` joins exact (target residue, partner entity)
contacts of one frame on an identical partner entity. It forms unordered
target-residue pairs within the target selection and stores sparse shared
presence per bridge type. Leaflet and distance-band regions are not yet
supported.

## Hydrogen-bond triplets

`analyses.hydrogen_bonds.runs` expands H-bond occupancy, counts, unique
H-bonded partners, bonds per reference entity and H-bonded neighbors per
entity. Each run names `left`/`right` populations as contacts do, plus
`hydrogens` and `acceptors` chemistry selections; only their atoms within the
populations take part. Each hydrogen's donor is its single bonded heavy atom in
the topology (`IdentityTable.bonds`); a hydrogen without exactly one bonded
heavy donor in its own population, or a hydrogen acceptor, is refused before
any frame is read. `hydrogen_bond_triplets` reuses `contact_pairs` for exact
donor–acceptor distances and measures the D–H···A angle at the hydrogen from
minimum-image vectors. `cutoff_A` (default 3.0 Å) and `angle_deg` (default
150°) share one `inclusive` convention. `HydrogenBondSearch` is the contact
search with those triplets as hits: each triplet is one left × right row in
whichever direction donates, so `PairReduction` counts triplets apart from
distinct physical pairs and `CoordinationReduction` counts distinct partners.
Identical populations count each triplet once and normalize bonds per reference
as `2 H_AA / N_A`. A group with no donor facing an acceptor in either direction
is an absent population, distinct from an eligible event-free zero.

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
contract. A producer that needs state across chunks (multi-origin
displacement, episodes) must add checkpointed state explicitly when it lands.

## Retained and removed components

| Retained | Why |
|---|---|
| `contracts/measurements.py`, `contracts/outputs.py` evidence types, `config/runs.py` requests and binding, `config/validation.py`, `core/molecules.py` | Accepted #349 identity contracts |
| `core/evidence_io.py`, `pipeline/persisted_inputs.validate_saved_evidence` | Accepted #359 evidence generations and admission; the persisted-input module keeps only this function |
| `core/alignment.fit_transform`, `apply_transform` | Validated Kabsch fit, extracted for the fitted phase |
| `core/glycans.py`, `core/sequence.py`, `core/motifs.py`, `core/persistence.py`, `core/provenance.py`, `config/` | Imported by the retained contracts and topology binding |

Removed from this branch: the legacy CLI and authoring, planning and
registry, all legacy observers (`observables/`, `interactions/`,
`mechanisms/`, `systems/`), legacy statistics and reporting, the fused
pipeline (`fused_*`, `runner`, `replica_tasks`, `preflight`), chunk-file
checkpoints, the SDC4 YAML and SLURM scripts, and every test of removed
behavior. Retained accepted tests moved to `tests/contracts/test_measurement_contracts.py`
and `tests/core/test_evidence_io.py`.

## Blueprint deviations

| Blueprint | Implemented | Reason |
|---|---|---|
| `build_observers(requests, topology, repout, *, pending)` | `build_observers(plan)` | The plan carries requests, bindings, pending keys and the fit; observers write nothing, so they need no output path |
| Observer `update / flush / prune_from / finalize` | `update / flush(grid)` | The pipeline owns pruning, commit and publication; per-observer pruning and finalization have no remaining responsibility |
| `commit_evidence_part(repout, part, batches, *, checkpoint) -> None` | takes the bound plan and pipeline grids, returns the new checkpoint | The plan supplies exact requests and bindings. Independent pipeline grids establish sample identity and coverage. |
| Separate stream and replay entry points in the historical design | One `run_replica` | Missing-only replay uses the same stream over the pending keys |
| `hydrogen_bond_triplets(frame, selection, *, criterion) -> TripletHits` and `reduce_hydrogen_bonds` | `hydrogen_bond_triplets(cell, positions, donors, hydrogens, acceptors, *, cutoff, chunk)` feeding `HydrogenBondSearch`, the contact search with triplet hits | Triplets reduce through the accepted pair and partner reducers instead of a parallel H-bond reducer; evidence for estimators 25/26 is `triplet_incidence` or `incidence_count` with `incidence_population` and pair presence/eligibility, not `triplet_population` alone |
| Project-level locking and saved-only publication | One advisory lock per replica and saved consolidation inside `run_replica` | #300 protects its replica transaction. Project-level publishing and reader coordination belong to later assignments. |

## Validation

```bash
python -m pytest -q tests
ruff check src tests scripts
python scripts/architecture_map.py --check-docs --check-links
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
