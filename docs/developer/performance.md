# Performance audit

This page records how MDscope's execution, inference and publication costs were measured, which changes were made, how each was shown to be equivalent, and which bottlenecks were deliberately left alone. It is a dated engineering record (December 2026, base `97adf4a`), not a contract. Re-measure before relying on the numbers.

## Method

`scripts/catalog_benchmark.py` builds one production-shaped study that requests every catalog estimator (49 measurements) on a synthetic membrane–protein system. The study has two systems × two replicas; `r2` is stored at a different cadence so native-frame displacement is exercised. The script then runs `execute`, `statistics` or `publish` in one process and reports a JSON line:

- wall and CPU time (CPU excludes child processes such as mkdssp);
- peak RSS;
- bytes read (`rchar`);
- XTC frames decoded;
- size of the results tree.

```bash
python scripts/catalog_benchmark.py prepare /tmp/catalog --lattice 24 --waters 6000 --span 600
python scripts/catalog_benchmark.py measure /tmp/catalog execute
python scripts/catalog_benchmark.py measure /tmp/catalog statistics
python scripts/catalog_benchmark.py measure /tmp/catalog publish --profile publish.html
```

The *medium* study (`--lattice 24 --waters 6000 --span 600`) has:

- 29,592 atoms and 1,152 lipids;
- 61 stored frames in `r1` and 121 in `r2`;
- 5,664 evidence files.

The *small* study (`--lattice 8 --waters 300 --span 200 --dense-pairs`) keeps every residue × residue hydrogen-bond run, so it measures the evidence layout at its worst. The *large* study (`--lattice 36 --waters 13500 --span 600`, 66,492 atoms) is the scaling point.

Measurement conditions:

- Machine: Linux, 4 CPUs, Python 3.13, NumPy 2.5, SciPy 1.18, MDAnalysis 2.11, FreeSASA 2.2.1, mkdssp 4.2.2.
- Threading variables (`OMP_NUM_THREADS` etc.) pinned to 1.
- Unprofiled timings are separate from pyinstrument profiles, which inflate Python-heavy code.
- strace was used to attribute I/O.

Equivalence was checked at two levels:

- **Kernels.** Each new kernel was compared with the code it replaced on randomized and adversarial inputs. Where the change has a new failure mode, the comparison is kept as a test: the cell-list normals against all pairs, the bootstrap streams against `jumped`, the in-flight DSSP rows. Chain labels and SASA neighborhoods were compared with scratch scripts; the existing topology-identity and SASA tests cover them.
- **Study.** Base and candidate outputs from the same study were compared byte for byte: every evidence file, the statistics generation, and every publication file.

No tolerance was widened and no test was weakened.

## Baseline

Medium study on the base revision, three repeats:

| command | wall s | CPU s | peak RSS MiB | read MiB | results MiB |
|---|---|---|---|---|---|
| execute | 66.6 / 66.7 / 70.7 | 46.4 / 45.6 / 49.5 | 246–248 | 1,642 | 33.1 |
| statistics | 48.4 / 50.3 / 50.0 | 48.3 / 50.2 / 49.9 | 146 | 223 | 40.5 |
| publish | 17.0 / 16.1 / 16.9 | 16.9 / 16.1 / 16.8 | 188 | 1,059 | 53.4 |

Where the time went (profiled; seconds are inflated but proportions hold):

- **Execute.** DSSP (one blocking mkdssp process per frame: 18 s of waiting) and membrane local normals (all-pairs, 7 s) led the per-frame work. They were followed by:
  - evidence commit and consolidation (about 20 s);
  - repeated topology parsing (30 `Universe` constructions over three files; 7.9 s of an unprofiled 39.8 s candidate run);
  - per-atom chain-label lookups in topology identity;
  - contacts, SASA and geometry.

  Of the 1.6 GiB read, 1.2 GiB is mkdssp loading `mmcif_pdbx.dic` on every call.
- **Statistics.** Per-draw Python dominated:
  - constructing a jumped Philox generator for each bootstrap draw (`draw_rng`);
  - concatenating moving blocks with `np.r_`;
  - gathering the rows of ratio-of-sums draws block by block.
- **Publish.** Matplotlib `savefig` (17 s of 25 s profiled). The 950 MiB read from DejaVuSans is FreeType streaming glyph data from files opened about twice each, not repeated font loading.

Stages that were audited and found already efficient:

- Configuration, selection binding and the census are per-replica fixed costs of about 2 s profiled each.
- Trajectory decoding reads each stored frame once (396 frames decoded for 364 stored frames plus planning reads).
- Periodic reconstruction is vectorized.
- Contacts and hydrogen bonds use MDAnalysis FastNS cell lists.
- RDF bins the shared cell-list pairs with `np.histogram`; density uses `np.histogram`/`histogramdd`.
- MSD already uses the FFT autocorrelation (`multi_origin_msd`) on native frames.
- RMSD/RMSF fit each frame with one 3 × 3 SVD (Kabsch).

## Implemented changes

Each change is its own commit. Byte-identical comparisons in this table are against the base on the benchmark studies.

| area | change | equivalence |
|---|---|---|
| topology identity (`core/sequence.py`, `core/molecules.py`) | Chain labels are read as whole `chainIDs`/`segids` arrays instead of per atom; bonds are sorted with `np.sort` + `np.lexsort`. | Byte-identical `topology_identity` and labels on four topologies. |
| evidence layout and reads (`core/evidence_io.py`) | Sparse rows are grouped by one stable argsort + `searchsorted` per batch instead of one scan per group (O(groups × cells) → O(cells log cells)). Each stripe file is read once, with its length and digest checked from the same bytes, instead of hashed and then read again. | All 5,664 evidence files byte-identical; existing evidence tests. |
| membrane local normals (`analyses/membrane.py`) | Neighbors within the radius come from a periodic FastNS cell list, re-measured exactly with the same minimum image. All pairs remain the fallback when the reach exceeds half the cell width. | Bitwise-identical angles and counts in 60 random cells (orthorhombic, skewed, rotated). New test against an all-pairs oracle at radii up to half the width, block sizes 1/37/1000, coincident points and a pair exactly at the radius. |
| SASA (`analyses/structure/sasa.py`) | Each target's possible occluders come from the shared contact search (`contact_pairs`) instead of a distance to every site. The overlap test and the FreeSASA call are unchanged; scratch stays within the observer's allowance. | Identical areas (max difference 0.0) over 40 configurations. |
| DSSP (`analyses/structure/dssp.py`) | mkdssp runs asynchronously. Up to `min(4, CPUs − 1)` calls stay in flight (CPUs from `sched_getaffinity`, so a scheduler binding is respected), and each call fills its own frame's row before any flush. | Same assignments. New test: a fake backend finishes frames out of order and fails on one; rows stay in place, the error names its frame and no temporary files remain. |
| bootstrap streams (`statistics/common.py`) | `draw_rng` builds `Philox(key, counter=[0, 0, ordinal, 0])`, the state `Philox(key).jumped(ordinal)` reaches, in a third of the time. Moving-block bounds are filled in place. | `records.jsonl` byte-identical. New test pins the stream to `jumped` for ordinals up to 2⁶³ − 1. |
| ratio-of-sums draws (`statistics/scalar.py`) | The resampled rows of a nonlinear draw are gathered with one index array. | Same rows in the same order; `records.jsonl` byte-identical. |

Net source change: 243 lines added and 85 removed in `src/` (+158), most of them the DSSP queue and the SASA neighborhood generator; 98 test lines added. Nothing was added to configuration, no memory setting was introduced, and no compiled, GPU or JIT dependency was added.

## Before and after

Unprofiled, threads pinned to 1, same machine. Times are means of the repeats shown; base and candidate ran on copies of the same inputs.

| study | command | repeats | base wall s | candidate wall s | change | base CPU s | candidate CPU s |
|---|---|---|---|---|---|---|---|
| medium (29,592 atoms) | execute | 3 | 68.0 | 38.0 | −44 % | 47.2 | 34.7 |
| medium | statistics | 3 | 49.6 | 23.7 | −52 % | 49.4 | 23.6 |
| medium | publish | 3 | 16.7 | 15.8 | unchanged (no rendering change) | 16.6 | 15.8 |
| small, dense pairs (26,024 evidence files) | execute | 2 | 62.2 | 51.4 | −17 % | 47.2 | 41.4 |
| large (66,492 atoms, 2,592 lipids) | execute | 1 | 112.7 | 68.5 | −39 % | 91.7 | 65.5 |
| large | statistics | 1 | 50.3 | 25.5 | −49 % | 50.2 | 25.5 |

Peak memory and I/O:

| study | command | peak RSS MiB base → candidate | read MiB base → candidate | frames decoded | results MiB |
|---|---|---|---|---|---|
| medium | execute | 247 → 257 | 1,642 → 1,632 | 396 → 396 | 33.11 → 33.11 |
| medium | statistics | 146 → 146 | 223 → 206 | 0 | 40.51 → 40.51 |
| medium | publish | 188 → 188 | 1,059 → 1,059 | 0 | 53.38 → 53.38 |
| small, dense pairs | execute | 153 → 152 | 487 → 471 | 140 → 140 | 29.41 → 29.41 |
| large | execute | 391 → 391 | 2,118 → 2,109 | 396 → 396 | 62.94 → 62.94 |
| large | statistics | 146 → 146 | 749 → 728 | 0 | 70.34 → 70.34 |

Notes on these tables:

- The medium execute peak rose by 10 MiB (4 %) in all three repeats and not at all in the large study. The cause was not isolated; the new searches draw their scratch from the observer allowance, which bounds them.
- CPU time excludes mkdssp, so execute's wall-minus-CPU gap is mostly the DSSP children and fsync. Overlapping mkdssp with the stream shrinks that gap (medium: 20.8 s → 3.3 s).
- Statistics reads fall because each evidence stripe is read once.
- From medium to large (2.25× the atoms), execute grows by 44.7 s on the base and by 30.5 s on the candidate. The candidate's ratio is higher (×1.80 against ×1.66) because the fixed DSSP start-up it removed did not grow with atoms. What still grows is per-frame neighbor work and the topology parsing of register item 5. Statistics time does not depend on atoms; it scales with groups, replicas and bootstrap draws.

Equivalence on the benchmark studies:

- Every evidence file is byte-identical between base and candidate: 5,664 medium, 26,024 small, 5,664 large.
- `statistics/` is byte-identical (medium) and `records.jsonl` is byte-identical (medium and large).
- All 63 publication files, figures and receipts are byte-identical (medium).
- Replica `inputs.json` receipts differ only in the input files' absolute paths, modification times and inodes, because the two copies live in different directories.
- After merging `main` at `21c2c2c` (NPT periodic displacement), the medium study was compared again against that revision: all 5,664 evidence files, `records.jsonl` and all 63 publication files are byte-identical, and the full suite passes (1,165 tests).

Kernel scaling (single frame, base → candidate):

| kernel | size | base | candidate |
|---|---|---|---|
| membrane local normals | 576 / 2,000 / 5,000 points | 18.3 / 183 / 1,218 ms | 5.0 / 13 / 23 ms |
| SASA | 600 targets, 60,000 occluders | 3.71 s | 1.96 s |
| bootstrap stream | one draw generator | 22.5 µs | 6.6 µs |

Test suite: all 1,106 existing tests pass unchanged; the 10 added tests pass (the in-flight DSSP test was added after the full run and was run on its own).

## Optimization register

Ranked by measured contribution to the medium study; items without a separate measurement follow the item they belong to. *Disposition* records what was done.

| rank | item | measured contribution (medium) | disposition |
|---|---|---|---|
| 1 | DSSP: one blocking mkdssp per frame | 18 s profiled of execute; 81 ms per call | implemented |
| 2 | Evidence commit and consolidation | about 20 s profiled of execute | per-part costs reduced (items 6, 7); layout and rewrite deferred (items 3, 4) |
| 3 | One evidence file per (role, group, stripe) | 5,664 files medium; dense pairs grow as N_left × N_right | implemented: one pack per generation, and a planning warning |
| 4 | Consolidation rewrites every committed part | rewrite share 3.7 s profiled of execute | low priority: small gain in the evidence transaction |
| 5 | Repeated topology parsing | 7.9 s of 39.8 s unprofiled execute | rejected, except one parse per reference file per planning call |
| 6 | Sparse group layout scans every cell per group | O(groups × cells) per batch | implemented |
| 7 | Each stripe hashed, then read again | two reads per stripe | implemented |
| 8 | Bootstrap generator per draw | 10.5 s profiled of statistics | implemented (×3.4 per draw); later repositioned and batched |
| 9 | Moving blocks concatenated with `np.r_` | 9.8 s profiled of statistics | implemented |
| 10 | Membrane local normals over all pairs | 7.2 s profiled of execute | implemented |
| 11 | Matplotlib `savefig` | 17 s profiled of 25 s publish | not changed |
| 12 | SASA distance to every site per target | 3.4 s profiled of execute | implemented |
| 13 | Per-atom chain labels in topology identity | 3.2 s profiled of execute | implemented (3.2 → 1.3 s) |
| 14 | Ratio-of-sums draws gathered block by block | under 1 s of statistics | implemented |
| 15 | FreeSASA computes each target's whole neighborhood | most of SASA after item 12 | not changed |
| 16 | Encoded stripe decoded before it is written | 1.4 s profiled of execute | kept: verification |
| 17 | Committed manifests reloaded under a reload lease | 1.3 s profiled of execute | kept: staleness guard |
| 18 | mkdssp loads its 1.2 GiB dictionary each call | 1.2 GiB read of 1.6 GiB | not changeable here |
| 19 | Manifests written with `json.dump(indent=2)` | about 2 s profiled of execute (`atomic_json`) | rejected |
| 20 | Replicas run one after another | — | rejected |

1. **DSSP subprocess per frame** (`analyses/structure/dssp.py`).
   - *Current:* `subprocess.run` per frame, waiting for each call.
   - *Inefficiency:* each call is mostly a fixed start-up (80 ms, 13 MiB), and the stream waits for it; O(frames) serial latency.
   - *Proposal:* keep up to `min(4, CPUs − 1)` calls in flight, CPUs from `sched_getaffinity`.
   - *Equivalence:* identical inputs, so identical assignments; rows are placed by frame index.
   - *Implementation complexity:* +60 lines. *Maintenance risk:* low, contained in one observer; abandoned calls are killed by a finalizer.
   - *Benchmark:* medium execute DSSP wait 18 s → 0.6 s profiled.
   - *Disposition:* implemented. In-flight children add up to 3 × 13 MiB of RSS outside the observer's allowance, which counts one call's evidence rows, not the backend.
2. **Evidence commit and consolidation** (`pipeline/streaming.py`, `core/evidence_io.py`, `core/persistence.py`).
   - *Current:* every chunk writes each stripe as its own immutable, fsynced file with a JSON manifest. At the end, consolidation re-reads, re-validates, re-encodes and re-fsyncs every part into the published generation.
   - *Inefficiency:* fixed per-file cost (open, fsync, manifest entry), paid twice per stripe. See items 3, 4, 6, 7.
   - *Disposition:* items 6 and 7 reduce per-part work without changing a byte. The rest changes the format or the transaction and needs owner review.
3. **One file per (role, group, stripe)** (`core/evidence_io.py`).
   - *Before:* a residue × residue run groups by every possible pair, every pair keeps a dense column per role, and each (role, group, stripe) was its own fsynced file: O(N_left × N_right × stripes) files. The files held a median of 249 bytes, so filesystem blocks and inodes, not data, set the cost, and a dense run could exhaust a cluster's inode quota.
   - *Now (evidence version 3):* a generation is two files, `evidence.pack` and `manifest.json`, whatever its groups and stripes. The pack holds every encoded stripe end to end, and each stripe's receipt records its offset beside the size and digests it already had. A reader fetches, hashes and decodes only its own byte range, so reading groups a few at a time stays linear. The parts must tile the pack exactly: a gap, an overlap or an unlisted byte is refused. The pack is flushed once, before the manifest that names it.
   - *Equivalence:* the encoded stripes, scientific identities, `records.jsonl` and statistics manifest are byte-identical to those of the file layout on the small dense study (25,820 stripes of 204 measurements). Only `physical_id`, which describes the layout, differs.
   - *Earlier evidence:* version 2 generations are read, verified and inferred from as before, without recomputation. A stream interrupted with version 2 chunks resumes, and publishes a packed generation.
   - *Measured:* see [evidence packing](#evidence-packing).
   - *What still grows with possible pairs:* the manifest (about 810 bytes per stream and stripe, 57 MiB per replica at 6,000 waters, about three times the pack), the memory its readers are charged, inference and the pair atlas. These follow from keeping evidence for every possible pair, so that an unobserved pair is a measured zero.
   - *Planning warning* (`pipeline/scale.py`): `validate --bind`, `plan --bind` and `execute` count each pair run's groups from the topology and warn above 10,000, with the evidence size to expect and how to group interchangeable molecules by type.
   - *Disposition:* implemented.
4. **Consolidation rewrite** (`pipeline/streaming.py:_run_locked`).
   - *Proposal:* when a published part would be byte-identical to a committed part (same encoding, same stripe), link or rename it instead of re-encoding and re-fsyncing it.
   - *Equivalence:* byte-identical files.
   - *Measured gain:* small. `write_evidence` must still read every committed row, because the whole-run checks need them: contiguous coverage, aligned supports, partition and profile bounds, the admission plan and the per-stream digests. Only the re-encode, write and fsync are saved: 3.7 s of a 58 s profiled candidate execute, perhaps 2–3 s unprofiled.
   - *Risks:*
     - Hard links are not available on every cluster or network filesystem, so a copy fallback is needed: two code paths in the evidence transaction.
     - The re-read must stay. It is also what refuses a committed part that changed on disk before publication.
   - *Implementation complexity:* moderate. *Maintenance risk:* moderate, in the code AGENTS.md asks to preserve.
   - *Disposition:* low priority.
5. **Repeated topology parsing** (`pipeline/runner.py:_universe`, `pipeline/grids.py`).
   - *Current:* preflight, the census, grids, fit references, planning and the stream each build their own `Universe`: 30 constructions over three files in the medium study, 0.2–0.3 s each.
   - *Proposal considered:* share one parsed `Topology` per file identity.
   - *Equivalence:* identical attributes for PDB (checked). GRO, PSF and TPR were not checked.
   - *Why rejected:*
     - **Provenance.** `plan_study_replica` parses the topology and then hashes it (`attest_input`). Today the gap between the two is milliseconds. A cache keyed on the filesystem receipt (size, mtime, inode) stretches it to the whole run, so a file rewritten with the same size and mtime (`rsync -a`, `cp -p`) would be analyzed from the old parse and recorded under the new digest. A safe cache would have to hash first and key on the digest.
     - **Memory.** A parsed topology is about 18.5 MiB per 30,000 atoms, roughly 600 MiB per million. Holding one across replicas lowers the memory each replica detects as available, which matters for large membranes under per-core memory limits.
     - **Shared state.** `Topology.copy()` costs 0.15 s against a 0.2 s parse, so a safe per-use copy saves little. Sharing the object uncopied couples universes through mutable topology state.
     - **Census check.** Re-parsing is also what lets planning refuse a topology whose census changed after preflight.
     - **Payoff.** The cost is fixed per replica: about 20 % of this short benchmark, about 1 % of a replica with thousands of frames.
   - *Disposition:* rejected. The one low-risk part is parsing each fit reference file once per planning call instead of once per fit, with nothing cached across calls.
6. **Sparse group layout** (`core/evidence_io.py:_sparse_cells`).
   - *Current:* each group selected its rows with a mask over every sparse cell of the batch: O(groups × cells).
   - *Proposal:* one stable argsort by group plus `searchsorted` bounds per batch: O(cells log cells).
   - *Equivalence:* same rows in the same order; byte-identical files.
   - *Implementation complexity:* +15 lines. *Maintenance risk:* low.
   - *Disposition:* implemented.
7. **Stripe read** (`core/evidence_io.py:_read_rows`).
   - *Current:* `file_digest` read the file to verify it, then `np.load`/parquet read it again.
   - *Proposal:* read the bytes once (`O_NOFOLLOW`, regular file, exact length), verify length and SHA-256, decode from memory.
   - *Equivalence:* same verification and the same decoded rows.
   - *Disposition:* implemented.
8. **Bootstrap generator per draw** (`statistics/common.py:draw_rng`).
   - *Current:* `Generator(Philox(key).jumped(ordinal))`.
   - *Proposal:* `Philox(key=key, counter=[0, 0, ordinal, 0])`, which is the state `jumped` produces (22.5 µs → 6.6 µs).
   - *Equivalence:* identical streams; a test pins it for ordinals up to 2⁶³ − 1.
   - *Disposition:* implemented.
   - *Follow-up (implemented):* one generator per key is repositioned to each ordinal's counter (`DrawStream`, 7.0 µs → 0.75 µs) instead of being rebuilt, and the block sums of up to 512 ordinals are reduced together (`statistics/scalar.py:_draw_means`). Each ordinal still reads its own stream, so draws stay seekable.
   - *Follow-up equivalence:* `records.jsonl` and the statistics manifest are byte-identical on the medium study, and `records.jsonl` on one five times longer; tests compare every batched estimator with one draw at a time.
   - *Follow-up benchmark:* medium statistics 24.4 s → 12.6 s (means of 3, Python 3.13, NumPy 2.6), peak RSS unchanged at 148 MiB. Gathers are capped at 8,192 blocks or rows, or one draw when that is larger.
9. **Moving blocks** (`statistics/common.py:moving_blocks`).
   - *Proposal:* fill preallocated start and stop arrays instead of building them with `np.r_`.
   - *Equivalence:* identical arrays.
   - *Disposition:* implemented.
10. **Membrane local normals** (`analyses/membrane.py:local_normal_deviation`).
    - *Current:* all pairs, O(n²) per frame.
    - *Proposal:* FastNS cell list on the wrapped points, then the same exact minimum-image re-measurement and the same summation order; all pairs when the reach exceeds half the cell width.
    - *Complexity:* O(n · neighbors).
    - *Equivalence:* bitwise.
    - *Benchmark:* 576 points 18.3 → 5.0 ms; 2,000 points 183 → 13 ms; 5,000 points 1,218 → 23 ms.
    - *Disposition:* implemented.
11. **Matplotlib rendering** (`reporting/`).
    - *Current:* `savefig` dominates publication. The large byte count is FreeType reading glyph data through an open file object, not repeated font loading (each font is opened about twice).
    - *Why not changed:* faster output would mean a different resolution, PNG compression or layout, which changes the figures and their receipts. That is a scientific-presentation decision.
12. **SASA candidate search** (`analyses/structure/sasa.py`).
    - *Current:* the minimum-image distance from each target to every site.
    - *Proposal:* candidates from the shared `contact_pairs` cell list, then the unchanged exact overlap test and FreeSASA call.
    - *Equivalence:* identical areas.
    - *Benchmark:* 600 targets among 60,000 occluders 3.71 s → 1.96 s; FreeSASA now dominates.
    - *Disposition:* implemented.
13. **Chain labels** (`core/sequence.py`).
    - *Proposal:* read `chainIDs` and `segids` as arrays once; sort bonds with `np.sort`/`np.lexsort`.
    - *Equivalence:* byte-identical identities.
    - *Benchmark:* fit-reference correspondence 3.2 s → 1.3 s profiled.
    - *Disposition:* implemented.
14. **Ratio-of-sums gather** (`statistics/scalar.py:_draw_mean`).
    - *Proposal:* one index array for the resampled rows.
    - *Equivalence:* same rows.
    - *Disposition:* implemented.
15. **FreeSASA per target** (`analyses/structure/sasa.py`).
    - *Current:* each target's Shrake–Rupley call computes every atom of its local neighborhood, but only the target's area is kept.
    - *Why not changed:* fewer calls would mean computing several targets in one FreeSASA call. That call would then see a different set of atoms, and bitwise-identical areas were not established. The remaining cost is inside FreeSASA.
16. **Pre-write decode** (`core/evidence_io.py:_write_part`).
    - *Why kept:* decoding the encoded stripe before it becomes an immutable generation is a deliberate guard against a defective encoder. Its cost is small next to the fsync.
17. **Manifest reload** (`core/evidence_io.py:_current_inventory`).
    - *Current:* before evidence is read, the manifest held in memory is compared once with the committed `manifest.json`. Later reads of the same object reuse the check while the file's status is unchanged. Statistics admission charges a reload lease for it (`tests/statistics/test_derived.py::test_metadata_heavy_parents_share_the_largest_reload_lease`).
    - *Why kept:* the reload is a staleness guard. It refuses inference from a manifest that no longer matches the saved generation, for example when statistics runs while another task re-executes the same study. That is part of inference from saved evidence only. It costs about 1 s. Comparing only the file's status would be cheaper but weaker.
    - *Disposition:* kept.
18. **mkdssp dictionary.** mkdssp 4.2 loads `mmcif_pdbx.dic` on every call. The pinned backend has no persistent mode, so the reads come from the page cache and are not changeable from MDscope.
19. **Indented JSON manifests.** Manifest sizes enter memory charges and receipts. A compact encoding would change both for about 1 s, so this was rejected.
20. **Parallel replicas.** Replicas within a system run one after another under one memory allowance. Systems can already run as separate scheduler tasks (`--system`; see [execution](../user/execution.md)). Running replicas concurrently inside one process would multiply peak memory under that allowance and contend for the same disk, so it was rejected. DSSP is the only stage that uses spare CPUs, because its cost is an external process.

## Remaining bottlenecks

In the order they cost the candidate:

1. **Evidence files and consolidation (register 3, 4).** These dominate any study with many pair groups: most of the dense-pairs study's 51 s, and file counts that grow as N_left × N_right. Packing has since fixed the file count and most of the commit time; the manifest, inference and atlas still grow with the possible pairs, which planning now warns about.
2. **Per-draw bootstrap work (register 8).** Draws are now batched, which halved the catalog study's statistics. What remains is mostly drawing each ordinal's block starts from its own Philox stream. Bins and categories that share a draw coordinate redraw the same starts: 80 % of the medium study's draws repeat. A 16 MiB cache of starts saved about 2.5 s more for 13 MiB of RSS in a prototype; it was not added, because series with different block lengths cannot share starts and the synthetic series all have the same one.
3. **Repeated topology parsing (register 5).** 7.9 s of the medium execute, fixed per replica. Rejected for the provenance and memory reasons in the register.
4. **Figure rendering (register 11).** Matplotlib's Agg rendering and PNG encoding dominate publication. Making them faster changes the figures.
5. **FreeSASA and mkdssp (register 15, 18).** Both costs are inside external code. mkdssp's start-up is now overlapped with the stream, and the SASA neighborhoods are as small as the exact overlap test allows.

### Evidence packing

Measured after the audit, with `--dense-pairs` studies on one 4-core machine, one run at a time unless noted.

| study | command | repeats | files layout | packed |
|---|---|---|---|---|
| `--lattice 12 --waters 300 --span 200` | execute, wall s | 2 | 98.0 | 39.9 |
| | statistics, wall s | 1 | 64.3 | 67.3 (within noise) |
| | files under `results/replicas` | | 26,028 | 412 |
| | disk used by execute, MiB | | 127 | 33 |
| | peak RSS of execute, MiB | | 145 | 144 |

At 6,000 waters (`--lattice 24 --waters 6000 --span 200`, the hydrogen-bond count run alone on one system's two replicas: 24,032 groups, 72,096 streams, one stripe), packed execution leaves 3 files per replica, a 20 MiB pack, a 57 MiB manifest and the input receipt, in place of some 72,000. It took 190 s with a 659 MiB peak, and statistics 128 s with a 659 MiB peak; other work shared the machine. The former estimate of 216,000 files was for three stripes, which are now three times the bytes in the same two files.

### Recommended next steps

1. Done: the planning warning and packed evidence (register 3).
2. If dense pair tables beyond some 100,000 groups are needed, a columnar manifest that stores each stripe's frames once and each stream's receipts as one row (register 3).
3. Consolidation linking, only if a measured workload shows the rewrite matters (register 4).
4. Parsing each fit reference file once per planning call (register 5).

Not recommended: a cross-call topology cache (register 5) and retiring the manifest reload (register 17).

## Scientific findings

No scientific errors were found in the audited paths. Every optimization reproduces the saved evidence and statistics byte for byte on the benchmark study.
