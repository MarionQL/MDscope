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
| Statistics window, draw policy or contrasts | Run statistics from the compatible saved evidence into a new directory |
| Figure style, format or composition | Publish from the same statistics into a new directory |

Before planning, `execute` resolves automatic distribution grids once for the whole study, whatever `--system` selects: it reads the cell of every sampled frame of every configured replica (XTC cells from the 52-byte frame headers, without decompressing coordinates; other formats one decoded pass) and records the supports, limiting replicas, exact edges and resolved identities in every executed replica's `inputs.json`. Axis-aligned cells are evaluated in batches, at a few microseconds per frame; each distinct sheared or triclinic cell builds the kernels' full cell factorizations, at one to a few milliseconds. A trajectory whose cells or times are read is attested again afterwards, and once every support is taken every configured trajectory is attested a final time before the study's grids are admitted (a file whose size, times and inode are unchanged is not read again): if one changed meanwhile, selected or not, recorded or scanned, `execute` stops before writing anything. A later or resumed execution reuses a recorded support while the trajectory's content, the exact frames and the policy are unchanged, so it scans nothing and resolves the same grid; system-by-system and combined execution produce the same evidence.

When a configuration measures displacement, the replica's stream reads every stored frame from the first sampled frame to the last, in one pass shared with every other measurement: only the displacement source sees the frames between sampled ones, and it keeps one running lateral sum per tracked atom. Every other measurement, fitted or not, still sees only the sampled frames. Reading every stored frame costs decoding time proportional to the stored frames, not the sampled ones (for a stride of 10, about ten times the reads of a structure-only pass); a configuration without displacement reads only the sampled frames. An interrupted displacement stream resumes from its checkpoint by re-reading the stored frames after the last committed sampled frame; no running sum is saved.

## Memory

`execute` needs no memory settings. When a replica is measured, it detects the memory it may use on the node where it runs: the tightest of a cgroup limit (which Slurm, PBS, LSF and container runtimes usually set), a Slurm job's `SLURM_MEM_PER_NODE` or `SLURM_MEM_PER_CPU`, the process limits (`ulimit -v`, `ulimit -d`) and the memory the operating system reports available. It subtracts what the process already holds (topology and trajectory reader) and plans its own large allocations within half of the rest; the other half is headroom for native libraries and temporaries. The log prints the allowance and where it came from. Set the top-level `memory` (for example `memory: 32GiB`) only where a scheduler enforces a limit it does not publish; a value above a detected cgroup, Slurm or process limit is reduced to that limit.

The allowance is one budget for the whole replica, shared by every measurement streamed together. Every frame measurement (contacts, hydrogen bonds, membrane geometry and order, densities and RDFs, displacement sources, geometry and structure) reserves what it keeps for the whole stream from it; one batch of work runs at a time and may use whatever those tables and the retained rows do not hold, so a large indivisible step (a fine grid's projection, one atom's neighbour candidates) is refused only when it cannot fit beside them. Divisible work is cut into chunks of a bounded share of what is free, at most 64 MiB however large the allowance: finer chunks cost little time, so more memory is not spent on them. Frame rows are retained until the rows of all measurements together would outgrow half of what the tables and the largest indivisible step leave; they are then written to staging within the chunk, and the chunk is committed as before. Nothing about the allowance is recorded: evidence, checkpoints and identities are the same on every node, and an interrupted execution resumes on a node with a different allowance.

`statistics` and `publish` detect their allowance the same way, from the same `memory` setting, and print it. Inference runs one measurement at a time: it charges the saved manifests it keeps and the largest single stripe its reader decodes, then infers a tile of pair groups (at most 256) or distribution bins at a time from what is left. A tile never changes a record, its draws or their order, so statistics are identical whatever the memory. Publication reads and draws one figure at a time; how pages are split under a small allowance is described in [publication](publication.md#memory).

### Allowance and resident memory

The allowance bounds MDscope's own sized work, not the process's resident memory (RSS). RSS also holds the Python interpreter and imported libraries (NumPy, MDAnalysis, Matplotlib: typically 100 to 400 MiB before any work), the topology and open trajectory, allocator fragmentation, and native buffers no estimate sees; external tools such as `mkdssp` run as their own processes (DSSP keeps up to one fewer than the CPUs the process may use, at most four, in flight). These are what the headroom half and the job's limit cover. So `memory: 512MiB` is a ceiling for the whole process, of which about half of what the process does not already hold is planned; a measured peak RSS above the printed allowance is expected, and peak RSS above `memory` means a native allocation outgrew the headroom. Setup proportional to the topology (bindings, selection images), which is resident when the allowance is computed, and the final consolidation of a replica's committed parts into its evidence (one stripe at a time under a 32 MiB read lease and a 16 MiB receipt admission, about 50 MiB at peak for 3,660 groups) are likewise outside the allowance and bounded independently of it.

Work that cannot be divided and does not fit (one frame of rows for every wide group axis, one table of eligible groups, one pair group's evidence and draws, one bin's series, one saved manifest, a figure's smallest page) is refused before it is allocated, naming what it needs, the bytes available and the allowance's source; run with more memory, or narrow the measurement.

### Migrating older configurations

`statistics.draws` still runs the exact count when set. Omitting it now uses adaptive endpoint precision. To reproduce the previous default for a new inference, set `statistics.draws: 2000`. Existing saved statistics and trajectory evidence can still be used. See [bootstrap settings](../science/statistics.md).

Earlier versions bounded each stage and measurement with its own `budget_bytes` (under `statistics`, `publication`, displacement and other measurement runs, and family `defaults`). These keys are retired: every command sizes its work from the one detected allowance. A configuration that still holds one is refused when it is loaded, naming the key's place and this migration. Delete every `budget_bytes`, including those in explicit configurations written by `mdscope resolve`; leave `memory` unset for automatic detection, or set the single top-level ceiling (for example `memory: 2GiB`). The keys never entered a scientific identity, so saved evidence and statistics remain valid.

Every input receipt is read under one allowance, 16 MiB charged as 16 KiB plus 24 bytes per byte of the file, and execution writes no receipt it could not read again: a grid resolution too large to leave 64 KiB of a receipt for the replica's own metadata is refused before any replica is measured (fine grids repeat their edges in every receipt: give them coarser widths or explicit boundaries, or split the study), and each whole receipt is checked before its replica is measured. Every input receipt is admitted once, and only what differs is kept: one copy of each replica's support, trajectory attestation and sampling, however many receipts repeat it, within a 64 MiB allowance. `statistics` holds the admitted resolution until it writes it into its manifest, so its charge is taken from the allowance of every inference; a budget it would exhaust is refused before any evidence is read. Each recorded support carries a `support_id`, the digest of its policy, trajectory identity, frames, frame counts and values, and must count exactly the frames its slice selects (and, for physical-time sampling, those its attested resolution selects). A support that is malformed or does not match its `support_id`, and receipts that record different supports for one trajectory's frames, or different contents for one unchanged file, are refused with the receipt they are in, before anything is written: restore that receipt, or remove it (its measurements are kept and checked again) and run `execute`. `statistics` admits the receipts the same way, after detecting its memory allowance and within it (each receipt is admitted against what the grid metadata already kept leaves, before it is decoded), recomputes the grids from them, refuses receipts that disagree or do not recompute, and records them for `publish`; neither reads a trajectory. The digests detect ordinary corruption and inconsistent provenance, not a deliberate rewrite of a receipt with recomputed digests: the input receipts are trusted local records, like the file digests they also hold, so keep them with the evidence.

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

### Evidence size of pair measurements

Each measurement of a replica is saved as two files, `evidence.pack` and `manifest.json`, however many groups it has. Evidence saved by earlier versions, with one file per group, is still read; it is not recomputed or rewritten.

Pair measurements (contact and hydrogen-bond occupancies and counts, bridges) keep evidence for every *possible* pair, so that a pair never seen in contact is a measured zero rather than missing. By default both axes are residues, and every water is a residue: four donors against 6,000 waters make 24,000 pairs. A hydrogen-bond count of them takes about 105 MiB per replica for every chunk of 100 sampled frames (the default `execution.chunk_frames`), more for longer chunks, and each pair is inferred. `validate --bind`, `plan --bind` and `execute` print a `large_pair_evidence` warning for a run above 10,000 pairs. The run still proceeds and its results are unaffected.

Single waters are interchangeable, so a table of individual waters is rarely the intended quantity. Group them by molecular type instead. Type groups need every molecule's bonded identity, so the species must be named under `populations` (one anchor atom per molecule).

**Use a separate configuration, with its own `output`, for a solvent population.** `populations` applies to the whole study: every population's anchors are membrane markers, so water there would enter leaflet assignment, membrane geometry and the `membrane` displacement frame. The populations are also part of every measurement's saved evidence, so changing them makes `execute` refuse what the study already holds. Copy the study's `systems`, `frames` and other inputs, leave out its membrane measurements, and set:

```yaml
output: results-water
populations:
  SOL: resname SOL and name O
analyses:
  hydrogen_bonds:
    hydrogen_bond_count:
      amide_water:
        left: protein and name N
        right: resname SOL
        hydrogens: protein and name H
        acceptors: resname SOL and name O
        axis_kinds: [residue, molecular_type]
```

If its systems declare a `composition`, list this configuration's populations there. This gives one group per residue instead of one per residue and water. It is a different measurement with its own identity: the count of a residue's hydrogen bonds with any water.

The axes to use depend on the run, and the warning names them:

| Run | `axis_kinds` |
|---|---|
| Few residues against many molecules | `[residue, molecular_type]`, or `[molecular_type, residue]` when the molecules are on the left |
| One selection against itself, such as lipids with lipids | `[molecular_type, molecular_type]` |
| A `union` partner axis | `[molecular_type, union]` |
| `exclude_neighbors`, bridges, or an occupancy that a derived residence time reads | Keep the axes and narrow the selections |

Species already under `populations`, such as the lipids, need no separate configuration: add a run with a new name.

### Progress and warnings

`execute`, `statistics`, and `publish` report progress on stderr. In a terminal they show a bar for sampled frames, completed measurements, or figure plans. Slurm and redirected logs get plain progress lines at the start, approximately every 30 seconds while work advances, and at completion. The estimate uses the observed rate for the current phase and appears after enough work has completed. Work without a measurable total, such as reading a topology, scanning a trajectory for automatic grids, or inferring one measurement, shows its name and elapsed time instead: continuously in a terminal, and about every 30 seconds in a log once it has run that long. On restart, execution starts the frame count at the last verified checkpoint and estimates time from work done in the current attempt.

Use `--log-level WARNING` to show warnings and errors only, or `--log-level DEBUG` for more detail. Output paths, final summaries and machine-readable command output use stdout.

Execution saves its warnings in the replica's `warnings.json`: a summary of frames with nonfinite coordinates, and `large_pair_evidence` for each large pair run it produces. The log shows a large run once per system when its replicas have the same number of pairs; every replica's file records it. The statistics manifest summarizes bootstrap draw caps per measurement. Publication records resource skips with the affected figure in the publication manifest. Each warning has a code, message, and context. Unsupported observations and unavailable products retain their own status and reasons in the scientific output.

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

The runner processes replicas within a system serially. Use unique outputs and disjoint input sidecar ownership for parallel system tasks. Execute each replica from one job at a time: its writer lock (`flock` on the replica directory) is refused while another writer holds it, but a filesystem mounted with node-local locks (Lustre `localflock`) cannot see a writer on another node, and one without lock support is refused before anything is written. With automatic distribution grids, each task's preflight also reads every other system's cells (and hashes any trajectory no receipt attests yet), so parallel tasks resolve the same grids; opening another system's XTC lets MDAnalysis create its missing offset sidecar, under MDAnalysis's own file lock. Where sidecar ownership must stay disjoint, give the grids explicit boundaries or create the sidecars before dispatch. For ARC, follow the [qualification procedure](../../scripts/qualification/README.md).
