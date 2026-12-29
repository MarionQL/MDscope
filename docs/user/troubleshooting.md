# Troubleshooting

| Symptom | Check |
|---|---|
| Unknown key or estimator | Run `mdscope schema` or `mdscope catalog`; check [YAML options](../reference/configuration.md). |
| Empty or mismatched selections | Run `mdscope plan CONFIG --bind`; check topology roles, atom names and per-replica overrides. A configured absent population must have count zero. |
| Fit correspondence rejected | Check the atom order, chain labels and repeated residue numbering in the fit reference. |
| `msd_trajectory is no longer accepted` | Delete the key. Displacement is reconstructed from the replica's own trajectory, stored frame by stored frame, whatever its wrapping. Evidence from the earlier alternate-trajectory source has another identity and is measured again. |
| `periodic is no longer accepted` | Delete the key from SASA and radius-of-gyration runs. Periodicity follows from the recorded cell. |
| Many displacement origins missing | Continuity breaks where a frame or its cell is invalid, where a stored time repeats or goes back (restart segments joined with an overlap), or where an atom moves half the narrowest cell width between stored frames. Check the stored cells, times and frame interval; remove overlapping frames when joining segments. |
| Existing output or incompatible receipt | Preserve existing results. Use the matching config for recovery or a fresh output root for changed inputs. |
| Estimate lacks an interval | Inspect block, effective observation and replica support in the exact records. |
| Figure missing | Read the publication manifest diagnostics and check the run identity and composition. |
| Residence inference unavailable | Check persistent residue-pair identity, observed span, censoring and support. |
| Needs more than this process can hold within its memory allowance | The message names the indivisible work and the detected limit (also printed by `execute`). Run with more memory (for example a larger Slurm `--mem`), or measure fewer wide group axes at once. |
| … need N bytes of memory, but M are available | `statistics` or `publish` could not fit one indivisible unit (a pair group's evidence and draws, one bin's series, a figure's page) in the allowance it printed. Run with more memory, or follow the remedy in the message (fewer draws, a narrower window or figure, a lower `style.dpi`). A figure that does not fit is skipped and listed; inference refuses. |
| `budget_bytes` is no longer accepted | Per-stage byte budgets were retired. Delete every `budget_bytes` (measurement runs, family defaults, statistics, publication); see [migration](execution.md#migrating-older-configurations). Automatic detection is the default; an optional top-level `memory` sets a process ceiling. |
| One stored evidence stripe holds at most N of its frames | A fine distribution grid or a large displacement cohort fills the evidence format's stripe in a few frames, whatever the memory. Lower `trajectory.chunk_frames` to the number named, or use fewer bins. |
| `large_pair_evidence` warning | The run keeps evidence for every possible residue pair, such as each single water. Narrow the selections, or group interchangeable molecules by type with the axes the warning names. Give solvent its own configuration and output: do not add it to a membrane study's `populations`. See [evidence size](execution.md#evidence-size-of-pair-measurements). |
| DSSP fails | Run `mkdssp --version`; check the resolved pin, component dictionary data and complete backbone atoms. For an omitted version, run `mdscope resolve` first. |
