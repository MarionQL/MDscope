# #348 Chunk E — executed baseline for owner review

**Recommendation.** Accept the A–E baseline and release #349 for synthetic identity and configuration work after owner review. The focused baseline passed 191 tests with zero skips, plus one independent APL calculation and 19 bounded workload runs. The original exact-revision full matrix failed a documentation-link assertion in each job. No scientific or recovery assertion failed in the collected evidence. The approved target estimators still require implementation and validation at their assigned milestones.

## Revision and environment

The clean integration ref remained at `3ae46b28322f420200ebf3546be07ba1a8fb24b1`. The Actions revisions verify that differences from it are limited to audit workflow/fixture files. [Main focused job](https://github.com/MarionQL/MDscope/actions/runs/47401890034/job/145282185700) at `a4f2b258315576e0a4de27328675a6549fd22db7` and [supplemental job](https://github.com/MarionQL/MDscope/actions/runs/47402080544/job/145282841138) at `32a2ab1565c5cf83cb1c87230052562c38290629`.

Both runners used Ubuntu 26.04.1 LTS x86-64, Python 3.11.18, four logical CPUs and one requested native math thread. Main runner AMD EPYC 9V74, 15,983 MiB RAM and 86 GiB free at setup. Supplemental runner Intel Xeon 6975P-C, 15,700 MiB RAM. Main dependencies include MDAnalysis 2.11.0, NumPy 2.4.6, SciPy 1.17.1, pandas 3.1.2, PyArrow 25.0.0, Matplotlib 3.11.2 and real FreeSASA 2.2.1. Use the harness `environment.txt` and `audit.json` for full resolved versions and platform identity. The main setup environment transcript stops at disk reporting before its cgroup and dependency/hash tail, so cgroup ceilings are unverified. The harness freeze supplies package evidence and [fixture-provenance.sha256](fixture-provenance.sha256) records hashes from the identical baseline tree.

Inputs include the tracked hand/reference JSON, generated mixed PDB/DCD (8 written frames, sampled at 0, 2, 4 and 6 ps), analytic geometry and topology fixtures, and synthetic saved Parquet. Existing data manifests provide expected hashes for release assets. Production TPRs, trajectories and production saved outputs were outside the supplied CI fixtures and were not fetched. Historical #307 TPR-only evidence applies to its own head, and #325 owns fresh topology and trajectory evidence, saved compatibility, ARC accounting and production promotion. See [historical #307 job](https://github.com/MarionQL/MDscope/actions/runs/46507751634/job/142162464760).

## Commands, results and recovery

The pinned workflow files contain the expanded commands and exact pytest file lists. [Main commands](https://github.com/MarionQL/MDscope/blob/a4f2b258315576e0a4de27328675a6549fd22db7/.github/workflows/chunk-e-baseline.yml) · [Supplemental commands](https://github.com/MarionQL/MDscope/blob/32a2ab1565c5cf83cb1c87230052562c38290629/.github/workflows/chunk-e-supplement.yml)

| Executed check | Observed result |
|---|---|
| Main scientific `python -m pytest -vv -ra --junitxml=evidence/science.xml …` | 95 passed in 8.85 s. Topology/HS identity, PBC, mixed-trajectory references, geometry, FreeSASA, contact and interaction statistics, lipid order, aqueous profiles and MSD. |
| Main recovery `python -m pytest -vv -ra --junitxml=evidence/recovery.xml …` | 70 passed in 29.35 s. Injected interruption, checkpoint integrity, committed chunk corruption or absence, previous output and completed sibling preservation, retry, saved-only regeneration and publication rollback. |
| `python .github/issue-348-chunk-e/apl_reference.py` | Area 24 Å², upper 12 Å²/lipid, lower 8 Å²/lipid, legacy equal-leaflet mean 10 Å²/lipid. Literal expected geometry and counts. The canonical per-leaflet identity and inference are #349/#360/#356. |
| Supplemental `python -m pytest -vv -ra --junitxml=evidence/targeted.xml …` | 26 passed in 3.06 s. Bonded H-bond events, fused membrane use and replay, leaflet partition, MSD, density-grid and solvation postprocessing references. |
| `python scripts/benchmark_workflow.py --audit /tmp/mdscope-e-audit --workloads initialization portable saved reporting --frames 64 --replicas 2 --observables 4 --interactions 2 --draws 64 --seed 2026 --repeat 3 --workers 1 --instrument` | 16 runs complete. Saved numerical digests agree across regular and instrumented repetitions. |
| `python scripts/benchmark_workflow.py --audit /tmp/mdscope-e-planning --workloads command --repeat 3 --workers 1 --command python scripts/check_config_contracts.py --output '{output}'` | Three runs complete. Each passed maintained schema, hash and CLI/API plan checks across five configurations and three fixtures. |

JUnit independently confirms counts and zero failures/errors/skips. This matters because the initial workflow pipes commands through tee without explicit Bash pipefail. The benchmark audit status and work-item exit codes were checked directly. The supplemental workflow uses Bash with pipefail.

Current mixed replay asserts numerical equality at 1e-9 for persisted tables, exact selected arrays and monotonic unique times `[0, 2, 4, 6]`. Separate streaming equivalence asserts table agreement at 1e-10. Checkpoint identity, missing/corrupt chunks and unsafe legacy restart are intentionally rejected. Assertions check bytes of surviving/completed output and saved-only paths forbid trajectory loading. Adding missing products ran targeted observer or density work while keeping prior payloads, with stage timings allowed to change. Failed finalization and figure/table publication preserve prior generations according to the tested failure modes. Detailed recovery replay cost is unmeasured. Saved-finalization profiling observed eight repeat pandas path reads, with necessity and byte amplification unproven.

### Baseline failure and environment limits

The original [full matrix](https://github.com/MarionQL/MDscope/actions/runs/47368917983) was reused after the connector recovered all four job logs. All four show exactly one failure, `tests/contracts/test_architecture_map.py::test_repository_documentation_links_are_current`. Python 3.11 with FreeSASA had 1,352 passes, no skips and two deselections. Python 3.12, 3.13 and minimum dependencies each had 1,348 passes, four skips and two deselections. The four optional real-FreeSASA cases were available and passed in Chunk E. The two deselections are outside default validation. No broad suite was rerun. The [isolated anchor repair](https://github.com/MarionQL/MDscope/commit/08b1577bea06e79135ebf72819605ac2822f9818) passed [its focused documentation check](https://github.com/MarionQL/MDscope/actions/runs/47378481594/job/145199855471). The frozen runtime baseline still has those anchors, and #372 already owns integrating the fix and validating the links. No scientific regression requiring an extra issue was identified. Direct Actions log/artifact downloads returned HTTP 403 from the redirect hosts. The GitHub connector successfully retrieved the old logs and the new ZIPs.

## Computation and persistence

Uninstrumented medians and ranges over three repeats per workload. Peak RSS is the largest sampled process-tree reading within the three. Planning ran on a separate host, so cross-host ratios are unsuitable.

| Workload | Wall seconds median [min, max] | CPU seconds median | Peak RSS MiB |
|---|---:|---:|---:|
| CLI import | 0.175 [0.175, 0.177] | 0.121 | 43.2 |
| Maintained config and planning | 1.236 [1.232, 1.250] | 1.221 | 104.9 |
| Mixed molecular fixture through published statistics | 2.752 [2.741, 2.761] | 2.716 | 298.6 |
| Saved scalar and interaction finalization | 1.177 [1.134, 1.209] | 1.122 | 237.6 |
| Selection, rendering and publication | 3.608 [3.591, 3.725] | 3.562 | 364.3 |

- **Portable fixture.** One named streaming stage, four profiled frame-decode calls and four fused membrane updates using one shared anchor mapping. Profiling does not count every reader open, setup/preflight read or neighbor search. Instrumented streaming took 0.492 s and finalization 0.370 s. Three regular runs each wrote about 670 kB in replica Parquet/NPY/NPZ data and generated 21 statistics Parquet files with 1,260 rows including inventory. The profiling run had one extra inventory row for `statistics_phase_profile.json`. Plots disabled by the fixture.
- **Saved finalization.** Two conditions with two replicas each, 64 frames per replica, four scalar channels including constant zero and missingness, two interaction identities and 64 draws, seed 2026. Input Parquet 63,464 bytes. Thirteen statistics Parquet files with 645 rows total, including derived and coverage tables. Repeated numerical digests agreed. The instrumented run counted 27 pandas Parquet reads, eight repeat paths. It does not count Arrow reads.
- **Publication.** Three PNG figures, corresponding three PDFs and one assembled PDF report per fixture run. Physical format counts use the actual selected publication folder once and exclude the pytest current alias.
- **I/O.** [measurements.tsv](measurements.tsv) records raw sampled `read_bytes`/`write_bytes` and `rchar`/`wchar`, staging-inclusive output bytes, evidence input/artifact payload bytes and output counts. Portable writes sampled at 1,863,680–1,908,736 bytes and saved writes at 438,272–593,920; both reported zero storage reads in regular samples despite logical reads. Sampled process-tree maxima are not cumulative I/O, cache hits and short-lived descendants affect attribution, RSS can double-count shared pages, and phases can overlap. Neighbor-search calls and exact whole-process trajectory opens were unavailable. #300 owns source traversal and recovery instrumentation, #359 owns saved-read and physical-layout benchmarking, and #338/#341/#181 and #325 own performance handoff and production requirements.

## Scientific coverage and open validation

[Coverage by approved estimator](coverage.tsv) assigns every row to the live implementation ledger. Executed component evidence has narrower scope than approved estimator parity. Static rows have concrete missing reference cases, and RMST is an unsupported current target capability.

| Family | Executed anchor | Remaining owners |
|---|---|---|
| Membrane (5) | Planar APL, flat normal, 32 Å local thickness, lipid-order naming, signed distance components | #360, #353 and scalar #356/#357 |
| Geometry (9) | Analytic known axes, crossing, proximity and periodic transforms, degenerate support | #352 |
| Structure (7) | FreeSASA analytic sphere, periodic caps and exact burial match, DSSP state coverage, mixed replay | #361–#364; nonlinear residue RMSF parity explicitly pending |
| Contacts (12) | PBC proximity, matching composition counts, zero vs missing, coordination and bridge support | #350, #365, #366; general identity, denominator and multiplicity acceptance pending |
| Hydrogen bonds (5) | Bonded pair and independent triplet/count support, eligible zeros and 20% screening component | #351, #366; canonical pair estimator and shared contrast draws pending |
| Distributions (4) | Hand 1D bins, projected area, periodic slab and RDF volume facts | #367; complete 2D and 3D temporal/profile validation pending |
| Displacement (3) | Direct sums and translation, diffusion linear fitting/conversion | #354; support and real regime qualification pending |
| Derived (4) | Censoring, risk sets and ties for legacy KM | #355, #368; RMST, common horizon, state and raw paired contrast fixtures pending |

Canonical named request validation sits in #349. Evidence and shared lifecycle sit in #359/#300. The scalar and reporting slices, including #369/#370, inherit the listed scientific tests and add publication acceptance. Producer and consumer cutovers #358/#371 and maintained authoring #372 depend on their accepted replacements. #373 owns cross-family recovery and numerical acceptance; #325 owns production release. No prerequisite or scientific acceptance criterion needs a ledger rewrite on the executed evidence.

## #348 acceptance review

| Criterion | Combined evidence |
|---|---|
| 49 rows and public product reconciliation | Chunk B checked 49 estimator routes, 456 declarations mapped to 38 ownership groups, including 13 dynamic routes. Unknown production combinations remain explicit. |
| Generated inventories and executed reference/benchmark checks | Chunk A executed architecture/config inspection. Chunk E executed focused CI and #338 benchmarks. Stale links and measurement limits are recorded. |
| Independent oracle or concrete downstream task for every family | Eight families mapped in this report with 49 row-level outcomes and gaps. |
| Visible dispositions and decisions, preserved data and runtime | Chunk B ownership and decisions, Chunk C stress overlay and Chunk D retirements. Audit-only changes on isolated branches. No production writes, runtime code changes or ARC runs. |
| Proceed from the accepted matrix and use existing inventories | The version-controlled design and 27-issue dependency sequence are the accepted authority. The review TSV supplements the accepted crosswalk with validation status. |

Prior evidence links on [#348](https://github.com/MarionQL/MDscope/issues/348) cover [A generated inventories](https://github.com/MarionQL/MDscope/issues/348#issuecomment-7417699849), [B reconciliation](https://github.com/MarionQL/MDscope/issues/348#issuecomment-7418641717), [C final stress review](https://github.com/MarionQL/MDscope/issues/348#issuecomment-7420011203) and [D ledger verification](https://github.com/MarionQL/MDscope/issues/348#issuecomment-7420838216). [Pinned science](https://github.com/MarionQL/MDscope/blob/8d4016c2f7e32d716ad369e7fe8d7b2625ea49b2/docs/MEASUREMENTS.md) · [Pinned blueprint](https://github.com/MarionQL/MDscope/blob/9ea9a266f2b7737616a0be13663090772f3b4563/docs/SCIENTIFIC_REFACTOR_BLUEPRINT.md) · [Live ledger](https://github.com/MarionQL/MDscope/issues/347).

Evidence packages include exact logs, JUnit, dependency captures, harness JSON, repeat outputs and synthetic inputs. [Main ZIP](https://github.com/MarionQL/MDscope/actions/runs/47401890034/artifacts/15878475868) · [Supplemental ZIP](https://github.com/MarionQL/MDscope/actions/runs/47402080544/artifacts/15876944467). Audit artifacts have 90-day retention. This report and compact measurement extracts are pinned separately. No implementation began. Await owner review on #348.
