# Validation and migration

## Check policy

Run checks for changed behavior after a coherent milestone; do not repeat heavy checks for small edits.

| Change | Local evidence | Before merge |
|---|---|---|
| Docs/comments | Links/examples; compile changed executable snippets | Automatic Python checks; no heavy dispatch |
| YAML/planning/schema metadata | Authoring/planner/config tests; check against actual producer | Python matrix; real data only if execution/preflight changes |
| Kernels/selections/coordinates/streaming/recovery | Independent references and entry-point/restart tests | Python matrix + relevant local real-data check |
| Statistics | Reference/family/dispatcher tests; missingness/replica checks | Python matrix; real data where the affected path requires it |
| Figures/routing/layout/labels | Inspect production-renderer synthetic previews | Python matrix + dispatched figure review |
| Packaging/dependencies/CLI | Installed import/CLI outside checkout | Matrix, wheel and sdist checks |
| Performance/hot paths | Numerical parity, representative comparison | Relevant benchmark; record CPU, RSS and I/O |

### Efficient iteration

Follow [agent delivery rules](../AGENTS.md#delivery). Diagnose failed assertions against producer contracts; reuse valid checks and avoid redundant full local suites. Regenerate the architecture diagram with `--write-docs` when dependencies change; verify with `--check-docs --check-links`.

### Affected-test selection

```bash
python scripts/architecture_map.py --affected-tests
python scripts/architecture_map.py --affected-tests --baseline HEAD
python scripts/architecture_map.py --affected-tests --changed-file src/mdscope/core/geometry.py
python scripts/architecture_map.py --test-inventory > /tmp/mdscope-test-inventory.json
python -m pytest -q tests/core tests/observables
python -m pytest -q -m reference tests
python -m pytest -q -m recovery tests
```

By default compare `origin/main` to HEAD and include staged, unstaged and untracked changes; repeat `--changed-file` to select reproducibly without Git. The JSON gives module paths, reasons, `pytest_command`, applicable non-pytest checks and conservative fallbacks. Run the command, inspect missing dynamic/scientific consumers, and follow the check policy above. Missing baselines, deleted files, shared fixtures and configuration/schema boundaries broaden selection; static imports cannot prove complete runtime coverage. Use `pytest --collect-only -q tests` for actual IDs (the inventory contains static declarations, not parametrized cases).

Markers `reference`, `integration`, `recovery`, `slow` and `benchmark` are orthogonal advisory filters. `slow` initially marks selected cases measured at ≥5 seconds in the pre-migration CI report; remeasure when fixtures change. Only `benchmark` is excluded by default. Do not use marker subsets or affected-test selection as a replacement for merge checks.

Reuse expensive immutable fixture products when measured savings justify the complexity; rebuild cheap synthetic inputs in isolated temporary directories. Never share mutable configuration, provenance, checkpoint files or output directories. Keep independent numerical oracles, distinct invalid-input cases and transaction failure injection. See [test architecture](ARCHITECTURE.md#test-architecture).

### Development commands

```bash
python -m pip install -e '.[test]'  # add sasa for native FreeSASA
python -m pytest -q tests          # default excludes benchmark tests
ruff check src tests scripts      # CI-blocking E9/F rules
ruff check --select F,I,C90,SIM,RET,UP .
vulture . --exclude ".venv,venv,.git,build,dist" --min-confidence 80
git ls-files -z '*.sh' | xargs -0 shellcheck
pytest -q -s -m benchmark tests/benchmarks/test_performance_benchmarks.py
```

- Review broader Ruff/Vulture findings within scope; remove confirmed dead code after checking callers and public contracts.
- Intentional re-exports: `import name as name`.
- Keep shell/checksum files LF (`.gitattributes`); Slurm rejects CRLF. On Windows, write with `newline="\n"`.

### Automation

Current configuration contracts are checked with `python scripts/check_config_contracts.py`: maintained YAML resolution, stable resolved hashes, and CLI/API plan agreement. Retired analysis interfaces are rejected rather than normalized against main. `--output DIR` exports the checked plans, defaults and accepted option schema; CI publishes them as `mdscope-config-reference`. These are generated from existing owners, not a second registry. The architecture artifact includes a static source index; the architecture diagram has an existing staleness test.

- `MDscope checks`: Python 3.11–3.13, 3.11 minimum dependencies, packaging and `bash -n` for tracked shell scripts. Superseded runs cancel.
- The 3.11 job runs blocking Ruff E9/F, plus review-only broader Ruff/Vulture diagnostics on PR-changed Python files; investigate candidates before deleting dynamic callers. It publishes `mdscope-coverage` (no minimum).
- Workflows use `contents: read`; external actions are SHA-pinned and updated by Dependabot. Review release notes before merging bumps.
- Figure review: Actions → MDscope figure review → Run workflow → PR branch. Review instructions: [Contributing](ARCHITECTURE.md#visual-review).
- `MDscope real-data regression`: add PR label `real-data-test` (remove/reapply to rerun), or manually dispatch on a branch. Label events run the current PR code; ordinary pushes do not run this job. SHA-pinned actions, read-only permissions, two numerical threads, 35-minute limit and uploaded logs/results.
- This job checks short-release SHA256 pins separately in `tests/data/short_release_data.sha256`, then exercises both TPRs, fused/independent SASA/DSSP, raw correlations, offline finalization and saved-data plotting. Full-resolution pins remain unchanged. Other scientific audits remain manual; no scheduled production computation.
- PR path filters see the cumulative diff, so a later docs-only push cannot reliably suppress earlier code-related jobs.

### Real GROMACS checks

```bash
python -m pip install -e '.[sasa]'  # Linux/WSL or ARC; no Windows FreeSASA wheel
scripts/run_real_data_checks.sh smoke
# Other checks: hbond solvation performance finalization box-sweep box-clearance all
```

- Full inputs belong in git-ignored `examples/data/`; outputs default to git-ignored `real_test_results/`. Overrides: `MDSCOPE_REAL_DATA`, `MDSCOPE_REAL_OUTPUT`.
- The runner checks full inputs against `tests/data/real_test_data.sha256`.
- [GitHub test-data assets](https://github.com/MarionQL/MDscope/releases/tag/v0.1.0) include restored short XTCs (41/40 frames, 50 ns spacing). They differ from the full-resolution checksum pins and cannot establish full performance/release validation. Do not replace the pins with short-input hashes.
- For derived smoke iteration, `python scripts/stride_real_data.py --stride 5` writes `examples/data/stride5/`, `provenance.json` and `SHA256SUMS`. Use `MDSCOPE_REAL_DATA=examples/data/stride5`; only `smoke`/`hbond` are allowed. Short inputs do not replace full-data merge evidence.
- Record commit, environment, command, result and input qualification in the PR. Full benchmark windows must fit the source trajectory.

### Evidence reuse

- Reuse passed evidence while relevant code, dependencies and inputs are unchanged.
- After edits, rerun affected checks; broaden for failures, integration changes or unresolved risks. CI covers the Python matrix; targeted success alone does not warrant repeating the full local suite.
- Docs/UI-only edits do not invalidate unchanged numerical evidence. Numerical or visual changes invalidate their affected evidence.
- Report failed, skipped, unavailable and resource-blocked checks explicitly; none counts as a pass. Required checks remain merge obligations.
- Before changing workflow filters, check required statuses. Never bypass a relevant failure with skip markers or weaker assertions.

## Scientific audit

Numerical oracles and short release tests exist; **six-production-replica convergence and biological conclusions remain unverified**. A passing numerical test is not evidence of physical mechanism.

### Priority findings

| Area | Established | Still unresolved |
|---|---|---|
| Lipid specificity | Matched local contact numerator/denominator corrected (PR #117); old unmatched metric retained separately | Six-replica effect and lipid-size/area/cutoff sensitivity |
| Residence | Observed span, interval-imputed duration, frame occupancy, censoring separated | Microscopic lifetime between saved frames; irregular-time occupancy |
| Solvation RDF | Correctly labeled **full-cell** reference; optional aqueous-slab reference | Solvent-excluded shell volume, real bulk plateau |
| SASA | Isolated-atom FreeSASA crash corrected analytically; sphere/cap oracles | Radii, topology element assignment and whole-target PBC |
| Shared states | Replica-balanced k-means; missing-feature/gap diagnostics | k/seed/feature stability, metastability, causality, nonrandom missingness |
| Time statistics | Invalid/gapped/irregular traces retain descriptive means but not unsupported temporal CIs | Missingness bias, low independent-replica count |
| Solvation memory | Event extraction streamed; survival risk-count computation batched | Other bridge/survival/SASA derivatives still materialize tables |
| Leaflets and MSD | Fixed cohorts distinguished from dynamic leaflets; direct-sum/PBC/drift tests | Flip-flop, stride aliasing, long-lag fit and finite-size effects |
| Membrane geometry | Planar/PBC reference tests and unsupported-box errors | Strongly curved/tilted cells, headgroup-height mismatch |
| Local bilayer normals | Whole-box-shift PBC invariance on every real-data frame; hard-cutoff ties (a neighbour within 2.5e-4 Å, ~10× measured float32 shift error, of the 15 Å cutoff) reported separately (#250) | Per-lipid tilt is discontinuous at the cutoff: one neighbour crossing it moved a ~16-neighbour tilt by ~1° (carb test data, 250 ns). Ensemble means are robust; per-lipid tilts and their tails are cutoff-sensitive |
| Lipid tail naming | Tail mappings checked against topology elements/bonds; per-species/tail coverage in `mdscope validate`; corrected default and optional `charmm36` preset use sn-1=C3x, sn-2=C2x (#272) | **Pre-#272 saved outputs retain reversed identities** (legacy `sn1`=C2x/sn-2, `sn2`=C3x/sn-1); rerun in fresh output directory. PSM/ceramide sphingosine and n_acyl tails are mapped separately by the opt-in charmm36 preset (#276), not pooled into sn chains |
| H bonds and bridges | Bond-verified molecule IDs, geometry thresholds | Protonation/chemical assignments; proximity is not cooperativity |

### Other model assumptions

The [scientific contracts](MEASUREMENTS.md#scientific-and-numerical-contracts) and [analysis guide](MEASUREMENTS.md#scientific-analyses)
define estimators and reference models. Remaining model-specific risks include:

- Density in oblique or undulating cells; fitting/mass/geometry dependence of structural metrics.
- Force-field names, bonds and oxygen-site assumptions for glycans. Linear attachment-relative numbering does not generalize to branched chains; real non-SDC4 glycan chemistry remains unverified.
- SDC4 motif, attachment and glycolipid identities are specific to the audited release topologies.
- Historical outputs may predate numerical corrections. Follow the [migration and reuse policy](#migration-and-numerical-reuse); never replace missing corrected fields with zero.

### Verification coverage

CI uploads an `mdscope-coverage` report on the Python 3.11 job; line coverage is not a scientific-validity score.

#### Hand-tested mutations

Six **isolated code-copy** changes were caught by numerical assertions, not import failures. This is **not** a global mutation score.

| Deliberate error | Test |
|---|---|
| Omit particle normalization in FFT MSD | `test_multi_origin_msd.py::test_fft_matches_independent_direct_sum` |
| Omit minimum-image step | `test_core_geometry_contracts.py::test_minimum_image_matches_independent_mdanalysis_reference` |
| All lipids assigned lower leaflet | `test_physical_validation.py::test_anchor_groups_vectorized_mapping` |
| Reverse isolated/environment SASA subtraction | `test_scientific_reference_oracles.py::test_sasa_burial_subtraction_and_exact_reference_identity` |
| Reverse paired bootstrap labels | `test_publication_references.py::test_nonconstant_paired_hierarchy_preserves_labels_and_draws` |
| Replace unavailable enrichment with zero | `test_scientific_reference_oracles.py::test_composition_reference_two_species_and_missing_denominator` |

Real FreeSASA sphere/cap geometry and fake-FreeSASA streaming parity verify **different** contracts.

#### Highest-value remaining checks

| Gap | Next check |
|---|---|
| Subprocess CLI code not covered in parent process | Trace spawned executions before inferring missing verification |
| SDC4/HS chemistry and selection preflight | Both pinned TPRs passed expanded audit in [PR #308](https://github.com/MarionQL/MDscope/pull/308); repeat on rebuilt or production topologies |
| Non-SDC4 glycan topologies | Audit a real N-/O-glycoprotein TPR/PSF (naming, linkage atoms, branches) |
| Long-event and large interaction memory | Measure peak RSS, output size, wall time on real six-replica work |
| Convergence/sensitivity | Inspect independent replicas, time windows, cutoff, RDF and diffusion behavior |
| Completed-stage artifact failure | Existing restart tests inject missing/corrupt companions; extend to newly introduced products |
| Irregular/missing time grids | Existing missingness oracles cover core contracts; extend to new estimators and test production support |
| Scientific interpretation | Challenge physical assumptions with independent reference models |

### Six-replica acceptance on ARC

Use a **fresh output directory** for changed estimators. Do not replace historical results.

```bash
git pull origin main
python -m pip install -e '.[test,sasa]'
python - <<'PY'
from pathlib import Path
import yaml
cfg = yaml.safe_load(Path("synd4_full_mechanisms.yaml").read_text())
cfg["project"]["output"] = "results_scientific_validation_<date>"
Path("synd4_scientific_validation.yaml").write_text(yaml.safe_dump(cfg, sort_keys=False))
PY
mdscope validate synd4_scientific_validation.yaml
mkdir -p slurm-out/mdscope
sbatch slurm/run_mdscope.sh synd4_scientific_validation.yaml
# Submit slurm/finalize_mdscope.sh with an afterok dependency on the returned job ID.
```

Review across **all six** trajectories:
1. Matched/legacy enrichment, anchor populations, cutoff/footprint sensitivity and per-replica agreement.
2. Observed/imputed duration by censor state and physical stride; compare time-based gap limits.
3. RDF aqueous references, hydration/SASA, K steric/null controls and shell stability.
4. Shared-state missing fractions, seed/k/feature sensitivity and transitions.
5. Diffusion lag windows, initial/dynamic leaflets, trajectory provenance.
6. Full event-table/finalizer peak memory, runtime and interaction scaling.

Do not pool frames as independent replicas. Historical issue closure does not replace unverified six-replica evidence.

## Release validation

### Portable numerical project

From an installed checkout (`python -m pip install -e '.[test]'`):

```bash
export MDSCOPE_STATS_WORKERS=1
python tests/validation_fixture.py create /tmp/mdscope-validation
mdscope validate /tmp/mdscope-validation/validation.yaml
mdscope run /tmp/mdscope-validation/validation.yaml
python tests/validation_fixture.py verify /tmp/mdscope-validation
```

- The destination must be **new**; the generator refuses to overwrite inputs.
- Keep generated PDB, DCD, YAML and `reference.json` together (YAML uses relative paths).
- Verification uses **saved numerical outputs**, without reopening trajectories.
- Eight synthetic frames; analyze **0,2,4,6**. The 45-atom model is not an equilibrated or chemically complete MD system.
- Independent values: `tests/data/validation_reference.json` and [SDC4 fixtures](#sdc4-scientific-reference-fixtures).

| Product | Expected independent result | Tolerance |
|---|---|---|
| Scalar time series | 0/2/4/6 ps, bilayer 32 Å, TM angle 0°, ectodomain 12 Å, HS 6 Å | 1e−5 |
| Bilayer normals | Flat plane, 0°; all 18 anchors supported | 1e−6 |
| Density | 9 anchors/occupied 5 Å bin, 9/50,000 Å⁻³, total 18 | 1e−12 |
| Local enrichment | 7/9 lipid anchors/leaflet in 15 Å; one-species fold 1 | 1e−12 |
| RDF pairs | 6 CA–water pairs/frame within 6 Å → 24 total | 1e−12 counts |
| Chain A residue distances | 20,16,12,8,4,4,8,12,16,12,8,4 Å | 1e−5 Å |
| Chain B distances | `sqrt(h²+(3+0.03×frame)²)` for A distances `h` | 1e−5 Å |

Density centers: −32.5/+32.5 Å (uncentered box-midpoint reference). RDF bins **at exact edges** can differ by backend rounding; check total counts. DCD float32/time arithmetic motivates tolerances.

The fixture covers fused structural/membrane/SDC4/solvation/distance observers and 100-draw statistics, **not** native FreeSASA/DSSP or between-replica uncertainty.

### Release checklist

- [ ] Record commit, Python/NumPy/MDAnalysis/FreeSASA versions, seed, worker allocation, commands, elapsed time, peak RSS, skips.
- [ ] Run `pytest -q tests` and the portable oracle; keep independent mathematical/PBC/chemical/failure references.
- [ ] Build wheel/sdist and install/test **outside checkout** for Python 3.11–3.13, plus the minimum-dependency job ([Architecture](ARCHITECTURE.md#architecture)).
- [ ] Run native FreeSASA sphere/cap/periodic tests; document optional skips.
- [ ] Check crash/restart parity, companion artifact identity, and non-destructive input failures.
- [ ] Review coordinate provenance, units, topology identities, leaflet definitions, sampling/censoring and missing-vs-zero.
- [ ] Run the local real-data checks (`scripts/run_real_data_checks.sh all` on the full `examples/data/` files), then separately all six production replicas and sensitivity/convergence.
- [ ] Cite [`CITATION.cff`](../CITATION.cff) with actual version/commit and comply with the repository [MIT License](../LICENSE) (retain copyright and license notice).

**Local investigation budget:** ~1 minute / 512 MiB for the tiny reference project with `MDSCOPE_STATS_WORKERS=1`. These are guidance, **not** timed CI assertions or production throughput predictions. Optional profiler: `pytest -q -s -m benchmark tests/benchmarks/test_performance_benchmarks.py`.

Record resource-blocked checks as **unverified**, never passed. A short reference run cannot support manuscript-level claims.

### Supported environments

| Source of truth | Contents |
|---|---|
| `pyproject.toml` `[project].dependencies` | Tested **minimum** versions (floors). Upper bounds only for a demonstrated incompatibility. |
| CI `python-checks (3.11, minimum dependencies)` | Installs every direct dependency at its floor (`uv --resolution lowest-direct`) and runs the suite. |
| CI `mdscope-tested-env-*` artifacts | Exact `pip freeze` of each tested job: the lock solution for that commit. Commit no hand-maintained lock. |
| `environment.yml` | Representative conda-forge environment with the same floors; not solver-tested in CI. |

- Bootstrap/permutation draws use seeded `numpy.random.Generator`; pin NumPy and worker allocation (`MDSCOPE_STATS_WORKERS`) for reproducibility. Distribution streams can change across NumPy releases (NEP 19).
- Save the tested-environment artifact with results. Exact small permutation enumeration is version-independent.

### Software releases and artifact identity

| Artifact | How obtained | Contains | Identifies code by |
|---|---|---|---|
| Repository checkout | `git clone`, `git checkout <tag or SHA>` | `src/mdscope`, `pyproject.toml`, `scripts/`, tests, docs, examples | commit SHA (`git rev-parse HEAD`) |
| sdist (`mdscope-X.Y.Z.tar.gz`) | `python -m build` | `src/mdscope`, `tests/`, `pyproject.toml`, README, LICENSE; no `scripts/`, `docs/` or examples | version + tag commit + SHA-256 |
| Wheel (`mdscope-X.Y.Z-py3-none-any.whl`) | `python -m build` / `pip install` | installed `mdscope` package and `.dist-info` only; no `pyproject.toml`, `scripts/` or tests by design | version + tag commit + SHA-256 |

Test-data assets are not software releases. Input availability and full-versus-short qualification: [Check policy](#real-gromacs-checks).

**Release procedure** (software releases use `vX.Y.Z` tags; never reuse data tags):

1. On an up-to-date `main` commit whose CI passed, set `__version__` in `src/mdscope/__init__.py` (the single version source) and `version:` in `CITATION.cff`; `tests/contracts/test_package_contract.py` and CI fail if they disagree.
2. Complete the checklist above; record skips as unverified.
3. `git tag -a vX.Y.Z -m "MDscope X.Y.Z"` on that commit and push the tag.
4. From a clean checkout of the tag: `python -m build`, then `sha256sum dist/*` (CI also writes both to the job summary).
5. Create a GitHub release for `vX.Y.Z` with the wheel, sdist and checksums, and release notes naming the commit, supported Python versions and tested-environment artifact. Only cite `vX.Y.Z` or a commit SHA as MDscope software.

## SDC4 scientific reference fixtures

These are **synthetic geometry and restart tests**, not force-field simulations or convergence evidence.

### Reference geometry

`tests/mechanisms/test_sdc4_geometry_references.py`: **45 atoms**, cubic **100 Å** box; chain B precedes A in topology order and repeats some lipid/HS residue numbers.

| Part | Coordinates / selection |
|---|---|
| Protein A/B | Ectodomain CA: z=36,32,28,24,20 Å; TM CA: z=12,8,4,0,−4,−8,−12 Å |
| TM sequence | GGIVGAA; x_A=0, x_B=3 Å (contact) or 8 Å (separated) |
| Lipid anchors | Nine POPC P atoms per leaflet; x,y ∈ {−10,0,10} Å; z=±16 Å |
| HS_A | z=26,30 Å; protein attachment at z=24 Å |
| Water | One oxygen at z=29 Å |

#### Independent expectations

| Observable | Reference | Boundary |
|---|---|---|
| TM crossing | 0° | Collapsed/tied PCA axes → unavailable |
| TM residue contact pairs ≤5 Å | 19 close; 0 separated | Cutoff equality included |
| GGIVG–GGIVG | 13 close; 0 separated | Missing optional motif → NaN, **not** 0 |
| GGIVG to complete opposite TM | 14 close; 0 separated | Multiple motif matches → error |
| Ectodomain height / tilt | 12 Å / 0° | Fewer than 4 CA sites → error |
| Local thickness / flat curvature | 32 Å / 0 Å⁻¹ | Sparse/degenerate surface → NaN |
| Quadratic curvature | 0.03 Å⁻¹ | Small-slope proxy |
| HS extension / two-site Rg | 6 Å / 2 Å | Collapsed chain: zero extension, unavailable orientation |
| Baseline HS/attachment lipid contacts | 0 | Lowered variant: 2 HS atom pairs, 1 attachment pair |
| Four-residue NxIP SASA | 10 nm² (=1+2+3+4) | Missing/nonfinite site → unavailable |

- Tilted A ectodomain: **45°**, same height. Tilted B TM axis: **60°** crossing and **−1** handedness under defined reference axes.
- Shift HS/attachment down 10 Å: one contacting lipid, membrane-contact state 1; extension remains 6 Å.
- Lattice wrapping, translation and 90° rotation about z preserve applicable scalars. Tilting a membrane relative to the *fixed z reference* does **not**.
- Validate both direct observer rows and saved Parquet outputs. Unsupported SDC4 triclinic local geometry must fail explicitly.

### Restart and finalization

`tests/pipeline/test_mixed_observer_restart.py`: eight synthetic PDB/DCD frames sampled at stride 2, comparing clean chunk-size-3 execution against interrupted chunk-size-1/2 runs.

| Injected failure | Must preserve |
|---|---|
| During a frame | Committed data; replay uncommitted work |
| After writing a part | Detect/prune only uncommitted parts |
| Before checkpoint replacement | Consistent checkpoint/part boundary |
| Missing/corrupt committed part; copied checkpoint | Fail without overwriting existing outputs |
| Offline finalize after input deletion | Never reopen trajectory; retain replica identity and tables |
| Unequal replica lengths / absent species | Equal replica weighting, missing values not zero |

Tests compare RMSD/RMSF/Rg, density, normals, lipid contacts, SDC4, solvation and multiple named profile runs. Final Parquet agreement uses rtol/atol 1e−9; map/matrix arrays are exact. Solvation `shell_stability.parquet` is *chunk-dependent* and not expected to match under changed chunk boundaries.

#### Checkpoint contract

- `cache/stream_checkpoint.npz` records inventory version, (system, replica) ID, sorted relative file paths, size and mtime-ns fingerprints.
- Verify before pruning or constructing restart observers. Remove only owned uncommitted chunks; never unrelated data.
- Incomplete legacy checkpoints lack proof of committed specialized outputs: start fresh. **Completed** legacy results can still be finalized offline.
- These fingerprints are metadata, **not** content hashes; matching size+mtime does not certify bytes.

### Analytical references

- Real FreeSASA heterogeneous spheres/caps: for R=3.1 Å, d=4 Å and r=element radius + 1.4 Å, `h = R − (d²+R²−r²)/(2d)`; exposed area `(4πR²−2πRh)/100` nm². Tolerance **0.006 nm²** at 20,000 surface points.
- `test_publication_references.py`: exactly **16** two-stage temporal/replica outcomes, scripted paired-label permutations, BH/permutation and numerical RNG references; unpinned cross-version RNG bitstreams are not promised.
- Exact two-sided independent 3+3 permutation: smallest p-value **0.10**.
- Additional independent chemistry, lipid PBC/area and residence oracles: `test_scientific_reference_oracles.py`, `test_lipid_contact_matrices.py`.

**Production gate still open:** all six ARC trajectories need chain/motif identities, chemical selections, matched windows, cutoffs, convergence and replicate agreement checked. [Release checklist](#release-validation).

## Practical validation and performance

1. Validate **both topologies** first: actual atom names, six HS attachments, intact lipid fragments, one anchor/molecule, target overlaps, water/ion identities and frame timing.
2. Run small standard solvation windows; inspect per-species counts, RDF shape, reference density, SASA and cutoff stability. Then activate limited kinetics/bridge sites.
3. Record total observer throughput, RSS and Parquet bytes on representative real frames. Optional benchmarks: `scripts/benchmark_solvation_real.py` (real frames) and `scripts/benchmark_lipid_contacts.py` (`batch_atoms` memory/time trade-off).
4. Check all individual replicas, frame windows, direct measured zeros versus missing fields, blocked/censored episodes and small-n test resolution.
5. Use [Scientific audit](#scientific-audit) for **measured** historical microbenchmarks; they do not predict six-replica runtime.

## Migration and numerical reuse

The full/finalize-fast/targeted YAMLs now select all relevant owners explicitly;
HS sugar hydration is an independent `hydration` request with
`include_protein: false` and `include_membrane: false`, preserving its original
HS-only population. Existing general hydration defaults remain unchanged. Baseline and the
hydrophobic contact YAML remain intentionally narrower. Simulation paths,
trajectory windows and output-root strings are preserved. Use a **fresh output
root for the changed scientific selections**; do not combine historical and
corrected local-environment/density products.

| Existing product | Reuse / recalculation policy |
|---|---|
| Helix/domain geometry, interprotomer tables, local membrane/order, maps, glycan shape and hydration, motif contacts/SASA, residence and matched specificity | Existing values remain readable through read-only saved-product readers; numerical parity checks cover unchanged estimators. Independent-format production requires regenerating or explicitly migrating its owner products; files are never silently relabeled as newly validated |
| Local-environment lipid grouping | Recalculate this analysis and its downstream statistics: bonded ownership replaces residue-name grouping. Whole-protein residue counts remain distinct from molecules and atom pairs; complete residue rows supply occupancy denominators |
| Density `acyl_tails` | Recalculate density and its statistics: CER160 was omitted by CER1, and all maintained YAMLs now select the audited hydrophobic carbons rather than polar/carbonyl sites. The label is `Hydrophobic lipid carbons` |
| New glycan/lipid molecule counts | Recalculate `glycan_conformation` to obtain them; old residue counts cannot reconstruct bonded molecule counts |
| Motif protein occlusion / neighbor counts | Recalculate if using historical selections near chain boundaries or repeated residue numbering: exclusion is now chain/segment-aware, matching residue-occlusion semantics. Short real-data parity is not proof every production frame is unaffected |
| HS per-sugar water counts | Existing numerical estimator remains equivalent; new generic hydration compartment/profile identities require deliberate migration or regeneration of that owner/statistics |
| Historical lipid H-bond molecular IDs | Derived counts/occupancies retain their definition; canonical IDs now use each full bonded molecule's minimum topology atom index, shared across analyses. Do not join historical sequential IDs to new IDs without a topology-derived mapping |
| Incomplete legacy SDC4 stream chunks | Finish with the original revision or replay into a fresh output. The retired YAML is rejected; old monolithic chunks are not independent completion evidence |

## Reproducible checks

```bash
python -m pytest -q tests/integration/test_mechanism_decomposition.py tests/pipeline/test_mixed_observer_restart.py tests/pipeline/test_unified_fused_replay.py
MDSCOPE_REAL_DATA=examples/data/short python tests/real_data/real_hs_topology_audit.py
MDSCOPE_REAL_DATA=examples/data/short python tests/real_data/real_hydrophobic_lipid_contacts.py
# Run sequentially using the same interpreter, input pins and CPU/BLAS limits:
PYTHONPATH=/path/to/reference/src python tests/real_data/real_mechanism_decomposition.py --config /path/to/reference/synd4_full_mechanisms.yaml --output real_test_results/decomposition/reference
python tests/real_data/real_mechanism_decomposition.py --output real_test_results/decomposition/current --compare real_test_results/decomposition/reference
```

Both release TPRs and both short XTCs are SHA256 checked. The real comparison
covers all 336 original time-series columns (335 measurements plus time),
14 Parquet products per system, and
exact map arrays over three frames per system. New chemically inapplicable
moiety/species rows are omitted; applicable measured zeros remain. Short-release
checks establish numerical software parity, not six-replica convergence,
scientific interpretation or production-scale performance.

Historical execution evidence: [PR #308](https://github.com/MarionQL/MDscope/pull/308). Current CI validates the maintained YAMLs and CLI/API plan agreement. Production replicas require separate scientific validation.

## Review regression checks

The standards review identified stale summary columns after disabling an owner,
including the final scalar owner; both now rebuild a saved frame-grid view
without trajectory access. The specification review identified sugar-only
lipid contacts losing remote anchors, interface reductions depending on group
order, and missing/unverified surface-site identities. Full-fragment mapping,
topology-based pair reductions, conditional companions and identity/time-grid
validation resolve those cases. These are executable independent references in
`tests/integration/test_mechanism_decomposition.py`, alongside offline completion of motif
SASA after specialized SASA, explicit non-SDC4 cohorts/species and corrected
per-owner saved-product provenance.

## Reference tests

```bash
pytest -q tests/core/test_core_geometry_contracts.py tests/observables/test_multi_origin_msd.py
pytest -q tests/statistics/test_publication_references.py tests/integration/test_scientific_reference_oracles.py
pytest -q tests/pipeline/test_mixed_observer_restart.py tests/core/test_planar_membrane_contracts.py
```

Independent numerical references cover PBC, mass/COG, sparse identity, exact permutations/FDR/bootstrap, area, SASA cap/sphere, MSD direct sums, residence and missingness. [Portable release validation](#release-validation) adds saved-output oracles; [SDC4 fixtures](#sdc4-scientific-reference-fixtures) cover SDC4 geometry. Real GROMACS checks and six-production-replica convergence remain separate.

## Scientific review

Review estimands, inputs/outputs, units, populations, provenance, assumptions, mathematics, data flow, integration and failure outcomes. Preserve frames, PBC, mass weighting, chemistry, time alignment, replica independence and missingness.

Reproduce defects at the affected entry point; use independent references and targeted fault injection. Verify artifact identity, integrity and completeness, not existence alone. Measure trajectory passes, memory, I/O and dense allocations when changing hot paths. Never weaken assertions; CI does not establish convergence.

See [scientific contracts](MEASUREMENTS.md#scientific-and-numerical-contracts) and [unresolved risks](#scientific-audit).


## Deterministic performance audit

`scripts/benchmark_workflow.py` owns development measurements and persisted profile summaries; the existing real-data and kernel benchmarks retain their scientific input qualification. No production dependency or executor is added.

```bash
python scripts/benchmark_workflow.py --audit /tmp/mdscope-audit --repeat 3 --instrument
# Independent saved-schema dimensions; replicas is PER condition (two conditions).
python scripts/benchmark_workflow.py --audit /tmp/mdscope-scaling --workloads saved \
  --frames 1024 --replicas 3 --observables 128 --interactions 8 --draws 256 \
  --workers 1 2 4 8 16 --repeat 3 --instrument
# Optional, separate instrumented runs; never mix these with plain timing medians.
python scripts/benchmark_workflow.py --audit /tmp/mdscope-alloc --workloads saved \
  --observables 32 --allocations --cprofile
python scripts/benchmark_workflow.py --compare /tmp/before/audit.json /tmp/after/audit.json \
  --comparison-output /tmp/comparison.json
python scripts/benchmark_workflow.py results/my_project --output /tmp/stages.csv
```

Use a fresh destination each time. Versioned `audit.json` and `audit.md` contain the same measurements/observations, commands, input identities, seed, revision/dirty state, dimensions, worker counts, affinity, thread limits, repeated wall/CPU/RSS values, output bytes and measurement limits. Logs, environment freeze and a working-tree patch are retained alongside them. Keep generated artifacts outside Git. `saved` uses real Parquet producer schemas and transactional statistics dispatch, including zero/missing traces; it never opens a trajectory. `portable` reuses the independent molecular oracle; `reporting` reuses a maintained production-renderer fixture. Neither is production MD evidence. An explicit `command` workload (`--command` last) can measure an existing qualified real-data command without another runner.

Linux process-tree RSS is sampled through PPid at 50 ms intervals; brief peaks can be missed and shared pages counted more than once. CPU includes completed descendants; exit I/O is process-local, with physical bytes potentially unavailable/zero in containers or cached reads. `rchar` records logical reads. Cold-interpreter wall/CPU includes imports, while work-only wall is also saved; post-work parity hashing is excluded. Non-Linux `/proc` measurements are unavailable. Native thread limits do not establish actual worker utilization. Compare matched repeats on the same host/environment; min/max dispersion is descriptive, not a confidence interval.

Classification thresholds (`--hotspot-share`, `--retained-mib`, `--cpu-efficiency`, `--minimum-speedup`) are explicit and deterministic. Rules report phase shares, resident growth, repeated saved paths, allocated CPU efficiency and worker speedup; instrumented phases may overlap. Cross-audit comparison requires equal inputs/environment for a matched interpretation and reports dimension slopes only when one dimension changes. Repeated reads do not establish redundant reads; RSS growth does not prove a leak. Copy volume/native allocations remain unavailable without additional instrumentation. `--allocations` captures Python allocation sites at replica load/write checkpoints, not native Arrow/NumPy allocator ownership.

No wall-time assertions run on shared CI. Correctness, numerical digest parity across repeats/workers, fixture reproducibility and malformed-input rules are blocking. Production six-replica resource acceptance and Slurm array scaling remain separate gates (#181/#325/#338).

### Saved-only ARC acceptance

`slurm/audit_saved_results.sh` reuses the shared Slurm environment setup and the same audit runner. It benchmarks a pinned baseline and the candidate in separate processes, with isolated **copied** saved inputs (no hard links), excluding previous project publications to prevent reuse from masquerading as recomputation. Staging/hashing are outside the timer. Reserve disk space for one full saved-input copy per repeat/worker/revision; these copies are retained for inspection. Input hashes are rechecked after staging and execution. Actual resolved YAML methods/seed/draws, implementation and harness revisions, environment, job ID and Slurm accounting are persisted. `--require-parity` rejects missing/failed/unmatched runs and unequal scientific tables; the byte/path publication inventory is recorded separately because profiling legitimately changes that metadata. No trajectory reader is scheduled.

From the candidate checkout, after setting the actual YAML and completed-results path:

```bash
mkdir -p slurm-out/mdscope
sbatch --cpus-per-task=16 --mem=8G slurm/audit_saved_results.sh \
  /absolute/path/production.yaml /absolute/path/completed_results \
  "$PWD/real_test_results/arc_audit_$(date +%Y%m%d_%H%M%S)" \
  429768a 1 2 4 8 16
```

Eight GiB is an explicit test allocation, not an optimization or evidence that production fits. Override resources to match the available node/account. A failed/OOM baseline remains failed evidence and the script still attempts the candidate. The initial `sacct-at-exit.txt` may precede final batch accounting; collect `sacct -j JOB --parsable2 --units=M --format=JobID,State,ExitCode,Elapsed,AllocCPUS,TotalCPU,MaxRSS,MaxDiskRead,MaxDiskWrite` after completion using `job_id.txt`. Queue/failed jobs are not passes. Production input availability, ARC 1/2/4 replica-array scaling, full-resolution 160-frame checks and six-replica scientific acceptance remain external; completed production trajectories should not be rerun just for this audit. No executor/default change is justified by the local worker matrix.
