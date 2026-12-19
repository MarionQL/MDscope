# #325 topology-only qualification

The topology gate uses the two v0.1.0 TPRs pinned by #307. Download only those TPRs. The original #307 audit scripts and selection sources are at revision `d6cfc1c5e25113dc473e3e030c9b683adcf9b752`. `topology-selectors.json` records their named selector inputs. The canonical topology fixture binds populations and matched SASA through the current configuration. Only the isolated/environment SASA and burial requests in this fixture are bound as canonical analyses. The #307 environment SASA selector also set `periodic: false`; that key is retired, since SASA periodicity now follows each frame's recorded cell, so it is no longer recorded here. The other assertions validate the historical reference selectors. Its labels and nonexistent trajectory declarations are for topology evidence only.

The audit records exact atom-set fingerprints and full identity differences, ordered glycan residues and attachment indices, per-molecule hydrophobic names and chemistry, ion and water validation, and ceramide/density membership. A count-preserving substitution fails the atom-set check. Omitting one tail atom and substituting `resname CER1` for `resname CER160` both fail on the pinned topologies. Pinned TPRs use CER160 as the ceramide residue name. The chain ID and bonded NF ownership distinguish GM1a, BGAL and free CER160. This fixture does not establish an alias for other inputs.

```bash
gh release download v0.1.0 --repo MarionQL/MDscope --pattern '*.tpr' --dir "$topology_dir"
(cd "$topology_dir" && sha256sum --strict --check "$repo/scripts/qualification/topology-pins.sha256")
python -m scripts.qualification.topology_audit "$topology_dir/carb-sdc4-step7_production.tpr" carb "$review_dir/carb"
python -m scripts.qualification.topology_audit "$topology_dir/nocarb-sdc4-step7_production.tpr" nocarb "$review_dir/nocarb"
```

The GitHub workflow verifies and publishes the prior 4,067-receipt preliminary bundle from an isolated pinned evidence ref. It stages only the two TPRs and archives both real audit reports. The preliminary dispatch experiment reproduces a path from changed floating-point evidence to changed receipts and bootstrap keys. It does not identify the cause of the earlier hosted discrepancy.

## Compare owner-approved production mappings

The historical pass does not certify production contact, H-bond, hydration, density, TM or other configured roles. Once the owner supplies the canonical production YAML and exact role expectations for each system, run the following once per pinned TPR. This checks its topology bytes against those of the configured replicas, then uses the existing canonical binder to compare every bound frame or burial selection by exact atom identities. It reads topology files and the configuration, with no trajectory reads.

```bash
python -m scripts.qualification.topology_audit "$pinned_tpr" "$system" "$fresh_audit_dir" \
    --approved-production-yaml "$approved_yaml" --role-mapping "$approved_mapping"
```

The mapping JSON is keyed by the pinned system name, then by `estimator_id/run_id/selection_id`. A value is a list of audited reference sets or an object with `atom_indices` containing exact owner-approved zero-based topology indices. Reference names include `protein`, `protein.PROA`, `protein.PROB`, `tm.A`, `tm.B`, `hs`, `hs_hydration_oxygen`, `hs_anionic_oxygen`, `whole_lipids`, `hydrophobic`, `density_acyl`, `water_oxygen`, `ion.K`, `ion.Cl` and `moiety.<name>` from the pinned selectors. Use approved indices for narrower selections. Missing or unknown roles fail the comparison. Maps for derived analyses should cover the bound selections of their parents. The audit archives scientific IDs, exact missing and extra indices, configuration and mapping digests, and a separate historical result. Production expectations and the approved YAML are still pending.

## ARC configuration and native receipt

Supply an owner-approved canonical YAML, exact independently replicated trajectories when authorized, fit references and the two system-to-replica selections. The generator preserves the requested settings, including production support and draw thresholds, and uses two fresh output roots. It rejects any resolved trajectory path used across distinct replica identities, including a source path reused as another replica's MSD input. Sharing topologies and reusing source and MSD files within one replica are valid. The generator performs path checks only. After the owner authorizes trajectory reads and inputs are staged, verify content before the first run and archive the identities:

```bash
python -m scripts.qualification.make_arc_configs "$review_dir/configs/representative.yaml" \
    --verify-authorized-trajectory-content >"$review_dir/trajectory-content-receipt.txt"
```

Duplicate-file checks do not establish that different files are independent simulations. The owner still supplies that assertion and the simulation provenance. The topology-only configuration contains nonexistent source and MSD sentinels inside its own newly created private directory.

```bash
python -m scripts.qualification.make_arc_configs "$approved_yaml" "$review_dir/configs" \
    --replicas "$first_system_replicas" --replicas "$second_system_replicas"
mdscope plan "$review_dir/configs/topology-only.yaml" --bind >"$review_dir/topology-bind.log"
mdscope plan "$review_dir/configs/topology-only.yaml" --json >"$review_dir/topology-plan.json"
mdscope plan "$review_dir/configs/representative.yaml" --json >"$review_dir/representative-plan.json"
cmp "$review_dir/topology-plan.json" "$review_dir/representative-plan.json"
```

Once the allocation and input reads are authorized, stage the exact wheel and a reviewed lock including numerical backends in the qualification environment. Use the task form inside each allocated compute task. It runs the existing MDscope entry point in the same Python process and records the native environment before and after the task, including its exit status. Set the wheel checksum from the reviewed build record before staging. The receipt verifies all installed package members against the wheel and records their actual loaded native libraries, runtime versions, affinity and thread settings. The planned audit environment requires `threadpoolctl` for the introspection step only.

```bash
srun python -m scripts.qualification.native_receipt task \
    --wheel "$approved_wheel" --wheel-sha256 "$approved_wheel_sha256" \
    --revision "$approved_revision" --packages "$approved_package_lock" \
    --output "$review_dir/execute-native.json" -- execute "$config"

srun python -m scripts.qualification.native_receipt task \
    --wheel "$approved_wheel" --wheel-sha256 "$approved_wheel_sha256" \
    --revision "$approved_revision" --packages "$approved_package_lock" \
    --output "$review_dir/statistics-native.json" -- statistics "$config"

python -m scripts.qualification.native_receipt compare \
    --output "$review_dir/native-differences.json" \
    "$review_dir/execute-native.json" "$review_dir/statistics-native.json"
```

Review recorded cross-task discrepancies, including native library SHA-256, CPU identity, affinity and thread settings. The comparison exits nonzero after writing any discrepancies for review.

## Proposed scientific acceptance rules

Submit these limits for owner review before looking at production conclusions. Same saved evidence within a pinned environment must preserve the exact scientific receipts, point and interval records, support statuses, and resampling identity on repeat. Repeated execution under the same approved environment must preserve evidence and provenance. Across deliberately qualified native environments, audit exact identity, window, masking, and support first. For finite comparisons, predeclare tolerance per estimator in its physical units against independent oracles and the relevant scientific effect. Angular summaries need a shortest signed angular comparison and the existing semicircle-support rules. Comparisons involving DSSP or other discrete assignments require the same residue correspondence, eligibility and state classification. Density and profile comparisons also require identical bin and residue keys. Approximate point agreement alone cannot qualify uncertainty.

For intervals close to zero or near a support transition, pre-register seeds 0, 1 and 2 with 2,000 and 10,000 draws. Hold the same evidence, window, block rule and supports. Record endpoints, centering and arc support where applicable, zero exclusion at each seed and budget, and exact receipt and draw key coordinates. The draw count is part of the canonical key. These are independent stream comparisons. Treat a change of support or zero-exclusion conclusion as pending independent review rather than selecting a favorable seed. The earlier A:ALA:3 RMSF discrepancy remains an explicit blocker until the native environment and scientific stability criteria are accepted.

## Supported ARC scaling

Begin with the existing serial `mdscope execute CONFIG` and one saved-only inference. The current CLI supports `execute --system`. There is no `replicate --index` option or production statistics worker setting in this revision. After separate job approval, a two-system experiment can use two `execute CONFIG --system NAME` tasks with disjoint system names. The runner writes each selected replica under its system's own result root. Use a fresh experiment generation and disjoint trajectory inputs and sidecar ownership, and preserve the common system, measurement and replica identities. Both tasks must finish successfully before running joint saved inference against the same config. Compare it and the full evidence inventories against an uninterrupted serial run. The synthetic check exercises this path without creating a new executor.

Use the #338, #341 and #181 accounting handoffs for wall and CPU time, peak RSS, disk I/O, output inventory and actual utilization. Collect `sacct` results by job and step on the approved ARC allocation. Arbitrary replica concurrency or historical bootstrap worker controls remain outside this candidate's supported CLI.

The owner must approve the production-specific residue mappings, final measurement YAML, trajectories, native environment and stability criteria, ARC resources, and allowed scaling/recovery runs. The #307 topology fixture provides exact pinned-topology checks, not authorization to choose production conditions or inference settings.

See [the #401 acceptance record](https://github.com/MarionQL/MDscope/pull/401#issuecomment-7589947896) for synthetic qualification archives and the [open #325 requirements](https://github.com/MarionQL/MDscope/issues/325) for production acceptance.

## Diffusion qualification

`diffusion.py` reads a saved statistics generation and reports whether any fit window supports a Fickian diffusion coefficient: local α, window sensitivity, origins per lag, replicate spread, laboratory/membrane ratios and the factorial effects of D. It reads only saved records and changes nothing. The [Syndecan-4 study guide](../../studies/syndecan4/README.md) gives the commands and criteria.

`diffusion_examples.py` regenerates the example figures in `docs/assets/diffusion` from the synthetic NPT study in `tests/membrane_motion_fixture.py` and writes their receipt; `--check` verifies the images against it.
