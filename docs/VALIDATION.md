# Validation and migration

### Practical validation and performance

1. Validate **both topologies** first: actual atom names, six HS attachments, intact lipid fragments, one anchor/molecule, target overlaps, water/ion identities and frame timing.
2. Run small standard solvation windows; inspect per-species counts, RDF shape, reference density, SASA and cutoff stability. Then activate limited kinetics/bridge sites.
3. Record total observer throughput, RSS and Parquet bytes on representative real frames. Optional benchmarks: `scripts/benchmark_solvation_real.py` (real frames) and `scripts/benchmark_lipid_contacts.py` (`batch_atoms` memory/time trade-off).
4. Check all individual replicas, frame windows, direct measured zeros versus missing fields, blocked/censored episodes and small-n test resolution.
5. Use [Scientific audit](#scientific-audit) for **measured** historical microbenchmarks; they do not predict six-replica runtime.

### Migration and numerical reuse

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

### Reproducible checks

```bash
python -m pytest -q tests/test_mechanism_decomposition.py tests/test_mixed_observer_restart.py tests/test_unified_fused_replay.py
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

### Review regression checks

The standards review identified stale summary columns after disabling an owner,
including the final scalar owner; both now rebuild a saved frame-grid view
without trajectory access. The specification review identified sugar-only
lipid contacts losing remote anchors, interface reductions depending on group
order, and missing/unverified surface-site identities. Full-fragment mapping,
topology-based pair reductions, conditional companions and identity/time-grid
validation resolve those cases. These are executable independent references in
`tests/test_mechanism_decomposition.py`, alongside offline completion of motif
SASA after specialized SASA, explicit non-SDC4 cohorts/species and corrected
per-owner Studio provenance.

### Reference tests

```bash
pytest -q tests/test_core_geometry_contracts.py tests/test_multi_origin_msd.py
pytest -q tests/test_publication_references.py tests/test_scientific_reference_oracles.py
pytest -q tests/test_mixed_observer_restart.py tests/test_planar_membrane_contracts.py
```

Independent numerical references cover PBC, mass/COG, sparse identity, exact permutations/FDR/bootstrap, area, SASA cap/sphere, MSD direct sums, residence and missingness. [Portable release validation](#release-validation) adds saved-output oracles; [SDC4 fixtures](#sdc4-scientific-reference-fixtures) cover SDC4 geometry. Real GROMACS checks and six-production-replica convergence remain separate.

### Scientific review

- Define behavior, inputs/outputs, units, populations, provenance and failure outcomes.
- Check assumptions, mathematics, state/data flow, integration, verification gaps and recovery.
- Preserve coordinate frames, PBC, mass weighting, selection chemistry, time alignment, replica independence and missing-versus-zero meaning.
- Reproduce substantive bugs and verify the affected entry point; prefer independent analytical references. Never weaken assertions to pass CI.
- Check artifact identity, integrity, completeness and provenance; file existence alone is insufficient.
- Preserve fused/sparse processing; measure trajectory passes, memory, I/O and dense pair allocations when changing hot paths.
- Review behavior and scientific evidence regardless of code origin. Use targeted fault injection where practical; green CI does not establish convergence.

Details: [Scientific contracts](MEASUREMENTS.md#scientific-and-numerical-contracts) · [Scientific audit](#scientific-audit) · [Check policy](#check-policy).
