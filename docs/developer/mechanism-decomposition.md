# Independent molecular mechanism measurements

`selections.mechanisms` contains reusable topology definitions. The eight
`analyses` switches below select numerical products independently. Definitions
never activate measurements. Maintained SDC4 YAMLs supply the biological
sequences, attachment chemistry, membrane anchors and interpretation roles.
The old `analyses.sdc4_mechanisms` configuration is retired and rejected, including
disabled entries. There is no YAML adapter, duplicate aggregate publisher or
monolithic completion API. Read-only saved-product readers can still consume
unchanged historical numerical files; these readers do not enable execution.

## Measurement inventory and ownership

Every original scalar namespace is retained so saved statistical selectors and
scientific figures keep their identities. The historical `sdc4_` prefix is an
output identity, not a protein requirement. In this inventory `c` is a configured
protein domain, `g` a covalently identified or explicit glycan, `m` a sequence
motif, `s` a lipid species, and `L` a leaflet. Positions/cutoffs are Å, time ps;
all measurements use unfitted source coordinates and periodic geometry.

| Selectable analysis | Original measurement(s) | Inputs / estimator | Units and missingness |
|---|---|---|---|
| `helix_geometry` | `ectodomain_c_height_A`, `tilt_deg` | Selected domain center relative to comparable leaflet anchors; terminal 10% CA centers define orientation | Å, degrees; <4 CA is an error |
| | `ectodomain_c_membrane_contact_state`, `lipid_contact_atom_fraction`, `lipid_contact_residue_count` | Capped domain-selection/lipid-heavy-atom query; state, distinct contacting target atoms / selected atoms, distinct lipid topology residues | Bernoulli, fraction, residues; selected CA remain CA, not silently expanded |
| | `tm_crossing_angle_deg`, `tm_crossing_handedness` | Sequence-oriented PCA axes, ordered helix pair and minimum-image separation | degrees, sign; degenerate PCA → NaN |
| | `tm_c_tilt_global_deg`, `tilt_local_deg`, `local_normal_deviation_deg` | PCA axis versus fixed z or two fitted local leaflet normals | degrees; sparse/degenerate local normals → NaN |
| `protein_interface` | `tm_interface_residue_pairs`; `gxxxg_c_to_other_tm_residue_pairs`; `gxxxg_interface_atom_contacts`, `interface_residue_pairs` | Reduce the existing complete interprotomer contact table by selected domains and configured helix motif | residue pairs or atom pairs, explicitly distinct; absent optional motif → NaN |
| | Interprotomer pair/residue frames and summaries | Existing `InterprotomerContacts`: observed residue pairs, minimum distance, atom-pair count; complete target residue rows with contacting atom fraction, partner count and any-contact state | Å, counts, fractions; occupancy denominator is every sampled frame |
| `glycan_conformation` | `hs_g_orientation_cos`, `extension_A`, `vertical_extension_A`, `lateral_extension_A` | Attachment-to-distal-terminus minimum-image vector; distal end chosen against attachment | cosine, Å; zero vector orientation → NaN |
| | `radius_of_gyration_A`, `shape_anisotropy`, `vertical_span_A` | Equal-heavy-atom centered gyration tensor in the attachment image, eigenvalues and z range | Å, dimensionless; collapsed anisotropy → NaN; this is not mass-weighted protein Rg |
| | `attachment_relative_tm_x/y/z_A` | Glycan attachment displacement from configured TM-pair midpoint | Å |
| | `lipid_contact_atom_pairs`, `lipid_contact_lipids`, `attachment_lipid_contact_pairs`, `membrane_contact_state` | Glycan/lipid and attachment/lipid capped queries | atom pairs, **residues** for historical `lipid_contact_lipids`, Bernoulli |
| | New `lipid_contact_residue_count`, `lipid_contact_molecules` | Explicit residue count and bonded molecular-owner count | residues versus molecules; never inferred from one another |
| | `hydration_water_count`, `hydration_water_per_heavy_atom`, `ion_*_count` | Unique selected water oxygens / glycan heavy atoms; unique selected monatomic ions | entities, entities/heavy atom; not oxygen-site hydration or RDF |
| | `hs_conditioned_solvation.parquet` | Within-replica mean hydration and ion count conditioned on measured membrane-contact state | descriptive means and contributing frames; no independent-frame significance test |
| `residue_environment` | Protein, glycan, lipid and union occluded fractions | Existing `ResidueOcclusion`; unique contacted target heavy atoms / residue heavy atoms; same-polymer near neighbors excluded | fractions; full residue/time grid includes measured zeros |
| | Polar-atom water coordination and support | Unique waters near residue N/O sites; selected polar/heavy atom counts and both cutoffs persisted | water entities, site counts, Å; zero sites is explicit support, not fabricated hydration |
| `motif_environment` | `motif_m_steric_occlusion_fraction`; protein/glycan/lipid occluded atom fractions; protein-neighbor residues | Capped queries on mapped motif heavy atoms, union of touched target atoms, same-polymer neighbor exclusion | fractions, residue counts; geometric occlusion, not SASA or affinity |
| | `glycan_contacts`, `lipid_contacts`; `hs_contact_residues`, `hs_contact_chains`, `hs_g_contact_state`, `hs_any_contact_state` | Atom-pair counts, distinct glycan residues/chains and per-chain/union Bernoulli traces | pairs, residues, chains, states kept distinct |
| | `hydration_water_count` | Unique selected water oxygens near motif heavy atoms | entities; distinct from polar-site residue hydration |
| | `proline_*_phi_deg`, `psi_deg`, `rama_region` | Configured role and sequence positions, existing periodic dihedral kernel and operational Ramachandran bins | degrees/category; missing backbone → NaN / `missing`; not DSSP |
| | `leaflet_relative_height_A`, `axis_normal_cos`, `to_*_min_distance_A`, `to_HS_min_distance_A` | Motif center relative to selected leaflet, end-to-end CA orientation, same-chain reference motif/glycan minimum distances | Å, cosine; no inferred PROA/PROB identity |
| | Motif SASA; acidic oxygen isolated/environment/buried SASA; sidechain-carbon SASA | Exact residue/time or atom/time joins to existing saved SASA runs; isolated minus environment burial | nm²; incomplete residue membership → NaN; no second FreeSASA calculation |
| `local_membrane` | `local_L_n_lipids`, `height_A`, `curvature_Ainv`, `local_thickness_A` | Comparable anchors in a TM-centered xy disk; leaflet mean heights; conditioned quadratic height fit; upper minus lower | molecules, Å, Å⁻¹; insufficient coverage/rank → NaN |
| | `local_minus_SCH`, `bulk_minus_SCH`; `order_s_L_near/far_n_lipids`, `near/far_minus_SCH`, `near_minus_far_SCH` | Existing membrane-order tail/site mapping; bonded C–H vectors; equal-site means within each lipid then equal-lipid means in each cohort | −S_CH, molecule counts; missing cohorts → NaN; distinct from a site-weighted profile |
| | Residue surface-site height, nearest lipid distance/atom/molecule/species | Local leaflet plane at selected CA plus exact small residue/lipid distance matrix, bonded ownership | Å and explicit topology identities; identities remain outside scalar inference |
| `molecular_contacts` | Region/species/leaflet/moiety specificity, residue contact rows | Shared motif query or region capped query reduced to bonded molecules; molecule's anchor defines leaflet and availability | contacted/available molecules, Å; absent species remain absent; inapplicable moieties omitted |
| | Whole-leaflet, legacy unmatched local, corrected matched local fractions/enrichments | Matched local numerator and denominator use the same anchor population; composition share divided by availability share | fractions/folds; zero denominator or undefined composition → NaN |
| | Accessible area and local number density | Existing leaflet-specific projected protein exclusion grid in region disk | nm², molecules/nm²; operational projected area, not affinity/free area |
| | Motif/region events; continuous and intermittent residence | Existing sampled contact-episode reducer, explicit all-frame denominator, censor flags; intermittent gap=1 sampled frame | ps, frame occupancy, observed/imputed durations remain separate |
| | Molecular cohort comparisons | Configured species cohorts; pool numerator/denominator before ratios, then equal-replica descriptive condition summaries | molecule counts and fractions; no invented CI/p/q |
| `molecular_distributions` | `lipid_leaflet_changes`; counts, density, bulk density, enrichment maps | Molecular anchors in the ordered TM-pair xy frame (or explicit fixed map direction); histogram and leaflet full-area reference | counts, lipids/nm², folds; absent bulk → NaN; no accessible-area correction |
| Existing `hydration` | Former SDC4 sugar hydration | Shared `selections.glycans.sdc4_hs`, existing oxygen-site/unique-water kernel and compartment aggregates | entities/site; same estimator, generic compartment/profile namespace |

Canonical outputs are `extensions/<analysis>/timeseries.parquet` and that
owner's registered companions. The detailed contact owner legitimately has a
frame-grid-only scalar primary. Audit JSON records effective selections and a
scientific identity specific to the owner. Historical companion filenames and
scalar labels are retained where existing saved-data consumers use them.

## Consolidation and execution

- Helix/local geometry, glycan shape, motif measurements and molecular maps
  have separate estimator modules. One compatible context prepares topology
  selections and frame intermediates. Distinct analysis overrides get distinct
  contexts in the **same** trajectory traversal.
- Existing interprotomer, residue-occlusion, membrane-order, glycan discovery,
  sequence identity, SASA, contact-episode and statistics implementations are
  reused. `core.molecules` owns full bonded lipid identities for environments,
  lipid contacts, motif/region contacts and lipid H bonds. `core.chemical_sites`
  owns terminal anionic-oxygen chemistry; SDC4 only selects/validates its groups.
- Glycan heavy-atom hydration versus sugar-oxygen hydration, CA-domain contacts
  versus whole-residue contacts, local equal-lipid order versus site profiles,
  and geometric occlusion versus SASA are distinct estimands. They are not
  silently substituted for each other.
- Scalar/profile CIs, permutations and FDR remain in the existing replica-aware
  saved-data statistical pipeline. Map bins and descriptive contact-conditioned
  summaries do not acquire unsupported inference.
- Primary streaming and selective replay share unfitted frames with other
  observers. Recovery selects exact registered owners, stages their products,
  and publishes each directory with the existing rollback/archive transaction.
  Completed sibling numerical files are untouched. Corrupt/missing committed
  companions fail safely; a missing primary schedules only that owner.
- New per-owner fingerprints exclude unrelated options. Correcting a residue
  water cutoff does not invalidate helix geometry. Incompatible core trajectory,
  topology or structural settings retain the existing project guard.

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

The original decomposition passed 1,392 local tests, both topology audits and
packaging checks. Retirement removes tests for the obsolete adapter and migrates
scientific references/recovery checks to canonical owners. The current CI check
validates maintained YAMLs, stable resolved configurations/hashes, and CLI/API
plan agreement directly; it does not compare with main or normalize retired
settings. Per-sugar position/type profiles now read generic hydration products
and use compartment-qualified identities. Full production replicas and the
Python-version CI matrix remain separate from local short-release evidence.

## Review regression checks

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
