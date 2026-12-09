# Synthetic scientific acceptance for #373

The 49 rows are keyed by the canonical YAML estimator name and pinned measurement
inventory number. Selections bind through the declared inputs and exact populations in
`mdscope validate --bind` and `mdscope plan --bind`. The
[generated configuration reference](CONFIGURATION.md) specifies all accepted criteria.
The axes below describe the bound populations. The oracle column links the independent
fixture or accepted oracle used with the saved-adapter regression and complete CI suite.

The integrated named-study fixture runs source and fitted measurements together, publishes
new runs after an injected checkpoint failure, compares all evidence and statistics with
an uninterrupted run, and checks that completed sibling evidence stays byte-identical.
It deletes raw inputs before repeating exact-window inference, comparing direct
contrasts in both orders, injecting a publication interruption and verifying rollback.
The hosted artifact includes the numerical export, figure receipts, review index and
resource measurements. The paired atlas, structural, APL and spatial review archives
retain their own independent fixtures. This is synthetic evidence for independent
acceptance review.

A moving-block row uses independent replica aggregation and direct contrasts with
pointwise intervals when eligibility, support and science permit. Signed crossing and
dihedral use wrapped means, contrasts and offsets. Occupancy states share temporal
draws over their eligible frames. Missingness stays explicit in saved results. The
displacement diagnostic and descriptive routes retain #354 scope. A per-replica
single-origin history has no system contrast, diffusion is descriptive, and
multi-origin curves here have no validated interval construction. Ordinary profiles
use exact canonically supported axes and windows. See the
[approved measurement definitions](MEASUREMENTS.md) for the applicable estimands.

Known scientific and operational limits include inadequate observed support or cadence,
undefined circular resultants, geometrically invalid coordinates, absent required
populations, mismatched canonical residue coverage, and RMSD replicas without one
provable exact local fit and measurement reference. DSSP publication requires unique
numeric sequence positions per chain. If existing evidence cannot attest the exact
scientific request, a new output generation requires the compatible source inputs.
Production selector accuracy, ARC throughput and production numerical acceptance
are the separate [#325 qualification](https://github.com/MarionQL/MDscope/issues/325).

| Row | YAML estimator | Bound axes | Saved evidence roles | Inference and uncertainty | Publication family | Oracle |
| ---: | --- | --- | --- | --- | --- | --- |
| 1 | `bilayer_normal` | leaflet | normal_deviation, fitted_anchor_count, leaflet_anchor_count | membrane, moving block | scalar | [Independent plane tilt](../tests/analyses/test_membrane_geometry.py) |
| 2 | `orientation_relative_to_reference` | selection | vector_reduce | framewise, moving block | scalar | [Directed and axial site vectors](../tests/analyses/test_geometry.py) |
| 3 | `signed_axis_crossing_angle` | selection_pair | circular_angle | framewise, moving block | scalar | [Handed Cartesian axes and wrapped contrasts](../tests/analyses/test_geometry.py) |
| 4 | `thickness` | bilayer | separation, lower_anchor_count, upper_anchor_count | membrane, moving block | scalar | [Planar leaflet spacing](../tests/analyses/test_membrane_geometry.py) |
| 5 | `area_per_lipid` | leaflet | projected_area, eligible_lipid_count | scalar, moving block | scalar | [Projected areas and physical lipid counts](../tests/statistics/test_saved_apl.py) |
| 6 | `lipid_order` | molecular_type, leaflet | molecule_order_sum, ordered_molecule_count, ordered_site_count | membrane, moving block | categorical | [Analytic C–H vectors and molecule weights](../tests/analyses/test_membrane_geometry.py) |
| 7 | `diffusion_coefficient` | molecular_type, leaflet | displacement_source | displacement, descriptive or history | scalar, categorical | [Known MSD slope and fit limits](../tests/analyses/test_displacement.py) |
| 8 | `single_origin_msd` | molecular_type, leaflet | displacement_source | displacement, descriptive or history | profile | [Periodic translated-origin histories](../tests/analyses/test_displacement.py) |
| 9 | `multi_origin_msd` | molecular_type, leaflet | displacement_source | displacement, descriptive or history | profile | [FFT versus direct continuous origins](../tests/analyses/test_displacement.py) |
| 10 | `density_1d` | selection, molecular_type, leaflet | bin_weight, bin_measure, bin_cross_section | distributions, joint moving block | profile | [Independent histogram boundaries](../tests/analyses/test_distributions.py) |
| 11 | `density_2d` | selection, molecular_type, leaflet | bin_weight, bin_measure | distributions, joint moving block | profile | [Area and mass normalization](../tests/analyses/test_distributions.py) |
| 12 | `density_3d` | selection, molecular_type | bin_weight, bin_measure | distributions, joint moving block | profile | [Voxel volume and periodic translation](../tests/analyses/test_distributions.py) |
| 13 | `rdf` | reference, partner | radial_pair_count, radial_expected_pairs, radial_target_count, radial_reference_density, radial_reference_count, radial_reference_volume | distributions, joint moving block | profile | [Analytic shell volumes and covered origins](../tests/analyses/test_distributions.py) |
| 14 | `minimum_distance_proximity` | residue, partner | complete_minimum | framewise, moving block | scalar, categorical, profile | [Exhaustive periodic nearest distance](../tests/analyses/test_geometry.py) |
| 15 | `signed_surface_distance` | residue, surface | signed_surface_distance, surface_anchor_count | membrane, moving block | scalar, profile | [Signed distance to analytic surfaces](../tests/analyses/test_membrane_geometry.py) |
| 16 | `composition_enrichment` | molecular_type, region, leaflet | local_count, available_count, local_total, available_total | composition, joint moving block | categorical | [Matched pooled reference folds](../tests/statistics/test_composition.py) |
| 17 | `contact_count` | reference, partner | physical_pair_count, pair_presence, pair_eligibility | pairwise, screened where applicable | pairwise | [Exhaustive periodic physical pairs](../tests/analyses/test_pairs.py) |
| 18 | `atom_pair_contact_count` | reference, partner | atom_pair_count, pair_presence, pair_eligibility | pairwise, screened where applicable | pairwise | [Atom versus entity multiplicity](../tests/analyses/test_pairs.py) |
| 19 | `contact_neighbors_per_entity` | reference_type, partner_type | incidence_count, incidence_population, pair_presence, pair_eligibility | pairwise, screened where applicable | categorical, pairwise | [Analytic directed neighbors](../tests/analyses/test_pairs.py) |
| 20 | `contact_pair_enrichment` | reference_type, partner_type | physical_pair_count, observed_possible_pairs, contact_total, possible_total, pair_presence, pair_eligibility | pairwise, screened where applicable | pairwise | [Pooled pair enrichment and direct bootstrap](../tests/statistics/test_pairwise.py) |
| 21 | `contact_occupancy` | reference, partner | pair_presence, pair_eligibility | pairwise, screened where applicable | pairwise | [Event-free complete frames](../tests/analyses/test_pairs.py) |
| 22 | `hydrogen_bond_occupancy` | reference, partner | pair_presence, pair_eligibility | pairwise, screened where applicable | pairwise | [Triplets reduced to physical occupancy](../tests/analyses/test_hydrogen_bonds.py) |
| 23 | `hydrogen_bond_count` | reference, partner | triplet_count, pair_presence, pair_eligibility | pairwise, screened where applicable | scalar, categorical, pairwise | [Exhaustive donor/hydrogen/acceptor triplets](../tests/analyses/test_hydrogen_bonds.py) |
| 24 | `unique_hbonded_partner_count` | reference, partner | unique_partner_count, target_population | pairwise, screened where applicable | scalar, categorical, pairwise | [Distinct chemically eligible partners](../tests/analyses/test_hydrogen_bonds.py) |
| 25 | `hbonds_per_reference_entity` | reference_type, partner_type | triplet_incidence, incidence_population, pair_presence, pair_eligibility | pairwise, screened where applicable | scalar, categorical, pairwise | [Directional reference incidence denominators](../tests/analyses/test_hydrogen_bonds.py) |
| 26 | `hbonded_neighbors_per_entity` | reference_type, partner_type | incidence_count, incidence_population, pair_presence, pair_eligibility | pairwise, screened where applicable | scalar, categorical, pairwise | [Unique directional pair incidences](../tests/analyses/test_hydrogen_bonds.py) |
| 27 | `connected_partner_fraction` | reference, partner | unique_partner_count, partner_population, connected_fraction_sum, target_population | pairwise, screened where applicable | scalar, categorical, pairwise | [Per-target eligible partner denominator](../tests/analyses/test_coordination.py) |
| 28 | `residue_occlusion` | residue, partner | touched_site_count, site_population | pairwise, screened where applicable | profile, pairwise | [Unique touched sites](../tests/analyses/test_coordination.py) |
| 29 | `coordination_count` | target, molecular_type | unique_partner_count | pairwise, screened where applicable | scalar, categorical, pairwise | [Distinct whole molecules under the cutoff](../tests/analyses/test_coordination.py) |
| 30 | `normalized_coordination_count` | target, molecular_type | unique_partner_count, site_population | pairwise, screened where applicable | scalar, categorical | [Per-entity normalization](../tests/analyses/test_coordination.py) |
| 31 | `coordination_occupancy` | target, molecular_type | occupied_target_count, target_population | pairwise, screened where applicable | scalar, categorical | [Observed targets with any partner](../tests/analyses/test_coordination.py) |
| 32 | `shared_entity_bridge_occupancy` | reference, partner, bridge_type | shared_presence | pairwise, screened where applicable | pairwise | [Identical bridge entity on both sides](../tests/analyses/test_coordination.py) |
| 33 | `radius_of_gyration` | selection | weighted_tensor_reduction | framewise, moving block | scalar | [Independent pair-distance Rg and weighted tensor](../tests/analyses/test_structure.py) |
| 34 | `rmsd` | selection | aligned_rmsd | framewise, moving block | scalar | [Known aligned deformation and missing fit](../tests/analyses/test_structure.py) |
| 35 | `rmsf` | chain, residue | aligned_positional_evidence | rmsf, moving block | profile | [Reference coordinate fluctuations](../tests/analyses/test_rmsf.py) |
| 36 | `dssp` | chain, residue, state | residue_state | framewise, moving block | profile | [Full DSSP code occupancy, missing denominators and chains](../tests/statistics/test_saved_states.py) |
| 37 | `sasa` | chain, residue, molecular_type | residue_or_lipid_area | surface, moving block | profile, categorical | [Analytic sphere area and occlusion](../tests/analyses/test_sasa.py) |
| 38 | `sasa_burial` | chain, residue, molecular_type | isolated_sasa, environment_sasa | surface, moving block | profile, categorical | [Same-frame isolated minus environment](../tests/reporting/test_structural_publication.py) |
| 39 | `endpoint_distance` | endpoint_pair | vector_reduce | framewise, moving block | scalar | [Wrapped analytic distances and weighted endpoints](../tests/analyses/test_geometry.py) |
| 40 | `projected_endpoint_displacement` | endpoint_pair | vector_reduce | framewise, moving block | scalar | [Axial and planar projections](../tests/analyses/test_geometry.py) |
| 41 | `spatial_span` | selection | vector_reduce | framewise, moving block | scalar | [Periodic reconstructed range](../tests/analyses/test_geometry.py) |
| 42 | `relative_position` | selection, reference | vector_reduce | framewise, moving block | scalar | [Ordered reference components](../tests/analyses/test_geometry.py) |
| 43 | `shape_anisotropy` | selection | weighted_tensor_reduction | framewise, moving block | scalar | [Independent covariance eigenvalues](../tests/analyses/test_structure.py) |
| 44 | `dihedral_angle` | selection | circular_angle | framewise, moving block | scalar | [Ordered torsion and branch-cut oracle](../tests/analyses/test_geometry.py) |
| 45 | `conformational_categories` | selection, state | eligible_state | framewise, moving block | categorical | [Joint indicators, valid zero and exact reversal](../tests/statistics/test_saved_states.py) |
| 46 | `restricted_mean_episode_duration` | reference, partner | replica_risk_curve | episodes, replica cluster | scalar, categorical, pairwise | [Hand-calculated restricted survival integrals](../tests/statistics/test_derived.py) |
| 47 | `event_survival_function` | reference, partner | replica_risk_curve | episodes, replica cluster | profile | [Risk sets and tied-event curves](../tests/statistics/test_derived.py) |
| 48 | `state_conditioned_mean` | selection, state | paired_state_outcome | paired, matched moving block | scalar, categorical | [Exact state/frame/outcome join](../tests/statistics/test_derived.py) |
| 49 | `correlations` | feature_pair | paired_observables | paired, matched moving block | pairwise | [Paired ranks and reversed direct contrast](../tests/statistics/test_derived.py) |

## ARC handoff for #325

After owner authorization, use the exact accepted integration SHA, its wheel and lock
the Python, numerical library and mkdssp versions in the ARC run record. Obtain the two
authorized pinned TPRs referenced in [#307](https://github.com/MarionQL/MDscope/pull/307),
their separately authorized representative trajectories, and matched topology/reference
files and expected selector assertions from the owner. Bring the approved production
YAML, sample window, fixed cohort frames, residue correspondence, exact populations and
expected reference outputs. Obtain the ARC allocation, project and scratch paths and
resource envelopes using the [#341 handoff](https://github.com/MarionQL/MDscope/issues/341)
and benchmarks [#338](https://github.com/MarionQL/MDscope/issues/338)
and [#181](https://github.com/MarionQL/MDscope/issues/181).

Use a new output path. Run the topology-only checks before trajectory execution.
The following commands are for the authorized ARC allocation with a new generation
named in the YAML and environment variables set to the owner's staged inputs.

```bash
git rev-parse HEAD > "$review_dir/revision.txt"
python -m pip freeze > "$review_dir/environment.txt"
sha256sum "$topology_one" "$topology_two" "$study_yaml" > "$review_dir/topology-inputs.sha256"
mdscope validate "$study_yaml" --bind > "$review_dir/topology-binding.log"
mdscope plan "$study_yaml" --bind --json > "$review_dir/request-plan.json"
sha256sum "$trajectory_one" "$trajectory_two" > "$review_dir/trajectory-inputs.sha256"
srun /usr/bin/time -v -o "$review_dir/execute.time" mdscope execute "$study_yaml"
srun /usr/bin/time -v -o "$review_dir/statistics.time" mdscope statistics "$study_yaml" --output "$statistics_dir"
srun /usr/bin/time -v -o "$review_dir/publish.time" mdscope publish "$study_yaml" --statistics "$statistics_dir" --output "$publication_dir"
sacct -j "$SLURM_JOB_ID" --format=JobID,State,ExitCode,Elapsed,TotalCPU,MaxRSS,MaxDiskRead,MaxDiskWrite > "$review_dir/sacct.txt"
```

Archive the pinned TPR-only assertions and results, input and evidence receipts,
scientific plan and exact numerical exports, all figure receipts and the visual index.
Also retain scheduler logs, storage and I/O measurements, bounded-budget refusals,
the authorized restart comparison and an inventory proving the previous generation
was preserved. Compare the measured evidence to the independent production oracles
and review every scientific or operational gap under #325 before requesting promotion.
