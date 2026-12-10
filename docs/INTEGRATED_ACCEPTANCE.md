# Synthetic scientific acceptance for #373

The 49 rows are keyed by the canonical YAML estimator name and pinned measurement
inventory number. Selections bind through the declared inputs and exact populations in
`mdscope validate --bind` and `mdscope plan --bind`. The
[generated configuration reference](CONFIGURATION.md) specifies all accepted criteria.
The axes below describe the bound populations. The oracle column links the independent
fixture or accepted oracle used with the saved-adapter regression and complete CI suite.

The integrated named-study fixture runs source and fitted measurements together, publishes
new runs after an injected checkpoint failure, compares all evidence and statistics with
an uninterrupted run, and checks that completed siblings are excluded from
observer construction, replay and writes. The eight corrected
framewise routes are checked against independent Cartesian or tensor
references on four replicas, with supported estimates and intervals,
direct contrast reversal and a one-observation window without intervals.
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
populations, mismatched canonical residue coverage, ambiguous RMSD site
identity and differing selected fit or measured reference coordinates.
Heterogeneous local topologies are admitted when both selected references match. DSSP publication requires unique
numeric sequence positions per chain. If existing evidence cannot attest the exact
scientific request, a new output generation requires the compatible source inputs.
Production selector accuracy, ARC throughput and production numerical acceptance
are the separate [#325 qualification](https://github.com/MarionQL/MDscope/issues/325).

Unsupported instances are diagnosed by the oracles and support regressions linked
below. The publication column records the exercised family paths, including
previously accepted family fixtures for the unchanged routes. The recovery
and resource evidence belongs to the exact corrected candidate.

| Row | YAML estimator | Bound axes | Saved evidence roles | Producer or numerical oracle | Saved inference | Uncertainty and contrast applicability | Publication family evidence |
| ---: | --- | --- | --- | --- | --- | --- | --- |
| 1 | `bilayer_normal` | leaflet | normal_deviation, fitted_anchor_count, leaflet_anchor_count | [Independent plane tilt](../tests/analyses/test_membrane_geometry.py) | [membrane](../tests/reporting/../statistics/test_membrane_inference.py) | moving block, direct contrast when supported | [scalar](../tests/reporting/test_saved_profiles.py) |
| 2 | `orientation_relative_to_reference` | selection | vector_reduce | [Directed and axial site vectors](../tests/analyses/test_geometry.py) | [framewise](../tests/reporting/../integration/test_consolidated_acceptance.py) | moving block, direct contrast when supported | [scalar](../tests/reporting/../integration/test_consolidated_acceptance.py) |
| 3 | `signed_axis_crossing_angle` | selection_pair | circular_angle | [Handed Cartesian axes and wrapped contrasts](../tests/analyses/test_geometry.py) | [framewise](../tests/reporting/../integration/test_consolidated_acceptance.py) | Wrapped blocks/contrast, undefined resultant unsupported | [scalar](../tests/reporting/../integration/test_consolidated_acceptance.py) |
| 4 | `thickness` | bilayer | separation, lower_anchor_count, upper_anchor_count | [Planar leaflet spacing](../tests/analyses/test_membrane_geometry.py) | [membrane](../tests/reporting/../statistics/test_membrane_inference.py) | moving block, direct contrast when supported | [scalar](../tests/reporting/../integration/test_consolidated_acceptance.py) |
| 5 | `area_per_lipid` | leaflet | projected_area, eligible_lipid_count | [Projected areas and physical lipid counts](../tests/statistics/test_saved_apl.py) | [scalar](../tests/reporting/../statistics/test_saved_apl.py) | moving block, direct contrast when supported | [scalar](../tests/reporting/test_apl_publication.py) |
| 6 | `lipid_order` | molecular_type, leaflet | molecule_order_sum, ordered_molecule_count, ordered_site_count | [Analytic C–H vectors and molecule weights](../tests/analyses/test_membrane_geometry.py) | [membrane](../tests/reporting/../statistics/test_membrane_inference.py) | moving block, direct contrast when supported | [categorical](../tests/reporting/../integration/test_consolidated_acceptance.py) |
| 7 | `diffusion_coefficient` | molecular_type, leaflet | displacement_source | [Known MSD slope and fit limits](../tests/analyses/test_displacement.py) | [displacement](../tests/reporting/../analyses/test_displacement.py) | Descriptive fit and direct contrast when supported | [scalar, categorical](../tests/reporting/test_actual_saved_publication.py) |
| 8 | `single_origin_msd` | molecular_type, leaflet | displacement_source | [Periodic translated-origin histories](../tests/analyses/test_displacement.py) | [displacement](../tests/reporting/../analyses/test_displacement.py) | Replica history, no population interval or contrast | [profile](../tests/reporting/test_actual_saved_publication.py) |
| 9 | `multi_origin_msd` | molecular_type, leaflet | displacement_source | [FFT versus direct continuous origins](../tests/analyses/test_displacement.py) | [displacement](../tests/reporting/../analyses/test_displacement.py) | Supported lags and direct contrast, interval unavailable | [profile](../tests/reporting/test_actual_saved_publication.py) |
| 10 | `density_1d` | selection, molecular_type, leaflet | bin_weight, bin_measure, bin_cross_section | [Independent histogram boundaries](../tests/analyses/test_distributions.py) | [distributions](../tests/reporting/../analyses/test_distributions.py) | joint moving block, direct contrast when supported | [profile](../tests/reporting/test_actual_saved_publication.py) |
| 11 | `density_2d` | selection, molecular_type, leaflet | bin_weight, bin_measure | [Area and mass normalization](../tests/analyses/test_distributions.py) | [distributions](../tests/reporting/../analyses/test_distributions.py) | joint moving block, direct contrast when supported | [profile](../tests/reporting/test_actual_saved_publication.py) |
| 12 | `density_3d` | selection, molecular_type | bin_weight, bin_measure | [Voxel volume and periodic translation](../tests/analyses/test_distributions.py) | [distributions](../tests/reporting/../analyses/test_distributions.py) | joint moving block, direct contrast when supported | [profile](../tests/reporting/test_actual_saved_publication.py) |
| 13 | `rdf` | reference, partner | radial_pair_count, radial_expected_pairs, radial_target_count, radial_reference_density, radial_reference_count, radial_reference_volume | [Analytic shell volumes and covered origins](../tests/analyses/test_distributions.py) | [distributions](../tests/reporting/../analyses/test_distributions.py) | joint moving block, direct contrast when supported | [profile](../tests/reporting/test_actual_saved_publication.py) |
| 14 | `minimum_distance_proximity` | residue, partner | complete_minimum | [Exhaustive periodic nearest distance](../tests/analyses/test_geometry.py) | [framewise](../tests/reporting/../integration/test_consolidated_acceptance.py) | moving block, direct contrast when supported | [scalar, categorical, profile](../tests/reporting/../integration/test_consolidated_acceptance.py) |
| 15 | `signed_surface_distance` | residue, surface | signed_surface_distance, surface_anchor_count | [Signed distance to analytic surfaces](../tests/analyses/test_membrane_geometry.py) | [membrane](../tests/reporting/../statistics/test_membrane_inference.py) | moving block, direct contrast when supported | [scalar, profile](../tests/reporting/test_saved_profiles.py) |
| 16 | `composition_enrichment` | molecular_type, region, leaflet | local_count, available_count, local_total, available_total | [Matched pooled reference folds](../tests/statistics/test_composition.py) | [composition](../tests/reporting/../statistics/test_composition.py) | joint moving block, direct contrast when supported | [categorical](../tests/reporting/test_actual_saved_publication.py) |
| 17 | `contact_count` | reference, partner | physical_pair_count, pair_presence, pair_eligibility | [Exhaustive periodic physical pairs](../tests/analyses/test_pairs.py) | [pairwise](../tests/reporting/../statistics/test_pairwise.py) | Direct contrast on eligible support, pair screening where applicable | [pairwise](../tests/reporting/test_saved_pairwise.py) |
| 18 | `atom_pair_contact_count` | reference, partner | atom_pair_count, pair_presence, pair_eligibility | [Atom versus entity multiplicity](../tests/analyses/test_pairs.py) | [pairwise](../tests/reporting/../statistics/test_pairwise.py) | Direct contrast on eligible support, pair screening where applicable | [pairwise](../tests/reporting/test_saved_pairwise.py) |
| 19 | `contact_neighbors_per_entity` | reference_type, partner_type | incidence_count, incidence_population, pair_presence, pair_eligibility | [Analytic directed neighbors](../tests/analyses/test_pairs.py) | [pairwise](../tests/reporting/../statistics/test_pairwise.py) | Direct contrast on eligible support, pair screening where applicable | [categorical, pairwise](../tests/reporting/test_saved_pairwise.py) |
| 20 | `contact_pair_enrichment` | reference_type, partner_type | physical_pair_count, observed_possible_pairs, contact_total, possible_total, pair_presence, pair_eligibility | [Pooled pair enrichment and direct bootstrap](../tests/statistics/test_pairwise.py) | [pairwise](../tests/reporting/../statistics/test_pairwise.py) | Direct contrast on eligible support, pair screening where applicable | [pairwise](../tests/reporting/test_saved_pairwise.py) |
| 21 | `contact_occupancy` | reference, partner | pair_presence, pair_eligibility | [Event-free complete frames](../tests/analyses/test_pairs.py) | [pairwise](../tests/reporting/../statistics/test_pairwise.py) | Direct contrast on eligible support, pair screening where applicable | [pairwise](../tests/reporting/test_saved_pairwise.py) |
| 22 | `hydrogen_bond_occupancy` | reference, partner | pair_presence, pair_eligibility | [Triplets reduced to physical occupancy](../tests/analyses/test_hydrogen_bonds.py) | [pairwise](../tests/reporting/../statistics/test_pairwise.py) | Direct contrast on eligible support, pair screening where applicable | [pairwise](../tests/reporting/test_saved_pairwise.py) |
| 23 | `hydrogen_bond_count` | reference, partner | triplet_count, pair_presence, pair_eligibility | [Exhaustive donor/hydrogen/acceptor triplets](../tests/analyses/test_hydrogen_bonds.py) | [pairwise](../tests/reporting/../statistics/test_pairwise.py) | Direct contrast on eligible support, pair screening where applicable | [scalar, categorical, pairwise](../tests/reporting/test_saved_pairwise.py) |
| 24 | `unique_hbonded_partner_count` | reference, partner | unique_partner_count, target_population | [Distinct chemically eligible partners](../tests/analyses/test_hydrogen_bonds.py) | [pairwise](../tests/reporting/../statistics/test_pairwise.py) | Direct contrast on eligible support, pair screening where applicable | [scalar, categorical, pairwise](../tests/reporting/test_saved_pairwise.py) |
| 25 | `hbonds_per_reference_entity` | reference_type, partner_type | triplet_incidence, incidence_population, pair_presence, pair_eligibility | [Directional reference incidence denominators](../tests/analyses/test_hydrogen_bonds.py) | [pairwise](../tests/reporting/../statistics/test_pairwise.py) | Direct contrast on eligible support, pair screening where applicable | [scalar, categorical, pairwise](../tests/reporting/test_saved_pairwise.py) |
| 26 | `hbonded_neighbors_per_entity` | reference_type, partner_type | incidence_count, incidence_population, pair_presence, pair_eligibility | [Unique directional pair incidences](../tests/analyses/test_hydrogen_bonds.py) | [pairwise](../tests/reporting/../statistics/test_pairwise.py) | Direct contrast on eligible support, pair screening where applicable | [scalar, categorical, pairwise](../tests/reporting/test_saved_pairwise.py) |
| 27 | `connected_partner_fraction` | reference, partner | unique_partner_count, partner_population, connected_fraction_sum, target_population | [Per-target eligible partner denominator](../tests/analyses/test_coordination.py) | [pairwise](../tests/reporting/../statistics/test_pairwise.py) | Direct contrast on eligible support, pair screening where applicable | [scalar, categorical, pairwise](../tests/reporting/test_saved_pairwise.py) |
| 28 | `residue_occlusion` | residue, partner | touched_site_count, site_population | [Unique touched sites](../tests/analyses/test_coordination.py) | [pairwise](../tests/reporting/../statistics/test_pairwise.py) | Direct contrast on eligible support, pair screening where applicable | [profile, pairwise](../tests/reporting/test_saved_pairwise.py) |
| 29 | `coordination_count` | target, molecular_type | unique_partner_count | [Distinct whole molecules under the cutoff](../tests/analyses/test_coordination.py) | [pairwise](../tests/reporting/../statistics/test_pairwise.py) | Direct contrast on eligible support, pair screening where applicable | [scalar, categorical, pairwise](../tests/reporting/test_saved_pairwise.py) |
| 30 | `normalized_coordination_count` | target, molecular_type | unique_partner_count, site_population | [Per-entity normalization](../tests/analyses/test_coordination.py) | [pairwise](../tests/reporting/../statistics/test_pairwise.py) | Direct contrast on eligible support, pair screening where applicable | [scalar, categorical](../tests/reporting/test_saved_pairwise.py) |
| 31 | `coordination_occupancy` | target, molecular_type | occupied_target_count, target_population | [Observed targets with any partner](../tests/analyses/test_coordination.py) | [pairwise](../tests/reporting/../statistics/test_pairwise.py) | Direct contrast on eligible support, pair screening where applicable | [scalar, categorical](../tests/reporting/test_saved_pairwise.py) |
| 32 | `shared_entity_bridge_occupancy` | reference, partner, bridge_type | shared_presence | [Identical bridge entity on both sides](../tests/analyses/test_coordination.py) | [pairwise](../tests/reporting/../statistics/test_pairwise.py) | Direct contrast on eligible support, pair screening where applicable | [pairwise](../tests/reporting/test_saved_pairwise.py) |
| 33 | `radius_of_gyration` | selection | weighted_tensor_reduction | [Independent pair-distance Rg and weighted tensor](../tests/analyses/test_structure.py) | [framewise](../tests/reporting/../integration/test_consolidated_acceptance.py) | moving block, direct contrast when supported | [scalar](../tests/reporting/../integration/test_consolidated_acceptance.py) |
| 34 | `rmsd` | selection | aligned_rmsd | [Known aligned deformation and missing fit](../tests/analyses/test_structure.py) | [framewise](../tests/reporting/../integration/test_consolidated_acceptance.py) | moving block, direct contrast when supported | [scalar](../tests/reporting/../integration/test_consolidated_acceptance.py) |
| 35 | `rmsf` | chain, residue | aligned_positional_evidence | [Reference coordinate fluctuations](../tests/analyses/test_rmsf.py) | [rmsf](../tests/reporting/test_structural_publication.py) | moving block, direct contrast when supported | [profile](../tests/reporting/test_structural_publication.py) |
| 36 | `dssp` | chain, residue, state | residue_state | [Full DSSP code occupancy, missing denominators and chains](../tests/statistics/test_saved_states.py) | [framewise](../tests/reporting/../statistics/test_saved_states.py) | moving block, direct contrast when supported | [profile](../tests/reporting/../statistics/test_saved_states.py) |
| 37 | `sasa` | chain, residue, molecular_type | residue_or_lipid_area | [Analytic sphere area and occlusion](../tests/analyses/test_sasa.py) | [surface](../tests/reporting/test_structural_publication.py) | moving block, direct contrast when supported | [profile, categorical](../tests/reporting/test_structural_publication.py) |
| 38 | `sasa_burial` | chain, residue, molecular_type | isolated_sasa, environment_sasa | [Same-frame isolated minus environment](../tests/reporting/test_structural_publication.py) | [surface](../tests/reporting/test_structural_publication.py) | moving block, direct contrast when supported | [profile, categorical](../tests/reporting/test_structural_publication.py) |
| 39 | `endpoint_distance` | endpoint_pair | vector_reduce | [Wrapped analytic distances and weighted endpoints](../tests/analyses/test_geometry.py) | [framewise](../tests/reporting/../integration/test_consolidated_acceptance.py) | moving block, direct contrast when supported | [scalar](../tests/reporting/../integration/test_consolidated_acceptance.py) |
| 40 | `projected_endpoint_displacement` | endpoint_pair | vector_reduce | [Axial and planar projections](../tests/analyses/test_geometry.py) | [framewise](../tests/reporting/../integration/test_consolidated_acceptance.py) | moving block, direct contrast when supported | [scalar](../tests/reporting/../integration/test_consolidated_acceptance.py) |
| 41 | `spatial_span` | selection | vector_reduce | [Periodic reconstructed range](../tests/analyses/test_geometry.py) | [framewise](../tests/reporting/../integration/test_consolidated_acceptance.py) | moving block, direct contrast when supported | [scalar](../tests/reporting/../integration/test_consolidated_acceptance.py) |
| 42 | `relative_position` | selection, reference | vector_reduce | [Ordered reference components](../tests/analyses/test_geometry.py) | [framewise](../tests/reporting/../integration/test_consolidated_acceptance.py) | moving block, direct contrast when supported | [scalar](../tests/reporting/../integration/test_consolidated_acceptance.py) |
| 43 | `shape_anisotropy` | selection | weighted_tensor_reduction | [Independent covariance eigenvalues](../tests/analyses/test_structure.py) | [framewise](../tests/reporting/../integration/test_consolidated_acceptance.py) | moving block, direct contrast when supported | [scalar](../tests/reporting/../integration/test_consolidated_acceptance.py) |
| 44 | `dihedral_angle` | selection | circular_angle | [Ordered torsion and branch-cut oracle](../tests/analyses/test_geometry.py) | [framewise](../tests/reporting/../integration/test_consolidated_acceptance.py) | Wrapped blocks/contrast, undefined resultant unsupported | [scalar](../tests/reporting/../integration/test_consolidated_acceptance.py) |
| 45 | `conformational_categories` | selection, state | eligible_state | [Joint indicators, valid zero and exact reversal](../tests/statistics/test_saved_states.py) | [framewise](../tests/reporting/../statistics/test_saved_states.py) | moving block, direct contrast when supported | [categorical](../tests/reporting/../integration/test_consolidated_acceptance.py) |
| 46 | `restricted_mean_episode_duration` | reference, partner | replica_risk_curve | [Hand-calculated restricted survival integrals](../tests/statistics/test_derived.py) | [episodes](../tests/reporting/../statistics/test_derived.py) | Replica-cluster inference on common supported duration | [scalar, categorical, pairwise](../tests/reporting/test_actual_saved_publication.py) |
| 47 | `event_survival_function` | reference, partner | replica_risk_curve | [Risk sets and tied-event curves](../tests/statistics/test_derived.py) | [episodes](../tests/reporting/../statistics/test_derived.py) | Replica-cluster inference on common supported duration | [profile](../tests/reporting/test_actual_saved_publication.py) |
| 48 | `state_conditioned_mean` | selection, state | paired_state_outcome | [Exact state/frame/outcome join](../tests/statistics/test_derived.py) | [paired](../tests/reporting/../statistics/test_derived.py) | matched moving block, direct contrast when supported | [scalar, categorical](../tests/reporting/test_actual_saved_publication.py) |
| 49 | `correlations` | feature_pair | paired_observables | [Paired ranks and reversed direct contrast](../tests/statistics/test_derived.py) | [paired](../tests/reporting/../statistics/test_derived.py) | matched moving block, direct contrast when supported | [pairwise](../tests/reporting/test_actual_saved_publication.py) |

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

## Numerical reuse for the thirteen routes

Each route reads committed stripes through `core.evidence_io.iter_evidence`
via the one-column projection in `statistics.framewise._column`. All use
`statistics.scalar.infer_scalar` for replica aggregation, temporal support,
direct contrasts and reversal. The circular routes use its existing
`statistics.circular.circular_mean` and `circular_offsets` functions.
Categories and DSSP share `_infer_occupancies` for joint draw indices.
These additions leave the accepted producer algorithms in place. The linked
historical functions are numerical antecedents or comparison oracles from
the pinned reference branch, where available.

| Route | Canonical producer and saved reduction | Historical reference or reuse rationale | Publication |
| --- | --- | --- | --- |
| Endpoint distance | `Geometry._measure` and `_vectors`, mean periodic endpoint norm | `mechanisms.geometry._vector` as identified in the blueprint | `render.render_figure` |
| Projected displacement | `Geometry._measure` and `projected_displacement`, mean declared component | `mechanisms.geometry._vector`; retain the accepted explicit axis/plane and image contract | `render.render_figure` |
| Relative position | `Geometry._measure`, mean signed component of the ordered minimum-image displacement | `mechanisms.geometry._vector` informs endpoint construction; the accepted frame axes define the exact projection | `render.render_figure` |
| Orientation | `Geometry._measure`, mean configured frame angle or cosine | `mechanisms.geometry._angle` and `_backbone_axis` reference the accepted vector and convention | `render.render_figure` |
| Spatial span | `Geometry._measure` with `SelectionImage`, mean selected range | Historical periodic geometry in `core.geometry`; the accepted range uses a coherent reconstructed selection | `render.render_figure` |
| Minimum-distance proximity | `Geometry._measure` and `nearest_distance`, mean exact eligible per-target minimum | Blueprint reference `observables.residue_membrane_distance._minimum_by_residue_hybrid`; retain the accepted complete bounded search | `render.render_figure`, `spatial._categorical_pages`, `spatial._line_pages` |
| RMSD | `RMSD.update`, mean independently fitted frame RMSDs | `observables.rmsd.compute_rmsd`; accepted frame alignment and RMSF's canonical correspondence attach exact selected reference provenance | `render.render_figure` |
| Radius of gyration | `Gyration.update` and `weighted_tensor`, mean frame square-root trace | `observables.radius_of_gyration.compute_rg`, matched to the selected weighting and image | `render.render_figure` |
| Shape anisotropy | `Gyration.update` and `weighted_tensor`, mean normalized frame tensor invariant | The historical gyration moment is the reference for weights; the accepted anisotropy formula preserves eigenvalue normalization | `render.render_figure` |
| Signed crossing angle | `Geometry._measure` and `signed_crossing`, circular frame reduction | `mechanisms.geometry._backbone_axis`; approved ordered handedness and circular support are retained | `render.render_figure` with `interval_segments` |
| Dihedral | `Geometry._measure` and `dihedral`, circular frame reduction | `calc_dihedrals` used by `mechanisms.motif_environment.measure` is the blueprint reference. The existing kernel checks periodic image and degeneracy. | `render.render_figure` with `interval_segments` |
| Conformational categories | `Geometry._measure`, exact bin indicators reduced over common observed frames | The same historical torsion reference. Saved indicators retain the configured partition in place of historical hard-coded categories. | `spatial._categorical_pages` |
| Comparable DSSP | `DSSP.update` and `parse_assignments`, named-state indicators over assigned residue frames | Full-state backend in `observables.dssp._run_dssp`; comparable saved inference retains every chain and supported denominator rather than relying on historical visual counts. | `spatial._line_pages` and `profiles._profile_panel` |

Historical references are indexed in the [pinned blueprint dispatch table](https://github.com/MarionQL/MDscope/blob/beefe6c850f0dfbfa0371e96dc00ae375318409c/docs/SCIENTIFIC_REFACTOR_BLUEPRINT.md#dispatch-and-reusable-numerical-boundaries).
