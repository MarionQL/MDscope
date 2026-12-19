# Scientific validation

| Layer | Evidence |
|---|---|
| Estimator numerics | Independent analytic checks and reduced molecular fixtures |
| Configured identity | Topology resolution, population census, trajectory content, fit and sampling receipts |
| Evidence transactions | Integrity, interrupted writes, missing-only replay and immutable generations |
| Saved inference | Repeated receipts and exact records, support, contrasts and deterministic resampling |
| Publication | Exact saved exports, artifact receipts and inspection of generated figures |
| Resource bounds | Metadata and payload admission, bounded working sets and measured fixture resources |

Compare repeat runs at fixed inputs, versions and native environment. Preserve full evidence hashes, software and native library identities, thread settings and draw coordinates. Compare eligibility and support before comparing finite values and interval conclusions. Predeclare tolerances in the estimator's physical units when qualifying a different environment.

The [#325 qualification commands](../../scripts/qualification/README.md) describe topology-only auditing, production selection mapping and ARC evidence collection. The [pinned scientific requirements](https://github.com/MarionQL/MDscope/blob/8d4016c2f7e32d716ad369e7fe8d7b2625ea49b2/docs/MEASUREMENTS.md) govern qualification.

## Displacement under constant pressure

`tests/analyses/test_npt_displacement.py` checks the native-frame reconstruction against references computed independently of MDscope's stream. Its NPT fixture rescales each stored frame affinely with the cell, as a barostat-coupled engine does, adds a known move, wraps into the new cell and stores single precision. The reference displacement is the sum of the applied moves.

| Case | Reference and tolerance |
|---|---|
| Stationary anchor stored in images 0, +1 and −2 cells while the cell grows 10 → 11 Å | Zero displacement, 1e-10 Å² (the superseded reconstruction gives 0, 1 and −2 Å) |
| Primary-cell, per-atom lattice-translated, far-translated and MDAnalysis `NoJump` inputs of one trajectory | One measurement; each equals the applied-move MSD within rtol 1e-4, 1e-3 Å² |
| Brownian motion, D = 0.5 nm²/ns, cell fluctuating 0.5 % | Single- and multi-origin MSD equal the direct references within rtol 1e-4; D equals 2.5 × an independent least-squares slope within 1e-4 and the true D within 15 % |
| Repeated face crossings while the cell expands, contracts or oscillates by 20 % | Single-origin MSD within rtol 1e-5, 1e-3 Å² |
| Triclinic cells with fluctuating γ, with and without tilt | Multi-origin MSD within rtol 1e-4 |
| Collective translation of a diffusing bilayer | Laboratory frame includes it and membrane frame removes it, each within rtol 1e-4 of its reference |
| Sampling strides 1, 3, 8, 24 and 40 stored frames | Values at shared times agree to 1e-9 |
| Chunks of 1, 4 and 7 frames, interrupted and resumed | Evidence identical to one uninterrupted pass |
| Invalid position, invalid cell, flattened cell, rewound and duplicated frame | Continuity breaks there only; eligible origins [4, 2, 0, 0]; values within blocks equal the reference |
| MDAnalysis `EinsteinMSD` of `NoJump` output in a fixed cell | Equal to MDscope's multi-origin MSD within rtol 1e-5 |
| Evidence written under the superseded reconstruction identity | Refused and left in place |

Nineteen of the 24 numerical cases fail on the superseded reconstruction, which differenced the stored images directly. The 24 numerical cases take 20 s with a peak resident set of 134 MB on one core. Under a 5 % fluctuating cell, `NoJump` follows the lattice-preserving reference and differs from the toroidal one by more than 0.1 Å, the difference between the two conventions described in [Measurements](measurements.md#displacement). The literature comparison rests on the published abstracts and MDAnalysis source; the full texts were not available to the review.

`tests/test_diffusion_qualification.py` checks the [diffusion qualification](../../scripts/qualification/diffusion.py) on analytic curves (power laws, linear MSD with an offset, caged-then-Fickian MSD, factorial Welch intervals) and on a synthetic 2 × 2 bilayer executed, inferred and qualified through the command line, where it recovers the model coefficients. Production trajectories have not been run or qualified here.
