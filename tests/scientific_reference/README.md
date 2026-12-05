# Scientific estimator references

Run from the repository root with Python 3.11 or later.

```sh
python -m unittest -v tests.scientific_reference.test_oracles
```

The six checks verify hand-derived expectations using synthetic inputs and the
standard library. Fixture coordinates are in Å and times in ps. A tuple's
position gives its local index unless an ordinal is supplied. The checks use
the [approved measurements](https://github.com/MarionQL/MDscope/blob/8d4016c2f7e32d716ad369e7fe8d7b2625ea49b2/docs/MEASUREMENTS.md)
and [revised blueprint](https://github.com/MarionQL/MDscope/blob/beefe6c850f0dfbfa0371e96dc00ae375318409c/docs/SCIENTIFIC_REFACTOR_BLUEPRINT.md).

| Owner | Scientific rationale and expected results |
| --- | --- |
| [#360](https://github.com/MarionQL/MDscope/issues/360) | The lateral cell determinant gives 8,000 Å² for the rectangular cell and 6,000 Å² for the skew cell. The initial upper/lower APL is 80/100 Å² per lipid. The skew cases give 120/undefined and undefined/80. Keep the zero denominator and absent anchor evidence distinct. Counts and leaflet membership are fixture inputs. |
| [#356](https://github.com/MarionQL/MDscope/issues/356) | Inclusive physical coverage is 0.5–4.5 ps. Replicas keep their own times and the invalid denominator's position on the grid. Frame-first APL means are 60 and 90 for A and 100 for B, so the system means are 75 and 100. Pooling valid A frames gives 70. Explicit length-two moving blocks select area and count together, including repeated replica occurrences with distinct temporal blocks. Direct B−A draws are 48, 12, 10, 33. The point is 25 and the linear 2.5/97.5 percentiles are [10.15, 46.875]. Reverse gives −25 and [−46.875, −10.15] from the same draws. |
| [#352](https://github.com/MarionQL/MDscope/issues/352) | The three targets give 0.5 Å across the boundary, 5 Å beyond the illustrative 1 Å search radius, and missing. The endpoint displacement gives distance √29 Å, signed axial projection +4 Å, and planar norm √13 Å. Reversing the separation normal to the plane reverses a ±90° crossing. Coplanar separation has undefined handedness. Circular mean at ±179° lies on the 180° seam and the two ordered differences are +2° and −2°. |
| [#361](https://github.com/MarionQL/MDscope/issues/361) | An inflated sphere of radius 3.1 Å has area 0.3844π nm². In the second frame its equal-radius periodic occluder removes a cap of height R/2, leaving 0.2883π nm². Matched burial is 0 and 0.0961π nm², averaging 0.04805π nm². A shifted time, different chain at the same residue label, or different probe makes the corresponding parent incompatible. Bonded lipid areas are 60 and 20 Å² before type averaging to 0.4 nm². A sugar with missing O5 has undefined complete-residue area. |
| [#362](https://github.com/MarionQL/MDscope/issues/362) | The known inverse rotation and translation bring the fit sites onto their reference exactly. The separate measurement sites have residuals 0 and 2 Å and RMSD √2 Å in both replica topologies. The reconstructed unequal-mass tensor has eigenvalues 1, ½, 0 Å², Rg √1.5 Å and anisotropy ⅓. Equal-site Rg is 4/3 Å. Synthetic DSSP codes give grouped helix fractions 2/3 and 0 for chains A and B, respectively. The missing A code contributes no denominator. Full observed states have fractions 1/3 per code on A and 1/4 per code on B. |
| [#363](https://github.com/MarionQL/MDscope/issues/363) | Use pairwise squared differences to check site population variance independently of the moment formula. Take each site root before averaging the two sugar sites. Full, repeated-single-position and biased draws give chain A RMSF (1 + 4√2/3)/2, 0 and √3/4 Å. Chain B's identically numbered residue is stationary in each draw. Missing O5 observations contribute no site support. |

Historical cases from `3d98d42` informed the in-plane skew cell
(`test_planar_membrane_contracts.py`), periodic boundary distance and
solvent-accessible cap (`test_scientific_reference_oracles.py`), known rigid
fit (`test_core_geometry_contracts.py`), and expanded block indices
(`test_parallel_bootstrap.py`). These fixtures extend those constructions
with distinct estimands or joint cases for the assigned issues.

The fixed bootstrap draws exercise arithmetic and reversal only. The cohort
and time grids are deliberately too small for production uncertainty, and
matching replica labels provide no pairing receipt. The SASA values give
continuous surface areas and require a numerical tolerance when comparing a
discretized backend. The DSSP fixture begins at the assignment boundary.
Nearest-image enumeration is restricted to the supplied orthorhombic case.
Backend and producer parity, restart, saved-only replay, and production
sampling support remain part of the owning assignments.
