# Statistical inference

For supported observations, evaluate the estimator within each independent simulation. Combine comparable replica estimates with equal weights over the shared physical window. More saved frames in a replica do not give it more system-level weight. Keep missing times and invalid denominators explicit.

![Replica resampling and contiguous temporal blocks](../assets/diagrams/bootstrap.svg)

Resample jointly observed numerators, denominators and paired observables. Recompute nonlinear statistics such as RMSF and ratios inside the draw. Episode survival and restricted mean duration resample replica curves, preserving censoring and common duration support. Diffusion fits are descriptive. [Estimator reference](../reference/measurements/index.md) lists routes and support policies.

### Temporal support

```text
Observed frames    0  1  2  3  4  5  6  7  8
Length-3 blocks   [0  1  2]
                     [1  2  3]
                        [2  3  4] ...
Example draw            [2  3  4] [0  1  2] [5  6  7]
```

Positive temporal autocorrelation reduces independent information. Statistical inefficiency is approximately $g = 1 + 2\sum_k \rho_k$ over the retained autocorrelation lags, and effective sample size is approximately $N/g$. On a regular grid, sum through the last positive lag before the first nonpositive lag and use $\lceil 2g\rceil$ frames per block. Set `block_frames` to override the block length. Unreliable dependence, inadequate blocks and temporal gaps can limit uncertainty. Inspect effective support and block lengths in the export. For MSD, only valid origins and observed displacements contribute.

### Direct contrasts and intervals

![Zero inclusion, zero exclusion and unavailable intervals](../assets/diagrams/contrasts.svg)

`statistics.contrasts` names any number of direct contrasts, each `<name>: [reference, target]` over two of the configured systems:

```yaml
statistics:
  contrasts:
    gm3_effect: [without_gm3, with_gm3]      # with_gm3 minus without_gm3
    cholesterol_effect: [popc, popc_chol]    # popc_chol minus popc
```

Every system has its own inference window, the physical coverage its own replicas share within `statistics.window_ps`, and its draws are keyed by its own name, window and admitted replicas. Adding, removing or re-executing another system therefore changes none of its records. Each contrast reads only its two systems over the window they share: when both windows are equal it reuses the systems' draws, and otherwise both systems are re-estimated on the shared window, which the contrast record reports. Episode, MSD and diffusion contrasts are recomputed the same way. Each system's survival durations, MSD lags and sampling interval are its own; a survival or MSD contrast uses the steps or lags of its two systems and needs them sampled at one interval. A pair with no shared coverage, sampled at different intervals, or whose shared window leaves an episode replica without a sample is listed under `incompatible_contrasts` instead, in the order each contrast was requested; the run continues with every system's own estimates. The one deliberate cross-system rule is the pair-shaped occupancy union screen below, which looks at every compared system. Neither the other systems nor the other contrasts change its value or its interval. Each saved record range lists one window per system and contrast it holds, and a figure requires every system or contrast panel to keep one window across the groups it draws. Each identity's contrast records follow its system records in the authored order. Several names may label one ordered pair, which is inferred and drawn once. A pair in both orders is computed once and the reversal is its exact projection. The name labels the contrast in the statistics receipt; it never enters a record, a draw or an identity, and the record is identified by its ordered systems. Compatibility is checked within each system for every measurement: all replicas of a system publish the same canonical groups, site chemistry, fit correspondence and site population, or inference stops. Between systems it is checked separately for each contrast. Systems may publish different groups, as oligomers of different sizes do. Each system keeps its estimates of the groups it publishes. A contrast is inferred only for a group that both of its systems publish with compatible chemistry, fit correspondence and sites. Each unsupported comparison is listed under `incompatible_contrasts` in the statistics receipt, with its measurement, ordered systems, reason and number of groups. Each saved record range lists the systems whose records it holds, so publication can plan a subset of systems without reading values; publication checks that list against the records of every range, drawn or left out, and refuses a range whose records hold other systems. Residues are never mapped or aligned between systems. Framewise measurements (RMSD, DSSP, residue distances and the other per-frame scalars) follow the same rule with one window and draw identity per system for all their groups, so a system's estimates do not depend on which groups other systems publish; RMSD compares two systems only when both bind the same canonical fit and measurement correspondence, and a configured conformational category set must be published whole by every replica. Each interval is pointwise and per contrast: several contrasts are not a factorial or multiplicity-adjusted analysis. A single-origin MSD is a per-replica time history, so it has replica records only and no contrast applies to it. Use the direct difference on each draw and report it in the original units. Angular contrasts use the shortest signed angular difference, and poorly defined circular centers or arcs can lack support. The reference is zero for differences and one for absolute enrichment. A pointwise interval excluding the reference does not establish multiplicity-adjusted significance.

| Inference setting | Meaning |
|---|---|
| 95% pointwise CI | For linear percentile intervals, use the 2.5th and 97.5th percentiles of the bootstrap draws for each estimate or direct contrast. |
| At least two independent replicas | Minimum for applicable system-level intervals. Each expected replica must also support the estimator. Some estimators have additional eligibility and conditional support rules. |
| 20 effective observations and 10 temporal blocks | Default minimum support where temporal inference applies. Inadequate support can leave an estimate without a CI. |
| Adaptive bootstrap | Omit `statistics.draws` to start at 2,000 draws and check both endpoints every 1,000 draws, up to 10,000. Require two consecutive checks within tolerance. For an exact draw count, set `statistics.draws` explicitly. |

The adaptive check uses binomial rank bands with a 95% Monte Carlo coverage target across both endpoints and all scheduled checks for one interval. Its tolerance is 10% of that interval's width at the first check. An initial zero width requires zero endpoint error at the later checks. Saved adaptive records report the policy version, actual draws, cap, tolerance, endpoint error bounds and whether the checks passed or reached the cap. The interval at the cap uses all valid draws generated for it. More draws improve numerical endpoint precision. Physical sampling adequacy depends on the trajectories, temporal dependence and independent replicas.

Categories measured on the same frames keep shared resampling indices. Individual pointwise intervals may stop at different draws. Each direct contrast uses complete draws of the difference from its two systems and may extend their streams past the counts used for their own intervals. A reversed contrast reuses the forward interval and its endpoint diagnostics in reverse order.

| Record status | Interpretation |
|---|---|
| Observed zero | Eligible observation with value zero and attested coverage |
| Absent population | The group is absent in the configured system |
| Missing or invalid | An observation is unavailable or an estimator prerequisite fails |
| Screened | Unfiltered points remain available. The pair misses the inference and figure threshold. |
| Unsupported uncertainty | Point estimate may exist. Interval bounds are unavailable. |

For applicable interaction-pair shapes, the union screen retains a pair when unrounded system occupancy is at least **20%** in any compared system. It uses complete support and equal replica weights. The same pair remains eligible in the other systems, including valid zeros. The numerical export keeps unscreened point estimates with explicit screening status.

See [sampling and uncertainty guidance](https://doi.org/10.33011/livecoms.1.1.5067) and the [generated inference reference](../reference/configuration.md#saved-inference-availability).
