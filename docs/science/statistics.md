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

`statistics.contrast: [reference, target]` names two of the configured systems; a study may hold any number. Every system's mean and draws are keyed by its own name, so the contrast reads only its two systems, and the other systems change neither its value nor its interval. Each study has one contrast; there are no multiple or factorial contrasts. A single-origin MSD is a per-replica time history, so it has replica records only and the contrast does not apply to it. Use the direct difference on each draw and report it in the original units. Angular contrasts use the shortest signed angular difference, and poorly defined circular centers or arcs can lack support. The reference is zero for differences and one for absolute enrichment. A pointwise interval excluding the reference does not establish multiplicity-adjusted significance. | Inference setting | Meaning |
|---|---|
| 95% pointwise CI | For linear percentile intervals, use the 2.5th and 97.5th percentiles of the bootstrap draws for each estimate or direct contrast. |
| At least two independent replicas | Minimum for applicable system-level intervals. Each expected replica must also support the estimator. Some estimators have additional eligibility and conditional support rules. |
| 20 effective observations and 10 temporal blocks | Default minimum support where temporal inference applies. Inadequate support can leave an estimate without a CI. |
| 2,000 draws | Default Monte Carlo budget. More draws stabilize the computed endpoints. Physical sampling adequacy depends on the trajectories, time dependence and independent replicas. |

| Record status | Interpretation |
|---|---|
| Observed zero | Eligible observation with value zero and attested coverage |
| Absent population | The group is absent in the configured system |
| Missing or invalid | An observation is unavailable or an estimator prerequisite fails |
| Screened | Unfiltered points remain available. The pair misses the inference and figure threshold. |
| Unsupported uncertainty | Point estimate may exist. Interval bounds are unavailable. |

For applicable interaction-pair shapes, the union screen retains a pair when unrounded system occupancy is at least **20%** in any compared system. It uses complete support and equal replica weights. The same pair remains eligible in the other systems, including valid zeros. The numerical export keeps unscreened point estimates with explicit screening status.

See [sampling and uncertainty guidance](https://doi.org/10.33011/livecoms.1.1.5067) and the [generated inference reference](../reference/configuration.md#saved-inference-availability).
