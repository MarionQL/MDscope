# Statistical inference

For supported observations, evaluate the estimator within each independent simulation. Combine comparable replica estimates with equal weights over the shared physical window. More saved frames in a replica do not give it more system-level weight. Keep missing times and invalid denominators explicit.

```mermaid
flowchart LR
    R[Independent replicas] --> S[Sample replicas with replacement]
    S --> B[Sample contiguous time blocks per occurrence]
    B --> F[Recompute each replica statistic]
    F --> M[Equal-replica summary per draw]
    M --> Q[Pointwise percentile bounds]
```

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

```text
contrast: [control, treated]      Δ = treated − control

    includes zero   ├───────●────┼────┤
    excludes zero                │       ├────●────┤
                                 0
```

Use the direct difference on each draw and report it in the original units. Angular contrasts use the shortest signed angular difference, and poorly defined circular centers or arcs can lack support. The reference is zero for differences and one for absolute enrichment. A pointwise interval excluding the reference does not establish multiplicity-adjusted significance. At least two supported replicas are required for a system-level interval. Few replicas limit population-level inference. The default draw budget is 2,000. A larger budget reduces Monte Carlo variation in endpoints.

| Record status | Interpretation |
|---|---|
| Observed zero | Eligible observation with value zero and attested coverage |
| Absent population | The group is absent in the configured system |
| Missing or invalid | An observation is unavailable or an estimator prerequisite fails |
| Screened | Unfiltered points remain available. The pair misses the inference and figure threshold. |
| Unsupported uncertainty | Point estimate may exist. Interval bounds are unavailable. |

For compatible interaction-pair products, the union screen retains pairs reaching the occupancy threshold in any compared system. Valid low occupancy and zeros in other systems remain meaningful. Inspect interaction eligibility, window and coverage before interpreting a contrast.

See [sampling and uncertainty guidance](https://doi.org/10.33011/livecoms.1.1.5067) and the [generated inference reference](../reference/configuration.md#saved-inference-availability).
