"""Descriptive secondary-structure diversity from saved DSSP assignments."""

import numpy as np
import pandas as pd

STATES = ("H", "E", "C")
RESIDUE = ["topology_residue_index", "residue"]
PERSISTENT_OCCUPANCY = .9
METRICS = ["within_entropy", "pooled_entropy", "replica_disagreement", "dominant_occupancy"]


def residue_axis(assignments):
    """Validate exact topology indices and unambiguous saved residue labels."""
    axis = assignments[RESIDUE].drop_duplicates().sort_values(RESIDUE[0])
    if (axis.isna().any().any() or axis[RESIDUE[0]].duplicated().any()
            or axis.residue.duplicated().any()):
        raise ValueError("Ambiguous saved DSSP residue identity")
    axis["chain"] = axis.residue.str.rsplit(":", n=1).str[0]
    return axis.reset_index(drop=True)


def entropy(probabilities):
    """Shannon entropy normalized to the three-state maximum."""
    p = np.asarray(probabilities, dtype=float)
    return -(p * np.log(np.where(p > 0, p, 1.0))).sum(axis=-1) / np.log(len(STATES))


def replica_diversity(assignments, expected_times=None):
    """Require one recognized state per residue at every saved sample time."""
    axis = residue_axis(assignments)
    times = assignments.time_ps.to_numpy(float)
    if not np.isfinite(times).all() or assignments.duplicated(["time_ps", RESIDUE[0]]).any():
        raise ValueError("Invalid DSSP assignment grid")
    grid = np.unique(times) if expected_times is None else np.asarray(expected_times, dtype=float)
    if not np.isfinite(grid).all() or (np.diff(grid) <= 0).any():
        raise ValueError("Invalid expected DSSP sampled frame grid")
    if not np.isin(times, grid).all():
        raise ValueError("DSSP assignment outside expected sampled frame grid")
    valid = assignments.loc[assignments.dssp.isin(STATES)]
    counts = (valid.groupby([*RESIDUE, "dssp"]).size().unstack(fill_value=0)
              .reindex(columns=STATES, fill_value=0).reset_index())
    table = axis.merge(counts, on=RESIDUE, how="left", validate="one_to_one")
    table["n_frames"] = len(grid)
    table["grid_source"] = "replicate_summary" if expected_times is not None else "assignments_only"
    table["n_frames_observed"] = table[list(STATES)].sum(axis=1).astype(int)
    complete = table.n_frames_observed.eq(table.n_frames) & table.n_frames.gt(0)
    table[list(STATES)] = table[list(STATES)].astype(float).div(table.n_frames, axis=0)
    table.loc[~complete, list(STATES)] = np.nan
    table["within_entropy"] = entropy(table[list(STATES)])
    return table


def condition_diversity(replicas, population):
    """Separate equal-replica mean entropy from entropy of pooled probabilities.

    All configured replicas must supply a complete distribution. Indices are
    local to a condition and compared across replicas only within that condition.
    """
    rows = []
    for system, frame in replicas.groupby("system", sort=False):
        axis = residue_axis(frame)
        values = frame.groupby("residue", sort=False)[[*STATES, "within_entropy"]]
        result = axis.join(values.mean(), on="residue")
        result["system"] = system
        result["n_replicates_expected"] = len(population[system])
        result["n_replicates_observed"] = result.residue.map(values.count()["within_entropy"])
        complete = result.n_replicates_observed.eq(result.n_replicates_expected)
        result.loc[~complete, [*STATES, "within_entropy"]] = np.nan
        result["pooled_entropy"] = entropy(result[list(STATES)])
        result["replica_disagreement"] = (result.pooled_entropy - result.within_entropy).clip(lower=0)
        result["dominant_occupancy"] = result[list(STATES)].max(axis=1, skipna=False)
        result["dominant_state"] = pd.Series(pd.NA, index=result.index, dtype="string")
        unique = complete & result[list(STATES)].eq(result.dominant_occupancy, axis=0).sum(axis=1).eq(1)
        result.loc[unique, "dominant_state"] = result.loc[unique, list(STATES)].idxmax(axis=1)
        rows.append(result)
    return pd.concat(rows, ignore_index=True)


def state_regions(conditions, minimum):
    """Find spatially consecutive DSSP runs using topology indices and chain labels."""
    rows = []
    for (system, chain), group in conditions.groupby(["system", "chain"]):
        if chain == "?":
            continue
        for metric, state, threshold in [("within_entropy", None, .5),
                                          *[("dominant_occupancy", s, PERSISTENT_OCCUPANCY) for s in STATES]]:
            eligible = group[metric].ge(threshold)
            if state is not None:
                eligible &= group.dominant_state.eq(state)
            subset = group.loc[eligible].sort_values(RESIDUE[0])
            for _, run in subset.groupby(subset[RESIDUE[0]].diff().ne(1).cumsum()):
                if len(run) >= minimum:
                    rows.append((system, chain, metric, state, threshold, len(run), run[metric].mean(),
                                 run.iloc[0][RESIDUE[0]], run.iloc[-1][RESIDUE[0]],
                                 run.residue.tolist()))
    return pd.DataFrame(rows, columns=["system", "chain", "metric", "state", "threshold", "length",
                                       "mean", "start_index", "end_index", "residues"])
