"""Deterministic coverage of saved between-system bootstrap intervals."""
import json
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd

from ..core.persistence import atomic_parquet

# Identity columns must match the keys used to create the comparison rows.
from ..contracts.statistics import CONTRAST_SOURCES as SOURCES


COLUMNS = [
    "family", "observable", "system_1", "system_2", "estimator", "status",
    "source_table", "difference_system2_minus_system1", "ci_low", "ci_high", "ci_level",
    "p_value", "q_value",
]


def scalar_contrast_exclusion(cfg, family, identity=None, owner=None):
    """One saved-row eligibility policy for discovery and forest coverage.

    Exact figure selection is a presentation concern and is applied by its caller.
    A source-only call checks display switches without reading its rows.
    """
    from ..contracts.statistics import SCALAR_CONTRAST_QC, SIMPLE_FAMILY_KEYS
    from .selection import metric_estimator_enabled
    options = cfg.get('plots', {})
    display_family = 'solvation' if family == 'solvation_rdfs' else family
    if options.get('families', {}).get(display_family) is False or options.get(display_family) is False:
        return 'disabled_figure_family'
    if identity is None:
        return None
    if owner == 'unmapped':
        return 'unknown_ownership'
    if cfg.get('analyses', {}).get(owner, {}).get('enabled') is False:
        return 'disabled_analysis'
    if identity.get('metric') in SCALAR_CONTRAST_QC:
        return 'diagnostic_QC'
    if family == 'interactions' and identity['interaction_type'] in options.get('interaction_exclude_kinds', []):
        return 'excluded_interaction_kind'
    keys = (('group', 'metric') if family == 'time_series' else
            ('interaction_type', 'interaction', 'metric') if family == 'interactions' else
            SIMPLE_FAMILY_KEYS[family])
    if not metric_estimator_enabled(cfg, family, tuple(identity.get(key) for key in keys), 'ci'):
        return 'inference_disabled_or_unselected'
    return None


def _identity(frame, keys):
    values = frame.loc[:, list(keys)]
    if "group" in keys:
        values = values.assign(group=values["group"].fillna(""))
    return [
        json.dumps(dict(zip(keys, row)), separators=(",", ":"), allow_nan=False)
        for row in values.itertuples(index=False, name=None)
    ]


def _interval_status(low, high):
    from ..contracts.evidence import interval_result
    result = interval_result(low, high)
    if result == 'missing_uncertainty':
        return 'unavailable_ci'
    if result == 'includes_reference':
        return 'includes_zero'
    return 'above_zero' if low > 0 else 'below_zero'


def write_contrast_coverage(dest: Path, systems, families):
    """Write an exhaustive row audit of the registered statistics families."""
    rows = []
    pairs = list(combinations(systems, 2))
    for family, folder, replica_file, contrast_file, keys, estimators in SOURCES:
        path = dest / folder / f"{contrast_file}.parquet"
        source = path.relative_to(dest).as_posix()
        if family not in families:
            continue
        enabled = families[family] == "enabled"
        if enabled and path.is_file():
            contrasts = pd.read_parquet(path)
            contrasts["observable"] = _identity(contrasts, keys)
        else:
            contrasts = pd.DataFrame(columns=["system_1", "system_2", "observable"])
        replica_path = dest / folder / f"{replica_file}.parquet"
        observed = {}
        lifetime_support = {}
        if enabled and replica_path.is_file():
            columns = ["system", *keys]
            if family == "interactions":
                columns.append("value")
            replicas = pd.read_parquet(replica_path, columns=columns)
            replicas["observable"] = _identity(replicas, keys)
            observed = replicas.groupby("observable").system.agg(set).to_dict()
            if family == "interactions":
                lifetime = replicas.loc[
                    replicas.metric.isin(["mean_lifetime_ps", "median_lifetime_ps"])
                ]
                lifetime_support = {key: set() for key in lifetime.observable}
                lifetime_support.update(
                    lifetime.loc[np.isfinite(lifetime.value)].groupby("observable").system.agg(set)
                )
        for first, second in pairs:
            base = dict(family=family, system_1=first, system_2=second, source_table=source)
            if not enabled:
                rows.append(dict(base, status="family_disabled"))
                continue
            subset = contrasts.loc[contrasts.system_1.eq(first) & contrasts.system_2.eq(second)]
            reported = set(subset.observable)
            expected = {key for key, present in observed.items() if first in present or second in present}
            for key in sorted(expected - reported):
                status = ("one_system_only" if not {first, second}.issubset(observed[key])
                          else "no_comparison")
                if key in lifetime_support and not {first, second}.issubset(lifetime_support[key]):
                    status = "missing_observed_episode_lifetime"
                for estimator in estimators:
                    rows.append(dict(base, observable=key, estimator=estimator, status=status))
            if not expected and subset.empty:
                rows.append(dict(base, status="no_observables"))
            for row in subset.to_dict("records"):
                for estimator in estimators:
                    prefix = "" if estimator == "saved" else estimator + "_"
                    low = row[prefix + "difference_ci_low"]
                    high = row[prefix + "difference_ci_high"]
                    rows.append(dict(
                        base, observable=row["observable"], estimator=estimator,
                        status=(row["ci_status"] if isinstance(row.get("ci_status"), str)
                                else _interval_status(low, high)),
                        difference_system2_minus_system1=row[prefix + "difference_system2_minus_system1"],
                        ci_low=low, ci_high=high, ci_level=row.get("ci_level"),
                        p_value=row.get(prefix + "p_value"), q_value=row.get(prefix + "q_value"),
                    ))
    coverage = pd.DataFrame(rows, columns=COLUMNS).sort_values(
        ["family", "system_1", "system_2", "observable", "estimator"],
        ignore_index=True,
    )
    atomic_parquet(dest / "coverage" / "contrast_coverage.parquet", coverage)
