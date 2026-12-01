"""Publish additional saved-data estimands inside the statistics generation."""

from itertools import combinations
import os
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd

from ..contracts.evidence import synthesis_settings
from ..core.persistence import atomic_json, atomic_parquet, publish_directory
from .dependencies import output_receipt, reuse_family
from .evidence import file_digest
from .hbond_profiles import eligible_zeros, hbond_profiles
from .secondary_structure import (
    METRICS, condition_diversity, replica_diversity, residue_axis, state_regions,
)

DSSP = "profiles/dssp/assignments.parquet"
HBONDS = "interactions/hydrogen_bonds"
EVENTS = f"{HBONDS}/events.parquet"
COUNTS = f"{HBONDS}/count_timeseries.parquet"
AXIS = f"{HBONDS}/residue_axis.parquet"
ROLES = f"{HBONDS}/static_roles.parquet"
FRAME_GRID = "summary/timeseries.parquet"


def dssp_contrasts(conditions, population):
    """Subtract complete equal-replica estimates in configured condition order."""
    tables = []
    for first, second in combinations(population, 2):
        left = conditions.loc[conditions.system.eq(first)].set_index("residue")
        right = conditions.loc[conditions.system.eq(second)].set_index("residue")
        delta = right[METRICS] - left[METRICS]
        for side, source, system in [(1, left, first), (2, right, second)]:
            delta[f"system_{side}"] = system
            delta[f"n_replicates_observed_{side}"] = (
                source.n_replicates_observed.reindex(delta.index, fill_value=0))
            delta[f"n_replicates_expected_{side}"] = len(population[system])
        tables.append(delta.reset_index())
    return pd.concat(tables, ignore_index=True) if tables else None


def _saved_frame_grid(rep):
    path = rep / FRAME_GRID
    return pd.read_parquet(path, columns=["time_ps"]).time_ps.to_numpy(float) if path.is_file() else None


def _write_dssp(dest, records, population, settings):
    tables = []
    for system, rep in records:
        if not (rep / DSSP).is_file():
            continue
        grid = _saved_frame_grid(rep)
        tables.append(replica_diversity(pd.read_parquet(rep / DSSP), grid).assign(
            system=system, replicate=rep.name))
    if not tables or not any(len(table) for table in tables):
        return "unavailable"
    replicas = pd.concat(tables, ignore_index=True)
    conditions = condition_diversity(replicas, population)
    atomic_parquet(dest / "replica_diversity.parquet", replicas)
    atomic_parquet(dest / "condition_diversity.parquet", conditions)
    contrasts = dssp_contrasts(conditions, population)
    if contrasts is not None:
        atomic_parquet(dest / "diversity_contrasts.parquet", contrasts)
    atomic_parquet(dest / "state_regions.parquet",
                   state_regions(conditions, settings["min_region_length"]))
    return "complete"


def _hbond_comparisons(replicas, population):
    """Summarize observed identities only when the complete replica set supports them."""
    measurements = ["occupancy", "mean_bonds"]
    keys = [c for c in replicas if c not in {*measurements, "system", "replicate", "n_frames"}]
    by_system = {}
    for system, expected in population.items():
        group = replicas.loc[replicas.system.eq(system)].groupby(keys, dropna=False)
        stats = group[measurements].mean()
        stats["n_replicates_observed"] = group.replicate.nunique()
        stats.loc[stats.n_replicates_observed.ne(len(expected)), measurements] = np.nan
        by_system[system] = stats.assign(n_replicates_expected=len(expected))
    conditions = pd.concat([table.reset_index().assign(system=system)
                            for system, table in by_system.items()], ignore_index=True)
    comparisons = []
    for first, second in combinations(population, 2):
        a, b = by_system[first], by_system[second]
        delta = b[measurements] - a[measurements]
        delta = delta.rename(columns={metric: f"{metric}_system2_minus_system1" for metric in measurements})
        for side, system, table in [(1, first, a), (2, second, b)]:
            delta[f"system_{side}"] = system
            delta[f"n_replicates_observed_{side}"] = table.n_replicates_observed.reindex(delta.index, fill_value=0)
            delta[f"n_replicates_expected_{side}"] = len(population[system])
        comparisons.append(delta.reset_index())
    return conditions, pd.concat(comparisons, ignore_index=True) if comparisons else None


def _write_hbonds(dest, records, population, spec):
    tables, coverage, observed = {}, [], []
    static_protein = (spec.get("mode", "protein_protein") == "protein_protein"
                      and spec.get("between") is None and not spec.get("update_selections", False))
    for system, rep in records:
        row = dict(system=system, replicate=rep.name, n_frames=0, status="missing_saved_inputs",
                   grid_source="unavailable")
        coverage.append(row)
        if not all((rep / source).is_file() for source in (EVENTS, COUNTS)):
            continue
        if not (rep / AXIS).is_file():
            row["status"] = "missing_protein_axis"
            continue
        assignments = pd.read_parquet(rep / AXIS, columns=["topology_residue_index", "residue"])
        if assignments.empty:
            row["status"] = "missing_protein_axis"
            continue
        counts = pd.read_parquet(rep / COUNTS)
        grid = _saved_frame_grid(rep)
        if grid is not None and not np.array_equal(counts.time_ps.to_numpy(float), grid):
            raise ValueError(f"{rep}: H-bond count grid disagrees with replica summary")
        row["grid_source"] = "replicate_summary" if grid is not None else "counts_only"
        axis = residue_axis(assignments)
        products = hbond_profiles(pd.read_parquet(rep / EVENTS), counts, axis)
        row.update(n_frames=len(counts), status="observed_events_only")
        roles = pd.read_parquet(rep / ROLES) if (rep / ROLES).is_file() else None
        observed.append((row, products, axis, roles))
    if observed and static_protein:
        candidates = pd.concat([products["atomic"] for _, products, _, _ in observed], ignore_index=True)
        candidates = candidates.drop(columns=["occupancy", "mean_bonds", "n_frames",
                                             "alpha_i_to_i_minus_4"]).drop_duplicates()
        for row, products, axis, roles in observed:
            if roles is not None and not roles.empty:
                eligible_zeros(products, candidates, axis, row["n_frames"], roles)
                row["status"] = "static_roles_attested"
    for row, products, _, _ in observed:
        for name, product in products.items():
            tables.setdefault(name, []).append(product.assign(system=row["system"], replicate=row["replicate"]))
    atomic_parquet(dest / "replica_coverage.parquet", pd.DataFrame(coverage))
    for name, parts in tables.items():
        replicas = pd.concat(parts, ignore_index=True)
        atomic_parquet(dest / f"replica_{name}.parquet", replicas)
        conditions, contrasts = _hbond_comparisons(replicas, population)
        atomic_parquet(dest / f"condition_{name}.parquet", conditions)
        if contrasts is not None:
            atomic_parquet(dest / f"{name}_contrasts.parquet", contrasts)
    return "complete" if tables else "unavailable"


def write_figure_inputs(cfg, root, source, destination, system_repouts, previous_complete):
    """Hash exact per-replica sources and reuse unchanged descriptive products."""
    population = {system: sorted(rep.name for rep in reps) for system, reps in system_repouts.items()}
    records = [(system, rep) for system, reps in system_repouts.items() for rep in sorted(reps)]
    analyses = cfg.get("analyses", {})
    settings = synthesis_settings(cfg)
    statuses = {}
    for family, sources, module in [
        ("dssp", (DSSP, FRAME_GRID), "secondary_structure.py"),
        ("hydrogen_bonds", (AXIS, ROLES, EVENTS, COUNTS, FRAME_GRID), "hbond_profiles.py"),
    ]:
        previous = source / "figure_inputs" / family
        target = destination / "figure_inputs" / family
        status = "disabled"
        if analyses.get(family, {}).get("enabled"):
            dependencies = {
                "schema_version": 2,
                "replicas_in_condition_order": list(population.items()),
                "inputs": [
                    (system, rep.name, os.path.relpath(rep / relative, root),
                     file_digest(rep / relative) if (rep / relative).is_file() else None)
                    for system, rep in records for relative in sources
                ],
                "code": {name: file_digest(Path(__file__).with_name(name))
                         for name in (Path(__file__).name, module, "secondary_structure.py")},
                "settings": ({"min_region_length": settings["min_region_length"]}
                             if family == "dssp" else {}),
                "measurement": analyses.get(family, {}),
                "protein_selection": cfg.get("selections", {}).get("protein"),
            }
            if previous_complete and reuse_family(previous, target, dependencies):
                status = "complete" if any(target.glob("replica_*.parquet")) else "unavailable"
                if family == "hydrogen_bonds" and not (target / "replica_pairs.parquet").is_file():
                    status = "unavailable"
            else:
                with TemporaryDirectory(prefix=".figure-inputs-", dir=destination) as temporary:
                    folder = Path(temporary) / family
                    folder.mkdir()
                    status = (_write_dssp(folder, records, population, settings) if family == "dssp"
                              else _write_hbonds(folder, records, population, analyses[family]))
                    atomic_json(folder / "dependencies.json", {
                        "dependencies": dependencies, "outputs": output_receipt(folder)})
                    with publish_directory(folder, target, destination / ".archives/figure_inputs", family):
                        pass
        elif target.exists():
            from ..core.persistence import archive_output
            archive_output(target, destination / ".archives/figure_inputs", family)
        statuses[family] = status
    return statuses
