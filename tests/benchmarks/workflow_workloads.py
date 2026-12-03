"""Deterministic development workloads using production saved-data owners."""
from copy import deepcopy
from pathlib import Path


def saved_fixture(root, *, frames, replicas, observables, interactions, seed):
    """Two conditions; replicas is the count per condition, dimensions independent."""
    import numpy as np
    import pandas as pd

    rng = np.random.default_rng(seed)
    repouts = {name: [] for name in ('reference', 'perturbed')}
    for condition, paths in repouts.items():
        for replica in range(replicas):
            rep = Path(root) / condition / f'rep{replica + 1}'
            (rep / 'summary').mkdir(parents=True)
            times = np.arange(frames, dtype=float)
            # Include constant zero, missing values and correlated traces.
            data = {'time_ps': times}
            for metric in range(observables):
                values = rng.normal(size=frames).cumsum() + (condition == 'perturbed')
                if metric == 0:
                    values[:] = 0
                if metric == 1:
                    values[frames // 2] = np.nan
                data[f'audit_{metric:04d}_A'] = values
            pd.DataFrame(data).to_parquet(rep / 'summary/timeseries.parquet', index=False)
            if interactions:
                folder = rep / 'interactions/salt_bridges'
                folder.mkdir(parents=True)
                rows = []
                for identity in range(interactions):
                    for time in times[(np.arange(frames) + identity) % 4 != 0]:
                        rows.append(dict(time_ps=time, residue_1=f'ASP{identity}',
                                         residue_2=f'LYS{identity}', interaction_class='interchain'))
                presence = pd.DataFrame(rows)
                presence.to_parquet(folder / 'presence.parquet', index=False)
                from mdscope.interactions.interaction_tables import event_lifetimes
                event_lifetimes(presence, ['residue_1', 'residue_2', 'interaction_class'], times, 1.5).to_parquet(
                    folder / 'lifetimes.parquet', index=False)
            paths.append(rep)
    return repouts


def saved_config(draws, seed, interactions):
    from mdscope.config import DEFAULTS
    from mdscope.contracts.statistics import STATISTICS_FAMILIES

    cfg = deepcopy(DEFAULTS)
    cfg['progress']['enabled'] = False
    cfg['statistics'].update(seed=seed, bootstrap_draws=draws,
                            families={name: name in {'time_series', 'interactions'}
                                      for name in STATISTICS_FAMILIES})
    cfg['statistics']['families']['interactions'] = bool(interactions)
    cfg['statistics']['hypothesis_tests'].update(enabled=False)
    return cfg


def run_saved(source, destination, *, draws, seed, interactions):
    """Exercise transactional statistics dispatch; never import a trajectory reader."""
    import shutil
    from mdscope.statistics.dispatch import analyze_project

    shutil.copytree(source, destination)
    paths = {condition.name: sorted(condition.glob('rep*'))
             for condition in sorted(destination.iterdir()) if condition.is_dir()}
    analyze_project(saved_config(draws, seed, interactions), destination, paths)


def run_portable(destination):
    """Existing independent molecular oracle, including initialization and fused pass."""
    from tests.validation_fixture import write_project, verify_project
    from mdscope.pipeline.runner import run_all

    config = write_project(destination)
    run_all(config)
    verify_project(destination)


def run_reporting(destination):
    """Use the maintained production-renderer fixture test, without new figure data."""
    import subprocess
    import sys

    result = subprocess.run([sys.executable, '-m', 'pytest', '-q',
                             'tests/reporting/test_reporting_replacement.py::test_reference_catalog_selects_each_composition',
                             '--basetemp', str(destination)], check=False)
    if result.returncode:
        raise RuntimeError(f'reporting fixture failed: {result.returncode}')
