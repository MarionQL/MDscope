# MDscope

Replicate-aware molecular dynamics (MD) analysis, rebuilt on the approved
[scientific specification](docs/MEASUREMENTS.md).

This branch is the clean architectural rebuild tracked in
[#347](https://github.com/MarionQL/MDscope/issues/347). It provides canonical
measurement identities, typed temporal evidence with commit, recovery and
missing-only replay, saved-only inference and atomic figure publication,
driven by one YAML document and the `mdscope` command. The legacy production
workflow remains on `main`.

```bash
python -m pip install -e '.[test]'
python -m pytest -q tests
```

## Workflow

```bash
mdscope catalog                                  # measurements, saved inference, compositions, style
mdscope validate study.yaml --bind               # check keys and resolve selections on each topology
mdscope plan study.yaml                          # exact estimator/run/scientific_id of every run
mdscope execute study.yaml                       # produce missing evidence; rerunning replays nothing
mdscope statistics study.yaml                    # saved-only inference into results/statistics
mdscope publish study.yaml --statistics results/statistics --output results/figures
```

Changing `style`, `formats`, labels or compositions and publishing again
reads only the saved statistics: no trajectory is opened, nothing is
inferred, and the exact numerical export is unchanged. Trajectories are
identified by the SHA-256 of their content; each replica's `inputs.json`
receipt lets `plan`, `statistics` and `publish` run after the topologies and
trajectories are removed. A replica may override its system's `topology` and
`fit_reference` (for example a different solvent count). `mdscope schema`
prints a JSON Schema for editor completion. The [examples](examples/) are
templates for Syndecan-4 with and without glycolipids, lipid-composition
bilayers, a transmembrane oligomer interface and a soluble PDZ–peptide
complex; their paths and selections are placeholders to replace and check
with `validate --bind`.

| Task | Guide |
|---|---|
| Every YAML key, default and choice | [Configuration reference](docs/CONFIGURATION.md) |
| Measurements, units and estimators | [Measurements](docs/MEASUREMENTS.md) |
| Packages, execution, recovery and inference | [Architecture](docs/ARCHITECTURE.md) |
| Adding an analysis, reducer, composition or aesthetic | [Extending](docs/EXTENDING.md) |
| Agent and contributor rules | [AGENTS.md](AGENTS.md) |
