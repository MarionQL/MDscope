# MDscope

Replicate-aware molecular dynamics (MD) analysis for protein structure, membranes, contacts, solvation, and condition comparisons.

## Start

Requires Python **3.11+**.

```bash
python -m pip install -e .
# Optional FreeSASA support:
python -m pip install -e '.[sasa]'

mdscope init --no-input --output analysis.yaml
# Edit TODO paths and explicit selections; enable the measurements you need.
mdscope schema --output mdscope.schema.json
mdscope validate analysis.yaml
mdscope run analysis.yaml
```

- **No trajectories yet?** The [synthetic quickstart](docs/USAGE.md#synthetic-quickstart) reaches `findings.md` in six commands from a checkout.
- Example configuration: [`synd4_baseline.yaml`](synd4_baseline.yaml); full SDC4 setup: [`synd4_full_mechanisms.yaml`](synd4_full_mechanisms.yaml).
- **First result to read:** `<output>/project_summary/statistics/findings.md`; inspect the adjacent Parquet tables and individual replicates before drawing conclusions.
- Restart, Slurm, offline statistics: [Workflows](docs/USAGE.md#workflows-and-saved-results).

## Guides

| Task | Guide |
|---|---|
| Configure, run, restart, YAML or Slurm | [Usage](docs/USAGE.md) |
| Understand observables and units | [Measurements](docs/MEASUREMENTS.md) |
| Compare conditions and interpret uncertainty | [Statistics](docs/STATISTICS.md) |
| Extend or debug implementation | [Architecture](docs/ARCHITECTURE.md) |
| Test, validate or migrate results | [Validation](docs/VALIDATION.md) |

## Interpret cautiously

| Risk | Required check |
|---|---|
| Equilibration and sampling | Select production frames explicitly; check stationarity and replica agreement |
| Statistical power | Three replicas per condition give only 20 exact unpaired assignments; prioritize effect size, CIs and individual replicas |
| Membrane geometry | Check leaflet/normal assumptions; membrane-relative density does not remove tilt or undulation |
| Molecular identities | Validate TPR bonds, lipid/HS selections and frame spacing |
| Contact lifetimes | Boundary-censored episodes and sparse sampling cannot establish continuous residence |

[Scientific analyses](docs/MEASUREMENTS.md) · [Validation limits](docs/VALIDATION.md#scientific-audit) · [MIT license](LICENSE)

Editor completion and CLI discovery: [YAML authoring](docs/USAGE.md#author-and-inspect-yaml).

## Releases and citation

- Cite the installed version (`mdscope --version`) and commit SHA using [`CITATION.cff`](CITATION.cff).
- Use a software `vX.Y.Z` tag or commit; test-data assets do not identify a software release.
- [Release validation](docs/VALIDATION.md#software-releases-and-artifact-identity): environments, artifact contents and publishing.
- [Check policy](docs/VALIDATION.md#real-gromacs-checks): real-data inputs and validation limits.
