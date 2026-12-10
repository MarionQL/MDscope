# MDscope

**Reproducible molecular dynamics analysis, statistical inference and publication.**

MDscope analyzes molecular dynamics simulations across independently replicated systems. Define scientific measurements in YAML, process trajectories, estimate uncertainty and generate publication figures. Saved scientific evidence lets you refine supported statistics and figures without repeatedly processing trajectories.

## Overview

```mermaid
flowchart LR
    A[Topology and trajectories] --> C[Validate and plan]
    B[Study YAML] --> C
    C --> D[Execute measurements]
    D --> E[(Saved evidence)]
    E --> F[Statistics]
    F --> G[Publication]
    style A fill:#dce7f3,color:#222
    style B fill:#f0e5ce,color:#222
    style D fill:#d4e7de,color:#222
    style E fill:#d6e8e9,color:#222
    style F fill:#e4ddef,color:#222
    style G fill:#e0e4e7,color:#222
```

| Capability | Examples |
|---|---|
| Protein structure | RMSD, RMSF, radius of gyration, DSSP |
| Molecular geometry | Distances, orientation, crossing angles |
| Membrane properties | Area per lipid, thickness, lipid order |
| Molecular interactions | Contacts, hydrogen bonds, coordination, bridges |
| Surface accessibility | SASA and matched burial |
| Spatial distributions | Density profiles, spatial maps, radial distribution functions |
| Displacement | Mean squared displacement and descriptive diffusion |
| Derived measurements | Residence, survival, conditional means and correlations |

Explore the [scientific measurement guide](docs/science/measurements.md) and [estimator reference](docs/reference/measurements/index.md).

## 1. Install MDscope

### Recommended: complete Conda environment

Install [Miniforge](https://github.com/conda-forge/miniforge) or use an existing Conda installation. The environment includes Python 3.12, all core dependencies, FreeSASA and DSSP.

```bash
git clone --branch rebuild/scientific-contract https://github.com/MarionQL/MDscope.git
cd MDscope
conda env create -f environment.yml
conda activate mdscope
```

The scientific rebuild is undergoing production qualification. Record the installed package versions for reproducible research; the environment specification is not an exact lock.

<details>
<summary>Alternative: Python virtual environment (Python 3.11–3.13)</summary>

From the cloned repository:

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install '.[sasa]'
```

On Windows PowerShell use `.venv\Scripts\Activate.ps1` instead of `source`. If you need DSSP, install a compatible DSSP 4 executable separately (e.g. `sudo apt install dssp` on supported Debian/Ubuntu systems). Ensure `mkdssp` and its chemical component data are available.

</details>

### Verify the installation

```bash
mdscope --help
mdscope catalog
python -c "import freesasa; print('FreeSASA available')"
mkdssp --version
```

The last two checks apply to installations intended to support SASA and DSSP.

## 2. Configure your study

### Choose a YAML template

| Template | Recommended use |
|---|---|
| [Starter](examples/starter.yaml) | Minimal configuration with one active RMSD run |
| [Complete estimator reference](examples/estimator_reference.yaml) | Discover every measurement; not a production workload |
| [Membrane composition](examples/membrane_composition.yaml) | Lipid bilayers |
| [Syndecan-4 and glycolipids](examples/sdc4_glycolipids.yaml) | Membrane proteins, lipids and glycans |
| [Oligomer interface](examples/oligomer_interface.yaml) | Protein complexes and intermolecular interactions |
| [Soluble PDZ](examples/soluble_pdz.yaml) | Soluble protein systems |

Copy the template you want to adapt:

```bash
cp examples/starter.yaml study.yaml
```

Replace the illustrative input paths, molecular identities, selections and counts with those of your simulations. Enable only the measurements you need.

### Understand the YAML

```mermaid
flowchart TD
    Y[study.yaml] --> A[Project and systems]
    Y --> B[Populations and selections]
    Y --> C[Frames and alignment]
    Y --> D[Scientific analyses]
    Y --> E[Statistical inference]
    Y --> F[Publication and execution]
    A --> A1[Topologies and independent replicas]
    D --> D1[Named measurement runs]
    E --> E1[Windows, contrasts and bootstrap]
    F --> F1[Figures, formats and resources]
```

| Configuration task | Reference |
|---|---|
| Define systems, replicas and populations | [Configuration guide](docs/user/configuration.md) |
| Choose scientific measurements | [Measurement guide](docs/science/measurements.md) |
| Find measurement-specific YAML | [Estimator reference YAML](examples/estimator_reference.yaml) |
| Look up accepted keys, options and defaults | [Configuration reference](docs/reference/configuration.md) |
| Configure uncertainty and comparisons | [Statistical methods](docs/science/statistics.md) |
| Select publication figures | [Figure gallery](docs/science/figures.md) and [compatibility reference](docs/reference/figures.md) |

### Enable YAML autocomplete

Install the [Red Hat YAML extension](https://marketplace.visualstudio.com/items?itemName=redhat.vscode-yaml) in VS Code. From the directory containing your study YAML, generate its schema:

```bash
mdscope schema > mdscope.schema.json
```

Add this as the first line of `study.yaml`:

```yaml
# yaml-language-server: $schema=./mdscope.schema.json
```

The editor can suggest configuration fields, permitted values and descriptions. Topology-dependent selections still require binding against the actual simulation inputs.

## 3. Resolve, validate and plan

**If you use DSSP:** omit `backend_version` (remove illustrative pins from templates). Resolve the installed version automatically into a new YAML beside the original:

```bash
mdscope resolve study.yaml --output study.resolved.yaml
```

Use `study.resolved.yaml` as your study configuration for execution, statistics and publication. Keep it with your results. An explicit `backend_version` remains supported; no resolution step is needed for already-pinned or non-DSSP studies. See [DSSP version resolution](docs/user/configuration.md#dssp-backend-version).

Before processing trajectories (use the resolved filename when applicable):

```bash
mdscope validate study.yaml --bind
mdscope plan study.yaml --bind
```

| Command | Purpose |
|---|---|
| `validate` | Check configuration and input paths |
| `validate --bind` | Resolve selections and check population identities |
| `plan --bind` | Inspect topology-bound scientific requests |

Review the bound populations and planned measurements. Successful validation does not prove that your selections represent the intended chemistry. See [troubleshooting](docs/user/troubleshooting.md) and [scientific validation](docs/science/validation.md).

## 4. Execute measurements

```bash
mdscope execute study.yaml
```

Scientific evidence is saved under the configured project output. The command reports retained and newly produced evidence.

To process only a configured system, for example `control`:

```bash
mdscope execute study.yaml --system control
```

For local execution, Slurm, supported system-level parallelism and recovery, see the [execution guide](docs/user/execution.md).

## 5. Calculate statistics

After all required measurement evidence is available:

```bash
mdscope statistics study.yaml --output statistics-v1
```

| Feature | Purpose |
|---|---|
| Independent replica aggregation | Avoid treating frames as independent replicas |
| Temporal block resampling | Account for correlated observations |
| Bootstrap confidence intervals | Estimate uncertainty for supported estimands |
| Direct contrasts | Compare configured systems |
| Support diagnostics | Identify insufficient evidence |

See the [statistical methods guide](docs/science/statistics.md) for assumptions, defaults and interpretation.

## 6. Generate publication figures

Configure the publication section of your YAML using the [publication guide](docs/user/publication.md) and [figure compatibility reference](docs/reference/figures.md).

```bash
mdscope publish study.yaml --statistics statistics-v1 --output figures-v1
```

Choose among eight supported compositions: scalar forests, structural profiles, category estimates and contrasts, ordered and sequence profiles, spatial maps and pair atlases. [Browse the figure gallery](docs/science/figures.md).

### Explore your outputs

```text
your-study/
├── study.yaml
├── mdscope.schema.json
├── measurement-results/
│   └── ... saved scientific evidence
├── statistics-v1/
│   ├── records.jsonl
│   └── manifest.json
└── figures-v1/
    ├── ... publication figures
    ├── records.jsonl
    └── manifest.json
```

*Illustrative layout; measurement paths depend on `project.output`.*

| Output | Purpose |
|---|---|
| Saved evidence | Reuse observations for inference |
| Statistical records | Exact estimates, intervals and support |
| Publication figures | Visual presentation of eligible results |
| Publication manifest | Artifact receipts and omitted-figure diagnostics |

## 7. Refine your analysis

| What changed? | Start with |
|---|---|
| Trajectory inputs, sampling or alignment | Validate, plan and execute |
| Measurement selections or cutoffs | Plan and execute affected requests |
| Additional compatible measurements | Execute missing evidence |
| Statistical time window within saved coverage | Statistics |
| Bootstrap settings or comparison direction | Statistics |
| Figure appearance, format or compatible composition | Publish |

Use fresh destinations for incompatible scientific generations, new statistics and publications. Preserve existing research outputs. See [execution and recovery](docs/user/execution.md).

## Documentation

| I want to… | Go to |
|---|---|
| Build a configuration | [Configuration guide](docs/user/configuration.md) |
| Discover YAML options | [Configuration reference](docs/reference/configuration.md) |
| Understand measurements | [Scientific measurement guide](docs/science/measurements.md) |
| Understand uncertainty | [Statistics](docs/science/statistics.md) |
| Run MDscope on HPC | [Execution guide](docs/user/execution.md) |
| Generate figures | [Publication guide](docs/user/publication.md) |
| Interpret figures | [Figure gallery](docs/science/figures.md) |
| Fix an error | [Troubleshooting](docs/user/troubleshooting.md) |
| Look up CLI options | [Command reference](docs/reference/cli.md) |
| Extend MDscope | [Developer guide](docs/developer/architecture.md) |

**[Full documentation manual](docs/index.md)**

## Contributing and support

- [Contribution guidelines](CONTRIBUTING.md)
- [Architecture](docs/developer/architecture.md) and [extension recipes](docs/developer/extending.md)
- [Testing](docs/developer/testing.md) and [scientific validation](docs/science/validation.md)
- [Report a bug or request a feature](https://github.com/MarionQL/MDscope/issues)

## Citation

See [CITATION.cff](CITATION.cff). Record the MDscope version and Git commit used for your analysis.

## License

[MIT License](LICENSE).
