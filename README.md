# MDscope

Replicate-aware molecular dynamics (MD) analysis, rebuilt on the approved
[scientific specification](docs/MEASUREMENTS.md).

This branch is the clean architectural rebuild. It currently provides the
canonical measurement identities, typed temporal evidence and the shared
replica frame stream with commit, recovery and missing-only replay. Scientific
producers, inference, figures and the command line are rebuilt by later
milestones of [#347](https://github.com/MarionQL/MDscope/issues/347). The
production workflow, its YAML and CLI remain on `main`.

```bash
python -m pip install -e '.[test]'
python -m pytest -q tests
```

| Task | Guide |
|---|---|
| Measurements, units and estimators | [Measurements](docs/MEASUREMENTS.md) |
| Packages, execution, recovery and extension | [Architecture](docs/ARCHITECTURE.md) |
| Agent and contributor rules | [AGENTS.md](AGENTS.md) |
