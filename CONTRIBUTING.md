# Contributing

- Read the [developer guide](docs/developer/architecture.md) and [agent instructions](AGENTS.md).
- Use one focused branch and draft pull request against `rebuild/scientific-contract`. Describe scientific or user-visible changes and include the exact validation commands and results.
- Verify new scientific behavior against independent oracles. Preserve evidence, recovery, resource and publication contracts.
- Run the [test and generation checks](docs/developer/testing.md). Review generated references and full-size synthetic figures when affected.
- Declare configuration options, defaults and choices once in `src/mdscope/config/options.py`, then run `python scripts/generate_docs.py --write`. Schema, references and the `#:` lines of `examples/reference.yaml` follow from it. Explain each new option in that file by hand.
