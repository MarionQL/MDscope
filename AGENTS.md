# MDscope agent instructions

- Use a focused branch and draft PR targeting `rebuild/scientific-contract`. Preserve main and research outputs. Stop for independent review.
- Read the [manual](docs/index.md), [scientific requirements at the approved revision](https://github.com/MarionQL/MDscope/blob/8d4016c2f7e32d716ad369e7fe8d7b2625ea49b2/docs/MEASUREMENTS.md), [approved blueprint](https://github.com/MarionQL/MDscope/blob/79858e8adac40e647ed4218d462add8edce5098d/docs/SCIENTIFIC_REFACTOR_BLUEPRINT.md), and the active issue. Preserve the pinned requirements during [#325](https://github.com/MarionQL/MDscope/issues/325).
- Preserve canonical request and binding identities, shared execution and replay, the evidence transaction, saved-only inference, and publication receipts. Use the current [package ownership](docs/developer/architecture.md).
- The seven mandatory gates cover blueprint adherence, science, integrity, recovery, bounded resources, scope and executed validation. Use the [#347 rubric](https://github.com/MarionQL/MDscope/issues/347): maintainability and extensibility 35%, scientific correctness and reproducibility 25%, usability 25%, computational efficiency 10%, documentation 5%.
- Run [applicable checks](docs/developer/testing.md) and the supported CI matrix on the exact candidate. Report revisions, results, resource measurements, limitations and any blueprint deviations. Preserve scientific oracles.
- Use deterministic synthetic fixtures. Production inputs, allocations and execution require owner authorization. Keep [qualification commands](scripts/qualification/README.md) accessible.
- Keep every function in `src/` and `scripts/` at most three block levels deep: flatten with guard clauses, filtered iteration or named helpers. [The nesting test](tests/contracts/test_nesting_depth.py) defines the count.
- Generate factual references from code authority. Author scientific meaning, interpretation and limitations. Inspect actual figures at full size.
