# Testing

```bash
python -m pip install -e '.[test,sasa]'
python -m pytest
ruff check src tests scripts
python scripts/generate_docs.py --check
python -m build
```

```mermaid
flowchart TD
    O[Independent mathematical or numerical oracle] --> K[Kernel tests]
    B[Bound synthetic topology and trajectory] --> C[CLI study tests]
    C --> R[Recovery and metadata admission]
    C --> P[Saved inference and publication receipts]
    K --> M[Supported Python CI matrix]
    R --> M
    P --> M
```

Use small deterministic systems and compare exact support, keys and provenance as well as numeric values. Resource tests should exercise refusal before guarded allocations and verify accepted minimum allowances. CI also checks packaging, the installed entry point, dependency layering, [block nesting](../../tests/contracts/test_nesting_depth.py) and generated references. See [scientific validation](../science/validation.md). `scripts/catalog_benchmark.py` times every catalog estimator in one production-shaped study; the [performance audit](performance.md) records its method, results and equivalence checks.

A pull request that changes only `docs/` and Markdown files runs the documentation checks: generated references, links and the tests that read the documentation. Any other change, and every push to `main`, runs the full suite on Python 3.11–3.13. The component data `mkdssp` needs is in [`tests/data/dssp`](../../tests/data/dssp/README.md); set `LIBCIFPP_DATA_DIR` to that directory if your DSSP installation has none.

### Generated configuration documentation

`python scripts/generate_docs.py --write` regenerates, from `config/options.py` and the catalog:

- the configuration and figure references, the CLI reference and `schema.json`;
- the `#:` lines of [`examples/reference.yaml`](../../examples/reference.yaml), the only example: each option's meaning, default and choices.

Everything else in the example is written by hand: its values and the `#` comments that explain how to choose them and what they do to the results. Generation stops if a declared option is missing from it, so a new option cannot go unexplained there. The example must validate against the schema and resolve. Change an option or default in `config/options.py`, then regenerate; never edit generated text by hand. `tests/test_resolve.py` checks that the example's explicit form is schema-valid, equivalent and idempotent.

### Documentation figures

Run `python scripts/generate_docs.py --figures` with the test and SASA extras. The command uses the synthetic fixtures, the Agg backend, and single-threaded numerical libraries. It checks source PNG receipts and that CLI publication preserves the exact statistics export. The gallery and montage contain raster images. Inspect each original at full size for layout, annotations, support and scientific meaning. Compare decoded images within the same Python, numerical and rendering environment. Across environments, review figures visually and compare numerical records under the validation policy. The inexpensive `--check` verifies the page, composition inventory, image decodability and receipt digests without rendering.
