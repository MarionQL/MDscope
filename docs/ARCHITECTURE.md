# Architecture and implementation

### Restart, completeness and verification

`registry.required_artifacts` describes companion files for configured analyses, not all possible outputs. Required products are checked before resume/finalization: primary columns and Parquet metadata, JSON objects, NPY shapes, NPZ CRC and relevant time/identity agreement. Disabled/optional products are not required.

- A *readable* artifact may still be scientifically stale. Compatible legacy results are reusable without hash-based gating; changed scientific definitions require deliberate regeneration.
- Missing/corrupt required companions must produce safe failure or reconstruction **without destroying valid outputs**.
- Checkpoint fingerprints use metadata, not a cryptographic content guarantee. Parquet footer integrity is not proof every data page or chemical selection is correct.
- Streaming contact-episode extraction is bounded; **other** finalization stages may still materialize tables. Do not infer production memory from toy tests.
