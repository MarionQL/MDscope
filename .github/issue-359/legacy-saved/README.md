# Matched legacy saved-data control

Same Cloud host, Python 3.12, same resolved package set and fixtures. The baseline source is the accepted Chunk E `3ae46b28322f420200ebf3546be07ba1a8fb24b1`. The candidate is `08e7e57a674bd71b624ad00aced115d9cc2b2419`. Neither run uses a production trajectory or routes through canonical evidence. The saved control checks for legacy numerical and resource regressions. Historic Chunk E hosted Actions measurements came from a different platform.

From each clean checkout, with its dependencies available:

```bash
export PYTHONPATH=src OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLBACKEND=Agg
python scripts/benchmark_workflow.py --audit "$output" --workloads saved --frames 64 \
  --replicas 2 --observables 4 --interactions 2 --draws 64 --seed 2026 --repeat 3 --workers 1 --instrument
python scripts/benchmark_workflow.py --compare "$baseline/audit.json" "$candidate/audit.json" \
  --comparison-output comparison.json --require-parity
```

Numerical parity passed and median output bytes agreed. Wall-time ranges overlap. No performance target or production extrapolation is inferred.
