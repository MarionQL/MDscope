# Identity construction review evidence for #349

Executed in the Cloud workspace on Linux x86-64 kernel 6.18.64 with three logical CPUs available, Python 3.12.14 and one requested OpenBLAS thread. Candidate runtime `1a2a788e916509daf28ea47de29a4a7ba838f829`, prior runtime `a50383b6c7f5e11ca44b6117cd6760501f3fc6f6`.

From the candidate worktree with its dependencies available:

```bash
audit=/absolute/path/to/.github/issue-349-evidence
prior=$(mktemp -d)
git archive a50383b6c7f5e11ca44b6117cd6760501f3fc6f6 src | tar -x -C "$prior"
for source in "$prior/src" "$PWD/src"; do
  for runs in 1 16; do
    PYTHONPATH="$source" OPENBLAS_NUM_THREADS=1 python "$audit/identity_benchmark.py" "$runs"
  done
done
PYTHONPATH=src:. python "$audit/preflight_probe.py"
```

The main workload repeats three binds of one 40,000-atom topology with 20,000 explicit paired bonded lipids. Each run has one APL request and one or 16 SASA requests. The synthetic run intentionally shares atom expressions. Each process records its high-water RSS including Python and fixture setup. Wall timers wrap identity binding alone. The first sample includes first-use backend/fragment setup. Counts distinguish topology from grouping digest calls. These observations do not establish timing thresholds or production costs.

The mixed-PDB probe counts actual universe opens separately from identity builds. It creates only synthetic topology and references a missing trajectory to ensure no trajectory is opened. Direct preflight opens once. Topology-aware inspect has an existing separate metadata reader and opens twice, but binds identity only once. Reorganizing that metadata API is outside this correction.
