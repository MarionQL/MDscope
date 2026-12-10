# Quickstart

Use Python 3.11–3.13. Install from a checkout to follow the synthetic example. The fixture writes a small two-system bilayer study with two trajectories per system, using the same inputs as the CLI regression tests.

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -e '.[test,sasa]'
study=$(mktemp -d)
python -c 'import sys; from tests.study_fixture import write_study; write_study(sys.argv[1])' "$study"

mdscope validate "$study/study.yaml" --bind
mdscope plan "$study/study.yaml"
mdscope execute "$study/study.yaml"
mdscope statistics "$study/study.yaml"
mdscope publish "$study/study.yaml" \
  --statistics "$study/results/statistics" --output "$study/figures"
ls "$study/figures"
```

| Output | Use |
|---|---|
| Evidence under `results/` | Repeat inference without trajectories |
| `results/statistics/records.jsonl` | Exact estimates, intervals and support |
| `figures/manifest.json` | Figure receipts and omitted-page diagnostics |
| `figures/*.svg` | Example lipid order and headgroup density figures |

The synthetic run uses a small draw budget for speed. Use the approved policy and support thresholds for scientific inference. See [execution](execution.md) for recovery and [publication](publication.md) for regenerating figures.
