"""Tests for saved input support."""
import json
import pandas as pd
import yaml
from mdscope.config import iter_replicates, resolve_config
from mdscope.pipeline.runner import _replicate_state_prefix
from mdscope.registry import analysis_output_plan
from mdscope.pipeline.persisted_inputs import inspect_results_directory
from tests.config_support import disabled_document


def saved_project(tmp_path):
    doc = disabled_document()
    doc["analyses"]["sasa"] = {"enabled": True}
    cfg = resolve_config(doc, base=tmp_path)
    root = tmp_path / "saved"
    rep = next(iter(iter_replicates(cfg, tmp_path / "analysis.yaml")))
    repout = root / rep.system / rep.label
    entry = next(iter(analysis_output_plan(cfg, repout)))
    entry.path.parent.mkdir(parents=True)
    pd.DataFrame({"time_ps": [0., 1., 2.], "topology_residue_index": [0, 0, 0], "residue": ["A:ALA1"] * 3,
                  "sasa_nm2": [1., 2., 3.]}).to_parquet(entry.path)
    summary = repout / "summary/timeseries.parquet"
    summary.parent.mkdir()
    pd.DataFrame({"time_ps": [0., 1., 2.]}).to_parquet(summary)
    (root / "resolved_config.yaml").write_text(yaml.safe_dump(cfg))
    marker = root / ".state" / (_replicate_state_prefix(rep) + "-" + entry.checkpoint_key + ".json")
    marker.parent.mkdir()
    marker.write_text(json.dumps({"status": "complete"}))
    return doc, cfg, root, rep, summary


def _row(doc, base, root):
    return next(r for r in inspect_results_directory(doc, base, root) if r["analysis"] == "sasa")
