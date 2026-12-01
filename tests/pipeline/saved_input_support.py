"""Tests for saved input support."""
import json
from shutil import copyfile
import pytest


@pytest.fixture(scope="session")
def saved_input_tables(tmp_path_factory):
    """Write deterministic numerical inputs once; no provenance is shared."""
    import pandas as pd

    folder = tmp_path_factory.mktemp("saved-input-tables")
    sasa = folder / "sasa.parquet"
    summary = folder / "summary.parquet"
    pd.DataFrame({"time_ps": [0., 1., 2.], "topology_residue_index": [0, 0, 0], "residue": ["A:ALA1"] * 3,
                  "sasa_nm2": [1., 2., 3.]}).to_parquet(sasa)
    pd.DataFrame({"time_ps": [0., 1., 2.]}).to_parquet(summary)
    return sasa, summary


@pytest.fixture
def saved_project(tmp_path, saved_input_tables):
    return build_saved_project(tmp_path, saved_input_tables)


def build_saved_project(tmp_path, tables):
    import yaml

    from mdscope.config import iter_replicates, resolve_config
    from mdscope.pipeline.runner import _replicate_state_prefix
    from mdscope.registry import analysis_output_plan
    from mdscope.studio.model import new_document

    doc = new_document()
    doc["analyses"]["sasa"] = {"enabled": True}
    cfg = resolve_config(doc, base=tmp_path)
    root = tmp_path / "saved"
    rep = next(iter(iter_replicates(cfg, tmp_path / "analysis.yaml")))
    repout = root / rep.system / rep.label
    entry = next(iter(analysis_output_plan(cfg, repout)))
    entry.path.parent.mkdir(parents=True)
    copyfile(tables[0], entry.path)
    summary = repout / "summary/timeseries.parquet"
    summary.parent.mkdir()
    copyfile(tables[1], summary)
    (root / "resolved_config.yaml").write_text(yaml.safe_dump(cfg))
    marker = root / ".state" / (_replicate_state_prefix(rep) + "-" + entry.checkpoint_key + ".json")
    marker.parent.mkdir()
    marker.write_text(json.dumps({"status": "complete"}))
    return doc, cfg, root, rep, summary


def _row(doc, base, root):
    from mdscope.studio.model import inspect_results_directory

    return next(r for r in inspect_results_directory(doc, base, root) if r["analysis"] == "sasa")
