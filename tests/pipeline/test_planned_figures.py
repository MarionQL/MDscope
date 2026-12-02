"""Production selection is shared by schema-only planning and Studio."""
import json
import subprocess
import sys
import yaml
import pytest

from mdscope.config import load_config, resolve_config
from mdscope.contracts.reporting import COMPOSITION_BINDINGS
from mdscope.config.reporting import publication_plan
from mdscope.planning import build_plan, authoring_catalog
from mdscope.studio.model import review


def test_exact_selection_cli_plan_and_studio_round_trip(tmp_path, project):
    path, _ = project("canonical_plan")
    raw = yaml.safe_load(path.read_text())
    raw["plots"] = {"enabled": True, "include": ["rmsd.temporal"], "tables": ["rmsd"], "reports": []}
    path.write_text(yaml.safe_dump(raw))
    cfg = load_config(path, check_paths=False)
    plan = build_plan(cfg, path)
    assert plan["reporting"]["figure_ids"] == ["rmsd.temporal"]
    assert plan["reporting"]["table_analyses"] == ["rmsd"]
    assert len(plan["reporting"]["catalog"]) == len(COMPOSITION_BINDINGS) == 69
    cli = subprocess.run([sys.executable, "-m", "mdscope.cli", "plan", str(path), "--format", "json"], check=True, capture_output=True, text=True)
    assert json.loads(cli.stdout) == plan
    exported, studio_plan = review(raw, tmp_path)
    assert yaml.safe_load(exported)["plots"] == raw["plots"]
    assert studio_plan["reporting"] == plan["reporting"]
    assert resolve_config(yaml.safe_load(exported), base=path.parent) == cfg


@pytest.mark.parametrize("obsolete", [{"presets": ["primary"]}, {"families": {}}, {"dpi": 200}, {"time_series": True}, {"include": ["time_series:rmsd_A:timeseries"]}])
def test_obsolete_reporting_options_are_rejected(obsolete):
    with pytest.raises(ValueError):
        resolve_config({"plots": obsolete})


def test_topology_free_catalog_and_authoritative_empty(project):
    path, _ = project("empty_plan")
    cfg = load_config(path, check_paths=False)
    cfg["plots"] = {"enabled": True, "include": [], "subjects": ["rmsd"], "tables": [], "reports": []}
    assert publication_plan(cfg)["figure_ids"] == []
    assert len(authoring_catalog(cfg, include_inactive=True)["figures"]["rmsd"]) == 2
