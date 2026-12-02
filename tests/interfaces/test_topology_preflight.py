"""Shared backend contracts retained after YAML authoring replacement."""
import pytest
import yaml
from tests.config_support import topology_preflight


def test_topology_preflight_real_counts_no_trajectory_read(project):
    path, root = project("yaml_topology")
    doc = yaml.safe_load(path.read_text())
    doc["systems"]["tiny"]["replicates"][0]["trajectory"] = "missing.xtc"
    doc["selections"]["groups"] = {"ca": {"selection": "protein and name CA"}}
    counts = topology_preflight(doc, path.parent)
    details = counts["tiny"]["groups"]["ca"]["measurement"]
    assert details["atoms"] > 0
    assert details["residues"] == details["atoms"]
    assert details["first_atoms"][0]["name"] == "CA"
    assert details["residue_labels"]
    assert not root.exists()
    for selection in ("resname NOTHING", "this is invalid syntax"):
        doc["selections"]["groups"]["ca"]["selection"] = selection
        with pytest.raises(ValueError):
            topology_preflight(doc, path.parent)
