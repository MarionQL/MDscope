"""The committed Syndecan-4 study configurations against the current schema, without their cluster inputs."""

from pathlib import Path

import pytest
import yaml
from jsonschema import Draft202012Validator

from mdscope import cli
from mdscope.config import load_config, resolve_config
from mdscope.config.options import json_schema

STUDY = Path(__file__).resolve().parents[1] / "studies" / "syndecan4"
SHARED = ("frames", "leaflet_cohort", "populations")


def study(name):
    path = STUDY / f"{name}.yaml"
    return yaml.safe_load(path.read_text(encoding="utf-8")), load_config(path, check_paths=False)


@pytest.mark.parametrize("name", ["membrane", "protein"])
def test_study_validates_resolves_and_publishes(name):
    raw, loaded = study(name)
    Draft202012Validator(json_schema()).validate(raw)
    requests = resolve_config(loaded)
    cli.publication(loaded, requests)
    assert all(len(system["replicas"]) == 3 for system in loaded["systems"].values())


def test_protein_study_repeats_the_membrane_study_inputs():
    membrane, _ = study("membrane")
    protein, _ = study("protein")
    assert set(protein["systems"]) == {"sdc4_gl", "sdc4_nogl"}
    assert all(protein["systems"][name] == membrane["systems"][name] for name in protein["systems"])
    assert all(protein[key] == membrane[key] for key in SHARED)


def test_membrane_study_design():
    raw, loaded = study("membrane")
    assert set(raw["systems"]) == {"sdc4_gl", "sdc4_nogl", "membrane_gl", "membrane_nogl"}
    # Without glycolipids, the ceramide is kept: free CER160 replaces GM1a and GalCer one for one.
    gl, nogl = (raw["systems"][name]["composition"] for name in ("sdc4_gl", "sdc4_nogl"))
    assert gl["GM1a"] + gl["BGAL"] == nogl["CER160"] > 0 and gl["CER160"] == nogl["GM1a"] == nogl["BGAL"] == 0
    assert raw["systems"]["membrane_nogl"]["composition"] == {"GM1a": 0, "BGAL": 0}
    estimators = {request.key.estimator_id for request in resolve_config(loaded)}
    assert {"multi_origin_msd", "single_origin_msd"} <= estimators
    # No fit window is qualified yet: diffusion stays configured but disabled.
    assert "diffusion_coefficient" not in estimators
    assert all(run["enabled"] is False for run in raw["analyses"]["displacement"]["diffusion_coefficient"].values())
    contrasts = raw["statistics"]["contrasts"].values()
    assert sorted(map(tuple, contrasts)) == sorted([
        ("membrane_gl", "sdc4_gl"), ("membrane_nogl", "sdc4_nogl"),
        ("sdc4_nogl", "sdc4_gl"), ("membrane_nogl", "membrane_gl")])


def test_sdc4_owner_supplied_trajectory_locations():
    """Lock the owner-approved SDC4 source-file paths into both study configurations.

    These are user-supplied whole-trajectory filenames, not evidence that their native
    frame cadence, preprocessing provenance or atom ordering has been validated.
    """
    membrane, _ = study("membrane")
    protein, _ = study("protein")
    prefix = "/projects/bevanlab/students/marionlopresti/hepsulf_MD"
    expected = {
        "sdc4_gl": (f"{prefix}/synd4_carbmemb/MDrun/rep1/step7_production.tpr",
                    f"{prefix}/synd4_carbmemb/final_traj/system-whole-rep{{i}}.xtc"),
        "sdc4_nogl": (f"{prefix}/synd4_new_final/prod/step7_production.tpr",
                      f"{prefix}/synd4_new_final/final_traj/system-whole-rep{{i}}.xtc"),
    }
    for config in (membrane, protein):
        for system, (topology, trajectory) in expected.items():
            assert config["systems"][system]["topology"] == topology
            for i in range(1, 4):
                assert config["systems"][system]["replicas"][f"rep{i}"]["trajectory"] == trajectory.format(i=i)
