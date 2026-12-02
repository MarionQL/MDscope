"""Independent replica-and-frame identity for saved torsion joint plots."""

import numpy as np
import pandas as pd
import pytest

from mdscope.config.defaults import DEFAULTS, merge
from mdscope.core.persistence import atomic_json, atomic_parquet
from mdscope.reporting.catalog import publish_catalog
from mdscope.reporting.catalog_audit import legacy_dispositions


@pytest.fixture
def motif_project(tmp_path):
    root = tmp_path / "project_summary/statistics"
    systems = ("film", "solution")
    population = {system: ["r1", "r2"] for system in systems}
    atomic_json(root / "manifest.json", {
        "status": "complete", "methods": {}, "families": {},
        "replica_population": population,
        "replicate_paths": [f"{system}/{replicate}"
                            for system in systems for replicate in population[system]],
    })
    for system in systems:
        for replicate in population[system]:
            folder = tmp_path / system / replicate / "extensions/motif_environment"
            atomic_parquet(tmp_path / system / replicate / "extensions/helix_geometry/timeseries.parquet",
                           pd.DataFrame({"time_ps": [0., 150., 310.],
                                         "model_ectodomain_A_height_A": [14., 18., 19.],
                                         "model_ectodomain_B_height_A": [10., 13., 15.]}))
            atomic_parquet(folder / "timeseries.parquet", pd.DataFrame({
                "time_ps": [0., 150., 310.],
                "motif_A_1_phi_deg": [-100., -80., np.nan],
                "motif_A_1_psi_deg": [90., 115., 130.],
                "motif_B_2_phi_deg": [-145., -130., -120.],
                "motif_B_2_psi_deg": [120., 100., 80.],
                "unpaired_phi_deg": [1., 2., 3.],
                "model_motif_NxIP_PROA_1_steric_occlusion_fraction": [.1, .3, .4],
                "model_motif_NxIP_PROB_2_steric_occlusion_fraction": [.5, .4, .2],
            }))
    return root, merge(DEFAULTS, {"systems": dict.fromkeys(systems, {})}), systems


def test_motif_joint_basic(motif_project, tmp_path):
    root, cfg, systems = motif_project
    identifier = "motif_environment.ramachandran"
    out = publish_catalog(cfg, root, tmp_path / "motifs", systems, [identifier], synthetic=True)
    folder = out / "motif_environment" / identifier
    assert len(list(folder.glob("*.png"))) == 1
    values = pd.read_csv(folder / "paired_torsion_values.csv")
    assert set(values.torsion_identity) == {"motif_A_1", "motif_B_2"}
    assert set(values.time_ps) == {0., 150., 310.}
    assert set(values.replicate) == {"r1", "r2"}
    assert values.phi_deg.isna().sum() == 4
    source, = legacy_dispositions(cfg, ["sdc4:film:vvhplvpl_proline_ramachandran"])
    assert source["disposition"] == "consolidated"
    assert source["replacement_candidates"] == [identifier]


def test_motif_joint_rejects_invalid_angles(motif_project, tmp_path):
    root, cfg, systems = motif_project
    source = tmp_path / "film/r1/extensions/motif_environment/timeseries.parquet"
    rows = pd.read_parquet(source)
    rows.loc[0, "motif_A_1_phi_deg"] = 361.
    atomic_parquet(source, rows)
    with pytest.raises(ValueError, match="Invalid saved motif torsion degrees"):
        publish_catalog(cfg, root, tmp_path / "bad", systems,
                        ["motif_environment.ramachandran"], synthetic=True)


def test_motif_height_basic(motif_project, tmp_path):
    root, cfg, systems = motif_project
    identifier = "motif_environment.height_occlusion_joint"
    out = publish_catalog(cfg, root, tmp_path / "height", systems[::-1], [identifier],
                          synthetic=True)
    folder = out / "motif_environment" / identifier
    assert len(list(folder.glob("*.png"))) == 1
    values = pd.read_csv(folder / "matched_frame_values.csv")
    assert set(values.chain) == {"A", "B"}
    assert set(values.time_ps) == {0., 150., 310.}
    assert set(values.system) == set(systems)
    assert (values.occlusion_fraction.between(0, 1)).all()
    old, = legacy_dispositions(cfg, ["sdc4:film:nxip_height_occlusion_joint"])
    assert old["replacement_candidates"] == [identifier]


def test_motif_height_rejects_unmatched_frame(motif_project, tmp_path):
    root, cfg, systems = motif_project
    path = tmp_path / "film/r1/extensions/helix_geometry/timeseries.parquet"
    data = pd.read_parquet(path)
    data.loc[0, "time_ps"] = data.loc[1, "time_ps"]
    atomic_parquet(path, data)
    with pytest.raises(ValueError, match="Nonmonotonic or duplicate"):
        publish_catalog(cfg, root, tmp_path / "invalid", systems,
                        ["motif_environment.height_occlusion_joint"], synthetic=True)
