"""Static output descriptors stay authoritative across registry and producers (#260)."""
import ast
import subprocess
import sys
from pathlib import Path

import pytest

from mdscope.contracts.outputs import (
    FUSED_OUTPUTS,
    OUTPUT_DESCRIPTORS,
    RUN_SCOPED_OUTPUTS,
)
from mdscope.registry import FusedOutput, artifact_schema, fused_output, required_artifacts


def test_each_persisted_output_has_one_descriptor():
    assert set(OUTPUT_DESCRIPTORS) == set(FUSED_OUTPUTS) | set(RUN_SCOPED_OUTPUTS)
    assert all(name == descriptor.name for name, descriptor in OUTPUT_DESCRIPTORS.items())
    assert all(descriptor.primary_path or descriptor.named_run
               for descriptor in OUTPUT_DESCRIPTORS.values())
    assert FUSED_OUTPUTS["lipid_enrichment"] == "extensions/lipid_footprint/timeseries.parquet"
    assert FUSED_OUTPUTS["helix_geometry"] == "extensions/helix_geometry/timeseries.parquet"
    assert RUN_SCOPED_OUTPUTS["sasa"] == ("profiles/sasa", "residue_sasa.parquet")
    assert RUN_SCOPED_OUTPUTS["residue_membrane_distance"] == (
        "profiles/residue_membrane_distance", "distance_matrix_A.npy"
    )


@pytest.mark.parametrize("name,companions", [
    ("membrane_order", ("site_mapping.parquet", "profile_index.parquet")),
    ("lipid_contacts", ("matrix.parquet", "selection_audit.json")),
    ("solvation", ("rdf.parquet", "target_residues.parquet", "metadata.json",
                   "species_timeseries.parquet", "target_summary.parquet",
                   "shell_candidates.parquet")),
    ("hydration", ("aggregate_counts.parquet", "target_metadata.parquet")),
    ("molecular_distributions", ("selection_audit.json", "lipid_density_maps.npz")),
])
def test_registry_reads_descriptor_companions(tmp_path, name, companions):
    entry = fused_output(tmp_path, name)
    cfg = {"analyses": {name: {"enabled": True}}}
    expected = (entry.path, *(entry.path.parent / item for item in companions))
    assert OUTPUT_DESCRIPTORS[name].companions == companions
    assert required_artifacts(entry, cfg) == expected


@pytest.mark.parametrize("name,filename,columns", [
    ("solvation", "counts.parquet", {"frame", "time_ps", "target_id", "n_solvent"}),
    ("hydration", "counts.parquet", {"frame", "time_ps", "compartment", "target_id", "water_count"}),
    ("hydration", "glycan_attachments.parquet", {"chain", "protein_atom_index", "n_sugars"}),
    ("membrane_order", "site_mapping.parquet", {"resname", "tail", "carbon_position", "atom_name"}),
    ("lipid_contacts", "matrix.parquet", {"leaflet", "species_a", "species_b", "enrichment"}),
    ("molecular_distributions", "lipid_density_maps.npz", None),
])
def test_descriptor_schema_is_registry_schema(tmp_path, name, filename, columns):
    entry = FusedOutput(name, tmp_path / "primary.parquet")
    expected = OUTPUT_DESCRIPTORS[name].schema(tmp_path / filename)
    assert artifact_schema(entry, tmp_path / filename) == expected
    if columns is None:
        assert {"counts", "density_per_nm2", "nframes"} <= set(expected["array_keys"])
    else:
        assert columns <= set(expected["columns"])


def test_producers_use_exact_descriptor_column_contracts():
    from mdscope.observables.hydration import HydrationObserver, ATTACHMENTS
    from mdscope.mechanisms.residue_occlusion import OCCLUSION_FILE
    from mdscope.observables.solvation import COUNT_COLUMNS
    from mdscope.observables.solvation_common import EPISODE_COLUMNS
    from mdscope.contracts.outputs import (
        GLYCAN_ATTACHMENTS_FILE,
        HYDRATION_COUNT_COLUMNS, RESIDUE_OCCLUSION_FILE,
        SOLVATION_COUNT_COLUMNS, SOLVATION_EPISODE_COLUMNS,
    )
    assert HydrationObserver.COUNT_COLUMNS is HYDRATION_COUNT_COLUMNS
    assert COUNT_COLUMNS is SOLVATION_COUNT_COLUMNS
    assert EPISODE_COLUMNS is SOLVATION_EPISODE_COLUMNS
    assert ATTACHMENTS == GLYCAN_ATTACHMENTS_FILE
    assert OCCLUSION_FILE == RESIDUE_OCCLUSION_FILE


def test_contract_module_is_dependency_free():
    """Static output metadata must not import MDAnalysis or a higher mdscope layer."""
    path = Path(__file__).resolve().parents[2] / "src/mdscope/contracts/outputs.py"
    module = ast.parse(path.read_text(encoding="utf-8"))
    imports = [node for node in ast.walk(module) if isinstance(node, (ast.Import, ast.ImportFrom))]
    # Typed evidence refers to the peer estimator contract only for typing.
    allowed_types = {node for block in module.body if isinstance(block, ast.If)
                     and isinstance(block.test, ast.Name) and block.test.id == "TYPE_CHECKING"
                     for node in block.body if isinstance(node, ast.ImportFrom)
                     and node.level == 1 and node.module == "measurements"}
    assert not any(isinstance(node, ast.ImportFrom) and node.level and node not in allowed_types
                   for node in imports)
    assert not any(isinstance(node, ast.Import) and
                   any(alias.name.startswith(("mdscope", "MDAnalysis", "pyarrow"))
                       for alias in node.names) for node in imports)
    code = ("import sys; from mdscope.contracts.outputs import OUTPUT_DESCRIPTORS; "
            "assert 'mdscope.registry' not in sys.modules; "
            "assert 'mdscope.observables.hydration' not in sys.modules; "
            "assert 'mdscope.observables.solvation' not in sys.modules")
    result = subprocess.run([sys.executable, "-c", code], text=True,
                            capture_output=True, timeout=45, check=False)
    assert result.returncode == 0, result.stderr


def test_named_run_output_identity_still_matches_historical_paths(tmp_path):
    assert fused_output(tmp_path, "sasa", run_id="default").path == (
        tmp_path / "profiles/sasa/residue_sasa.parquet")
    assert fused_output(tmp_path, "sasa", run_id="named").path == (
        tmp_path / "profiles/sasa/named/residue_sasa.parquet")
    assert fused_output(tmp_path, "residue_membrane_distance", run_id="default").path == (
        tmp_path / "profiles/residue_membrane_distance/default/distance_matrix_A.npy")


def test_frame_evidence_roles_keep_their_own_units_types_and_domains():
    from dataclasses import replace

    import numpy as np

    from mdscope.contracts.measurements import MeasurementKey, estimator_definition, estimator_definitions
    from mdscope.contracts.outputs import (
        EvidenceBatch, EvidenceBinding, FrameGrid, validate_evidence_batch,
    )

    # Every required role either has one declared frame contract or is rejected explicitly.
    declared = {}
    for definition in estimator_definitions():
        for role in definition.required_evidence_roles:
            try:
                declared[role] = definition.evidence_role(role)
            except ValueError as exc:
                assert "no declared frame contract" in str(exc)
    assert {"pair_presence", "pair_eligibility", "projected_area", "eligible_lipid_count"} <= set(declared)
    # A frame indicator or count is not the estimator's published fraction or ratio.
    assert estimator_definition("contact_occupancy").units == "Fraction"
    assert declared["pair_presence"].unit == "indicator" and declared["pair_presence"].kinds == "biu"
    assert estimator_definition("area_per_lipid").units == "Å²"
    assert declared["eligible_lipid_count"].unit == "lipids" and declared["eligible_lipid_count"].kinds == "iu"
    with pytest.raises(ValueError, match="not required by area_per_lipid"):
        estimator_definition("area_per_lipid").evidence_role("pair_presence")

    def batch(estimator, role, unit, values, axes=("leaflet",)):
        key = MeasurementKey(estimator, "fixture", "f" * 64)
        grid = FrameGrid(("p", "s", "r"), np.arange(2), np.arange(2), np.array([0., 1.]),
                         np.ones(2, dtype=bool), "d" * 64, "source", "periodic")
        state = np.zeros((2, 1), dtype=np.uint8)
        binding = EvidenceBinding(key, "a" * 64, "b" * 64, "c" * 64, True, axes)
        return EvidenceBatch(binding, grid, role, unit, (("upper",) * len(axes),), values, state, state == 0)

    apl = estimator_definition("area_per_lipid")
    area = batch("area_per_lipid", "projected_area", "Å²", np.array([[60.], [61.]]))
    count = batch("area_per_lipid", "eligible_lipid_count", "lipids", np.array([[1], [1]]))
    validate_evidence_batch(area, apl)
    validate_evidence_batch(count, apl)
    occupancy = estimator_definition("contact_occupancy")
    presence = batch("contact_occupancy", "pair_presence", "indicator",
                     np.array([[0], [1]], dtype=np.uint8), ("reference", "partner"))
    presence = replace(presence, groups=(("chain-A:7", "lipid"),))
    validate_evidence_batch(presence, occupancy)
    for bad, definition, reason in (
        (replace(count, unit="Å²"), apl, "'eligible_lipid_count' requires"),
        (replace(count, values=np.array([[1.], [1.]])), apl, "'eligible_lipid_count' requires"),
        (replace(count, values=np.array([[1], [0]])), apl, "positive observed"),
        (replace(area, unit="nm²"), apl, "'projected_area' requires"),
        (replace(presence, unit="Fraction"), occupancy, "'pair_presence' requires"),
        (replace(presence, values=np.array([[0.], [1.]])), occupancy, "'pair_presence' requires"),
        (replace(presence, values=np.array([[0], [2]], dtype=np.uint8)), occupancy, "binary observed"),
    ):
        with pytest.raises(ValueError, match=reason):
            validate_evidence_batch(bad, definition)
    endpoint = batch("endpoint_distance", "vector_reduce", "Å", np.array([[1.], [2.]]), ("endpoint_pair",))
    with pytest.raises(ValueError, match="no declared frame contract.*_EVIDENCE_ROLES"):
        validate_evidence_batch(endpoint, estimator_definition("endpoint_distance"))
