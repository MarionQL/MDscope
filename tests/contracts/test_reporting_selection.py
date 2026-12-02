"""The accepted catalog is available without loading renderers or saved data."""

import subprocess
import sys

import pytest

from mdscope.contracts.reporting import COMPOSITION_BINDINGS, validate_composition_ids


def test_accepted_catalog_remains_exact_and_lightweight():
    assert len(COMPOSITION_BINDINGS) == 69
    subprocess.run([sys.executable, "-c", """
import sys
from mdscope.contracts.reporting import COMPOSITION_BINDINGS
assert len(COMPOSITION_BINDINGS) == 69
assert 'matplotlib' not in sys.modules
assert 'MDAnalysis' not in sys.modules
assert 'mdscope.reporting.catalog' not in sys.modules
"""], check=True)


def test_empty_exact_selection_and_obsolete_ids():
    validate_composition_ids([])
    validate_composition_ids(None)
    validate_composition_ids(["rmsd.distribution_effects"])
    with pytest.raises(ValueError, match="obsolete"):
        validate_composition_ids(["time_series:rmsd_A:timeseries"])
    with pytest.raises(ValueError, match="duplicate"):
        validate_composition_ids(["rmsd.distribution_effects"] * 2)


def test_renderer_bindings_derive_from_one_contract():
    from mdscope.reporting.catalog import COMPOSITIONS

    assert set(COMPOSITIONS) == set(COMPOSITION_BINDINGS)
    for identifier, callback in COMPOSITIONS.items():
        module, function, arguments, *_metadata = COMPOSITION_BINDINGS[identifier]
        assert (callback.func.__module__, callback.func.__name__, callback.keywords) == (
            module, function, arguments)


def test_subject_selection_and_overview_default_preserve_empty():
    from mdscope.contracts.reporting import composition_descriptor, resolve_reporting_selection

    assert resolve_reporting_selection({"enabled": True, "include": [], "subjects": ["rmsd"]}) == []
    assert resolve_reporting_selection({"enabled": False, "include": ["rmsd.temporal"]}) == []
    assert resolve_reporting_selection({"enabled": True, "subjects": []}) == []
    ids = resolve_reporting_selection({"enabled": True, "subjects": ["rmsd"]})
    assert ids == ["rmsd.distribution_effects"]
    assert resolve_reporting_selection({"enabled": True, "include": ["rmsd.temporal"],
                                        "subjects": []}) == ["rmsd.temporal"]
    assert all(composition_descriptor(identifier)["collection"] == "overview"
               for identifier in resolve_reporting_selection({"enabled": True}))
    with pytest.raises(ValueError, match="subjects"):
        resolve_reporting_selection({"enabled": True, "subjects": ["time_series"]})


def test_explicit_composition_metadata_describes_saved_views():
    from mdscope.contracts.reporting import composition_descriptor

    for identifier in COMPOSITION_BINDINGS:
        descriptor = composition_descriptor(identifier)
        assert descriptor["kind"] in {"temporal", "spatial", "matrix", "profile",
                                      "distribution", "interval", "joint", "diagnostic"}
        assert descriptor["views"]
        assert descriptor["collection"] in {"overview", "details", "quality_control"}
    assert composition_descriptor("protein_interface.contact_atlas")["kind"] == "profile"
    assert composition_descriptor("residue_membrane_distance.temporal_matrix")["kind"] == "matrix"
    assert composition_descriptor("potassium_bridge_audit.coordination_rdf")["kind"] == "profile"
    assert composition_descriptor("quality_control.autocorrelation")["collection"] == "quality_control"
    assert composition_descriptor("membrane.single_origin_diffusion")["views"] == ["replica"]
    assert composition_descriptor("membrane.single_origin_diffusion")["collection"] == "details"


def test_full_mechanisms_requests_all_applicable_saved_compositions():
    from pathlib import Path

    from mdscope.config import load_config
    from mdscope.config.reporting import publication_plan

    cfg = load_config(Path(__file__).resolve().parents[2] /
                      "synd4_full_mechanisms.yaml", check_paths=False)
    plan = publication_plan(cfg)
    excluded = {"density_1d.snapshot", "ligand_contacts.residue_atlas",
                "ligand_contacts.atom_atlas"}
    assert set(plan["figure_ids"]) == set(COMPOSITION_BINDINGS) - excluded
    assert len(plan["figure_ids"]) == 66
    assert len(plan["table_analyses"]) == 27
    assert "evidence" in plan["table_analyses"]
    assert {"sasa", "rmsf", "membrane_order", "solvation"} <= set(plan["table_analyses"])
    assert plan["reports"] == ["scientific", "quality_control"]
