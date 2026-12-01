"""Validation rules for sdc4 configuration."""

from ..mechanisms import mechanism_settings, legacy_mechanisms, mechanism_names
import numpy as np
from ...core.glycans import validate_glycan_spec
from ..runs import analysis_runs, _validate_path_component, analysis_enabled


def validate_sdc4(cfg):
    old = cfg.get("analyses", {}).get("sdc4_mechanisms", {})
    if old.get("enabled") and not legacy_mechanisms(cfg):
        raise ValueError("Use the legacy sdc4_mechanisms preset OR independent mechanism analyses; migrate shared definitions to selections.mechanisms before selecting independent analyses")
    if not legacy_mechanisms(cfg):
        validate_independent_mechanisms(cfg)
        return
    mechanisms = mechanism_settings(cfg)
    sugar_cutoff = mechanisms.get("hs_sugar_water_cutoff_A")
    if sugar_cutoff is not None and (
            not mechanisms.get("enabled") or not (mechanisms.get("hs_auto") or {}).get("enabled")
            or not mechanisms.get("water_oxygen_selection")
            or not np.isfinite(float(sugar_cutoff)) or float(sugar_cutoff) <= 0):
        raise ValueError("sdc4_mechanisms.hs_sugar_water_cutoff_A requires enabled SDC4 and hs_auto, water_oxygen_selection and a positive cutoff")
    water_cutoff = mechanisms.get("residue_water_cutoff_A")
    if water_cutoff is not None and (not mechanisms.get("residue_occlusion")
            or not mechanisms.get("water_oxygen_selection")
            or not np.isfinite(float(water_cutoff)) or float(water_cutoff) <= 0):
        raise ValueError("sdc4_mechanisms.residue_water_cutoff_A requires residue_occlusion, water_oxygen_selection and a positive cutoff")
    if not isinstance(mechanisms.get("residue_occlusion", False), bool):
        raise ValueError("sdc4_mechanisms.residue_occlusion must be a boolean")
    if type(mechanisms.get("interprotomer_contacts", False)) is not bool:
        raise ValueError("sdc4_mechanisms.interprotomer_contacts must be a boolean")
    if type(mechanisms.get("tm_local_tilt", False)) is not bool:
        raise ValueError("sdc4_mechanisms.tm_local_tilt must be a boolean")
    if type(mechanisms.get("ceramide_scaffold_pooling", False)) is not bool:
        raise ValueError("sdc4_mechanisms.ceramide_scaffold_pooling must be a boolean")
    if mechanisms.get("ceramide_scaffold_pooling") and (
            not mechanisms.get("motif_lipid_residence")
            or not {"ceramide_head", "ceramide_tail"} <= set(
                mechanisms.get("lipid_moiety_selections") or {})):
        raise ValueError("sdc4_mechanisms.ceramide_scaffold_pooling requires "
                         "motif_lipid_residence and ceramide_head/tail moieties")
    surface_sites = mechanisms.get("residue_surface_sites", {})
    if not isinstance(surface_sites, dict) or any(
            not isinstance(name, str) or not name.strip()
            or not isinstance(selection, str) or not selection.strip()
            for name, selection in surface_sites.items()):
        raise ValueError("sdc4_mechanisms.residue_surface_sites must map site names to selections")
    environment_run = mechanisms.get("environment_sasa_run")
    if mechanisms.get("enabled") and environment_run is not None:
        sasa_runs = {run.run_id: run.spec for run in analysis_runs(cfg, "sasa")}
        reference = mechanisms.get("sasa_run", "default")
        if (not isinstance(environment_run, str) or environment_run not in sasa_runs
                or sasa_runs[environment_run].get("reference_run") != reference):
            raise ValueError("sdc4_mechanisms.environment_sasa_run must reference its sasa_run")
    if mechanisms.get("enabled"):
        tm = mechanisms.get("tm_chains") or {}
        ecto = mechanisms.get("ectodomains") or {}
        hs = mechanisms.get("hs_chains") or {}
        sites = mechanisms.get("hs_attachment_sites") or {}
        if not isinstance(tm, dict) or len(tm) != 2 or set(tm) != set(ecto):
            raise ValueError("sdc4_mechanisms needs two matching tm_chains and ectodomains")
        hs_auto = mechanisms.get("hs_auto") or {}
        if hs_auto.get("enabled"):
            if hs or sites:
                raise ValueError("Use hs_auto OR explicit hs_chains/hs_attachment_sites, not both")
            validate_glycan_spec(hs_auto, "sdc4_mechanisms.hs_auto", min_residues=2)
        elif not isinstance(hs, dict) or not isinstance(sites, dict) or set(hs) != set(sites):
            raise ValueError("sdc4_mechanisms.hs_chains and hs_attachment_sites must match")
        for group in (tm, ecto, hs, sites):
            for key, selection in group.items():
                _validate_path_component(str(key), "sdc4 mechanism group")
                if not isinstance(selection, str) or not selection.strip():
                    raise ValueError("SDC4 group selections must be nonempty strings")
        if not mechanisms.get("lipid_anchors") or not mechanisms.get("lipid_contact_selection"):
            raise ValueError("sdc4_mechanisms requires lipid_anchors and lipid_contact_selection")
        if not mechanisms.get("surface_anchor_species") or not isinstance(mechanisms["surface_anchor_species"], list):
            raise ValueError("sdc4_mechanisms.surface_anchor_species must be a nonempty list")
        if (hs or hs_auto.get("enabled")) and not mechanisms.get("water_oxygen_selection"):
            raise ValueError("HS hydration requires water_oxygen_selection")
        if str(mechanisms.get("axis", "z")).lower() != "z":
            raise ValueError("sdc4_mechanisms supports z-normal membranes only")
        if float(mechanisms.get("map_extent_A", 40)) <= 0 or float(mechanisms.get("map_bin_A", 2)) <= 0:
            raise ValueError("sdc4_mechanisms map extent and bin size must be positive")
        if int(mechanisms.get("local_min_lipids", 8)) < 8:
            raise ValueError("sdc4_mechanisms.local_min_lipids must be >= 8")
        if mechanisms.get("local_order", {}).get("enabled") and not mechanisms["local_order"].get("lipid_selection"):
            raise ValueError("sdc4_mechanisms.local_order.lipid_selection is required")

def validate_potassium_bridge_audit(cfg):
    if analysis_enabled(cfg, "potassium_bridge_audit"):
        analyses = cfg["analyses"]
        solvation = analyses["solvation"]
        motif = solvation["targets"].get("motif", {}).get("acidic_patch", {})
        hs = mechanism_settings(cfg)["hs_auto"]
        if not (solvation.get("water_selection") and isinstance(motif, dict)
                and motif.get("sequence") and motif.get("selection")
                and hs.get("glycan_selection") and hs.get("attachment_selection")):
            raise ValueError("potassium_bridge_audit requires solvation water and acidic_patch "
                             "selectors and sdc4_mechanisms.hs_auto selections")


def validate_independent_mechanisms(cfg):
    """Validate only requested science; shared definitions enable nothing."""
    from ...contracts.outputs import MECHANISM_OPTIONS
    for name in mechanism_names(cfg):
        spec = mechanism_settings(cfg, name)
        for key in ("contact_cutoff_A", "hydration_cutoff_A", "ion_cutoff_A",
                    "local_radius_A", "map_extent_A", "map_bin_A"):
            if key not in MECHANISM_OPTIONS[name]:
                continue
            value = spec.get(key)
            if value is None or not np.isfinite(float(value)) or float(value) <= 0:
                raise ValueError(f"{name}.{key} must be finite and positive")
        if "axis" in MECHANISM_OPTIONS[name] and spec.get("axis", "z") != "z":
            raise ValueError(f"{name}: source-frame membrane reference currently supports z only")
        if name == "helix_geometry" and not spec.get("tm_chains"):
            raise ValueError("helix_geometry requires tm_chains selections")
        if name == "protein_interface" and len(spec.get("protein_chains") or spec.get("tm_chains") or {}) != 2:
            raise ValueError("protein_interface requires exactly two tm_chains selections")
        if name in {"glycan_conformation", "local_membrane", "molecular_contacts", "molecular_distributions"}:
            if not spec.get("lipid_anchors") or not spec.get("lipid_contact_selection"):
                raise ValueError(f"{name} requires lipid_anchors and lipid_contact_selection")
        if name == "glycan_conformation":
            if not spec.get("water_oxygen_selection"):
                raise ValueError("glycan_conformation requires water_oxygen_selection")
            if not (spec.get("hs_chains") or (spec.get("hs_auto") or {}).get("enabled")):
                raise ValueError("glycan_conformation requires explicit or covalent glycan chains")
        auto = spec.get("hs_auto") or {}
        if auto.get("enabled") and name in {"glycan_conformation", "residue_environment", "motif_environment"}:
            validate_glycan_spec(auto, f"{name}.hs_auto", min_residues=2 if name == "glycan_conformation" else 1)
            if spec.get("hs_chains") or spec.get("hs_attachment_sites"):
                raise ValueError(f"{name}: use covalent discovery OR explicit glycan chains and attachments")
        elif name in {"glycan_conformation", "residue_environment", "motif_environment"} and set(spec.get("hs_chains") or {}) != set(spec.get("hs_attachment_sites") or {}):
            raise ValueError(f"{name}: explicit glycan chains and attachments must match")
        if name in {"local_membrane", "helix_geometry", "motif_environment"} and spec.get("lipid_anchors"):
            if type(spec.get("local_min_lipids")) is not int or spec["local_min_lipids"] < 3:
                raise ValueError(f"{name}.local_min_lipids must be an integer >= 3")
        if name == "molecular_distributions" and spec.get("map_reference_direction") is not None:
            direction = np.asarray(spec["map_reference_direction"], float)
            if direction.shape != (2,) or not np.isfinite(direction).all() or np.linalg.norm(direction) <= 0:
                raise ValueError("molecular_distributions.map_reference_direction must be a finite nonzero xy vector")
        if spec.get("residue_water_cutoff_A") is not None and name == "residue_environment":
            value = float(spec["residue_water_cutoff_A"])
            if not np.isfinite(value) or value <= 0 or not spec.get("water_oxygen_selection"):
                raise ValueError("residue_environment requires a positive water cutoff and water selection")
        if name == "motif_environment" and spec.get("environment_sasa_run"):
            runs = {run.run_id: run.spec for run in analysis_runs(cfg, "sasa")}
            environment = spec["environment_sasa_run"]
            if environment not in runs or runs[environment].get("reference_run") != spec.get("sasa_run", "default"):
                raise ValueError("motif_environment.environment_sasa_run must reference its sasa_run")
        if name == "molecular_contacts" and spec.get("cohorts"):
            cohorts = spec["cohorts"]
            if not isinstance(cohorts, dict) or not all(isinstance(values, list) and values for values in cohorts.values()):
                raise ValueError("molecular_contacts.cohorts must map names to nonempty species lists")
            members = [member for values in cohorts.values() for member in values]
            if any(not isinstance(member, str) or not member for member in members):
                raise ValueError("Molecular cohort species must be nonempty strings")
            if len(set(members)) != len(members):
                raise ValueError("Molecular comparison cohorts overlap")
            moieties = spec.get("cohort_moieties")
            if not isinstance(moieties, list) or not moieties or not set(moieties) <= set(spec.get("lipid_moiety_selections") or {}):
                raise ValueError("molecular_contacts.cohort_moieties must name configured chemical moieties")
