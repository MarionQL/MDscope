"""Validation rules for independent molecular measurements and system presets."""

from ..mechanisms import mechanism_settings, mechanism_names
import numpy as np
from ...core.glycans import validate_glycan_spec
from ..runs import analysis_runs, analysis_enabled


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
                             "selectors and covalent glycan selections")


def validate_mechanisms(cfg):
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
        if name == "motif_environment" and (spec.get("motif_roles") or {}).get("proline_geometry"):
            positions = spec.get("proline_positions")
            if (not isinstance(positions, list) or not positions
                    or any(type(position) is not int or position < 0 for position in positions)
                    or len(set(positions)) != len(positions)):
                raise ValueError("motif_environment.proline_positions must explicitly list distinct nonnegative motif positions")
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
