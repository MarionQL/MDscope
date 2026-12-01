"""Shared scientific definitions and independent measurement selection."""

from ..contracts.outputs import MECHANISM_ANALYSES
from .defaults import MECHANISM_DEFAULTS, merge
from .runs import analysis_spec


def mechanism_names(cfg):
    return tuple(name for name in MECHANISM_ANALYSES
                 if analysis_spec(cfg, name).get("enabled", False))


def mechanism_settings(cfg, name=None):
    """Effective selections/options; shared definitions never enable an analysis."""
    common = merge(MECHANISM_DEFAULTS, cfg.get("selections", {}).get("mechanisms", {}))
    if name is not None:
        common = merge(common, analysis_spec(cfg, name))
    if common.get("glycan_definition"):
        from ..core.glycans import glycan_definition
        common["hs_auto"] = {"enabled": True, **glycan_definition(
            cfg.get("selections", {}).get("glycans", {}), common["glycan_definition"])}
    active = set(mechanism_names(cfg))
    common["enabled"] = bool(active)
    common["residue_occlusion"] = "residue_environment" in active
    common["interprotomer_contacts"] = "protein_interface" in active
    common["motif_lipid_residence"] = "molecular_contacts" in active
    return common


def measurement_identity(cfg, name):
    """Only scientific inputs consumed by this owner, including shared dependencies."""
    from ..contracts.outputs import MECHANISM_OPTIONS
    spec = mechanism_settings(cfg, name)
    result = {key: spec.get(key) for key in sorted(MECHANISM_OPTIONS[name])}
    if name == "local_membrane" and (spec.get("local_order") or {}).get("enabled"):
        order = cfg.get("analyses", {}).get("membrane_order", {})
        result["tail_naming"] = {key: order.get(key) for key in ("tails", "lipid_overrides", "tail_preset")}
    return result


def cohort_comparisons_requested(spec):
    """Explicit molecular cohort comparison request."""
    return bool(spec.get("cohorts"))
