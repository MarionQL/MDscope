"""Configuration-only SDC4 compatibility preset and independent measurement selection."""
from copy import deepcopy

from ..contracts.outputs import MECHANISM_ANALYSES
from .defaults import DEFAULTS, merge
from .runs import analysis_spec


def mechanism_names(cfg):
    independent = tuple(name for name in MECHANISM_ANALYSES
                        if analysis_spec(cfg, name).get("enabled", False))
    if independent or "mechanisms" in cfg.get("selections", {}):
        return independent
    old = analysis_spec(cfg, "sdc4_mechanisms")
    if not old.get("enabled", False):
        return ()
    return tuple(name for name in MECHANISM_ANALYSES
                 if name != "residue_environment" or old.get("residue_occlusion"))


def legacy_mechanisms(cfg):
    return ("mechanisms" not in cfg.get("selections", {})
            and not any(analysis_spec(cfg, name).get("enabled", False)
                        for name in MECHANISM_ANALYSES))


def mechanism_settings(cfg, name=None):
    """Effective selections/options; definitions never enable an analysis."""
    old = analysis_spec(cfg, "sdc4_mechanisms")
    if legacy_mechanisms(cfg):
        result = deepcopy(old)
        if result.get("ceramide_scaffold_pooling"):
            result.setdefault("cohorts", {"GM1a+BGAL": ["GM1a", "BGAL"], "CER160": ["CER160"]})
            result.setdefault("cohort_moieties", ["ceramide_head", "ceramide_tail"])
        return result
    common = merge(DEFAULTS["analyses"]["sdc4_mechanisms"], {
        "motifs": {}, "require_motifs": False, "helix_motif_pattern": None, "motif_roles": {},
    })
    # Explicit-empty motif definitions must stay empty (merge is recursive).
    common["motifs"] = {}
    common = merge(common, cfg.get("selections", {}).get("mechanisms", {}))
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
    """Explicit generic cohorts or the public legacy SDC4 preset request."""
    return bool(spec.get("cohorts") or spec.get("ceramide_scaffold_pooling"))
