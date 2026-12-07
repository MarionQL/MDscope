"""Resolve production reporting requests using canonical analysis activation."""
from itertools import combinations
import re

from ..contracts.measurements import MeasurementKey

from ..contracts.reporting import SCALAR_CONDITION_COLORS, composition_subject, resolve_reporting_selection
from .runs import analysis_enabled


def publication_plan(cfg):
    """Resolve the same deterministic publication request for planning and execution."""
    plots = cfg.get("plots", {})
    ids = resolve_reporting_selection(plots)
    if plots.get("include") is None:
        ids = [identifier for identifier in ids
               if identifier.split(".", 1)[0] in {"quality_control", "integrative"}
               or analysis_enabled(cfg, identifier.split(".", 1)[0])]
    tables = plots.get("tables", [])
    if not isinstance(tables, list) or any(not isinstance(owner, str) for owner in tables):
        raise ValueError("plots.tables must be a list of analysis-owned statistical tables")
    if len(set(tables)) != len(tables):
        raise ValueError("plots.tables contains duplicate owners")
    owners = set(cfg.get("analyses", {})) | {"evidence", "integrative", "coupling_screen"}
    unknown = set(tables) - owners
    if unknown:
        raise ValueError(f"Unknown statistical table owners: {sorted(unknown)}")
    if not plots.get("enabled", False):
        tables = []
    return {"figure_ids": ids, "table_analyses": tables,
            "reports": list(plots.get("reports", ["scientific", "quality_control"])),
            "comparisons": [list(pair) for pair in combinations(cfg.get("systems", {}), 2)]}


def composition_eligibility(cfg, identifier):
    """Describe known configuration prerequisites without probing saved inputs.

    A conditional result leaves scientific data admission to the saved-product
    validators; a scheduled analysis alone never proves a figure is available.
    """
    owner = composition_subject(identifier)
    if len(cfg.get("systems", {})) < 2:
        return {"availability": "unavailable_configuration",
                "reason": "Requires two configured conditions; add a second condition or select only statistical tables."}
    scheduled = owner in {"quality_control", "integrative"} or analysis_enabled(cfg, owner)
    prefix = "" if scheduled else "Analysis is not scheduled; compatible saved products may still be published. "
    return {"availability": "conditional_on_saved_data",
            "reason": prefix + "Requires completed saved statistics, a current evidence receipt and compatible saved numerical products; validated during publication."}


def scalar_publication_plan(cfg, *, section="scalar_publication"):
    """Validate configured system order, scalar membership and output formats."""
    spec = cfg[section]
    systems = {}
    for item in spec["systems"]:
        key = (item["project"], item["system"])
        if any(not isinstance(part, str) or not part for part in key) or key in systems:
            raise ValueError("Publication needs unique, fully qualified system identities")
        label, role = item.get("label", key[1]), item.get("role")
        color = SCALAR_CONDITION_COLORS.get(role, item.get("color"))
        if not isinstance(label, str) or not label or not isinstance(color, str) or not re.fullmatch(r"#[0-9a-fA-F]{6}", color):
            raise ValueError("Publication needs a display label and condition role or hex color")
        systems[key] = (label, color)
    if len(systems) < 2 or len({label for label, _ in systems.values()}) != len(systems):
        raise ValueError("Publication needs at least two systems with distinct display labels")
    formats = tuple(spec.get("formats", ("pdf", "svg")))
    if not formats or len(set(formats)) != len(formats) or set(formats) - {"pdf", "svg", "png"}:
        raise ValueError("Choose unique PDF, SVG or PNG formats")
    mode = spec.get("mode", "combined")
    if mode not in {"combined", "separate"}:
        raise ValueError("Scalar publication mode must be combined or separate")
    compositions = spec.get("compositions", {})
    if not isinstance(compositions, dict) or any(not isinstance(name, str) or not name.isidentifier()
                                                 for name in compositions):
        raise ValueError("Scalar compositions need safe unique names")
    groups = {}
    for name, selections in compositions.items():
        if not isinstance(selections, list) or not selections:
            raise ValueError("Select at least one scalar identity per composition")
        keys = []
        for key in selections:
            if isinstance(key, dict) and set(key) == {"measurement", "group", "coordinate"}:
                keys.append((MeasurementKey(**key["measurement"]), tuple(key["group"]), tuple(key["coordinate"])))
            elif (isinstance(key, (list, tuple)) and len(key) >= 3
                  and all(isinstance(part, str) and part for part in key)):
                keys.append(tuple(key))
            else:
                raise ValueError("Select an exact scalar identity or an unambiguous estimator, run and group")
        groups[name] = tuple(keys)
    return systems, groups, formats, mode
