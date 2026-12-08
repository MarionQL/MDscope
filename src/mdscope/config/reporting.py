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


def saved_figure_requests(spec):
    """Resolve exact display selections, including physical coordinates."""
    from math import isfinite

    from ..contracts.reporting import SavedFigureRequest

    requests = []
    for item in spec.get("figures", ()):
        if not isinstance(item, dict) or set(item) - {"measurement", "family", "slices", "history", "category_order"}:
            raise ValueError("Unknown saved figure option")
        family = item.get("family")
        if family not in {"categorical", "profile", "pairwise"}:
            raise ValueError("Choose a saved categorical, profile or pairwise figure")
        key = MeasurementKey(**item["measurement"])
        if any(not isinstance(part, str) or not part for part in (key.estimator_id, key.run_id, key.scientific_id)):
            raise ValueError("A saved figure needs a complete measurement key")
        slices = []
        for position in item.get("slices", ()):
            if (not isinstance(position, dict) or set(position) != {"axis", "at"}
                    or position["axis"] not in ("x", "y", "z")
                    or type(position["at"]) not in (int, float) or not isfinite(position["at"])):
                raise ValueError("A physical slice needs an axis and finite coordinate")
            slices.append((position["axis"], float(position["at"])))
        categories = tuple(tuple(group) for group in item.get("category_order", ()))
        if any(not group or any(not isinstance(member, str) or not member for member in group) for group in categories):
            raise ValueError("Category order requires exact group identities")
        history = item.get("history", False)
        if (type(history) is not bool or len(set(slices)) != len(slices) or len(set(categories)) != len(categories)
                or ((slices or history) and family != "profile") or (categories and family != "categorical")):
            raise ValueError("Incompatible or duplicated saved figure selection")
        requests.append(SavedFigureRequest(key, family, tuple(slices), history, categories))
    if not requests or len(set(requests)) != len(requests):
        raise ValueError("Select unique saved figure compositions")
    return tuple(requests)
