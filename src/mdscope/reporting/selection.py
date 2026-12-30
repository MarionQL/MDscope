"""Choose the figures of one publication from its overrides and the saved result shape of each measurement.

Every measurement in a statistics generation gets a decision: the figures
drawn for it, or why none is. A measurement named under
``publication.figures`` takes exactly its overrides (``enabled: false``
omits it). Otherwise, unless ``baseline`` is false, it takes its baseline
figure: the first composition, in the order below, that its saved records
actually support (each candidate is planned on the records, never assumed):

1. ``structural_profile`` for RMSF, SASA and matched burial;
2. ``scalar_forest`` when every record is one value per group. Records that
   carry the pair occupancy screen never take it, because only the saved
   views below draw the screen; estimates on pair presence, and the episodes
   derived from them, reach it only after those views;
3. ``pair_atlas`` when the records hold exact pair identities;
4. ``sequence_profile`` for residue-indexed profiles;
5. ``category_estimates`` for discrete groups;
6. the default profile composition of the saved coordinate axis
   (``ordered_profile``, ``spatial_map``).

Temporal histories (single-origin MSD, and any ``history`` view) are
supplementary and never a baseline; 3D maps need explicit slices. No
estimator saves atom-indexed groups, so no atom-level output can become a
baseline. Records are never removed from the exact export, whatever the
figure decision.
"""

from collections import defaultdict
from dataclasses import asdict, dataclass, replace

from ..config.reporting import saved_figure_request
from ..contracts.measurements import MeasurementKey, estimator_definition
from ..contracts.reporting import COMPOSITIONS, SavedFigureRequest
from ..errors import ResourceRefusal
from .prepare import plan_saved_figures
from .profiles import plan_structural_figures

# Evidence roles of estimates on exact pairs, whose pair and sequence views precede a scalar forest.
SCREENED_ROLES = frozenset({"pair_presence", "replica_risk_curve"})
# Estimators whose saved results are temporal views, published only on request.
SUPPLEMENTARY = {"single_origin_msd": "A single-origin MSD is a replica time history (supplementary); request it "
                                      "with publication.figures.<path>: {history: true}"}


@dataclass(frozen=True)
class Selection:
    """What each renderer route draws, and one decision per saved measurement."""

    scalar: dict
    structural: dict
    saved: tuple[SavedFigureRequest, ...]
    decisions: tuple[dict, ...]


def scalar_shaped(key, item):
    """One value per exact group: what a scalar forest can draw."""
    measurement, _, coordinate = key
    return (not coordinate or measurement.estimator_id == "minimum_distance_proximity") and "pair_features" not in item


def _saved_plans(request, subset, systems):
    """Eligible saved plans of one request on these records, or the planner's refusal reason."""
    try:
        plans = list(plan_saved_figures(subset, systems, (request,)))
    except ValueError as exc:
        return (), str(exc)
    eligible = tuple(plan for plan in plans if plan.eligible)
    reasons = sorted({plan.eligibility_reason for plan in plans if not plan.eligible})
    return eligible, "; ".join(reasons) or "No saved figure plan"


def _baseline(measurement, subset, systems, screened):
    """The baseline route of one measurement's saved records: ``(route, saved request | None, None)`` or a reason."""
    definition = estimator_definition(measurement.estimator_id)
    if definition.id in SUPPLEMENTARY:
        return None, None, SUPPLEMENTARY[definition.id]
    families = definition.allowed_figure_families
    reasons = []
    if measurement.estimator_id in COMPOSITIONS["structural_profile"].estimators:
        try:
            list(plan_structural_figures(subset, systems))
            return "structural", None, None
        except ValueError as exc:
            reasons.append(f"structural_profile: {exc}")
    # Any request without a union axis is screened, whatever its estimator's roles, and only saved plans draw
    # the screen. Estimates on pair presence try their pair and sequence views first even without one.
    if "scalar" in families and screened(subset):
        families = tuple(family for family in families if family != "scalar")
        reasons.append("scalar_forest: the records carry the pair occupancy screen")
    pair_first = bool(set(definition.required_evidence_roles) & SCREENED_ROLES)
    candidates = [] if pair_first or "scalar" not in families else ["scalar"]
    if "pairwise" in families:
        candidates.append("pairwise")
    if "profile" in families and "residue" in definition.group_axes:
        candidates.append("profile")
    candidates += [family for family in ("scalar", "categorical", "profile")
                   if family in families and family not in candidates]
    for family in candidates:
        if family == "scalar":
            if all(scalar_shaped(key, item) for key, item in subset.items()):
                return "scalar", None, None
            reasons.append("scalar_forest: the records are not one value per group")
            continue
        request = SavedFigureRequest(measurement, family)
        plans, reason = _saved_plans(request, subset, systems)
        if plans and not any(plan.geometry == "history" for plan in plans):
            return "saved", replace(request, composition=plans[0].composition), None
        reasons.append(f"{family}: {reason}")
    return None, None, "; ".join(reasons) or "No composition draws these saved results"


def _override_decision(override, measurement, subset, systems, screened, scalar, structural, saved):
    """The status, reason and composition of one ``publication.figures`` entry; a selected one is routed."""
    if override.get("enabled", True) is False:
        return "skipped", "Disabled by publication.figures", None
    route = _route(override)
    if route is None:
        try:
            route, request, reason = _baseline(measurement, subset, systems, screened)
        except ResourceRefusal as exc:
            return "skipped", f"Over the memory allowance: {exc}", None
        if route is None:
            return "unsupported", reason, None
    elif route == "saved":
        request = saved_figure_request(_saved_item(override))
    else:
        request = None
    composition = override.get("composition")
    if route == "saved" and request.composition is None:
        # A family alone: record the compositions its planner chooses for these records.
        plans, _ = _saved_plans(request, subset, systems)
        composition = ", ".join(dict.fromkeys(plan.composition for plan in plans)) or None
    if route == "scalar" and not all(scalar_shaped(key, value) for key, value in subset.items()):
        return "unsupported", "scalar_forest draws one value per group; these records are not", "scalar_forest"
    _assign(route, request, subset, scalar, structural, saved)
    return "selected", "Requested by publication.figures", composition or _composition(route, request)


def select_figures(spec, inventory, systems, *, screened, context=None, paths=None):
    """Route every saved measurement to its figures and record why each is drawn or not.

    ``spec`` is the resolved ``publication`` section (``config.reporting.
    publication_config``). ``screened`` tells whether one measurement's
    saved ranges carry the pair occupancy screen (``saved_products.
    records_screened``); it is asked only for a baseline that could be a
    scalar forest, and its ``ResourceRefusal`` skips that measurement alone.
    ``context`` holds the exact configured requests: a saved
    measurement outside it is never drawn. ``paths`` names each measurement key by its configured path in the decisions.
    """
    paths = paths or {}
    by_measurement = defaultdict(dict)
    for key, item in inventory.items():
        by_measurement[key[0]][key] = item
    overrides = defaultdict(list)
    for item in spec.get("figures", ()):
        overrides[MeasurementKey(**item["measurement"])].append(item)
    scalar, structural, saved, decisions = {}, {}, [], []

    def decide(measurement, status, reason=None, composition=None):
        decisions.append({"measurement": asdict(measurement),
                          "path": paths.get(measurement, f"{measurement.estimator_id}/{measurement.run_id}"),
                          "status": status, "composition": composition, "reason": reason})

    for measurement, item in overrides.items():
        if measurement not in by_measurement:
            # An explicitly requested saved figure keeps the planner's own unavailable plan and reason.
            saved.extend(saved_figure_request(_saved_item(override)) for override in item
                         if override.get("enabled", True) and _route(override) == "saved")
            decide(measurement, "unsupported", "The statistics generation has no records of this measurement")
    for measurement in sorted(by_measurement, key=lambda key: (paths.get(key, ""), repr(key))):
        subset = by_measurement[measurement]
        if context is not None and measurement not in context:
            decide(measurement, "unsupported", "Saved scientific identity does not match an exact configured measurement")
            continue
        if measurement in overrides:
            for override in overrides[measurement]:
                decide(measurement, *_override_decision(override, measurement, subset, systems, screened,
                                                        scalar, structural, saved))
            continue
        if spec.get("baseline", True) is False:
            decide(measurement, "skipped", "publication.baseline is false and publication.figures does not name it")
            continue
        try:
            route, request, reason = _baseline(measurement, subset, systems, screened)
        except ResourceRefusal as exc:
            decide(measurement, "skipped", f"Over the memory allowance: {exc}")
            continue
        if route is None:
            decide(measurement, "unsupported", reason)
            continue
        _assign(route, request, subset, scalar, structural, saved)
        decide(measurement, "selected", "Baseline figure of its saved result shape", _composition(route, request))
    if len(set(saved)) != len(saved):
        raise ValueError("Select unique saved figure compositions")
    return Selection(scalar, structural, tuple(saved), tuple(decisions))


def dispositions(decisions, figures):
    """The final disposition of every decision, once its figures are rendered.

    ``figures`` lists each planned figure as ``(measurements, composition,
    artifacts, reason, skipped)``: the measurement keys its records come from,
    its composition, the files drawn, the planner's eligibility or the
    renderer's unavailability reason when none is, and the resource refusal
    that skipped it (or ``None``). A ``selected`` decision becomes
    ``generated``, with the artifacts drawn for its measurement in its
    composition (and any of its figures skipped over budget); ``skipped``, when
    every figure that would have drawn it was over its budget; or
    ``unsupported`` with the reasons nothing was drawn. ``skipped`` and
    ``unsupported`` decisions stand.
    """
    final = []
    for decision in decisions:
        if decision["status"] != "selected":
            final.append(decision)
            continue
        measurement = MeasurementKey(**decision["measurement"])
        named = set((decision["composition"] or "").split(", ")) - {""}
        mine = [figure for figure in figures if measurement in figure[0] and (not named or figure[1] in named)]
        artifacts = [name for figure in mine for name in figure[2]]
        over = sorted({figure[4] for figure in mine if figure[4]})
        if artifacts:
            final.append({**decision, "status": "generated", "artifacts": artifacts,
                          **({"skipped_figures": over} if over else {})})
        elif over:
            final.append({**decision, "status": "skipped", "reason": "Over the memory allowance: " + "; ".join(over)})
        else:
            reasons = sorted({figure[3] for figure in mine if figure[3]})
            final.append({**decision, "status": "unsupported", "reason": "; ".join(reasons) or
                          "Selected, but no figure plan drew these saved records"})
    return tuple(final)


def describe_dispositions(decisions):
    """One line per decision: ``status  path  composition  artifacts or reason``."""
    lines = []
    for item in decisions:
        detail = ", ".join(item.get("artifacts", ())) or item.get("reason") or ""
        if item.get("skipped_figures"):  # a figure left out over the allowance is reported, never silent
            detail += "; skipped: " + "; ".join(item["skipped_figures"])
        lines.append(f"{item['status']:<11} {item['path']}  {item.get('composition') or '-'}  {detail}")
    return lines


def _route(override):
    if override.get("composition"):
        return COMPOSITIONS[override["composition"]].route
    family = override.get("family")
    return None if family is None else "scalar" if family == "scalar" else "saved"


def _saved_item(override):
    return {key: value for key, value in override.items() if key not in {"path", "enabled"}}


def _composition(route, request):
    if route == "scalar":
        return "scalar_forest"
    if route == "structural":
        return "structural_profile"
    return request.composition


def _assign(route, request, subset, scalar, structural, saved):
    if route == "scalar":
        scalar.update(subset)
    elif route == "structural":
        structural.update(subset)
    else:
        saved.append(request)
