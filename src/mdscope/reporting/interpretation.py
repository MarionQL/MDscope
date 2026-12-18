"""Resolve embedded figure labels from exact request and result contracts."""

from dataclasses import dataclass
from decimal import Decimal
import json
import re

from ..config.runs import MeasurementRequest
from ..config.validation import validate_measurement_requests

_NAMES = {
    "area_per_lipid": "Molecular area per lipid",
    "composition_enrichment": "Local molecular composition enrichment",
    "contact_occupancy": "Contact occupancy",
    "coordination_count": "Unique coordinating entities",
    "correlations": "Correlation of paired observables",
    "dssp": "Secondary-structure occupancy (DSSP)",
    "event_survival_function": "Survival of sampled contact episodes",
    "restricted_mean_episode_duration": "Restricted mean episode duration (RMST)",
    "sasa": "Solvent-accessible surface area (SASA)",
    "sasa_burial": "Buried solvent-accessible surface area",
    "rmsf": "Root-mean-square fluctuation (RMSF)",
    "single_origin_msd": "Single-origin lateral mean squared displacement",
    "multi_origin_msd": "Multi-origin lateral mean squared displacement",
}
_RESIDUE = re.compile(r"([^:]+):([A-Z][A-Z0-9]{1,3}):(-?\d+[A-Za-z]?)$")
_SUPPORT = {
    "absent_population": "population absent",
    "state_absent": "state never visited",
    "state_population_absent": "label population absent",
    "outcome_absent": "outcome population absent",
    "outcome_invalid": "in-state outcome invalid",
    "outcome_missing": "in-state outcome missing",
    "label_missing": "state labels missing",
    "empty_risk_set": "no episode with an observed onset",
    "horizon_unsupported": "restriction horizon unsupported",
    "no_observed_samples": "no observed samples",
    "incomplete_support": "incomplete replica support",
    "invalid_denominator": "invalid denominator",
    "missing_observation": "missing observation",
}
def confidence_label(level):
    """Express the recorded level as a percentage without whole-percent rounding."""
    return f"{(Decimal(str(level)) * 100).normalize():f}%"


def quantity(estimator):
    return _NAMES.get(estimator, estimator.replace("_", " ").capitalize())


def biological_label(identity):
    """Display the canonical residue identity without changing its exact key."""
    if match := _RESIDUE.fullmatch(identity):
        chain, name, position = match.groups()
        return f"{name.title()} {position} (chain {chain})"
    return identity


def group_label(key, group):
    labels = tuple(biological_label(part) for part in group)
    if key.estimator_id == "composition_enrichment" and len(labels) >= 2 and labels[1] == "contact":
        return " · ".join((labels[0], "contact shell", *labels[2:]))
    return " · ".join(labels)


def support_label(status):
    return _SUPPORT.get(status, status.replace("_", " "))


def unavailable_reason(row):
    if not row:
        return "row omitted"
    if row.value is not None:
        return None
    for support in (row.conditional_support, row.episode_support):
        if support is not None and support.status not in {"supported", "unavailable"}:
            return support_label(support.status)
    return support_label(row.observation_status.name.lower())


def admitted_context(requests, budget_bytes):
    """Accept canonical requests by exact scientific fingerprint, including parents."""
    context = {}
    charge = 0
    if not isinstance(requests, (tuple, list)):
        raise ValueError("Publication context needs a bounded list of canonical measurement requests")
    for request in requests:
        if not isinstance(request, MeasurementRequest) or request.key in context:
            raise ValueError("Publication context needs unique canonical measurement requests")
        charge += 4096 + 16 * (
            sum(len(name) + len(value) for name, value in request.criterion_values)
            + sum(len(item.expression) for item in request.selections)
        )
        if charge > budget_bytes:
            raise ValueError("Publication measurement context exceeds the metadata budget; run with more memory")
        if request.key.scientific_id != request.scientific_fingerprint():
            raise ValueError("Publication context scientific fingerprint does not match its measurement")
        context[request.key] = request
    validate_measurement_requests(tuple(context.values()))
    return context, charge


@dataclass(frozen=True)
class Interpretation:
    title: str
    study: str
    population: str | None = None
    key: str = ""

    @property
    def heading(self):
        return f"{self.study}\n{self.title}" if self.study else self.title


def interpret(plan, context, study):
    estimator = plan.measurement.estimator_id
    title = quantity(estimator)
    request = context.get(plan.measurement)
    criteria = dict(request.criterion_values) if request else {}

    def read(name):
        return json.loads(criteria.get(name, "null"))

    population = None
    key = ""
    if estimator == "state_conditioned_mean":
        state = read("state") or {}
        outcome = request.dependencies[-1] if request and request.dependencies else None
        if state.get("group") and state.get("label"):
            residue = biological_label(state["group"][-1])
            population = f"{residue} · {state['label']} state"
            if state.get("codes"):
                population += f" (DSSP {state['codes']})"
        if plan.axes == ("state_occupancy",):
            title = "State occupancy"
            key = "State observations / valid labels"
        else:
            title = f"Conditional {quantity(outcome.estimator_id)}" if outcome else "Conditional outcome"
            key = "Mean of valid outcomes in the selected state"
    elif estimator == "composition_enrichment":
        key = "Local / matched-reference mole fraction · neutral ratio 1 · neutral difference 0"
    elif estimator == "correlations":
        if (method := read("method")) in {"pearson", "spearman"}:
            title = f"{method.capitalize()} correlation of paired observables"
    elif estimator.startswith("density_"):
        weighting = read("weighting")
        title = f"Spatial {'number' if weighting == 'number' else 'mass' if weighting == 'mass' else 'quantity'} density"
        frame = {"box_center": "box-centered", "membrane": "membrane-relative",
                 "domain_pair": "domain-aligned"}.get(read("reference"))
        if frame:
            title += f" ({frame})"
        key = "Marks at saved bin centers"
        if request:
            population_selection = next((part.expression for part in request.selections
                                         if part.id == "population" and len(part.expression) <= 60), None)
            if population_selection:
                key += f" · Selection: {population_selection}"
    elif plan.geometry == "history":
        key = "Replica trajectories referenced to their initial lateral configurations"
    elif estimator == "multi_origin_msd":
        key = "Lateral displacement averaged over time origins"
    if estimator in {"event_survival_function", "restricted_mean_episode_duration"}:
        items = ["Kaplan–Meier steps" if plan.geometry == "step" else "Area under sampled survival curve"]
        if (horizon := read("horizon_ps")) is not None:
            items.append(f"Horizon {horizon:g} ps")
        if read("convention") == "observed_span":
            items.append("Observed span")
        if (gap := read("gap_ps")) is not None:
            items.append(f"Gap allowance {gap:g} ps")
        if request and len(request.dependencies) == 1:
            parent = context.get(request.dependencies[0])
            cutoff = json.loads(dict(parent.criterion_values).get("cutoff_A", "null")) if parent else None
            if cutoff is not None:
                items.append(f"Contact cutoff {cutoff:g} Å")
        key = " · ".join(items)
    if estimator in {"composition_enrichment", "contact_occupancy", "coordination_count"}:
        if (cutoff := read("cutoff_A")) is not None:
            key = " · ".join(filter(None, (key, f"Contact cutoff {cutoff:g} Å")))
    if estimator == "contact_occupancy":
        key = " · ".join(filter(None, (key, "Saved pair screening")))
    return Interpretation(title, study, population, key)


def quantity_axis(plan, description, units, *, contrast=False):
    estimator = plan.measurement.estimator_id
    if plan.geometry == "sequence":
        # The figure heading identifies the estimator and the panel identifies the contrast.
        name = {"minimum_distance_proximity": "Distance", "dssp": "State occupancy",
                "signed_surface_distance": "Signed distance", "residue_occlusion": "Occlusion"}.get(estimator)
        if name:
            return f"Δ {name.lower()} ({units})" if contrast else f"{name} ({units})"
    if estimator == "composition_enrichment":
        return "Difference in enrichment ratios" if contrast else "Local / reference mole fraction (ratio)"
    if estimator == "event_survival_function" or plan.axes == ("state_occupancy",):
        name = "Survival probability" if estimator == "event_survival_function" else "State occupancy"
        return f"Difference in {name.lower()}" if contrast else name
    if estimator in {"single_origin_msd", "multi_origin_msd"}:
        name = "Lateral MSD"
    elif estimator in {"sasa", "sasa_burial", "rmsf"}:
        name = {"sasa": "SASA", "sasa_burial": "Buried SASA", "rmsf": "RMSF"}[estimator]
    elif estimator == "state_conditioned_mean" and " (SASA)" in description.title:
        name = "Conditional SASA"
    else:
        name = quantity(estimator)
    return f"{'Difference in ' if contrast else ''}{name} ({units})"


POINTWISE_KEY = ("○ interval unavailable · × missing · + population absent · | omitted\n"
                 "□ screened · ◇ screen unresolved · ▽ invalid denominator")


def panel_label(panel, systems):
    """Name one system panel or one ordered direct contrast, target first."""
    target, reference = panel
    return systems[target][0] if reference is None else f"{systems[target][0]} − {systems[reference][0]}"


def figure_key(interpretation, summary):
    sample = summary.episode_sample_ps
    if sample is None:
        return interpretation.key
    return " · ".join(filter(None, (interpretation.key, f"Sample interval {sample:g} ps")))


def interval_note(summary):
    levels = ", ".join(confidence_label(level) for level in summary.confidence_levels)
    return f"{levels} pointwise confidence intervals" if levels else "Confidence intervals unavailable"
