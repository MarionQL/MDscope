"""Resolve display names and captions from exact request and result contracts."""

from dataclasses import dataclass
from decimal import Decimal
import json
import re

from ..config.runs import MeasurementRequest
from ..config.validation import validate_measurement_requests
from ..contracts.measurements import estimator_definition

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
_SETTINGS = {
    "cutoff_A": ("Contact cutoff", " Å"),
    "reference": ("Reference", ""),
    "weighting": ("Weighting", ""),
    "axis": ("Analysis axis", ""),
    "horizon_ps": ("Restriction horizon", " ps"),
    "duration_step_ps": ("Requested duration increment", " ps"),
    "gap_ps": ("Maximum bridged gap", " ps"),
    "fit_window_ps": ("Fit window (ps)", ""),
    "method": ("Association method", ""),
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
            raise ValueError("Publication measurement context exceeds the metadata budget")
        if request.key.scientific_id != request.scientific_fingerprint():
            raise ValueError("Publication context scientific fingerprint does not match its measurement")
        context[request.key] = request
    validate_measurement_requests(tuple(context.values()))
    return context, charge


@dataclass(frozen=True)
class Interpretation:
    title: str
    definition: str
    settings: tuple[str, ...]
    study: str
    population: str | None = None

    @property
    def heading(self):
        return f"{self.study}\n{self.title}" if self.study else self.title


def _settings(request):
    values = dict(request.criterion_values)
    result = [f"`{item.id}` selection `{item.expression}`" for item in request.selections]
    for key, (label, suffix) in _SETTINGS.items():
        if key in values:
            value = json.loads(values[key])
            if isinstance(value, str):
                value = value.replace("_", " ")
            result.append(f"{label} {value}{suffix}")
    return result


def interpret(plan, context, study):
    measurement = plan.measurement
    estimator = measurement.estimator_id
    title = quantity(estimator)
    definition = estimator_definition(estimator).reduction
    request = context.get(measurement)
    criteria = {key: json.loads(value) for key, value in request.criterion_values} if request else {}
    settings = _settings(request) if request else ["Exact request criteria unavailable in this publication"]
    population = None
    if request:
        for dependency in request.dependencies:
            if parent := context.get(dependency):
                details = _settings(parent)
                if details:
                    settings.append(f"{quantity(dependency.estimator_id)} parent — " + "; ".join(details))
    if estimator == "state_conditioned_mean":
        state = criteria.get("state", {})
        outcome = request.dependencies[-1] if request and request.dependencies else None
        # The structured request carries exact identities for the state and outcome.
        residue = biological_label(state["group"][-1]) if state.get("group") else None
        label = state.get("label")
        if residue and label:
            population = f"{residue} · {label} state"
            if state.get("codes"):
                settings.append(f"DSSP state codes {state['codes']} for {residue}")
        if plan.axes == ("state_occupancy",):
            title = "State occupancy"
            definition = "Within each replica, frames assigned to the state divided by frames with valid state labels."
        else:
            title = f"Conditional {quantity(outcome.estimator_id)}" if outcome else "Conditional outcome"
            definition = "Within each replica, mean outcome among valid outcome samples in the specified state."
    elif estimator == "correlations" and criteria.get("method") in {"pearson", "spearman"}:
        title = f"{criteria['method'].capitalize()} correlation of paired observables"
    elif estimator.startswith("density_"):
        weighting = criteria.get("weighting")
        title = f"Spatial {'number' if weighting == 'number' else 'mass' if weighting == 'mass' else 'quantity'} density"
        if criteria.get("reference") in {"box_center", "membrane", "domain_pair"}:
            frame = {"box_center": "box-centered", "membrane": "membrane-relative",
                     "domain_pair": "domain-aligned"}[criteria["reference"]]
            title += f" ({frame})"
    return Interpretation(title, definition, tuple(settings), study, population)


def quantity_axis(plan, description, units, *, contrast=False):
    estimator = plan.measurement.estimator_id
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


def write_caption(stream, plan, description, summary, systems, paths, entry, annotations):
    """Write an editable legend linked to the exact plan ID and saved receipts."""
    title = description.heading.replace("\n", " · ")
    print(f'<a id="{plan.id}"></a>\n\n## {title}\n', file=stream)
    print(description.definition, file=stream)
    if description.population:
        print(f"Population and state — {description.population}.", file=stream)
    if description.settings:
        print("\nMeasurement context — " + "; ".join(description.settings) + ".", file=stream)
    print(f"\nNamed run `{plan.measurement.run_id}`. Exact keys, hashes and source receipts are in the publication manifest.", file=stream)
    if summary is None:
        print(f"\nUnavailable — {entry.get('unavailable_reason') or plan.eligibility_reason}.\n", file=stream)
        return
    groups = {}
    if not description.population and not summary.feature_pairs:
        for _, group, _ in plan.record_keys:
            groups.setdefault(group, None)
            if len(groups) > 6:
                break
    if groups:
        examples = ", ".join(group_label(plan.measurement, group) for group in tuple(groups)[:6])
        suffix = "; additional identities are listed in the numerical export" if len(groups) > 6 else ""
        print(f"\nBiological groups — {examples}{suffix}.", file=stream)
    for pair in summary.feature_pairs:
        features = [f"{quantity(key.estimator_id)} for {group_label(key, endpoint)}"
                    for key, endpoint in pair]
        print(f"Paired observables — {features[0]} and {features[1]}.", file=stream)
    conditions = [systems[target][0] for target, reference in summary.panels if reference is None]
    contrasts = [f"{systems[target][0]} minus {systems[reference][0]}"
                 for target, reference in summary.panels if reference is not None]
    if conditions:
        print("\nConditions — " + ", ".join(conditions) + ".", file=stream)
    if contrasts:
        print("Direct contrasts — " + "; ".join(contrasts) + ".", file=stream)
    if plan.geometry == "history":
        print("Replica trajectories are referenced to their initial lateral configuration. The abscissa is elapsed trajectory time. This diagnostic does not determine a diffusion coefficient.", file=stream)
    else:
        print("System estimates give equal weight to contributing independent replicas after within-replica reduction. Exact expected and contributing replicas are listed per value in the numerical export.", file=stream)
    if plan.measurement.estimator_id == "multi_origin_msd":
        print("The abscissa is lag time over supported lateral displacement origins. This curve alone does not establish a diffusion coefficient.", file=stream)
    print(f"Recorded numerical units — {summary.units}.", file=stream)
    if plan.slice_at:
        axis, at = plan.slice_at
        print(f"Displayed slice — {'xyz'[axis]} = {at:g} Å in the named coordinate frame.", file=stream)
    if plan.geometry == "profile" or plan.geometry == "sequence":
        print("Sequence positions are shown as integer residue positions; exact residue identities are retained in the export.", file=stream)
    if plan.geometry == "map":
        print("Colored squares are marks at saved physical bin centers. Their glyph size does not encode bin extents. Comparable slices use the same absolute and signed contrast scales.", file=stream)
    if plan.geometry in {"ordered", "history", "sequence", "step"}:
        print("Gaps preserve unavailable positions. Shading or whiskers show recorded pointwise intervals where supported.", file=stream)
    if plan.geometry == "sequence":
        print("Sequence positions retain their residue and chain identities. Named regions use the validated contiguous-position annotation settings.", file=stream)
    if plan.geometry == "step":
        print("Groups without a visible estimate are retained in the export and omitted from plots when supported groups exist. Post-steps show the exact sampled Kaplan–Meier knots. Risk sets retain onset-observed episodes and right censoring.", file=stream)
    if plan.measurement.estimator_id == "restricted_mean_episode_duration":
        print("RMST is the integral of the supported survival curve through the common restriction horizon. The units describe sampled durations.", file=stream)
    if plan.measurement.estimator_id == "composition_enrichment":
        print("The numerator is the local species mole fraction and the denominator is its matched reference mole fraction. The neutral absolute ratio is one and the neutral between-system difference is zero.", file=stream)
    if plan.measurement.estimator_id == "contact_occupancy":
        print("Absolute estimates are percentages of eligible frames with contact. Differences are percentage points. A pair passes the union screen when any eligible system reaches the occupancy threshold (canonical default 20%). The exact run threshold is unavailable here; stored screening statuses govern display.", file=stream)
    if plan.geometry in {"atlas", "map"}:
        print("Color encodes the saved value. The diverging scale centers on zero for signed contrasts. Status glyphs distinguish unsupported estimates and uncertainty from measured zero.", file=stream)
    if summary.intervals:
        labels = [f"{confidence_label(level)} {method.replace('_', ' ')}" for level, method in summary.intervals]
        print("Recorded pointwise intervals — " + "; ".join(labels) + ". Intervals describe individual estimates.", file=stream)
    else:
        print("Confidence intervals are unavailable for the displayed estimates.", file=stream)
    if plan.geometry not in {"atlas", "map"}:
        print("Hollow points indicate unavailable intervals. Whiskers or bands show supported pointwise bounds.", file=stream)
    for cadence, gap, horizon, convention in summary.episodes:
        sampling = f"{cadence:g} ps" if cadence is not None else "unavailable"
        print(f"Sample interval {sampling}; gap allowance {gap:g} ps; restriction horizon {horizon:g} ps; duration convention {convention.replace('_', ' ')}.", file=stream)
        if convention == "observed_span":
            print("Observed span runs from the first to the last observed in-episode sample.", file=stream)
    if summary.conditional:
        print("Saved conditional support by system (state assignments / valid labels; valid in-state outcomes; status):", file=stream)
        for system, group, assigned, valid, outcomes, status in summary.conditional:
            print(f"- {systems[system][0]} · {description.population or group_label(plan.measurement, group)} — {assigned}/{valid}; {outcomes}; {support_label(status)}.", file=stream)
        if contrasts:
            print("A conditional outcome contrast requires supported outcomes in both conditions.", file=stream)
    for name in ("conditional_support", "episode_support"):
        if found := summary.support.get(name):
            print(f"Recorded {name.replace('_', ' ')} — " + ", ".join(support_label(x) for x in sorted(found)) + ".", file=stream)
    if summary.additional_support:
        print("Additional recorded support combinations appear in the full numerical export.", file=stream)
    if plan.geometry in {"sequence", "atlas"} and annotations:
        print("Sequence annotations — " + "; ".join(
            f"{item['label']} on chain {item['chain']} ({item['kind']})" for item in annotations
        ) + ". Exact chain positions accompany the receipt.", file=stream)
    if plan.connectivity and any("_connections." in path.name for path in paths):
        print("Ordered track arrows follow the saved direction. Width scales with the larger supported system estimate; descriptive color gives the condition with the larger estimate beyond the neutral band. Dashed arrows have no supported interval.", file=stream)
    if paths:
        print("\nFigure files — " + ", ".join(f"[`{path.name}`]({path.name})" for path in paths) + ".\n", file=stream)
